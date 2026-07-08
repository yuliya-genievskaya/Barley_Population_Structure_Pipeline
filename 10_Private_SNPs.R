################################################################################
# 10_Private_SNPs.R
#
# Population Structure Pipeline
# Detection of population-specific private SNPs
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#   - Results/Objects/marker_map_all.rds or Input/Marker_information.txt
#
# Output:
#   Tables:
#     Results/Tables/Private_SNPs.txt
#     Results/Tables/Private_SNPs_Summary.txt
#     Results/Tables/Private_SNPs_by_chromosome.txt
#
#   Figures:
#     Results/Figures/Private_SNPs_by_population.tiff/pdf
#     Results/Figures/Private_SNPs_by_population_chromosome.tiff/pdf
#
#   Objects:
#     Results/Objects/PrivateSNPs.rds
#     Results/Objects/PrivateSNPs_summary.rds
#
# Notes:
#   - Genotypes are coded as 0, 1, 2; missing values are allowed as NA.
#   - A private SNP is defined here as a marker where the alternative allele
#     is present in exactly one population and absent from all other populations.
################################################################################

rm(list = ls())
gc()

message("[10_Private_SNPs] Starting private SNP analysis...")

################################################################################
# Source project configuration and shared functions
################################################################################

if (!file.exists("config.R")) {
  stop("config.R was not found in the working directory: ", getwd())
}
source("config.R")

if (!file.exists("functions.R")) {
  stop("functions.R was not found in the working directory: ", getwd())
}
source("functions.R")

################################################################################
# Required packages
################################################################################

required_packages <- c("ggplot2", "dplyr", "tidyr", "readr", "tibble", "data.table")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(data.table)

################################################################################
# Helper functions
################################################################################

safe_dir_create_local <- function(path) {
  if (exists("safe_dir_create", inherits = TRUE)) {
    return(safe_dir_create(path))
  }
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

get_config_value <- function(possible_names, default = NULL) {
  for (nm in possible_names) {
    if (exists(nm, inherits = TRUE)) {
      value <- get(nm, inherits = TRUE)
      if (!is.null(value)) return(value)
    }
  }
  default
}

get_first_existing_file <- function(paths) {
  paths <- unique(paths[!is.na(paths) & nzchar(paths)])
  existing <- paths[file.exists(paths)]
  if (length(existing) == 0) return(NA_character_)
  existing[1]
}

read_table_auto_local <- function(file) {
  if (exists("read_table_auto", inherits = TRUE)) {
    return(read_table_auto(file))
  }
  first_line <- readLines(file, n = 1, warn = FALSE)
  sep <- "\t"
  if (grepl(";", first_line) && !grepl("\t", first_line)) sep <- ";"
  if (grepl(",", first_line) && !grepl("\t", first_line)) sep <- ","
  utils::read.table(
    file,
    header = TRUE,
    sep = sep,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = "\"",
    na.strings = c("NA", "NaN", "", " ", ".")
  )
}

extract_input_objects <- function(data_obj) {
  out <- list(
    geno = NULL,
    sample_info = NULL,
    marker_info = NULL
  )
  
  if (is.data.frame(data_obj) || is.matrix(data_obj)) {
    out$geno <- as.data.frame(data_obj, check.names = FALSE)
    return(out)
  }
  
  if (!is.list(data_obj)) {
    stop("data.rds must contain either a matrix/data.frame or a list with genotype data.")
  }
  
  geno_names <- c(
    "geno", "genotypes", "geno_matrix", "snp_matrix", "SNP_matrix",
    "SNP_numeric", "snp_numeric", "X", "G", "numeric_genotypes",
    "geno_numeric", "markers", "snp"
  )
  sample_names <- c(
    "sample_info", "samples", "metadata", "meta", "sample_metadata",
    "pheno", "individuals", "accessions", "pop_info", "population_info"
  )
  marker_names <- c(
    "marker_info", "markers_info", "map", "snp_info", "SNP_info",
    "marker_metadata", "marker_map", "marker_map_all"
  )
  
  for (nm in geno_names) {
    if (nm %in% names(data_obj)) {
      out$geno <- as.data.frame(data_obj[[nm]], check.names = FALSE)
      break
    }
  }
  
  for (nm in sample_names) {
    if (nm %in% names(data_obj)) {
      out$sample_info <- as.data.frame(data_obj[[nm]], check.names = FALSE)
      break
    }
  }
  
  for (nm in marker_names) {
    if (nm %in% names(data_obj)) {
      out$marker_info <- as.data.frame(data_obj[[nm]], check.names = FALSE)
      break
    }
  }
  
  if (is.null(out$geno)) {
    candidate_lengths <- vapply(data_obj, function(x) {
      if (is.data.frame(x) || is.matrix(x)) ncol(x) else 0L
    }, integer(1))
    
    if (length(candidate_lengths) > 0 && max(candidate_lengths, na.rm = TRUE) > 2) {
      out$geno <- as.data.frame(data_obj[[which.max(candidate_lengths)]], check.names = FALSE)
    }
  }
  
  if (is.null(out$geno)) {
    stop("Could not identify genotype matrix inside data.rds. Please check object names.")
  }
  
  out
}

standardize_sample_info <- function(geno_df, sample_info = NULL) {
  n <- nrow(geno_df)
  
  population_col_candidates <- c(
    "Population", "population", "Pop", "pop", "Group", "group", "Origin", "origin"
  )
  sample_col_candidates <- c(
    "SampleID", "sample_id", "Sample", "sample", "ID", "id", "Genotype",
    "genotype", "Accession", "accession", "QB", "Code", "code"
  )
  
  if (is.null(sample_info)) {
    sample_info <- data.frame(row_id = seq_len(n), stringsAsFactors = FALSE)
  } else {
    sample_info <- as.data.frame(sample_info, check.names = FALSE)
    if (nrow(sample_info) != n) {
      warning(
        "sample_info has ", nrow(sample_info), " rows, but genotype matrix has ", n,
        " rows. Reconstructing sample_info from genotype table."
      )
      sample_info <- data.frame(row_id = seq_len(n), stringsAsFactors = FALSE)
    }
  }
  
  if (!"Population" %in% names(sample_info)) {
    pop_col <- intersect(population_col_candidates, names(sample_info))[1]
    if (!is.na(pop_col)) {
      sample_info$Population <- as.character(sample_info[[pop_col]])
    } else if ("population" %in% names(geno_df)) {
      sample_info$Population <- as.character(geno_df$population)
    } else if ("Population" %in% names(geno_df)) {
      sample_info$Population <- as.character(geno_df$Population)
    } else if ("Pop" %in% names(geno_df)) {
      sample_info$Population <- as.character(geno_df$Pop)
    } else {
      stop("Population column was not found. Expected 'population' or 'Population'.")
    }
  }
  
  if (!"SampleID" %in% names(sample_info)) {
    id_col <- intersect(sample_col_candidates, names(sample_info))[1]
    if (!is.na(id_col)) {
      sample_info$SampleID <- as.character(sample_info[[id_col]])
    } else if ("SampleID" %in% names(geno_df)) {
      sample_info$SampleID <- as.character(geno_df$SampleID)
    } else if ("sample" %in% names(geno_df)) {
      sample_info$SampleID <- as.character(geno_df$sample)
    } else if (!is.null(rownames(geno_df)) && all(nzchar(rownames(geno_df)))) {
      sample_info$SampleID <- rownames(geno_df)
    } else {
      sample_info$SampleID <- paste0("QB", sprintf("%02d", seq_len(n)))
    }
  }
  
  sample_info$Population <- as.factor(sample_info$Population)
  sample_info$SampleID <- as.character(sample_info$SampleID)
  sample_info
}

prepare_genotype_matrix_no_imputation <- function(geno_df, sample_info) {
  geno_df <- as.data.frame(geno_df, check.names = FALSE)
  
  metadata_columns <- c(
    "Population", "population", "Pop", "pop", "Group", "group", "Origin", "origin",
    "SampleID", "sample_id", "Sample", "sample", "ID", "id", "Genotype",
    "genotype", "Accession", "accession", "QB", "Code", "code", "row_id"
  )
  
  marker_cols <- setdiff(names(geno_df), metadata_columns)
  
  if (length(marker_cols) == 0) {
    stop("No marker columns were detected in the genotype matrix.")
  }
  
  x <- geno_df[, marker_cols, drop = FALSE]
  
  x_numeric <- as.data.frame(lapply(x, function(v) {
    if (is.factor(v)) v <- as.character(v)
    suppressWarnings(as.numeric(v))
  }), check.names = FALSE)
  
  all_na_markers <- names(x_numeric)[vapply(x_numeric, function(v) all(is.na(v)), logical(1))]
  if (length(all_na_markers) > 0) {
    warning("Removing ", length(all_na_markers), " markers with all NA/non-numeric values.")
    x_numeric <- x_numeric[, setdiff(names(x_numeric), all_na_markers), drop = FALSE]
  }
  
  if (ncol(x_numeric) < 2) {
    stop("Fewer than two numeric markers remained after filtering.")
  }
  
  values <- unique(as.vector(as.matrix(x_numeric)))
  values <- values[!is.na(values)]
  wrong_values <- values[!(values %in% c(0, 1, 2))]
  if (length(wrong_values) > 0) {
    stop(
      "Unexpected genotype values detected. Allowed values are only 0, 1, 2 and NA. Unexpected values: ",
      paste(wrong_values, collapse = ", ")
    )
  }
  
  rownames(x_numeric) <- make.unique(sample_info$SampleID)
  as.matrix(x_numeric)
}

alt_allele_frequency <- function(g) {
  nAA <- sum(g == 0, na.rm = TRUE)
  nAB <- sum(g == 1, na.rm = TRUE)
  nBB <- sum(g == 2, na.rm = TRUE)
  total <- 2 * (nAA + nAB + nBB)
  
  if (total == 0) return(NA_real_)
  
  (nAB + 2 * nBB) / total
}

called_genotypes <- function(g) {
  sum(!is.na(g))
}

private_snp_for_marker <- function(g, population, marker) {
  populations <- sort(unique(as.character(population)))
  present <- logical(length(populations))
  names(present) <- populations
  freq <- numeric(length(populations))
  names(freq) <- populations
  called <- integer(length(populations))
  names(called) <- populations
  alt_count <- integer(length(populations))
  names(alt_count) <- populations
  
  for (pop in populations) {
    idx <- as.character(population) == pop
    gp <- g[idx]
    
    present[pop] <- any(gp > 0, na.rm = TRUE)
    freq[pop] <- alt_allele_frequency(gp)
    called[pop] <- called_genotypes(gp)
    alt_count[pop] <- sum(gp == 1, na.rm = TRUE) + 2 * sum(gp == 2, na.rm = TRUE)
  }
  
  if (sum(present, na.rm = TRUE) == 1) {
    private_population <- names(which(present))
    return(data.frame(
      Population = private_population,
      Marker = marker,
      Alt_Allele_Frequency = freq[private_population],
      Alt_Allele_Count = alt_count[private_population],
      Called_Genotypes = called[private_population],
      Populations_with_alt_allele = sum(present, na.rm = TRUE),
      stringsAsFactors = FALSE
    ))
  }
  
  NULL
}

save_ggplot_both <- function(plot_object, file_base, width, height, dpi = 600) {
  tiff_file <- paste0(file_base, ".tiff")
  pdf_file  <- paste0(file_base, ".pdf")
  
  ggplot2::ggsave(
    filename = tiff_file,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    compression = "lzw"
  )
  
  ggplot2::ggsave(
    filename = pdf_file,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf
  )
}

################################################################################
# Project directories
################################################################################

results_dir <- get_config_value(c("results_dir", "RESULTS_DIR", "dir_results"), "Results")
tables_dir  <- get_config_value(c("tables_dir", "TABLES_DIR", "dir_tables"), file.path(results_dir, "Tables"))
figures_dir <- get_config_value(c("figures_dir", "FIGURES_DIR", "dir_figures"), file.path(results_dir, "Figures"))
objects_dir <- get_config_value(
  c("objects_dir", "OBJECTS_DIR", "dir_objects", "rds_dir", "RDS_DIR", "dir_rds"),
  file.path(results_dir, "Objects")
)
input_dir <- get_config_value(c("input_dir", "INPUT_DIR", "dir_input"), "Input")

safe_dir_create_local(results_dir)
safe_dir_create_local(tables_dir)
safe_dir_create_local(figures_dir)
safe_dir_create_local(objects_dir)

################################################################################
# Read prepared data
################################################################################

input_rds_from_config <- get_config_value(
  c(
    "data_rds", "DATA_RDS", "prepared_data_rds", "prepared_data_file",
    "prepared_rds", "PREPARED_RDS", "input_rds", "INPUT_RDS"
  ),
  NULL
)

input_rds <- get_first_existing_file(c(
  input_rds_from_config,
  file.path(objects_dir, "data.rds"),
  file.path("Results", "Objects", "data.rds"),
  "data.rds",
  file.path(input_dir, "data.rds"),
  file.path("Input", "data.rds")
))

if (is.na(input_rds)) {
  stop("Could not find data.rds. Expected Results/Objects/data.rds or path from config.R.")
}

message("[10_Private_SNPs] Reading prepared data: ", input_rds)
data_obj <- readRDS(input_rds)
input_objects <- extract_input_objects(data_obj)

sample_info <- standardize_sample_info(
  geno_df = input_objects$geno,
  sample_info = input_objects$sample_info
)

geno_matrix <- prepare_genotype_matrix_no_imputation(
  geno_df = input_objects$geno,
  sample_info = sample_info
)

if (nrow(geno_matrix) != nrow(sample_info)) {
  stop("Genotype matrix and sample metadata have different number of rows after preparation.")
}

markers <- colnames(geno_matrix)
population <- sample_info$Population
populations <- sort(unique(as.character(population)))

message("[10_Private_SNPs] Samples: ", nrow(geno_matrix))
message("[10_Private_SNPs] Markers: ", ncol(geno_matrix))
message("[10_Private_SNPs] Populations: ", paste(populations, collapse = ", "))

################################################################################
# Read marker map
################################################################################

marker_map <- NULL

marker_map_rds <- get_first_existing_file(c(
  file.path(objects_dir, "marker_map_all.rds"),
  file.path(objects_dir, "marker_map_clean.rds"),
  file.path("Results", "Objects", "marker_map_all.rds"),
  file.path("Results", "Objects", "marker_map_clean.rds")
))

if (!is.na(marker_map_rds)) {
  message("[10_Private_SNPs] Reading marker map: ", marker_map_rds)
  marker_map <- readRDS(marker_map_rds)
} else if (!is.null(input_objects$marker_info)) {
  marker_map <- input_objects$marker_info
} else {
  marker_file_from_config <- get_config_value(
    c("marker_info_file", "MARKER_INFO_FILE", "marker_file", "MARKER_FILE"),
    NULL
  )
  marker_file <- get_first_existing_file(c(
    marker_file_from_config,
    file.path(input_dir, "Marker_information.txt"),
    file.path("Input", "Marker_information.txt"),
    "Marker_information.txt"
  ))
  
  if (!is.na(marker_file)) {
    message("[10_Private_SNPs] Reading marker map: ", marker_file)
    marker_map <- read_table_auto_local(marker_file)
  }
}

if (is.null(marker_map)) {
  warning("Marker map was not found. Chromosome and position columns will be NA.")
  marker_map <- data.frame(
    Marker = markers,
    Chromosome = NA_character_,
    Position = NA_real_,
    stringsAsFactors = FALSE
  )
}

required_map_columns <- c("Marker", "Chromosome", "Position")
if (!all(required_map_columns %in% names(marker_map))) {
  warning("Marker map does not contain Marker, Chromosome and Position columns. Chromosome and position will be set to NA.")
  marker_map <- data.frame(
    Marker = markers,
    Chromosome = NA_character_,
    Position = NA_real_,
    stringsAsFactors = FALSE
  )
} else {
  marker_map <- marker_map[, required_map_columns]
  marker_map$Marker <- as.character(marker_map$Marker)
  marker_map$Chromosome <- as.character(marker_map$Chromosome)
  marker_map$Position <- suppressWarnings(as.numeric(marker_map$Position))
}

################################################################################
# Detect private SNPs
################################################################################

message("[10_Private_SNPs] Searching private SNPs...")

private_list <- vector("list", length(markers))
private_counter <- 1L

for (m in seq_along(markers)) {
  res <- private_snp_for_marker(
    g = geno_matrix[, m],
    population = population,
    marker = markers[m]
  )
  
  if (!is.null(res)) {
    private_list[[private_counter]] <- res
    private_counter <- private_counter + 1L
  }
}

private_snps <- dplyr::bind_rows(private_list)

if (nrow(private_snps) == 0) {
  private_snps <- data.frame(
    Population = character(0),
    Marker = character(0),
    Alt_Allele_Frequency = numeric(0),
    Alt_Allele_Count = integer(0),
    Called_Genotypes = integer(0),
    Populations_with_alt_allele = integer(0),
    stringsAsFactors = FALSE
  )
}

message("[10_Private_SNPs] Private SNPs found: ", nrow(private_snps))

private_snps <- private_snps %>%
  dplyr::left_join(marker_map, by = "Marker") %>%
  dplyr::select(
    Population,
    Marker,
    Chromosome,
    Position,
    Alt_Allele_Frequency,
    Alt_Allele_Count,
    Called_Genotypes,
    Populations_with_alt_allele
  ) %>%
  dplyr::mutate(
    Alt_Allele_Frequency = round(Alt_Allele_Frequency, 6)
  ) %>%
  dplyr::arrange(Population, Chromosome, Position, Marker)

################################################################################
# Summary tables
################################################################################

summary_table <- private_snps %>%
  dplyr::count(Population, name = "Private_SNPs") %>%
  dplyr::right_join(
    data.frame(Population = populations, stringsAsFactors = FALSE),
    by = "Population"
  ) %>%
  dplyr::mutate(Private_SNPs = ifelse(is.na(Private_SNPs), 0L, Private_SNPs)) %>%
  dplyr::arrange(factor(Population, levels = populations))

chromosome_summary <- private_snps %>%
  dplyr::filter(!is.na(Chromosome)) %>%
  dplyr::count(Population, Chromosome, name = "Private_SNPs") %>%
  tidyr::complete(
    Population = populations,
    Chromosome = sort(unique(marker_map$Chromosome[!is.na(marker_map$Chromosome)])),
    fill = list(Private_SNPs = 0L)
  ) %>%
  dplyr::arrange(Population, Chromosome)

################################################################################
# Save tables and objects
################################################################################

message("[10_Private_SNPs] Saving tables and objects...")

readr::write_tsv(private_snps, file.path(tables_dir, "Private_SNPs.txt"))
readr::write_tsv(summary_table, file.path(tables_dir, "Private_SNPs_Summary.txt"))
readr::write_tsv(chromosome_summary, file.path(tables_dir, "Private_SNPs_by_chromosome.txt"))

saveRDS(private_snps, file.path(objects_dir, "PrivateSNPs.rds"))
saveRDS(summary_table, file.path(objects_dir, "PrivateSNPs_summary.rds"))
saveRDS(chromosome_summary, file.path(objects_dir, "PrivateSNPs_by_chromosome.rds"))

################################################################################
# Figures
################################################################################

message("[10_Private_SNPs] Building figures...")

base_theme <- ggplot2::theme_bw(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    axis.title = ggplot2::element_text(size = 15, face = "bold", colour = "black"),
    axis.text = ggplot2::element_text(size = 13, colour = "black"),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid = ggplot2::element_blank(),
    legend.title = ggplot2::element_text(size = 13, face = "bold", colour = "black"),
    legend.text = ggplot2::element_text(size = 11, colour = "black")
  )

p_summary <- ggplot2::ggplot(
  summary_table,
  ggplot2::aes(x = Population, y = Private_SNPs)
) +
  ggplot2::geom_col(fill = "grey70", colour = "black", linewidth = 0.3, width = 0.72) +
  ggplot2::labs(
    title = "Private SNPs by population",
    x = "Population",
    y = "Number of private SNPs"
  ) +
  base_theme +
  ggplot2::theme(legend.position = "none")

save_ggplot_both(
  plot_object = p_summary,
  file_base = file.path(figures_dir, "Private_SNPs_by_population"),
  width = 9,
  height = 5.2,
  dpi = 600
)

if (nrow(chromosome_summary) > 0 && any(chromosome_summary$Private_SNPs > 0)) {
  p_chr <- ggplot2::ggplot(
    chromosome_summary,
    ggplot2::aes(x = Chromosome, y = Private_SNPs, fill = Population)
  ) +
    ggplot2::geom_col(colour = "black", linewidth = 0.2, width = 0.75) +
    ggplot2::facet_wrap(~ Population, ncol = 3, scales = "free_y") +
    ggplot2::labs(
      title = "Private SNPs by chromosome and population",
      x = "Chromosome",
      y = "Number of private SNPs",
      fill = "Population"
    ) +
    base_theme +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 90,
        size = 11,
        colour = "black",
        vjust = 0.5,
        hjust = 1
      ),
      legend.position = "none"
    )
  
  save_ggplot_both(
    plot_object = p_chr,
    file_base = file.path(figures_dir, "Private_SNPs_by_population_chromosome"),
    width = 11,
    height = 6.5,
    dpi = 600
  )
}

################################################################################
# Console output
################################################################################

cat("\n")
cat("=========================================\n")
cat(" Private SNP analysis completed\n")
cat("=========================================\n")
cat("Samples      :", nrow(geno_matrix), "\n")
cat("Markers      :", ncol(geno_matrix), "\n")
cat("Populations  :", length(populations), "\n")
cat("Private SNPs :", nrow(private_snps), "\n\n")

print(summary_table)

message("[10_Private_SNPs] Done.")
message("[10_Private_SNPs] Tables saved to: ", tables_dir)
message("[10_Private_SNPs] Figures saved to: ", figures_dir)
message("[10_Private_SNPs] RDS saved to: ", file.path(objects_dir, "PrivateSNPs.rds"))

################################################################################
# End of 10_Private_SNPs.R
################################################################################
