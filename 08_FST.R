################################################################################
# 08_FST.R
#
# Population Structure Pipeline
# Pairwise weighted FST analysis based on VCFtools log files
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#   - Input/FST/*.log
#
# Output:
#   Tables:
#     Results/Tables/Pairwise_FST.txt
#     Results/Tables/Pairwise_FST_long.txt
#     Results/Tables/Global_weighted_FST.txt
#
#   Figures:
#     Results/Figures/Pairwise_FST_heatmap.tiff
#     Results/Figures/Pairwise_FST_heatmap.pdf
#
#   Objects:
#     Results/Objects/Pairwise_FST.rds
#
# Notes:
#   - Weighted FST is extracted from VCFtools *.log files.
#   - Log file names must contain population pairs separated by '_vs_'.
#     Example: AkAES_vs_KaAES.log
#   - Population sizes are calculated automatically from data.rds.
################################################################################

rm(list = ls())
gc()

message("[08_FST] Starting pairwise FST analysis...")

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

required_packages <- c("ggplot2", "dplyr", "tidyr", "readr", "tibble", "scales")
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
library(scales)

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
    "marker_metadata"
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

extract_weighted_fst <- function(file) {
  txt <- readLines(file, warn = FALSE)
  
  weighted_lines <- txt[grep("weighted\\s+Fst\\s+estimate", txt, ignore.case = TRUE)]
  
  if (length(weighted_lines) == 0) {
    weighted_lines <- txt[grep("weighted\\s+FST\\s+estimate", txt, ignore.case = TRUE)]
  }
  
  if (length(weighted_lines) == 0) {
    warning("No weighted FST found in: ", file)
    return(NA_real_)
  }
  
  line <- weighted_lines[length(weighted_lines)]
  value_text <- sub(".*:\\s*", "", line)
  value_text <- gsub("[^0-9eE+\\.-]", "", value_text)
  value <- suppressWarnings(as.numeric(value_text))
  
  if (is.na(value)) {
    warning("Could not parse weighted FST value from: ", file)
  }
  
  value
}

parse_comparison_name <- function(file) {
  comparison <- tools::file_path_sans_ext(basename(file))
  comparison <- gsub("\\.weir$", "", comparison, ignore.case = TRUE)
  comparison <- gsub("\\.fst$", "", comparison, ignore.case = TRUE)
  comparison
}

interpret_fst <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x < 0.05 ~ "Little differentiation",
    x < 0.15 ~ "Moderate differentiation",
    x < 0.25 ~ "Great differentiation",
    TRUE ~ "Very great differentiation"
  )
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
fst_dir <- get_config_value(c("fst_dir", "FST_DIR", "dir_fst"), file.path(input_dir, "FST"))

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

message("[08_FST] Reading prepared data: ", input_rds)
data_obj <- readRDS(input_rds)
input_objects <- extract_input_objects(data_obj)

sample_info <- standardize_sample_info(
  geno_df = input_objects$geno,
  sample_info = input_objects$sample_info
)

populations <- sort(unique(as.character(sample_info$Population)))
population_sizes <- table(sample_info$Population)
population_sizes <- population_sizes[populations]

message("[08_FST] Populations: ", paste(populations, collapse = ", "))
message("[08_FST] Population sizes: ", paste(names(population_sizes), population_sizes, sep = "=", collapse = ", "))

################################################################################
# Read VCFtools log files
################################################################################

if (!dir.exists(fst_dir)) {
  stop("FST directory was not found: ", fst_dir)
}

log_files <- list.files(
  fst_dir,
  pattern = "\\.log$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(log_files) == 0) {
  stop("No .log files found in FST directory: ", fst_dir)
}

expected_files <- length(populations) * (length(populations) - 1) / 2

message("[08_FST] FST log files found: ", length(log_files))
message("[08_FST] Expected pairwise files: ", expected_files)

if (length(log_files) != expected_files) {
  warning(
    "Expected ", expected_files, " log files for ", length(populations),
    " populations, but found ", length(log_files), ". The script will continue, but please check missing/extra comparisons."
  )
}

comparisons <- vapply(log_files, parse_comparison_name, character(1))

pairs <- strsplit(comparisons, "_vs_", fixed = TRUE)
valid_pair <- vapply(pairs, length, integer(1)) == 2

if (!all(valid_pair)) {
  stop(
    "Some log file names do not contain '_vs_': ",
    paste(basename(log_files[!valid_pair]), collapse = ", ")
  )
}

pair_df <- data.frame(
  File = basename(log_files),
  Comparison = comparisons,
  Population1 = vapply(pairs, `[`, character(1), 1),
  Population2 = vapply(pairs, `[`, character(1), 2),
  Weighted_FST = vapply(log_files, extract_weighted_fst, numeric(1)),
  stringsAsFactors = FALSE
)

unknown_pops <- setdiff(unique(c(pair_df$Population1, pair_df$Population2)), populations)
if (length(unknown_pops) > 0) {
  stop(
    "Some population names from FST log files were not found in data.rds: ",
    paste(unknown_pops, collapse = ", "),
    "\nExpected populations: ", paste(populations, collapse = ", ")
  )
}

if (any(is.na(pair_df$Weighted_FST))) {
  warning("Some weighted FST values are NA. Check VCFtools log files listed in Pairwise_FST_long.txt.")
}

pair_df <- pair_df %>%
  dplyr::mutate(
    Population1 = factor(Population1, levels = populations),
    Population2 = factor(Population2, levels = populations),
    Interpretation = interpret_fst(Weighted_FST)
  ) %>%
  dplyr::arrange(Population1, Population2)

################################################################################
# Create symmetric FST matrix
################################################################################

message("[08_FST] Creating pairwise FST matrix...")

fst_matrix <- matrix(
  0,
  nrow = length(populations),
  ncol = length(populations),
  dimnames = list(populations, populations)
)

for (i in seq_len(nrow(pair_df))) {
  p1 <- as.character(pair_df$Population1[i])
  p2 <- as.character(pair_df$Population2[i])
  value <- pair_df$Weighted_FST[i]
  
  fst_matrix[p1, p2] <- value
  fst_matrix[p2, p1] <- value
}

fst_matrix_rounded <- round(fst_matrix, 5)

################################################################################
# Global weighted mean FST
################################################################################

message("[08_FST] Calculating global weighted mean FST...")

upper_pairs <- which(upper.tri(fst_matrix), arr.ind = TRUE)
upper_values <- fst_matrix[upper_pairs]
upper_pop1 <- rownames(fst_matrix)[upper_pairs[, 1]]
upper_pop2 <- colnames(fst_matrix)[upper_pairs[, 2]]
upper_weights <- as.numeric(population_sizes[upper_pop1]) * as.numeric(population_sizes[upper_pop2])

valid_global <- !is.na(upper_values) & !is.na(upper_weights)

global_weighted_fst <- sum(upper_values[valid_global] * upper_weights[valid_global]) / sum(upper_weights[valid_global])

global_fst_table <- data.frame(
  Statistic = c(
    "Number of populations",
    "Number of pairwise comparisons",
    "Global weighted mean FST"
  ),
  Value = c(
    length(populations),
    sum(valid_global),
    round(global_weighted_fst, 6)
  ),
  stringsAsFactors = FALSE
)

################################################################################
# Save tables and objects
################################################################################

message("[08_FST] Saving tables and objects...")

readr::write_tsv(
  as.data.frame(fst_matrix_rounded) %>% tibble::rownames_to_column("Population"),
  file.path(tables_dir, "Pairwise_FST.txt")
)

readr::write_tsv(
  pair_df %>%
    dplyr::mutate(Weighted_FST = round(Weighted_FST, 6)),
  file.path(tables_dir, "Pairwise_FST_long.txt")
)

readr::write_tsv(
  global_fst_table,
  file.path(tables_dir, "Global_weighted_FST.txt")
)

fst_results <- list(
  fst_matrix = fst_matrix,
  fst_matrix_rounded = fst_matrix_rounded,
  pairwise_table = pair_df,
  population_sizes = population_sizes,
  global_weighted_fst = global_weighted_fst,
  input_rds = input_rds,
  fst_dir = fst_dir,
  log_files = log_files
)

saveRDS(fst_results, file.path(objects_dir, "Pairwise_FST.rds"))

################################################################################
# Heatmap
################################################################################

message("[08_FST] Building heatmap...")

heatmap_df <- as.data.frame(as.table(fst_matrix))
colnames(heatmap_df) <- c("Population1", "Population2", "Weighted_FST")

heatmap_df <- heatmap_df %>%
  dplyr::mutate(
    Population1 = factor(Population1, levels = populations),
    Population2 = factor(Population2, levels = populations),
    Label = sprintf("%.3f", Weighted_FST)
  )

max_fst <- max(fst_matrix, na.rm = TRUE)
if (!is.finite(max_fst) || max_fst <= 0) max_fst <- 1

base_theme <- ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    axis.title = element_blank(),
    
    axis.text.x = element_text(
      size = 13,
      colour = "black",
      angle = 0,          # горизонтально
      hjust = 0.5,
      vjust = 0,
      margin = margin(b = 8)
    ),
    
    axis.text.y = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.ticks = element_blank(),
    
    panel.grid = element_blank(),
    
    panel.border = element_blank(),   # убрать рамку
    
    axis.line = element_blank(),      # убрать линии осей
    
    plot.background = element_rect(fill = "white", colour = NA),
    
    panel.background = element_rect(fill = "white", colour = NA),
    
    legend.title = element_text(size = 13),
    
    legend.text = element_text(size = 11),
    
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    )
  )

p_heatmap <- ggplot2::ggplot(
  heatmap_df,
  ggplot2::aes(x = Population2, y = Population1, fill = Weighted_FST)
) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2::geom_text(ggplot2::aes(label = Label), size = 4.6, colour = "black") +
  ggplot2::scale_fill_gradient(
    low = "white",
    high = "firebrick",
    limits = c(0, max_fst),
    name = "Weighted FST"
  ) +
  ggplot2::scale_x_discrete(position = "top") +
  ggplot2::coord_fixed() +
  ggplot2::labs(
    title = "Pairwise weighted FST among barley populations"
  ) + base_theme


save_ggplot_both(
  plot_object = p_heatmap,
  file_base = file.path(figures_dir, "Pairwise_FST_heatmap"),
  width = 7.2,
  height = 6.2,
  dpi = 600
)

################################################################################
# Console output
################################################################################

cat("\n")
cat("=========================================\n")
cat(" Pairwise weighted FST analysis completed\n")
cat("=========================================\n")
cat("Populations             :", length(populations), "\n")
cat("Expected comparisons    :", expected_files, "\n")
cat("Log files found         :", length(log_files), "\n")
cat("Global weighted mean FST:", round(global_weighted_fst, 6), "\n\n")

print(fst_matrix_rounded)

message("[08_FST] Done.")
message("[08_FST] Tables saved to: ", tables_dir)
message("[08_FST] Figures saved to: ", figures_dir)
message("[08_FST] RDS saved to: ", file.path(objects_dir, "Pairwise_FST.rds"))

################################################################################
# End of 08_FST.R
################################################################################
