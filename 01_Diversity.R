################################################################################
# 03_Diversity.R
#
# Population Structure Pipeline
# Genetic diversity indices by population for 86 barley accessions
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#
# Output:
#   Tables:
#     Results/Tables/Population_statistics.txt
#     Results/Tables/Population_statistics_full.txt
#     Results/Tables/Population_summary.txt
#     Results/Tables/Marker_diversity_statistics.txt
#
#   Figures:
#     Results/Figures/Diversity_MAF.tiff/pdf
#     Results/Figures/Diversity_Ho_He.tiff/pdf
#     Results/Figures/Diversity_PIC.tiff/pdf
#     Results/Figures/Diversity_Shannon.tiff/pdf
#     Results/Figures/Diversity_Fis.tiff/pdf
#     Results/Figures/Diversity_PPL.tiff/pdf
#
#   Objects:
#     Results/Objects/diversity_results.rds
#
# Notes:
#   - Missing values are NOT imputed before diversity calculations.
#   - Population colours are taken from config.R.
#
################################################################################

rm(list = ls())
gc()

message("[03_Diversity] Starting genetic diversity analysis...")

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

required_packages <- c("ggplot2", "dplyr", "tidyr", "readr", "tibble")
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
    na.strings = c("NA", "NaN", "", " ")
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
  
  rownames(x_numeric) <- make.unique(sample_info$SampleID)
  as.matrix(x_numeric)
}

get_population_style_from_config <- function(populations, possible_names, style_label) {
  populations <- as.character(populations)
  pop_levels <- levels(factor(populations))
  
  style_object <- get_config_value(possible_names, default = NULL)
  
  if (is.null(style_object)) {
    stop(
      style_label, " was not found in config.R. Expected one of: ",
      paste(possible_names, collapse = ", "),
      call. = FALSE
    )
  }
  
  if (is.null(names(style_object))) {
    if (length(style_object) < length(pop_levels)) {
      stop(
        style_label, " in config.R has no names and contains fewer values than populations.",
        call. = FALSE
      )
    }
    style_object <- setNames(style_object[seq_along(pop_levels)], pop_levels)
  }
  
  missing_levels <- setdiff(pop_levels, names(style_object))
  if (length(missing_levels) > 0) {
    stop(
      style_label, " in config.R does not contain values for population(s): ",
      paste(missing_levels, collapse = ", "),
      call. = FALSE
    )
  }
  
  style_object[pop_levels]
}

################################################################################
# Diversity functions
# Defined only if absent from functions.R, so this script does not require
# overwriting the current project functions.R.
################################################################################

if (!exists("calc_maf", inherits = TRUE)) {
  calc_maf <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_real_)
    p <- mean(x) / 2
    min(p, 1 - p)
  }
}

if (!exists("calc_ho", inherits = TRUE)) {
  calc_ho <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_real_)
    mean(x == 1)
  }
}

if (!exists("calc_he", inherits = TRUE)) {
  calc_he <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_real_)
    p <- mean(x) / 2
    2 * p * (1 - p)
  }
}

if (!exists("calc_pic", inherits = TRUE)) {
  calc_pic <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_real_)
    p <- mean(x) / 2
    1 - (p^2 + (1 - p)^2) - 2 * p^2 * (1 - p)^2
  }
}

if (!exists("calc_shannon", inherits = TRUE)) {
  calc_shannon <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_real_)
    p <- mean(x) / 2
    if (p <= 0 || p >= 1) return(0)
    -(p * log2(p) + (1 - p) * log2(1 - p))
  }
}

if (!exists("calc_missing", inherits = TRUE)) {
  calc_missing <- function(x) {
    mean(is.na(x)) * 100
  }
}

if (!exists("calc_callrate", inherits = TRUE)) {
  calc_callrate <- function(x) {
    100 - calc_missing(x)
  }
}

if (!exists("calc_ppl", inherits = TRUE)) {
  calc_ppl <- function(maf) {
    mean(maf > 0, na.rm = TRUE) * 100
  }
}

if (!exists("calc_fis", inherits = TRUE)) {
  calc_fis <- function(x) {
    Ho <- calc_ho(x)
    He <- calc_he(x)
    if (is.na(He) || He == 0) return(NA_real_)
    1 - Ho / He
  }
}

if (!exists("calculate_population_statistics", inherits = TRUE)) {
  calculate_population_statistics <- function(X) {
    MAF      <- apply(X, 2, calc_maf)
    Ho       <- apply(X, 2, calc_ho)
    He       <- apply(X, 2, calc_he)
    PIC      <- apply(X, 2, calc_pic)
    Shannon  <- apply(X, 2, calc_shannon)
    Missing  <- apply(X, 2, calc_missing)
    CallRate <- apply(X, 2, calc_callrate)
    Fis      <- apply(X, 2, calc_fis)
    
    stat <- function(v) {
      c(
        Mean   = mean(v, na.rm = TRUE),
        SD     = sd(v, na.rm = TRUE),
        Median = median(v, na.rm = TRUE),
        Min    = min(v, na.rm = TRUE),
        Max    = max(v, na.rm = TRUE)
      )
    }
    
    missing <- stat(Missing)
    call    <- stat(CallRate)
    maf     <- stat(MAF)
    ho      <- stat(Ho)
    he      <- stat(He)
    pic     <- stat(PIC)
    shannon <- stat(Shannon)
    fis     <- stat(Fis)
    
    data.frame(
      N = nrow(X),
      
      Mean_Missing   = missing["Mean"],
      SD_Missing     = missing["SD"],
      Median_Missing = missing["Median"],
      Min_Missing    = missing["Min"],
      Max_Missing    = missing["Max"],
      
      Mean_CallRate   = call["Mean"],
      SD_CallRate     = call["SD"],
      Median_CallRate = call["Median"],
      Min_CallRate    = call["Min"],
      Max_CallRate    = call["Max"],
      
      Mean_MAF   = maf["Mean"],
      SD_MAF     = maf["SD"],
      Median_MAF = maf["Median"],
      Min_MAF    = maf["Min"],
      Max_MAF    = maf["Max"],
      
      Mean_Ho   = ho["Mean"],
      SD_Ho     = ho["SD"],
      Median_Ho = ho["Median"],
      Min_Ho    = ho["Min"],
      Max_Ho    = ho["Max"],
      
      Mean_He   = he["Mean"],
      SD_He     = he["SD"],
      Median_He = he["Median"],
      Min_He    = he["Min"],
      Max_He    = he["Max"],
      
      Mean_PIC   = pic["Mean"],
      SD_PIC     = pic["SD"],
      Median_PIC = pic["Median"],
      Min_PIC    = pic["Min"],
      Max_PIC    = pic["Max"],
      
      Mean_Shannon   = shannon["Mean"],
      SD_Shannon     = shannon["SD"],
      Median_Shannon = shannon["Median"],
      Min_Shannon    = shannon["Min"],
      Max_Shannon    = shannon["Max"],
      
      Mean_Fis   = fis["Mean"],
      SD_Fis     = fis["SD"],
      Median_Fis = fis["Median"],
      Min_Fis    = fis["Min"],
      Max_Fis    = fis["Max"],
      
      PPL = calc_ppl(MAF),
      
      check.names = FALSE
    )
  }
}

calculate_marker_statistics <- function(X, population_name = "All") {
  data.frame(
    Population = population_name,
    Marker = colnames(X),
    Missing = apply(X, 2, calc_missing),
    CallRate = apply(X, 2, calc_callrate),
    MAF = apply(X, 2, calc_maf),
    Ho = apply(X, 2, calc_ho),
    He = apply(X, 2, calc_he),
    PIC = apply(X, 2, calc_pic),
    Shannon = apply(X, 2, calc_shannon),
    Fis = apply(X, 2, calc_fis),
    stringsAsFactors = FALSE,
    check.names = FALSE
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
qc_dir <- get_config_value(c("qc_dir", "QC_DIR", "dir_qc"), file.path(results_dir, "QC"))
input_dir <- get_config_value(c("input_dir", "INPUT_DIR", "dir_input"), "Input")

safe_dir_create_local(results_dir)
safe_dir_create_local(tables_dir)
safe_dir_create_local(figures_dir)
safe_dir_create_local(objects_dir)
safe_dir_create_local(qc_dir)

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

candidate_rds_files <- c(
  input_rds_from_config,
  file.path(objects_dir, "data.rds"),
  file.path(objects_dir, "prepared_data.rds"),
  file.path(objects_dir, "population_structure_data.rds"),
  file.path("Results", "Objects", "data.rds"),
  file.path("Results", "Objects", "prepared_data.rds"),
  file.path("data.rds"),
  "data.rds",
  file.path(input_dir, "data.rds"),
  file.path("Input", "data.rds")
)

extra_rds_files <- unique(c(
  list.files(objects_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(file.path("Results", "Objects"), pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(".", pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(input_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files("Input", pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
))
extra_rds_files <- extra_rds_files[
  !grepl("pca_results\\.rds$|dapc_results\\.rds$|diversity_results\\.rds$", basename(extra_rds_files), ignore.case = TRUE)
]

input_rds <- get_first_existing_file(c(candidate_rds_files, extra_rds_files))

genotype_file_from_config <- get_config_value(
  c(
    "snp_numeric_file", "SNP_NUMERIC_FILE", "geno_file", "GENO_FILE",
    "genotype_file", "GENOTYPE_FILE", "input_genotype_file", "INPUT_GENOTYPE_FILE"
  ),
  NULL
)

genotype_file <- get_first_existing_file(c(
  genotype_file_from_config,
  "SNP_numeric_sorted_QB.txt",
  "SNP_numeric.txt",
  file.path(input_dir, "SNP_numeric_sorted_QB.txt"),
  file.path(input_dir, "SNP_numeric.txt"),
  file.path("Input", "SNP_numeric_sorted_QB.txt"),
  file.path("Input", "SNP_numeric.txt")
))

if (!is.na(input_rds)) {
  message("[03_Diversity] Reading prepared data: ", input_rds)
  data_obj <- readRDS(input_rds)
  input_objects <- extract_input_objects(data_obj)
} else if (!is.na(genotype_file)) {
  message("[03_Diversity] data.rds was not found. Using genotype table instead: ", genotype_file)
  geno_df <- read_table_auto_local(genotype_file)
  input_objects <- list(
    geno = geno_df,
    sample_info = NULL,
    marker_info = NULL
  )
} else {
  stop("Could not find input data. Expected either Results/Objects/data.rds or genotype table.")
}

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

message("[03_Diversity] Samples: ", nrow(geno_matrix))
message("[03_Diversity] Markers used: ", ncol(geno_matrix))
message("[03_Diversity] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# Population plotting styles from config.R
################################################################################

population_colors <- get_population_style_from_config(
  populations = sample_info$Population,
  possible_names = c(
    "population_colors", "pop_colors", "POP_COLORS",
    "population_palette", "pop_palette", "COLORS_POP"
  ),
  style_label = "Population colors"
)

################################################################################
# Population statistics
################################################################################

populations <- sort(unique(as.character(sample_info$Population)))

population_statistics_list <- vector("list", length(populations))
marker_statistics_list <- vector("list", length(populations))

for (i in seq_along(populations)) {
  pop <- populations[i]
  ind <- as.character(sample_info$Population) == pop
  
  X_pop <- geno_matrix[ind, , drop = FALSE]
  
  tmp <- calculate_population_statistics(X_pop)
  tmp$Population <- pop
  
  population_statistics_list[[i]] <- tmp
  marker_statistics_list[[i]] <- calculate_marker_statistics(X_pop, population_name = pop)
}

population_statistics_full <- dplyr::bind_rows(population_statistics_list) %>%
  dplyr::relocate(Population)

population_statistics <- population_statistics_full %>%
  dplyr::select(
    Population,
    N,
    Mean_Missing,
    SD_Missing,
    Mean_CallRate,
    SD_CallRate,
    Mean_MAF,
    SD_MAF,
    Mean_Ho,
    SD_Ho,
    Mean_He,
    SD_He,
    Mean_PIC,
    SD_PIC,
    Mean_Shannon,
    SD_Shannon,
    Mean_Fis,
    SD_Fis,
    PPL
  )

population_statistics_full_rounded <- population_statistics_full %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4)))

population_statistics_rounded <- population_statistics %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4)))

marker_statistics <- dplyr::bind_rows(marker_statistics_list) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 6)))

overall_marker_statistics <- calculate_marker_statistics(geno_matrix, population_name = "Overall") %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 6)))

################################################################################
# Summary table
################################################################################

summary_table <- data.frame(
  Statistic = c(
    "Number of populations",
    "Number of samples",
    "Number of SNPs",
    "Mean missing data (%)",
    "Mean call rate (%)",
    "Overall mean MAF",
    "Overall mean Ho",
    "Overall mean He",
    "Overall mean PIC",
    "Overall mean Shannon index",
    "Overall mean Fis",
    "Overall PPL (%)"
  ),
  Value = c(
    length(populations),
    nrow(geno_matrix),
    ncol(geno_matrix),
    round(mean(overall_marker_statistics$Missing, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$CallRate, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$MAF, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$Ho, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$He, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$PIC, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$Shannon, na.rm = TRUE), 4),
    round(mean(overall_marker_statistics$Fis, na.rm = TRUE), 4),
    round(calc_ppl(overall_marker_statistics$MAF), 4)
  ),
  stringsAsFactors = FALSE
)

################################################################################
# Save tables
################################################################################

readr::write_tsv(population_statistics_rounded, file.path(tables_dir, "Population_statistics.txt"))
readr::write_tsv(population_statistics_full_rounded, file.path(tables_dir, "Population_statistics_full.txt"))
readr::write_tsv(marker_statistics, file.path(tables_dir, "Marker_diversity_statistics.txt"))
readr::write_tsv(overall_marker_statistics, file.path(tables_dir, "Marker_diversity_statistics_overall.txt"))
readr::write_tsv(summary_table, file.path(tables_dir, "Population_summary.txt"))
readr::write_tsv(summary_table, file.path(qc_dir, "Population_summary.txt"))

################################################################################
# Figures
################################################################################

base_theme <- ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 16, colour = "black"),
    axis.text = ggplot2::element_text(size = 13, colour = "black"),
    legend.title = ggplot2::element_text(size = 14, colour = "black"),
    legend.text = ggplot2::element_text(size = 12, colour = "black"),
    legend.position = "none",
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

plot_population_bar <- function(data, y_col, y_label, title_text, file_name, width = 7.2, height = 5.2) {
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = Population,
      y = .data[[y_col]],
      fill = Population
    )
  ) +
    ggplot2::geom_col(width = 0.72, colour = "black", linewidth = 0.25) +
    ggplot2::scale_fill_manual(values = population_colors, drop = FALSE) +
    ggplot2::labs(
      title = title_text,
      x = "Population",
      y = y_label
    ) +
    base_theme +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
    )
  
  save_ggplot_both(
    plot_object = p,
    file_base = file.path(figures_dir, file_name),
    width = width,
    height = height,
    dpi = 600
  )
  
  p
}

p_maf <- plot_population_bar(
  data = population_statistics_rounded,
  y_col = "Mean_MAF",
  y_label = "Mean MAF",
  title_text = "Mean minor allele frequency by population",
  file_name = "Diversity_MAF"
)

p_pic <- plot_population_bar(
  data = population_statistics_rounded,
  y_col = "Mean_PIC",
  y_label = "Mean PIC",
  title_text = "Mean polymorphism information content by population",
  file_name = "Diversity_PIC"
)

p_shannon <- plot_population_bar(
  data = population_statistics_rounded,
  y_col = "Mean_Shannon",
  y_label = "Mean Shannon index",
  title_text = "Mean Shannon index by population",
  file_name = "Diversity_Shannon"
)

p_fis <- plot_population_bar(
  data = population_statistics_rounded,
  y_col = "Mean_Fis",
  y_label = "Mean Fis",
  title_text = "Mean inbreeding coefficient by population",
  file_name = "Diversity_Fis"
)

p_ppl <- plot_population_bar(
  data = population_statistics_rounded,
  y_col = "PPL",
  y_label = "Polymorphic loci (%)",
  title_text = "Percentage of polymorphic loci by population",
  file_name = "Diversity_PPL"
)

ho_he_plot_data <- population_statistics_rounded %>%
  dplyr::select(Population, Mean_Ho, Mean_He) %>%
  tidyr::pivot_longer(
    cols = c(Mean_Ho, Mean_He),
    names_to = "Statistic",
    values_to = "Value"
  ) %>%
  dplyr::mutate(
    Statistic = dplyr::recode(
      Statistic,
      Mean_Ho = "Observed heterozygosity",
      Mean_He = "Expected heterozygosity"
    )
  )

p_ho_he <- ggplot2::ggplot(
  ho_he_plot_data,
  ggplot2::aes(
    x = Population,
    y = Value,
    fill = Statistic
  )
) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(width = 0.78),
    width = 0.68,
    colour = "black",
    linewidth = 0.25
  ) +
  ggplot2::labs(
    title = "Observed and expected heterozygosity by population",
    x = "Population",
    y = "Mean heterozygosity",
    fill = "Statistic"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 16, colour = "black"),
    axis.text = ggplot2::element_text(size = 13, colour = "black"),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
    legend.title = ggplot2::element_text(size = 14, colour = "black"),
    legend.text = ggplot2::element_text(size = 12, colour = "black"),
    legend.position = "right",
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

save_ggplot_both(
  plot_object = p_ho_he,
  file_base = file.path(figures_dir, "Diversity_Ho_He"),
  width = 8.0,
  height = 5.2,
  dpi = 600
)

################################################################################
# Save full diversity object
################################################################################

diversity_results <- list(
  population_statistics = population_statistics_rounded,
  population_statistics_full = population_statistics_full_rounded,
  marker_statistics = marker_statistics,
  overall_marker_statistics = overall_marker_statistics,
  summary = summary_table,
  sample_info = sample_info,
  genotype_matrix_dimensions = dim(geno_matrix),
  populations = populations,
  population_colors = population_colors,
  input_rds = input_rds,
  genotype_file = genotype_file
)

saveRDS(diversity_results, file.path(objects_dir, "diversity_results.rds"))

################################################################################
# Print results
################################################################################

cat("\n")
cat("=========================================\n")
cat(" Population diversity analysis completed\n")
cat("=========================================\n")
cat("Populations :", length(populations), "\n")
cat("Samples     :", nrow(geno_matrix), "\n")
cat("Markers     :", ncol(geno_matrix), "\n\n")

print(population_statistics_rounded)

message("[03_Diversity] Done.")
message("[03_Diversity] Tables saved to: ", tables_dir)
message("[03_Diversity] Figures saved to: ", figures_dir)
message("[03_Diversity] QC summary saved to: ", qc_dir)
message("[03_Diversity] RDS saved to: ", file.path(objects_dir, "diversity_results.rds"))

################################################################################
# End of 03_Diversity.R
################################################################################
