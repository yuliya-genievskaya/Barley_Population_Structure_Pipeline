################################################################################
# 07_AMOVA.R
#
# Population Structure Pipeline
# Analysis of Molecular Variance (AMOVA) for 86 barley accessions
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#
# Output:
#   Tables:
#     Results/Tables/AMOVA_Table.txt
#     Results/Tables/AMOVA_Variance.txt
#     Results/Tables/AMOVA_Summary.txt
#     Results/Tables/AMOVA_Phi.txt
#
#   Objects:
#     Results/Objects/AMOVA_distance.rds
#     Results/Objects/AMOVA.rds
#     Results/Objects/amova_results.rds
#
# Notes:
#   - Missing SNP genotypes are imputed by marker mean before distance calculation.
#   - Nei genetic distance is calculated using StAMPP::stamppNeisD().
#   - AMOVA is performed using pegas::amova() with 999 permutations by default.
################################################################################

rm(list = ls())
gc()

message("[07_AMOVA] Starting AMOVA analysis...")

set.seed(123)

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

required_packages <- c("adegenet", "StAMPP", "pegas", "dplyr", "readr", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(adegenet)
library(StAMPP)
library(pegas)
library(dplyr)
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

prepare_genotype_matrix_for_amova <- function(geno_df, sample_info) {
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

  zero_variance_markers <- names(x_numeric)[vapply(x_numeric, function(v) {
    vv <- v[!is.na(v)]
    length(unique(vv)) <= 1
  }, logical(1))]

  if (length(zero_variance_markers) > 0) {
    warning("Removing ", length(zero_variance_markers), " monomorphic/zero-variance markers.")
    x_numeric <- x_numeric[, setdiff(names(x_numeric), zero_variance_markers), drop = FALSE]
  }

  if (ncol(x_numeric) < 2) {
    stop("Fewer than two polymorphic numeric markers remained after filtering.")
  }

  marker_means <- vapply(x_numeric, function(v) mean(v, na.rm = TRUE), numeric(1))
  for (j in seq_along(x_numeric)) {
    idx_na <- is.na(x_numeric[[j]])
    if (any(idx_na)) x_numeric[[j]][idx_na] <- marker_means[j]
  }

  rownames(x_numeric) <- make.unique(sample_info$SampleID)
  as.matrix(x_numeric)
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

candidate_rds_files <- c(
  input_rds_from_config,
  file.path(objects_dir, "data.rds"),
  file.path("Results", "Objects", "data.rds"),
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
  !grepl(
    "pca_results\\.rds$|dapc_results\\.rds$|diversity_results\\.rds$|snmf_results\\.rds$|kinship_results\\.rds$|amova_results\\.rds$",
    basename(extra_rds_files),
    ignore.case = TRUE
  )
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
  message("[07_AMOVA] Reading prepared data: ", input_rds)
  data_obj <- readRDS(input_rds)
  input_objects <- extract_input_objects(data_obj)
} else if (!is.na(genotype_file)) {
  message("[07_AMOVA] data.rds was not found. Using genotype table instead: ", genotype_file)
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

geno_matrix <- prepare_genotype_matrix_for_amova(
  geno_df = input_objects$geno,
  sample_info = sample_info
)

if (nrow(geno_matrix) != nrow(sample_info)) {
  stop("Genotype matrix and sample metadata have different number of rows after preparation.")
}

message("[07_AMOVA] Samples: ", nrow(geno_matrix))
message("[07_AMOVA] Markers used: ", ncol(geno_matrix))
message("[07_AMOVA] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# Create genlight object
################################################################################

message("[07_AMOVA] Creating genlight object...")

gl <- new(
  "genlight",
  geno_matrix,
  ind.names = sample_info$SampleID,
  pop = sample_info$Population
)

################################################################################
# Nei genetic distance
################################################################################

message("[07_AMOVA] Calculating Nei genetic distance...")

dist_mat <- StAMPP::stamppNeisD(
  gl,
  FALSE
)

saveRDS(dist_mat, file.path(objects_dir, "AMOVA_distance.rds"))
write.table(
  as.matrix(dist_mat),
  file.path(tables_dir, "AMOVA_Nei_distance_matrix.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

################################################################################
# AMOVA
################################################################################

nperm <- as.integer(get_config_value(c("amova_nperm", "AMOVA_NPERM"), 999))
if (is.na(nperm) || nperm < 0) nperm <- 999

message("[07_AMOVA] Running AMOVA with ", nperm, " permutations...")

pop_df <- data.frame(
  Population = sample_info$Population
)

amova_res <- pegas::amova(
  dist_mat ~ Population,
  data = pop_df,
  nperm = nperm
)

saveRDS(amova_res, file.path(objects_dir, "AMOVA.rds"))

################################################################################
# Variance components and percentages
################################################################################

variance <- amova_res$varcomp$sigma2
variance_names <- rownames(amova_res$varcomp)
percent <- variance / sum(variance, na.rm = TRUE) * 100

source_labels <- variance_names
source_labels <- gsub("^Population$", "Among populations", source_labels)
source_labels <- gsub("^Error$", "Within populations", source_labels)
source_labels <- gsub("^Within$", "Within populations", source_labels)
source_labels <- gsub("^Among$", "Among populations", source_labels)

amova_summary <- data.frame(
  Source = source_labels,
  Variance = round(variance, 6),
  Percent = round(percent, 2),
  stringsAsFactors = FALSE
)

phi <- pegas::getPhi(
  setNames(
    amova_res$varcomp$sigma2,
    rownames(amova_res$varcomp)
  )
)

phi_table <- as.data.frame(phi, check.names = FALSE)

phi_table <- tibble::rownames_to_column(
  phi_table,
  var = "Statistic"
)

names(phi_table)[-1] <- "Value"

################################################################################
# Save tables
################################################################################

readr::write_tsv(
  tibble::rownames_to_column(as.data.frame(amova_res$tab), var = "Source"),
  file.path(tables_dir, "AMOVA_Table.txt")
)

readr::write_tsv(
  tibble::rownames_to_column(as.data.frame(amova_res$varcomp), var = "Source"),
  file.path(tables_dir, "AMOVA_Variance.txt")
)

readr::write_tsv(
  amova_summary,
  file.path(tables_dir, "AMOVA_Summary.txt")
)

readr::write_tsv(
  phi_table,
  file.path(tables_dir, "AMOVA_Phi.txt")
)

################################################################################
# Save full result object
################################################################################

amova_results <- list(
  distance = dist_mat,
  amova = amova_res,
  variance_summary = amova_summary,
  phi = phi,
  phi_table = phi_table,
  nperm = nperm,
  sample_info = sample_info,
  genotype_matrix_dimensions = dim(geno_matrix),
  input_rds = input_rds,
  genotype_file = genotype_file
)

saveRDS(amova_results, file.path(objects_dir, "amova_results.rds"))

################################################################################
# Console output
################################################################################

cat("\n")
cat("=======================================\n")
cat(" AMOVA RESULTS\n")
cat("=======================================\n\n")

print(amova_res)

cat("\nAMOVA variance summary\n\n")
print(amova_summary)

cat("\nPhi statistics\n\n")
print(phi_table)

cat("\n")
cat("[07_AMOVA] Done.\n")
cat("[07_AMOVA] Tables saved to: ", tables_dir, "\n", sep = "")
cat("[07_AMOVA] Objects saved to: ", objects_dir, "\n", sep = "")

################################################################################
# End of 07_AMOVA.R
################################################################################
