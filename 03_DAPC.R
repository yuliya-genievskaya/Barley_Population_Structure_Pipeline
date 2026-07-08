################################################################################
# 02_DAPC.R
#
# Population Structure Pipeline
# DAPC analysis for 86 barley accessions genotyped with SNP markers
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#
# Output:
#   Tables:
#     Results/Tables/DAPC_find_clusters_BIC.txt
#     Results/Tables/DAPC_K5_membership_probabilities.txt
#     Results/Tables/DAPC_K5_coordinates.txt
#     Results/Tables/DAPC_K5_assignments.txt
#     Results/Tables/DAPC_cross_validation.txt
#
#   Figures:
#     Results/Figures/DAPC_find_clusters_BIC.tiff/pdf
#     Results/Figures/DAPC_K5_scatter_LD1_LD2.tiff/pdf
#     Results/Figures/DAPC_K5_assignment_barplot.tiff/pdf
#     Results/Figures/DAPC_K5_cross_validation.tiff/pdf
#
#   Objects:
#     Results/Objects/dapc_results.rds
#
# Notes:
#   - Final K is fixed at K = 5 because it was selected by the elbow method.
#   - Population colours and shapes are taken only from config.R.
################################################################################

rm(list = ls())
gc()

message("[02_DAPC] Starting DAPC analysis...")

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
# Local helper functions
################################################################################

safe_dir_create_local <- function(path) {
  if (exists("safe_dir_create", inherits = TRUE)) {
    return(safe_dir_create(path))
  }
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

get_first_existing_file <- function(paths) {
  paths <- unique(paths[!is.na(paths) & nzchar(paths)])
  existing <- paths[file.exists(paths)]
  if (length(existing) == 0) return(NA_character_)
  existing[1]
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

prepare_genotype_matrix <- function(geno_df, sample_info) {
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

save_base_plot_both <- function(file_base, width, height, dpi, plot_expression) {
  tiff_file <- paste0(file_base, ".tiff")
  pdf_file  <- paste0(file_base, ".pdf")
  
  grDevices::tiff(
    filename = tiff_file,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    compression = "lzw"
  )
  eval.parent(plot_expression)
  grDevices::dev.off()
  
  grDevices::cairo_pdf(
    filename = pdf_file,
    width = width,
    height = height
  )
  eval.parent(plot_expression)
  grDevices::dev.off()
}

################################################################################
# Required packages
################################################################################

required_packages <- c("adegenet", "ggplot2", "dplyr", "tidyr", "readr", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(adegenet)
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)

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
  file.path(objects_dir, "prepared_data.rds"),
  file.path(objects_dir, "population_structure_data.rds"),
  file.path(objects_dir, "prepared_data_objects.rds"),
  file.path(results_dir, "Objects", "data.rds"),
  file.path(results_dir, "Objects", "prepared_data.rds"),
  file.path(results_dir, "Objects", "population_structure_data.rds"),
  file.path("Results", "Objects", "data.rds"),
  file.path("Results", "Objects", "prepared_data.rds"),
  file.path("Results", "Objects", "population_structure_data.rds"),
  file.path(results_dir, "RDS", "data.rds"),
  file.path(results_dir, "RDS", "prepared_data.rds"),
  file.path(results_dir, "data.rds"),
  file.path("Results", "RDS", "data.rds"),
  file.path("Results", "RDS", "prepared_data.rds"),
  file.path("Results", "data.rds"),
  "data.rds",
  "prepared_data.rds",
  file.path(input_dir, "data.rds"),
  file.path(input_dir, "prepared_data.rds"),
  file.path("Input", "data.rds"),
  file.path("Input", "prepared_data.rds")
)

extra_rds_files <- unique(c(
  list.files(objects_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(file.path(results_dir, "Objects"), pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(file.path("Results", "Objects"), pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(file.path(results_dir, "RDS"), pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(".", pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files(input_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE),
  list.files("Input", pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
))
extra_rds_files <- extra_rds_files[!grepl("dapc_results\\.rds$|pca_results\\.rds$", basename(extra_rds_files), ignore.case = TRUE)]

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

marker_file_from_config <- get_config_value(
  c("marker_info_file", "MARKER_INFO_FILE", "marker_file", "MARKER_FILE"),
  NULL
)

marker_file <- get_first_existing_file(c(
  marker_file_from_config,
  "Marker_information.txt",
  file.path(input_dir, "Marker_information.txt"),
  file.path("Input", "Marker_information.txt")
))

if (!is.na(input_rds)) {
  message("[02_DAPC] Reading prepared data: ", input_rds)
  data_obj <- readRDS(input_rds)
  input_objects <- extract_input_objects(data_obj)
} else if (!is.na(genotype_file)) {
  message("[02_DAPC] data.rds was not found. Using genotype table instead.")
  geno_df <- read_table_auto_local(genotype_file)
  marker_info <- NULL
  if (!is.na(marker_file)) {
    message("[02_DAPC] Reading marker information: ", marker_file)
    marker_info <- read_table_auto_local(marker_file)
  }
  input_objects <- list(
    geno = geno_df,
    sample_info = NULL,
    marker_info = marker_info
  )
} else {
  stop(
    "Could not find input data. Expected either prepared data.rds or genotype table."
  )
}

sample_info <- standardize_sample_info(
  geno_df = input_objects$geno,
  sample_info = input_objects$sample_info
)

geno_matrix <- prepare_genotype_matrix(
  geno_df = input_objects$geno,
  sample_info = sample_info
)

if (nrow(geno_matrix) != nrow(sample_info)) {
  stop("Genotype matrix and sample metadata have different number of rows after preparation.")
}

message("[02_DAPC] Samples: ", nrow(geno_matrix))
message("[02_DAPC] Markers used for DAPC: ", ncol(geno_matrix))
message("[02_DAPC] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# Population plotting styles from config.R only
################################################################################

population_colors <- get_population_style_from_config(
  populations = sample_info$Population,
  possible_names = c(
    "population_colors", "pop_colors", "POP_COLORS",
    "population_palette", "pop_palette", "COLORS_POP"
  ),
  style_label = "Population colors"
)

population_shapes <- get_population_style_from_config(
  populations = sample_info$Population,
  possible_names = c(
    "population_shapes", "pop_shapes", "POP_SHAPES",
    "population_pch", "pop_pch", "PCH_POP"
  ),
  style_label = "Population shapes"
)
population_shapes <- as.numeric(population_shapes)
names(population_shapes) <- names(population_colors)

################################################################################
# DAPC parameters
################################################################################

final_k <- as.integer(get_config_value(c("dapc_k", "DAPC_K", "final_dapc_k", "FINAL_DAPC_K"), 5))
if (is.na(final_k) || final_k < 2) final_k <- 5

max_n_clust <- as.integer(get_config_value(c("dapc_max_n_clust", "DAPC_MAX_N_CLUST"), 20))
if (is.na(max_n_clust) || max_n_clust < final_k) max_n_clust <- max(20, final_k)

find_clusters_n_pca <- as.integer(get_config_value(c("dapc_find_clusters_n_pca", "DAPC_FIND_CLUSTERS_N_PCA"), 50))
find_clusters_n_pca <- min(find_clusters_n_pca, nrow(geno_matrix) - 1, ncol(geno_matrix))

kmeans_pcs <- as.integer(get_config_value(c("dapc_kmeans_pcs", "DAPC_KMEANS_PCS"), 20))
kmeans_pcs <- min(kmeans_pcs, nrow(geno_matrix) - 1, ncol(geno_matrix))

xval_n_pca_max <- as.integer(get_config_value(c("dapc_xval_n_pca_max", "DAPC_XVAL_N_PCA_MAX"), 50))
xval_n_pca_max <- min(xval_n_pca_max, nrow(geno_matrix) - 1, ncol(geno_matrix))

xval_training_set <- as.numeric(get_config_value(c("dapc_xval_training_set", "DAPC_XVAL_TRAINING_SET"), 0.9))
if (is.na(xval_training_set) || xval_training_set <= 0 || xval_training_set >= 1) xval_training_set <- 0.9

xval_n_rep <- as.integer(get_config_value(c("dapc_xval_n_rep", "DAPC_XVAL_N_REP"), 100))
if (is.na(xval_n_rep) || xval_n_rep < 1) xval_n_rep <- 100

message("[02_DAPC] Final K fixed at: ", final_k, " (selected by elbow method)")
message("[02_DAPC] find.clusters max.n.clust: ", max_n_clust)
message("[02_DAPC] find.clusters n.pca: ", find_clusters_n_pca)
message("[02_DAPC] k-means PCs: ", kmeans_pcs)
message("[02_DAPC] xval n.pca.max: ", xval_n_pca_max)
message("[02_DAPC] xval repetitions: ", xval_n_rep)

################################################################################
# Create genlight object
################################################################################

gen <- new(
  "genlight",
  geno_matrix,
  ind.names = sample_info$SampleID,
  pop = sample_info$Population
)

################################################################################
# Diagnostic clustering: find.clusters and BIC plot
################################################################################

message("[02_DAPC] Running find.clusters for BIC diagnostics...")

set.seed(123)
grp <- find.clusters(
  gen,
  max.n.clust = max_n_clust,
  n.pca = find_clusters_n_pca,
  choose.n.clust = FALSE,
  stat = "BIC"
)

if (is.null(grp$Kstat)) {
  stop("find.clusters did not return Kstat; cannot create BIC table.")
}

if (is.atomic(grp$Kstat) || is.numeric(grp$Kstat)) {
  bic_values <- as.numeric(grp$Kstat)
  bic_df <- tibble(
    K = seq_along(bic_values),
    BIC = bic_values
  )
} else if (is.data.frame(grp$Kstat) || is.list(grp$Kstat)) {
  if (all(c("K", "BIC") %in% names(grp$Kstat))) {
    bic_df <- tibble(
      K = as.numeric(grp$Kstat$K),
      BIC = as.numeric(grp$Kstat$BIC)
    )
  } else {
    bic_values <- as.numeric(unlist(grp$Kstat))
    bic_df <- tibble(
      K = seq_along(bic_values),
      BIC = bic_values
    )
  }
} else {
  bic_values <- as.numeric(grp$Kstat)
  bic_df <- tibble(
    K = seq_along(bic_values),
    BIC = bic_values
  )
}

bic_df <- bic_df %>%
  dplyr::filter(!is.na(K), !is.na(BIC))

readr::write_tsv(bic_df, file.path(tables_dir, "DAPC_find_clusters_BIC.txt"))

base_theme <- ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 16, colour = "black"),
    axis.text = ggplot2::element_text(size = 13, colour = "black"),
    legend.title = ggplot2::element_text(size = 14, colour = "black"),
    legend.text = ggplot2::element_text(size = 12, colour = "black"),
    legend.position = "right",
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

p_bic <- ggplot2::ggplot(bic_df, ggplot2::aes(x = K, y = BIC)) +
  ggplot2::geom_line(linewidth = 0.8, colour = "black") +
  ggplot2::geom_point(size = 2.8, colour = "black") +
  ggplot2::geom_vline(xintercept = final_k, linetype = "dashed", linewidth = 0.55) +
  ggplot2::scale_x_continuous(breaks = seq(min(bic_df$K), max(bic_df$K), 1)) +
  ggplot2::labs(
    title = "DAPC find.clusters diagnostic BIC",
    x = "Number of clusters (K)",
    y = "BIC"
  ) +
  base_theme

save_ggplot_both(
  plot_object = p_bic,
  file_base = file.path(figures_dir, "DAPC_find_clusters_BIC"),
  width = 7.2,
  height = 5.2,
  dpi = 600
)

################################################################################
# PCA and k-means clustering for final K = 5
################################################################################

message("[02_DAPC] Running PCA for k-means clustering...")

X <- adegenet::tab(gen, NA.method = "mean")

pca_for_kmeans <- prcomp(
  X,
  center = TRUE,
  scale. = FALSE,
  rank. = kmeans_pcs
)

set.seed(123)
km <- kmeans(
  pca_for_kmeans$x[, seq_len(kmeans_pcs), drop = FALSE],
  centers = final_k,
  nstart = 100
)

clusters <- factor(km$cluster)
levels(clusters) <- paste0("Cluster ", seq_len(final_k))

cluster_assignments <- data.frame(
  SampleID = sample_info$SampleID,
  Population = sample_info$Population,
  DAPC_cluster = clusters,
  stringsAsFactors = FALSE
)

readr::write_tsv(cluster_assignments, file.path(tables_dir, paste0("DAPC_K", final_k, "_assignments.txt")))

################################################################################
# Cross-validation for retained PCs
################################################################################

message("[02_DAPC] Running xvalDapc...")

set.seed(123)

xval_plot_file_base <- file.path(figures_dir, paste0("DAPC_K", final_k, "_cross_validation"))

save_base_plot_both(
  file_base = xval_plot_file_base,
  width = 7.2,
  height = 5.2,
  dpi = 600,
  plot_expression = quote({
    xval <- xvalDapc(
      X,
      clusters,
      n.pca.max = xval_n_pca_max,
      training.set = xval_training_set,
      result = "groupMean",
      center = TRUE,
      scale = FALSE,
      n.rep = xval_n_rep,
      xval.plot = TRUE
    )
  })
)

extract_first_numeric <- function(x) {
  if (is.null(x)) return(NA_real_)
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0) return(NA_real_)
  y[1]
}

best_pca <- extract_first_numeric(xval[["Number of PCs Achieving Highest Mean Success"]])

if (is.na(best_pca)) {
  best_pca <- extract_first_numeric(xval[["Number of PCs Achieving Lowest MSE"]])
}

if (is.na(best_pca)) {
  best_pca <- extract_first_numeric(xval[["n.pca"]])
}

if (is.na(best_pca)) {
  best_pca <- min(20, xval_n_pca_max)
}

best_pca <- as.integer(round(best_pca))
best_pca <- max(1, min(best_pca, xval_n_pca_max))

message("[02_DAPC] Optimal PCs from xvalDapc: ", best_pca)

xval_summary <- data.frame(
  Parameter = c(
    "Final K",
    "K selection rationale",
    "k-means PCs",
    "xval n.pca.max",
    "xval training set",
    "xval repetitions",
    "Optimal PCs"
  ),
  Value = c(
    final_k,
    "K = 5 selected by elbow method",
    kmeans_pcs,
    xval_n_pca_max,
    xval_training_set,
    xval_n_rep,
    best_pca
  ),
  stringsAsFactors = FALSE
)
readr::write_tsv(xval_summary, file.path(tables_dir, "DAPC_cross_validation.txt"))

################################################################################
# Final DAPC
################################################################################

message("[02_DAPC] Fitting final DAPC...")

dapc1 <- xval$DAPC

if (is.null(dapc1)) {
  dapc1 <- dapc(
    X,
    clusters,
    n.pca = best_pca,
    n.da = final_k - 1,
    center = TRUE,
    scale = FALSE
  )
}

levels(dapc1$grp) <- paste0("Cluster ", seq_len(final_k))

################################################################################
# Posterior probabilities, coordinates and assignments
################################################################################

posterior <- as.data.frame(dapc1$posterior, check.names = FALSE)
posterior <- posterior %>%
  dplyr::mutate(
    SampleID = sample_info$SampleID,
    Population = sample_info$Population,
    Assigned_cluster = dapc1$grp,
    Max_posterior_probability = apply(dapc1$posterior, 1, max)
  ) %>%
  dplyr::relocate(SampleID, Population, Assigned_cluster, Max_posterior_probability)

ld_coordinates <- as.data.frame(dapc1$ind.coord, check.names = FALSE)
ld_coordinates <- ld_coordinates %>%
  dplyr::mutate(
    SampleID = sample_info$SampleID,
    Population = sample_info$Population,
    DAPC_cluster = dapc1$grp
  ) %>%
  dplyr::relocate(SampleID, Population, DAPC_cluster)

assignment_table <- posterior %>%
  dplyr::select(SampleID, Population, Assigned_cluster, Max_posterior_probability)

readr::write_tsv(posterior, file.path(tables_dir, paste0("DAPC_K", final_k, "_membership_probabilities.txt")))
readr::write_tsv(ld_coordinates, file.path(tables_dir, paste0("DAPC_K", final_k, "_coordinates.txt")))
readr::write_tsv(assignment_table, file.path(tables_dir, paste0("DAPC_K", final_k, "_assignments_from_posterior.txt")))

################################################################################
# DAPC scatter plot: base adegenet style, no ellipses/ovals
################################################################################

cluster_colors <- get_config_value(c("dapc_cluster_colors", "DAPC_CLUSTER_COLORS"), NULL)
if (is.null(cluster_colors)) {
  cluster_colors <- grDevices::hcl.colors(final_k, palette = "Dark 3")
  names(cluster_colors) <- paste0("Cluster ", seq_len(final_k))
} else {
  if (is.null(names(cluster_colors))) {
    cluster_colors <- setNames(cluster_colors[seq_len(final_k)], paste0("Cluster ", seq_len(final_k)))
  }
  cluster_colors <- cluster_colors[paste0("Cluster ", seq_len(final_k))]
}

save_base_plot_both(
  file_base = file.path(figures_dir, paste0("DAPC_K", final_k, "_adegenet_scatter")),
  width = 7.0,
  height = 5.8,
  dpi = 600,
  plot_expression = quote({
    par(
      cex.lab = 1.4,
      cex.axis = 1.2,
      cex.main = 1.4,
      font.lab = 2,
      mar = c(5, 5, 4, 2)
    )
    scatter(
      dapc1,
      legend = FALSE,
      scree.da = FALSE,
      scree.pca = FALSE,
      bg = "white",
      pch = 20,
      cex = 2,
      cstar = 0,
      solid = 1,
      col = cluster_colors
    )
    title(main = paste0("DAPC scatter plot, K = ", final_k))
  })
)

################################################################################
# DAPC scatter plot: ggplot by population, using config colours/shapes
################################################################################

if (!"LD1" %in% names(ld_coordinates)) {
  stop("LD1 was not found in DAPC coordinates.")
}
if (!"LD2" %in% names(ld_coordinates)) {
  ld_coordinates$LD2 <- 0
}

p_ld <- ggplot2::ggplot(
  ld_coordinates,
  ggplot2::aes(
    x = LD1,
    y = LD2,
    colour = Population,
    shape = Population
  )
) +
  ggplot2::geom_point(size = 3.5, alpha = 0.95, stroke = 0.85) +
  ggplot2::scale_colour_manual(values = population_colors, drop = FALSE) +
  ggplot2::scale_shape_manual(values = population_shapes, drop = FALSE) +
  ggplot2::labs(
    title = paste0("DAPC scatter plot, K = ", final_k),
    x = "Linear discriminant 1 (LD1)",
    y = "Linear discriminant 2 (LD2)",
    colour = "Population",
    shape = "Population"
  ) +
  base_theme

save_ggplot_both(
  plot_object = p_ld,
  file_base = file.path(figures_dir, paste0("DAPC_K", final_k, "_scatter_LD1_LD2")),
  width = 7.2,
  height = 5.6,
  dpi = 600
)

################################################################################
# Assignment / membership plot
################################################################################

posterior_long <- posterior %>%
  dplyr::select(SampleID, Population, dplyr::starts_with("Cluster ")) %>%
  tidyr::pivot_longer(
    cols = dplyr::starts_with("Cluster "),
    names_to = "Cluster",
    values_to = "Posterior_probability"
  )

sample_order <- posterior %>%
  dplyr::mutate(order_id = dplyr::row_number()) %>%
  dplyr::arrange(Population, SampleID) %>%
  dplyr::pull(SampleID)

posterior_long$SampleID <- factor(posterior_long$SampleID, levels = sample_order)

p_assignment <- ggplot2::ggplot(
  posterior_long,
  ggplot2::aes(
    x = SampleID,
    y = Posterior_probability,
    fill = Cluster
  )
) +
  ggplot2::geom_col(width = 1.0, colour = NA) +
  ggplot2::scale_fill_manual(values = cluster_colors, drop = FALSE) +
  ggplot2::scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +
  ggplot2::labs(
    title = paste0("DAPC assignment probabilities, K = ", final_k),
    x = "Individuals",
    y = "Posterior probability",
    fill = "Cluster"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    axis.title = ggplot2::element_text(size = 16, colour = "black"),
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(size = 13, colour = "black"),
    legend.title = ggplot2::element_text(size = 14, colour = "black"),
    legend.text = ggplot2::element_text(size = 12, colour = "black"),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

save_ggplot_both(
  plot_object = p_assignment,
  file_base = file.path(figures_dir, paste0("DAPC_K", final_k, "_assignment_barplot")),
  width = 10.5,
  height = 5.2,
  dpi = 600
)

################################################################################
# Save full DAPC object
################################################################################

dapc_results <- list(
  genlight = gen,
  X = X,
  find_clusters = grp,
  find_clusters_BIC = bic_df,
  final_k = final_k,
  final_k_rationale = "K = 5 selected by elbow method",
  pca_for_kmeans = pca_for_kmeans,
  kmeans = km,
  clusters = clusters,
  xval = xval,
  best_pca = best_pca,
  dapc = dapc1,
  posterior = posterior,
  ld_coordinates = ld_coordinates,
  cluster_assignments = cluster_assignments,
  sample_info = sample_info,
  genotype_matrix_dimensions = dim(geno_matrix),
  population_colors = population_colors,
  population_shapes = population_shapes,
  cluster_colors = cluster_colors,
  input_rds = input_rds,
  genotype_file = genotype_file
)

saveRDS(dapc_results, file.path(objects_dir, "dapc_results.rds"))

message("[02_DAPC] Done.")
message("[02_DAPC] Tables saved to: ", tables_dir)
message("[02_DAPC] Figures saved to: ", figures_dir)
message("[02_DAPC] RDS saved to: ", file.path(objects_dir, "dapc_results.rds"))

################################################################################
# End of 02_DAPC.R
################################################################################
