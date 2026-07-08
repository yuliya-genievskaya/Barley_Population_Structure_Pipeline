################################################################################
# 04_sNMF.R
#
# Population Structure Pipeline
# Sparse Non-negative Matrix Factorization (sNMF) analysis
# for 86 barley accessions genotyped with SNP markers
#
# Current project order:
#   01_Diversity.R
#   02_PCA.R
#   03_DAPC.R
#   04_sNMF.R
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#
# Output:
#   Tables:
#     Results/Tables/sNMF_cross_entropy_K1_K8.txt
#     Results/Tables/sNMF_best_runs_K1_K8.txt
#     Results/Tables/sNMF_K*_Q_matrix_original_order.txt
#     Results/Tables/sNMF_K*_Q_matrix_sorted_order.txt
#     Results/Tables/sNMF_K*_assignments.txt
#
#   Figures:
#     Results/Figures/sNMF_optimal_K_cross_entropy.tiff/pdf
#     Results/Figures/sNMF_K*_barplot_original_order.tiff/pdf
#     Results/Figures/sNMF_K*_barplot_sorted_order.tiff/pdf
#
#   Objects:
#     Results/Objects/sNMF/barley.geno
#     Results/Objects/sNMF/snmf_project.snmfProject
#     Results/Objects/snmf_results.rds
#
# Notes:
#   - Final K is fixed at K = 8 because it was selected by the elbow method.
#   - Barplots are generated for all K = 1 to 15.
#   - For each K, both original order and Q-sorted order barplots are saved.
################################################################################

rm(list = ls())
gc()

message("[04_sNMF] Starting sNMF analysis...")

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

required_packages <- c("LEA", "ggplot2", "dplyr", "tidyr", "readr", "tibble", "RColorBrewer")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nFor LEA, use: BiocManager::install('LEA')",
    call. = FALSE
  )
}

library(LEA)
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(RColorBrewer)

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

prepare_genotype_matrix_for_snmf <- function(geno_df, sample_info) {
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
  
  for (j in seq_along(x_numeric)) {
    x_numeric[[j]][is.na(x_numeric[[j]])] <- 9
    x_numeric[[j]] <- round(x_numeric[[j]])
  }
  
  invalid_values <- sort(unique(as.vector(as.matrix(x_numeric))))
  invalid_values <- invalid_values[!invalid_values %in% c(0, 1, 2, 9)]
  
  if (length(invalid_values) > 0) {
    stop(
      "Genotype matrix contains values other than 0, 1, 2 or NA/9 after conversion: ",
      paste(invalid_values, collapse = ", ")
    )
  }
  
  rownames(x_numeric) <- make.unique(sample_info$SampleID)
  as.matrix(x_numeric)
}

write_lea_geno <- function(geno_matrix, output_file) {
  # LEA / EIGENSTRAT .geno format:
  #   one line = one SNP/locus
  #   characters within the line = individuals/samples
  # Therefore, for 86 samples and 29,920 SNPs, LEA must report:
  #   -n = 86 individuals
  #   -L = 29,920 loci
  # Missing values are coded as 9.
  con <- file(output_file, open = "wt")
  on.exit(close(con), add = TRUE)
  
  for (j in seq_len(ncol(geno_matrix))) {
    writeLines(paste(geno_matrix[, j], collapse = ""), con = con)
  }
  
  invisible(output_file)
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

get_snmf_palette <- function(k) {
  config_palette <- get_config_value(c("snmf_colors", "SNMF_COLORS", "q_colors", "Q_COLORS"), NULL)
  
  if (!is.null(config_palette)) {
    if (length(config_palette) < k) {
      stop("snmf_colors/SNMF_COLORS in config.R contains fewer colours than K = ", k)
    }
    return(as.character(config_palette[seq_len(k)]))
  }
  
  if (k <= 8) {
    return(RColorBrewer::brewer.pal(max(3, k), "Set1")[seq_len(k)])
  }
  
  c(
    RColorBrewer::brewer.pal(8, "Set1"),
    RColorBrewer::brewer.pal(max(3, k - 8), "Dark2")[seq_len(k - 8)]
  )
}

make_q_long <- function(Q_matrix, sample_info, sorted = FALSE) {
  Q_matrix <- as.matrix(Q_matrix)
  colnames(Q_matrix) <- paste0("Q", seq_len(ncol(Q_matrix)))
  
  original_position <- seq_len(nrow(Q_matrix))
  
  if (sorted) {
    major_group <- apply(Q_matrix, 1, which.max)
    order_index <- order(
      major_group,
      -Q_matrix[cbind(seq_len(nrow(Q_matrix)), major_group)],
      as.character(sample_info$Population),
      sample_info$SampleID
    )
    
    Q_matrix <- Q_matrix[order_index, , drop = FALSE]
    sample_info <- sample_info[order_index, , drop = FALSE]
    original_position <- original_position[order_index]
  }
  
  Q_df <- as.data.frame(Q_matrix, check.names = FALSE)
  Q_df$Plot_position <- seq_len(nrow(Q_df))
  Q_df$Original_position <- original_position
  Q_df$SampleID <- sample_info$SampleID
  Q_df$Population <- sample_info$Population
  Q_df$Assigned_cluster <- paste0("Q", apply(Q_matrix, 1, which.max))
  Q_df$Max_Q <- apply(Q_matrix, 1, max)
  
  Q_long <- Q_df %>%
    tidyr::pivot_longer(
      cols = dplyr::starts_with("Q"),
      names_to = "Cluster",
      values_to = "Q"
    ) %>%
    dplyr::mutate(
      Cluster = factor(Cluster, levels = paste0("Q", seq_len(ncol(Q_matrix))))
    )
  
  list(
    Q_df = Q_df,
    Q_long = Q_long
  )
}

plot_snmf_barplot <- function(Q_long, k, palette, title_text) {
  ggplot2::ggplot(
    Q_long,
    ggplot2::aes(
      x = Plot_position,
      y = Q,
      fill = Cluster
    )
  ) +
    ggplot2::geom_col(width = 1.0, colour = NA) +
    ggplot2::scale_fill_manual(values = palette, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(Q_long$Plot_position)),
      labels = sort(unique(Q_long$Original_position))
    ) +
    ggplot2::labs(
      title = title_text,
      x = "Individuals",
      y = "Ancestry proportion",
      fill = "Cluster"
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_text(size = 16, face = "bold", colour = "black"),
      axis.title.y = ggplot2::element_text(size = 16, face = "bold", colour = "black"),
      axis.text.x = ggplot2::element_text(size = 7.5, angle = 90, vjust = 0.5, hjust = 1, colour = "black"),
      axis.text.y = ggplot2::element_text(size = 13, colour = "black"),
      axis.ticks.x = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = 14, face = "bold", colour = "black"),
      legend.text = ggplot2::element_text(size = 12, colour = "black"),
      legend.position = "right",
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.5)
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
snmf_dir <- file.path(objects_dir, "sNMF")

safe_dir_create_local(results_dir)
safe_dir_create_local(tables_dir)
safe_dir_create_local(figures_dir)
safe_dir_create_local(objects_dir)
safe_dir_create_local(snmf_dir)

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
  !grepl("pca_results\\.rds$|dapc_results\\.rds$|diversity_results\\.rds$|snmf_results\\.rds$", basename(extra_rds_files), ignore.case = TRUE)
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
  message("[04_sNMF] Reading prepared data: ", input_rds)
  data_obj <- readRDS(input_rds)
  input_objects <- extract_input_objects(data_obj)
} else if (!is.na(genotype_file)) {
  message("[04_sNMF] data.rds was not found. Using genotype table instead: ", genotype_file)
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

geno_matrix <- prepare_genotype_matrix_for_snmf(
  geno_df = input_objects$geno,
  sample_info = sample_info
)

if (nrow(geno_matrix) != nrow(sample_info)) {
  stop("Genotype matrix and sample metadata have different number of rows after preparation.")
}

message("[04_sNMF] Samples: ", nrow(geno_matrix))
message("[04_sNMF] Markers used: ", ncol(geno_matrix))
message("[04_sNMF] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# sNMF parameters
################################################################################

k_min <- as.integer(get_config_value(c("snmf_k_min", "SNMF_K_MIN"), 1))
k_max <- as.integer(get_config_value(c("snmf_k_max", "SNMF_K_MAX"), 15))
final_k <- as.integer(get_config_value(c("snmf_final_k", "SNMF_FINAL_K", "snmf_elbow_k", "SNMF_ELBOW_K"), 8))
snmf_repetitions <- as.integer(get_config_value(c("snmf_repetitions", "SNMF_REPETITIONS"), 10))
snmf_alpha <- as.numeric(get_config_value(c("snmf_alpha", "SNMF_ALPHA"), 100))
snmf_project_mode <- as.character(get_config_value(c("snmf_project_mode", "SNMF_PROJECT_MODE"), "new"))

if (is.na(k_min) || k_min < 1) k_min <- 1
if (is.na(k_max) || k_max < k_min) k_max <- 15
if (is.na(final_k) || final_k < k_min || final_k > k_max) final_k <- 8
if (is.na(snmf_repetitions) || snmf_repetitions < 1) snmf_repetitions <- 10
if (is.na(snmf_alpha) || snmf_alpha <= 0) snmf_alpha <- 100
if (!snmf_project_mode %in% c("new", "continue", "force")) snmf_project_mode <- "new"

k_values <- k_min:k_max

message("[04_sNMF] K range: ", paste(k_values, collapse = ", "))
message("[04_sNMF] Final K fixed at: ", final_k, " (selected by elbow method)")
message("[04_sNMF] Repetitions: ", snmf_repetitions)
message("[04_sNMF] Alpha: ", snmf_alpha)

################################################################################
# Write LEA .geno file
################################################################################

geno_file <- file.path(snmf_dir, "barley.geno")

message("[04_sNMF] Writing LEA .geno file: ", geno_file)
write_lea_geno(geno_matrix, geno_file)

geno_n_lines <- length(readLines(geno_file, warn = FALSE))
geno_first_line_width <- nchar(readLines(geno_file, n = 1, warn = FALSE))
message("[04_sNMF] .geno loci/lines: ", geno_n_lines)
message("[04_sNMF] .geno individuals/line width: ", geno_first_line_width)

if (geno_n_lines != ncol(geno_matrix) || geno_first_line_width != nrow(geno_matrix)) {
  stop(
    "Incorrect .geno orientation. Expected ", ncol(geno_matrix),
    " lines/SNPs and ", nrow(geno_matrix),
    " genotypes per line/samples, but got ", geno_n_lines,
    " lines and ", geno_first_line_width, " genotypes per line."
  )
}

# Remove previous sNMF project files to avoid reusing a wrongly oriented .geno project.
old_project_file <- file.path(snmf_dir, "barley.snmfProject")
old_project_dir  <- file.path(snmf_dir, "barley.snmf")
if (file.exists(old_project_file)) file.remove(old_project_file)
if (dir.exists(old_project_dir)) unlink(old_project_dir, recursive = TRUE, force = TRUE)

sample_info_for_snmf <- sample_info %>%
  dplyr::mutate(
    Original_position = dplyr::row_number()
  ) %>%
  dplyr::select(Original_position, SampleID, Population)

readr::write_tsv(sample_info_for_snmf, file.path(tables_dir, "sNMF_sample_order.txt"))

################################################################################
# Run sNMF
################################################################################

message("[04_sNMF] Running sNMF...")

set.seed(123)

old_wd <- getwd()
setwd(snmf_dir)
on.exit(setwd(old_wd), add = TRUE)

project <- LEA::snmf(
  "barley.geno",
  K = k_values,
  repetitions = snmf_repetitions,
  entropy = TRUE,
  alpha = snmf_alpha,
  project = snmf_project_mode
)

setwd(old_wd)

################################################################################
# Cross-entropy summary and optimal K plot
################################################################################

message("[04_sNMF] Summarising cross-entropy...")

ce_mean <- sapply(k_values, function(k) {
  mean(LEA::cross.entropy(project, K = k), na.rm = TRUE)
})

ce_sd <- sapply(k_values, function(k) {
  sd(LEA::cross.entropy(project, K = k), na.rm = TRUE)
})

best_run_by_k <- sapply(k_values, function(k) {
  which.min(LEA::cross.entropy(project, K = k))
})

best_ce_by_k <- sapply(k_values, function(k) {
  min(LEA::cross.entropy(project, K = k), na.rm = TRUE)
})

ce_df <- data.frame(
  K = k_values,
  Mean_cross_entropy = ce_mean,
  SD_cross_entropy = ce_sd,
  Best_cross_entropy = best_ce_by_k,
  Best_run = best_run_by_k,
  stringsAsFactors = FALSE
)

readr::write_tsv(ce_df, file.path(tables_dir, paste0("sNMF_cross_entropy_K", k_min, "_K", k_max, ".txt")))

best_run_final_k <- ce_df$Best_run[ce_df$K == final_k]
if (length(best_run_final_k) == 0 || is.na(best_run_final_k)) {
  best_run_final_k <- which.min(LEA::cross.entropy(project, K = final_k))
}

best_runs_table <- ce_df %>%
  dplyr::select(K, Best_run, Best_cross_entropy)

readr::write_tsv(best_runs_table, file.path(tables_dir, paste0("sNMF_best_runs_K", k_min, "_K", k_max, ".txt")))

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

p_ce <- ggplot2::ggplot(ce_df, ggplot2::aes(x = K, y = Mean_cross_entropy)) +
  ggplot2::geom_line(linewidth = 0.8, colour = "black") +
  ggplot2::geom_point(size = 2.8, colour = "black") +
  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = Mean_cross_entropy - SD_cross_entropy,
      ymax = Mean_cross_entropy + SD_cross_entropy
    ),
    width = 0.15,
    linewidth = 0.45,
    colour = "black"
  ) +
  ggplot2::geom_vline(xintercept = final_k, linetype = "dashed", linewidth = 0.6, colour = "black") +
  ggplot2::scale_x_continuous(
    breaks = k_values,
    limits = c(min(k_values), max(k_values))
  ) +
  ggplot2::labs(
    title = "Optimal K by sNMF",
    x = "Number of ancestral populations (K)",
    y = "Cross-entropy"
  ) +
  base_theme

save_ggplot_both(
  plot_object = p_ce,
  file_base = file.path(figures_dir, "sNMF_optimal_K_cross_entropy"),
  width = 7.2,
  height = 5.2,
  dpi = 600
)

################################################################################
# Q matrices and barplots for K = 1 to 15
################################################################################

message("[04_sNMF] Saving Q matrices and barplots for all K...")

q_matrices <- list()
q_tables_original <- list()
q_tables_sorted <- list()
assignment_tables <- list()
barplots_original <- list()
barplots_sorted <- list()

for (k in k_values) {
  message("[04_sNMF] Processing K = ", k)
  
  best_run_k <- ce_df$Best_run[ce_df$K == k]
  Q_matrix <- as.matrix(LEA::Q(project, K = k, run = best_run_k))
  
  row_sums <- rowSums(Q_matrix, na.rm = TRUE)
  
  if (any(is.na(row_sums) | row_sums == 0)) {
    stop("Some rows in Q matrix have NA or zero row sum for K = ", k)
  }
  
  Q_matrix <- Q_matrix / row_sums
  
  if (nrow(Q_matrix) != nrow(sample_info)) {
    stop(
      "Unexpected Q matrix dimensions for K = ", k,
      ": Q has ", nrow(Q_matrix), " rows, but sample_info has ",
      nrow(sample_info), " samples. Check .geno orientation."
    )
  }
  
  colnames(Q_matrix) <- paste0("Q", seq_len(k))
  
  q_matrices[[paste0("K", k)]] <- Q_matrix
  
  q_original <- make_q_long(
    Q_matrix = Q_matrix,
    sample_info = sample_info,
    sorted = FALSE
  )
  
  q_sorted <- make_q_long(
    Q_matrix = Q_matrix,
    sample_info = sample_info,
    sorted = TRUE
  )
  
  q_tables_original[[paste0("K", k)]] <- q_original$Q_df
  q_tables_sorted[[paste0("K", k)]] <- q_sorted$Q_df
  
  assignment_table <- q_original$Q_df %>%
    dplyr::select(
      Original_position,
      SampleID,
      Population,
      Assigned_cluster,
      Max_Q
    )
  
  assignment_tables[[paste0("K", k)]] <- assignment_table
  
  readr::write_tsv(
    q_original$Q_df,
    file.path(tables_dir, paste0("sNMF_K", k, "_Q_matrix_original_order.txt"))
  )
  
  readr::write_tsv(
    q_sorted$Q_df,
    file.path(tables_dir, paste0("sNMF_K", k, "_Q_matrix_sorted_order.txt"))
  )
  
  readr::write_tsv(
    assignment_table,
    file.path(tables_dir, paste0("sNMF_K", k, "_assignments.txt"))
  )
  
  palette_k <- get_snmf_palette(k)
  names(palette_k) <- paste0("Q", seq_len(k))
  
  p_original <- plot_snmf_barplot(
    Q_long = q_original$Q_long,
    k = k,
    palette = palette_k,
    title_text = paste0("Population structure inferred using sNMF (K = ", k, ")")
  )
  
  p_sorted <- plot_snmf_barplot(
    Q_long = q_sorted$Q_long,
    k = k,
    palette = palette_k,
    title_text = paste0("Population structure inferred using sNMF (K = ", k, "), sorted by Q")
  )
  
  save_ggplot_both(
    plot_object = p_original,
    file_base = file.path(figures_dir, paste0("sNMF_K", k, "_barplot_original_order")),
    width = 10.5,
    height = 5.2,
    dpi = 600
  )
  
  save_ggplot_both(
    plot_object = p_sorted,
    file_base = file.path(figures_dir, paste0("sNMF_K", k, "_barplot_sorted_order")),
    width = 10.5,
    height = 5.2,
    dpi = 600
  )
  
  barplots_original[[paste0("K", k)]] <- p_original
  barplots_sorted[[paste0("K", k)]] <- p_sorted
}

################################################################################
# Save full results object
################################################################################

snmf_results <- list(
  project = project,
  k_values = k_values,
  final_k = final_k,
  final_k_rationale = "K = 8 selected by elbow method",
  repetitions = snmf_repetitions,
  alpha = snmf_alpha,
  cross_entropy = ce_df,
  best_runs = best_runs_table,
  best_run_final_k = best_run_final_k,
  q_matrices = q_matrices,
  q_tables_original = q_tables_original,
  q_tables_sorted = q_tables_sorted,
  assignment_tables = assignment_tables,
  sample_info = sample_info,
  genotype_matrix_dimensions = dim(geno_matrix),
  input_rds = input_rds,
  genotype_file = genotype_file,
  lea_geno_file = geno_file,
  snmf_dir = snmf_dir
)

saveRDS(snmf_results, file.path(objects_dir, "snmf_results.rds"))

cat("\n")
cat("=========================================\n")
cat(" sNMF analysis completed\n")
cat("=========================================\n")
cat("K range        :", paste(k_values, collapse = ", "), "\n")
cat("Final K        :", final_k, "(elbow method)\n")
cat("Best run K=8   :", best_run_final_k, "\n")
cat("Samples        :", nrow(geno_matrix), "\n")
cat("Markers        :", ncol(geno_matrix), "\n\n")

print(ce_df)

message("[04_sNMF] Done.")
message("[04_sNMF] Tables saved to: ", tables_dir)
message("[04_sNMF] Figures saved to: ", figures_dir)
message("[04_sNMF] sNMF files saved to: ", snmf_dir)
message("[04_sNMF] RDS saved to: ", file.path(objects_dir, "snmf_results.rds"))

################################################################################
# End of 04_sNMF.R
################################################################################
