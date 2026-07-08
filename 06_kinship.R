################################################################################
# 06_kinship.R
#
# Population Structure Pipeline
# VanRaden kinship matrix for 86 barley accessions genotyped with SNP markers
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#   - Results/Objects/NJ_tree.rds (optional, used for ordering if available)
#
# Output:
#   Tables:
#     Results/Tables/Kinship_matrix.txt
#     Results/Tables/Kinship_summary.txt
#
#   Figures:
#     Results/Figures/Kinship_heatmap.tiff/pdf
#     Results/Figures/Kinship_histogram.tiff/pdf
#
#   Objects:
#     Results/Objects/Kinship_matrix.rds
#     Results/Objects/kinship_results.rds
#
# Notes:
#   - Kinship is calculated using rrBLUP::A.mat (VanRaden method).
#   - Missing marker values are handled by rrBLUP::A.mat.
#   - Sample names are expected to already be QB codes from data.rds.
#   - If Results/Objects/NJ_tree.rds exists, the heatmap is ordered by tree tips.
################################################################################

rm(list = ls())
gc()

message("[06_kinship] Starting kinship analysis...")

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

required_packages <- c("rrBLUP", "ComplexHeatmap", "circlize", "ggplot2", "dplyr", "readr", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nFor ComplexHeatmap, use: BiocManager::install('ComplexHeatmap')",
    call. = FALSE
  )
}

library(rrBLUP)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(dplyr)
library(readr)
library(tibble)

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

prepare_genotype_matrix_for_kinship <- function(geno_df, sample_info) {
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

save_complexheatmap_both <- function(heatmap_object, file_base, width, height, dpi = 600) {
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
  ComplexHeatmap::draw(heatmap_object)
  grDevices::dev.off()

  grDevices::cairo_pdf(
    filename = pdf_file,
    width = width,
    height = height
  )
  ComplexHeatmap::draw(heatmap_object)
  grDevices::dev.off()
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
    "pca_results\\.rds$|dapc_results\\.rds$|diversity_results\\.rds$|snmf_results\\.rds$|kinship_results\\.rds$|Kinship_matrix\\.rds$|NJ_tree\\.rds$",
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
  message("[06_kinship] Reading prepared data: ", input_rds)
  data_obj <- readRDS(input_rds)
  input_objects <- extract_input_objects(data_obj)
} else if (!is.na(genotype_file)) {
  message("[06_kinship] data.rds was not found. Using genotype table instead: ", genotype_file)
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

geno_matrix <- prepare_genotype_matrix_for_kinship(
  geno_df = input_objects$geno,
  sample_info = sample_info
)

if (nrow(geno_matrix) != nrow(sample_info)) {
  stop("Genotype matrix and sample metadata have different number of rows after preparation.")
}

message("[06_kinship] Samples: ", nrow(geno_matrix))
message("[06_kinship] Markers used: ", ncol(geno_matrix))
message("[06_kinship] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# Population colours from config.R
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
# Calculate VanRaden kinship matrix
################################################################################

message("[06_kinship] Calculating VanRaden kinship matrix using rrBLUP::A.mat...")

K <- rrBLUP::A.mat(geno_matrix)

rownames(K) <- rownames(geno_matrix)
colnames(K) <- rownames(geno_matrix)

message("[06_kinship] Kinship matrix dimension: ", paste(dim(K), collapse = " x "))

################################################################################
# Order samples for heatmap
################################################################################

heatmap_order <- rownames(K)
order_source <- "sample order in data.rds"

tree_file <- get_first_existing_file(c(
  file.path(objects_dir, "NJ_tree.rds"),
  file.path("Results", "Objects", "NJ_tree.rds")
))

if (!is.na(tree_file)) {
  message("[06_kinship] Ordering heatmap by NJ tree: ", tree_file)
  tree <- readRDS(tree_file)
  tree_order <- tree$tip.label[tree$tip.label %in% rownames(K)]
  if (length(tree_order) == nrow(K)) {
    heatmap_order <- tree_order
    order_source <- "NJ_tree.rds tip order"
  } else {
    warning(
      "NJ tree tip labels do not fully match kinship matrix row names. ",
      "Using sample order from data.rds instead."
    )
  }
} else {
  message("[06_kinship] NJ_tree.rds was not found. Using sample order from data.rds.")
}

K_ordered <- K[heatmap_order, heatmap_order, drop = FALSE]

sample_info_ordered <- sample_info %>%
  dplyr::mutate(SampleID = as.character(SampleID)) %>%
  dplyr::slice(match(heatmap_order, SampleID))

if (any(is.na(sample_info_ordered$SampleID))) {
  stop("Some ordered kinship sample IDs were not found in sample_info.")
}

population_ordered <- as.character(sample_info_ordered$Population)

################################################################################
# Save matrices and summary tables
################################################################################

saveRDS(K, file.path(objects_dir, "Kinship_matrix.rds"))
saveRDS(K_ordered, file.path(objects_dir, "Kinship_matrix_ordered.rds"))

readr::write_tsv(
  as.data.frame(K, check.names = FALSE) %>% tibble::rownames_to_column("SampleID"),
  file.path(tables_dir, "Kinship_matrix.txt")
)

readr::write_tsv(
  as.data.frame(K_ordered, check.names = FALSE) %>% tibble::rownames_to_column("SampleID"),
  file.path(tables_dir, "Kinship_matrix_ordered.txt")
)

upper_values <- K[upper.tri(K)]
diagonal_values <- diag(K)

kinship_summary <- data.frame(
  Statistic = c(
    "Number of samples",
    "Number of markers",
    "Ordering source",
    "Mean kinship off-diagonal",
    "Median kinship off-diagonal",
    "Minimum kinship off-diagonal",
    "Maximum kinship off-diagonal",
    "SD kinship off-diagonal",
    "Mean kinship diagonal",
    "Minimum kinship diagonal",
    "Maximum kinship diagonal"
  ),
  Value = c(
    nrow(K),
    ncol(geno_matrix),
    order_source,
    round(mean(upper_values, na.rm = TRUE), 6),
    round(stats::median(upper_values, na.rm = TRUE), 6),
    round(min(upper_values, na.rm = TRUE), 6),
    round(max(upper_values, na.rm = TRUE), 6),
    round(stats::sd(upper_values, na.rm = TRUE), 6),
    round(mean(diagonal_values, na.rm = TRUE), 6),
    round(min(diagonal_values, na.rm = TRUE), 6),
    round(max(diagonal_values, na.rm = TRUE), 6)
  ),
  stringsAsFactors = FALSE
)

readr::write_tsv(kinship_summary, file.path(tables_dir, "Kinship_summary.txt"))

sample_order_table <- data.frame(
  Heatmap_order = seq_along(heatmap_order),
  SampleID = heatmap_order,
  Population = population_ordered,
  stringsAsFactors = FALSE
)
readr::write_tsv(sample_order_table, file.path(tables_dir, "Kinship_heatmap_sample_order.txt"))

################################################################################
# Kinship heatmap
################################################################################

message("[06_kinship] Building kinship heatmap...")

ha_top <- ComplexHeatmap::HeatmapAnnotation(
  Population = population_ordered,
  col = list(Population = population_colors),
  show_annotation_name = TRUE,
  annotation_name_side = "left"
)

ha_left <- ComplexHeatmap::rowAnnotation(
  Population = population_ordered,
  col = list(Population = population_colors),
  show_annotation_name = FALSE
)

kin_min <- min(K_ordered, na.rm = TRUE)
kin_max <- max(K_ordered, na.rm = TRUE)

if (kin_min < 0 && kin_max > 0) {
  col_fun <- circlize::colorRamp2(
    c(kin_min, 0, kin_max),
    c("navy", "white", "firebrick")
  )
} else {
  col_fun <- circlize::colorRamp2(
    c(kin_min, kin_max),
    c("white", "firebrick")
  )
}

kinship_heatmap <- ComplexHeatmap::Heatmap(
  K_ordered,
  name = "Kinship",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = ha_top,
  left_annotation = ha_left,
  row_title = NULL,
  column_title = "VanRaden Kinship Matrix",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
  heatmap_legend_param = list(
    title = "Kinship",
    title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 10)
  )
)

save_complexheatmap_both(
  heatmap_object = kinship_heatmap,
  file_base = file.path(figures_dir, "Kinship_heatmap"),
  width = 8.0,
  height = 6.0,
  dpi = 600
)

################################################################################
# Kinship histogram
################################################################################

hist_data <- data.frame(
  Kinship = as.numeric(upper_values),
  stringsAsFactors = FALSE
)

p_hist <- ggplot2::ggplot(hist_data, ggplot2::aes(x = Kinship)) +
  ggplot2::geom_histogram(
    bins = 40,
    fill = "grey80",
    colour = "grey40",
    linewidth = 0.35
  ) +
  ggplot2::labs(
    title = "Distribution of Kinship Values",
    x = "Kinship coefficient",
    y = "Frequency"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 16, colour = "black"),
    axis.text = ggplot2::element_text(size = 13, colour = "black"),
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

save_ggplot_both(
  plot_object = p_hist,
  file_base = file.path(figures_dir, "Kinship_histogram"),
  width = 7.0,
  height = 5.0,
  dpi = 600
)

################################################################################
# Save full results object
################################################################################

kinship_results <- list(
  kinship_matrix = K,
  kinship_matrix_ordered = K_ordered,
  kinship_summary = kinship_summary,
  sample_order = sample_order_table,
  sample_info = sample_info,
  population_colors = population_colors,
  order_source = order_source,
  genotype_matrix_dimensions = dim(geno_matrix),
  input_rds = input_rds,
  genotype_file = genotype_file,
  tree_file = tree_file
)

saveRDS(kinship_results, file.path(objects_dir, "kinship_results.rds"))

message("[06_kinship] Done.")
message("[06_kinship] Tables saved to: ", tables_dir)
message("[06_kinship] Figures saved to: ", figures_dir)
message("[06_kinship] RDS saved to: ", file.path(objects_dir, "kinship_results.rds"))

cat("\n")
cat("-----------------------------------------\n")
cat("Kinship analysis completed.\n")
cat("-----------------------------------------\n")

################################################################################
# End of 06_kinship.R
################################################################################
