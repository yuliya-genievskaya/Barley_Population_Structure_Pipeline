################################################################################
# 05_tree_IBS.R
#
# Population Structure Pipeline
# Neighbor-Joining tree based on IBS matrix for 86 barley accessions
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/data.rds
#   - Input/IBS.mibs or IBS.mibs
#   - Input/IBS_QB.mibs.id or IBS_QB.mibs.id
#
# Output:
#   Tables:
#     Results/Tables/IBS_matrix.txt
#     Results/Tables/IBS_distance_matrix.txt
#     Results/Tables/IBS_tree_tip_metadata.txt
#
#   Figures:
#     Results/Figures/NJ_tree_IBS.tiff/pdf
#     Results/Figures/IBS_heatmap.tiff/pdf
#
#   Objects:
#     Results/Objects/NJ_tree_IBS.rds
#     Results/Objects/NJ_tree_IBS.nwk
#
# Notes:
#   - IBS.mibs is the square IBS similarity matrix produced by PLINK.
#   - IBS_QB.mibs.id must contain the same row order as IBS.mibs, but with QB IDs.
#   - Genetic distance is calculated as 1 - IBS.
#   - Population colours are taken only from config.R.
################################################################################

rm(list = ls())
gc()

message("[05_tree_IBS] Starting Neighbor-Joining tree analysis based on IBS...")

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

required_packages <- c("ape", "ggplot2", "dplyr", "tidyr", "readr", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(ape)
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

save_base_tree_both <- function(file_base, width, height, dpi, plot_expression) {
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
  eval(plot_expression)
  grDevices::dev.off()

  grDevices::cairo_pdf(
    filename = pdf_file,
    width = width,
    height = height
  )
  eval(plot_expression)
  grDevices::dev.off()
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
safe_dir_create_local(input_dir)

################################################################################
# Read prepared metadata from data.rds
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
  stop("Could not find prepared data.rds. Expected Results/Objects/data.rds or path from config.R.")
}

message("[05_tree_IBS] Reading prepared data: ", input_rds)
data_obj <- readRDS(input_rds)
input_objects <- extract_input_objects(data_obj)

sample_info <- standardize_sample_info(
  geno_df = input_objects$geno,
  sample_info = input_objects$sample_info
)

message("[05_tree_IBS] Samples in metadata: ", nrow(sample_info))
message("[05_tree_IBS] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# Read IBS matrix and ID file
################################################################################

ibs_file_from_config <- get_config_value(
  c("ibs_file", "IBS_FILE", "ibs_matrix_file", "IBS_MATRIX_FILE"),
  NULL
)

ibs_id_file_from_config <- get_config_value(
  c("ibs_id_file", "IBS_ID_FILE", "ibs_mibs_id_file", "IBS_MIBS_ID_FILE"),
  NULL
)

ibs_file <- get_first_existing_file(c(
  ibs_file_from_config,
  file.path(input_dir, "IBS.mibs"),
  file.path("Input", "IBS.mibs"),
  "IBS.mibs"
))

ibs_id_file <- get_first_existing_file(c(
  ibs_id_file_from_config,
  file.path(input_dir, "IBS_QB.mibs.id"),
  file.path("Input", "IBS_QB.mibs.id"),
  "IBS_QB.mibs.id",
  file.path(input_dir, "IBS.mibs.id"),
  file.path("Input", "IBS.mibs.id"),
  "IBS.mibs.id"
))

if (is.na(ibs_file)) {
  stop("IBS matrix file was not found. Expected Input/IBS.mibs or IBS.mibs.")
}
if (is.na(ibs_id_file)) {
  stop("IBS ID file was not found. Expected Input/IBS_QB.mibs.id or IBS_QB.mibs.id.")
}

message("[05_tree_IBS] Reading IBS matrix: ", ibs_file)
ibs <- as.matrix(utils::read.table(
  ibs_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
))

storage.mode(ibs) <- "numeric"

message("[05_tree_IBS] Reading IBS IDs: ", ibs_id_file)
ibs_id <- utils::read.table(
  ibs_id_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (ncol(ibs_id) < 2) {
  stop("IBS ID file must have at least two columns, as produced by PLINK .mibs.id files.")
}

ibs_ids <- as.character(ibs_id[[2]])

################################################################################
# Validate IBS matrix and align metadata
################################################################################

if (nrow(ibs) != ncol(ibs)) {
  stop("IBS matrix is not square: ", nrow(ibs), " x ", ncol(ibs))
}

if (nrow(ibs) != length(ibs_ids)) {
  stop(
    "IBS matrix dimension does not match IBS ID file. Matrix rows: ", nrow(ibs),
    "; IDs: ", length(ibs_ids)
  )
}

if (anyDuplicated(ibs_ids)) {
  duplicated_ids <- unique(ibs_ids[duplicated(ibs_ids)])
  stop("Duplicate sample IDs in IBS ID file: ", paste(duplicated_ids, collapse = ", "))
}

rownames(ibs) <- ibs_ids
colnames(ibs) <- ibs_ids

metadata_ids <- as.character(sample_info$SampleID)
missing_in_metadata <- setdiff(ibs_ids, metadata_ids)
missing_in_ibs <- setdiff(metadata_ids, ibs_ids)

if (length(missing_in_metadata) > 0) {
  stop(
    "Some IBS IDs were not found in data.rds metadata: ",
    paste(missing_in_metadata, collapse = ", ")
  )
}

if (length(missing_in_ibs) > 0) {
  warning(
    "Some metadata IDs were not found in IBS matrix and will not be included in the tree: ",
    paste(missing_in_ibs, collapse = ", ")
  )
}

sample_info_ibs <- sample_info %>%
  dplyr::filter(SampleID %in% ibs_ids) %>%
  dplyr::mutate(SampleID = as.character(SampleID))

sample_info_ibs <- sample_info_ibs[match(ibs_ids, sample_info_ibs$SampleID), , drop = FALSE]

if (!all(as.character(sample_info_ibs$SampleID) == ibs_ids)) {
  stop("Metadata could not be aligned to IBS ID order.")
}

################################################################################
# Population colours from config.R only
################################################################################

population_colors <- get_population_style_from_config(
  populations = sample_info_ibs$Population,
  possible_names = c(
    "population_colors", "pop_colors", "POP_COLORS",
    "population_palette", "pop_palette", "COLORS_POP"
  ),
  style_label = "Population colors"
)

################################################################################
# Convert IBS to distance and build Neighbor-Joining tree
################################################################################

message("[05_tree_IBS] Converting IBS similarity to genetic distance: 1 - IBS")
dist_mat <- 1 - ibs

# Ensure exact zero diagonal and symmetry after numerical conversion.
diag(dist_mat) <- 0
dist_mat <- (dist_mat + t(dist_mat)) / 2

if (any(is.na(dist_mat))) {
  stop("Distance matrix contains NA values.")
}
if (any(dist_mat < -1e-8)) {
  stop("Distance matrix contains negative values. Please check IBS matrix.")
}

dist_mat[dist_mat < 0] <- 0

dist_obj <- stats::as.dist(dist_mat)

message("[05_tree_IBS] Building Neighbor-Joining tree...")
tree <- ape::nj(dist_obj)
tree <- ape::ladderize(tree)

################################################################################
# Tip metadata and colours
################################################################################

tip_metadata <- data.frame(
  Tip = tree$tip.label,
  stringsAsFactors = FALSE
) %>%
  dplyr::left_join(
    sample_info_ibs %>%
      dplyr::select(SampleID, Population),
    by = c("Tip" = "SampleID")
  )

if (any(is.na(tip_metadata$Population))) {
  stop(
    "Population could not be assigned to tree tip(s): ",
    paste(tip_metadata$Tip[is.na(tip_metadata$Population)], collapse = ", ")
  )
}

tip_col <- population_colors[as.character(tip_metadata$Population)]

################################################################################
# Save tables and objects
################################################################################

message("[05_tree_IBS] Saving matrices, metadata and tree objects...")

readr::write_tsv(
  as.data.frame(ibs, check.names = FALSE) %>%
    tibble::rownames_to_column("SampleID"),
  file.path(tables_dir, "IBS_matrix.txt")
)

readr::write_tsv(
  as.data.frame(dist_mat, check.names = FALSE) %>%
    tibble::rownames_to_column("SampleID"),
  file.path(tables_dir, "IBS_distance_matrix.txt")
)

readr::write_tsv(
  tip_metadata,
  file.path(tables_dir, "IBS_tree_tip_metadata.txt")
)

saveRDS(tree, file.path(objects_dir, "NJ_tree_IBS.rds"))
ape::write.tree(tree, file = file.path(objects_dir, "NJ_tree_IBS.nwk"))

################################################################################
# Plot Neighbor-Joining tree
################################################################################

message("[05_tree_IBS] Plotting Neighbor-Joining tree...")

save_base_tree_both(
  file_base = file.path(figures_dir, "NJ_tree_IBS"),
  width = 8.5,
  height = 11.5,
  dpi = 600,
  plot_expression = quote({
    par(
      mar = c(1, 1, 3, 1),
      cex.main = 1.3,
      font.main = 2
    )

    ape::plot.phylo(
      tree,
      type = "phylogram",
      tip.color = tip_col,
      font = 2,
      cex = 0.75,
      edge.width = 1.8,
      no.margin = TRUE
    )

    ape::add.scale.bar(
      length = NULL,
      lwd = 1.5,
      cex = 0.8
    )

    legend(
      "topright",
      legend = names(population_colors),
      fill = population_colors,
      border = NA,
      bty = "n",
      cex = 0.85,
      text.font = 2
    )

    title(
      main = "Neighbor-Joining Tree Based on IBS Distance",
      font.main = 2,
      cex.main = 1.2
    )
  })
)

################################################################################
# Optional IBS heatmap
################################################################################

message("[05_tree_IBS] Plotting IBS heatmap...")

# Order heatmap according to tree tip order.
heatmap_order <- tree$tip.label
ibs_ordered <- ibs[heatmap_order, heatmap_order, drop = FALSE]
heatmap_metadata <- tip_metadata[match(heatmap_order, tip_metadata$Tip), , drop = FALSE]

ibs_long <- as.data.frame(ibs_ordered, check.names = FALSE) %>%
  tibble::rownames_to_column("SampleID_1") %>%
  tidyr::pivot_longer(
    cols = -SampleID_1,
    names_to = "SampleID_2",
    values_to = "IBS"
  ) %>%
  dplyr::mutate(
    SampleID_1 = factor(SampleID_1, levels = heatmap_order),
    SampleID_2 = factor(SampleID_2, levels = rev(heatmap_order))
  )

p_heatmap <- ggplot2::ggplot(
  ibs_long,
  ggplot2::aes(x = SampleID_1, y = SampleID_2, fill = IBS)
) +
  ggplot2::geom_tile() +
  ggplot2::scale_fill_gradient(
    low = "white",
    high = "black",
    name = "IBS"
  ) +
  ggplot2::labs(
    title = "IBS similarity matrix",
    x = "Samples",
    y = "Samples"
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5, colour = "black"),
    axis.title = ggplot2::element_text(size = 14, colour = "black"),
    axis.text.x = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    legend.title = ggplot2::element_text(size = 12, colour = "black"),
    legend.text = ggplot2::element_text(size = 11, colour = "black"),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

save_ggplot_both(
  plot_object = p_heatmap,
  file_base = file.path(figures_dir, "IBS_heatmap"),
  width = 7.0,
  height = 6.2,
  dpi = 600
)

################################################################################
# Save complete results
################################################################################

ibs_tree_results <- list(
  tree = tree,
  ibs_matrix = ibs,
  distance_matrix = dist_mat,
  tip_metadata = tip_metadata,
  sample_info_ibs = sample_info_ibs,
  population_colors = population_colors,
  input_rds = input_rds,
  ibs_file = ibs_file,
  ibs_id_file = ibs_id_file
)

saveRDS(ibs_tree_results, file.path(objects_dir, "IBS_tree_results.rds"))

cat("\n")
cat("=========================================\n")
cat(" IBS Neighbor-Joining tree completed\n")
cat("=========================================\n")
cat("Samples       :", length(ibs_ids), "\n")
cat("IBS file      :", ibs_file, "\n")
cat("IBS ID file   :", ibs_id_file, "\n")
cat("Tree RDS      :", file.path(objects_dir, "NJ_tree_IBS.rds"), "\n")
cat("Tree Newick   :", file.path(objects_dir, "NJ_tree_IBS.nwk"), "\n\n")

message("[05_tree_IBS] Done.")
message("[05_tree_IBS] Tables saved to: ", tables_dir)
message("[05_tree_IBS] Figures saved to: ", figures_dir)
message("[05_tree_IBS] RDS saved to: ", objects_dir)

################################################################################
# End of 05_tree_IBS.R
################################################################################
