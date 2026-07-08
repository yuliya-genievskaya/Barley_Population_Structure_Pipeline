################################################################################
# 01_PCA.R
# Population Structure Pipeline — PCA analysis
#
# Input priority:
#   1) Prepared RDS from config.R, if it exists
#   2) Results/Objects/*.rds, Results/RDS/*.rds, Results/data.rds, data.rds, Input/data.rds
#   3) SNP_numeric_sorted_QB.txt or SNP_numeric.txt from config/current/Input folder
#
# Output:
#   - Results/Tables/PCA_eigenvalues.txt
#   - Results/Tables/PCA_scores.txt
#   - Results/Tables/PCA_loadings_PC1_PC20.txt
#   - Results/Tables/PCA_marker_loadings_top_PC1_PC20.txt
#   - Results/Figures/PCA_PC1_PC2.tiff / .pdf
#   - Results/Figures/PCA_PC1_PC3.tiff / .pdf
#   - Results/Figures/PCA_PC2_PC3.tiff / .pdf
#   - Results/Figures/PCA_scree_first20.tiff / .pdf
#   - Results/Figures/PCA_loadings_PC01_PC20.tiff / .pdf
#   - Results/Objects/pca_results.rds
#
# Notes:
#   - Population colors and shapes are taken only from config.R.
#   - PCA is calculated from SNP numeric matrix coded as 0/1/2 with NA allowed.
#   - Missing genotypes are mean-imputed per marker before PCA.
#   - Loadings are saved for the first 20 PCs.
################################################################################

rm(list = ls())
gc()

################################################################################
# 1. Load project architecture
################################################################################

message("[01_PCA] Starting PCA analysis...")

if (!file.exists("config.R")) {
  stop("config.R was not found in the working directory: ", getwd())
}
source("config.R")

if (!file.exists("functions.R")) {
  stop("functions.R was not found in the working directory: ", getwd())
}
source("functions.R")

################################################################################
# 2. Helper functions used only in this script
################################################################################

safe_dir_create <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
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
    quote = "\""
  )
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

read_table_auto <- function(file) {
  message("[01_PCA] Reading text genotype file: ", file)
  read.delim(
    file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE,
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
    "geno", "genotypes", "geno_matrix", "snp_matrix", "SNP_matrix", "SNP_numeric",
    "snp_numeric", "X", "G", "numeric_genotypes", "geno_numeric", "markers", "snp"
  )
  sample_names <- c(
    "sample_info", "samples", "metadata", "meta", "sample_metadata", "pheno",
    "individuals", "accessions", "pop_info", "population_info"
  )
  marker_names <- c(
    "marker_info", "markers_info", "map", "snp_info", "SNP_info", "marker_metadata"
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
    if (max(candidate_lengths, na.rm = TRUE) > 2) {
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
    "SampleID", "sample_id", "Sample", "sample", "ID", "id", "Genotype", "genotype",
    "Accession", "accession", "QB", "Code", "code"
  )
  
  if (is.null(sample_info)) {
    sample_info <- data.frame(row_id = seq_len(n), stringsAsFactors = FALSE)
  } else {
    sample_info <- as.data.frame(sample_info, check.names = FALSE)
    if (nrow(sample_info) != n) {
      warning("sample_info has ", nrow(sample_info), " rows, but genotype matrix has ", n,
              " rows. Reconstructing sample_info from genotype table.")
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
    "SampleID", "sample_id", "Sample", "sample", "ID", "id", "Genotype", "genotype",
    "Accession", "accession", "QB", "Code", "code", "row_id"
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

################################################################################
# 3. Packages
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
# 4. Paths
################################################################################

results_dir <- get_config_value(c("results_dir", "RESULTS_DIR", "dir_results"), "Results")
tables_dir  <- get_config_value(c("tables_dir", "TABLES_DIR", "dir_tables"), file.path(results_dir, "Tables"))
figures_dir <- get_config_value(c("figures_dir", "FIGURES_DIR", "dir_figures"), file.path(results_dir, "Figures"))
objects_dir <- get_config_value(
  c("objects_dir", "OBJECTS_DIR", "dir_objects", "rds_dir", "RDS_DIR", "dir_rds"),
  file.path(results_dir, "Objects")
)
rds_dir     <- objects_dir
input_dir   <- get_config_value(c("input_dir", "INPUT_DIR", "dir_input"), "Input")

safe_dir_create(results_dir)
safe_dir_create(tables_dir)
safe_dir_create(figures_dir)
safe_dir_create(objects_dir)

################################################################################
# 5. Read prepared data or fallback genotype table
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
  "G:/Work/Barley/50K SNP/QB from KAZ population structure/Results/Objects/data.rds",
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

extra_rds_files <- extra_rds_files[!grepl("pca_results\\.rds$", basename(extra_rds_files), ignore.case = TRUE)]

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
  message("[01_PCA] Reading prepared data: ", input_rds)
  data_obj <- readRDS(input_rds)
  input_objects <- extract_input_objects(data_obj)
} else if (!is.na(genotype_file)) {
  message("[01_PCA] data.rds was not found. Using genotype table instead.")
  geno_df <- read_table_auto_local(genotype_file)
  marker_info <- NULL
  if (!is.na(marker_file)) {
    message("[01_PCA] Reading marker information: ", marker_file)
    marker_info <- read_table_auto_local(marker_file)
  }
  input_objects <- list(
    geno = geno_df,
    sample_info = NULL,
    marker_info = marker_info
  )
} else {
  stop(
    "Could not find input data. Expected either prepared data.rds or genotype table.\n",
    "Checked RDS paths: config path, G:/Work/Barley/50K SNP/QB from KAZ population structure/Results/Objects/data.rds, Results/Objects/*.rds, Results/RDS/*.rds, Results/data.rds, data.rds, Input/data.rds.\n",
    "Checked genotype paths: config path, SNP_numeric_sorted_QB.txt, SNP_numeric.txt, Input/SNP_numeric_sorted_QB.txt, Input/SNP_numeric.txt."
  )
}

################################################################################
# 6. Prepare data for PCA
################################################################################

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

message("[01_PCA] Samples: ", nrow(geno_matrix))
message("[01_PCA] Markers used for PCA: ", ncol(geno_matrix))
message("[01_PCA] Populations: ", paste(levels(sample_info$Population), collapse = ", "))

################################################################################
# 7. PCA
################################################################################

pca <- prcomp(
  geno_matrix,
  center = TRUE,
  scale. = TRUE,
  rank. = min(20, nrow(geno_matrix) - 1, ncol(geno_matrix))
)

n_pc_available <- ncol(pca$x)
n_pc_loadings <- min(20, n_pc_available)

pca_variance <- pca$sdev^2
pca_variance_percent <- 100 * pca_variance / sum(pca_variance)
pca_cumulative_percent <- cumsum(pca_variance_percent)

pca_eigenvalues <- data.frame(
  PC = paste0("PC", seq_along(pca_variance)),
  Eigenvalue = pca_variance,
  Variance_percent = pca_variance_percent,
  Cumulative_variance_percent = pca_cumulative_percent,
  stringsAsFactors = FALSE
)

pca_scores <- as.data.frame(pca$x[, seq_len(n_pc_available), drop = FALSE], check.names = FALSE) %>%
  tibble::rownames_to_column("SampleID_unique") %>%
  dplyr::bind_cols(sample_info %>% dplyr::select(SampleID, Population), .)

pca_loadings <- as.data.frame(pca$rotation[, seq_len(n_pc_loadings), drop = FALSE], check.names = FALSE) %>%
  tibble::rownames_to_column("Marker")

readr::write_tsv(pca_eigenvalues, file.path(tables_dir, "PCA_eigenvalues.txt"))
readr::write_tsv(pca_scores, file.path(tables_dir, "PCA_scores.txt"))
readr::write_tsv(pca_loadings, file.path(tables_dir, "PCA_loadings_PC1_PC20.txt"))

################################################################################
# 8. Top marker loadings for PC1-PC20
################################################################################

top_n_loadings <- get_config_value(c("top_n_loadings", "TOP_N_LOADINGS"), 30)
top_n_loadings <- as.integer(top_n_loadings)
if (is.na(top_n_loadings) || top_n_loadings < 1) top_n_loadings <- 30

pca_loadings_long <- pca_loadings %>%
  tidyr::pivot_longer(
    cols = dplyr::starts_with("PC"),
    names_to = "PC",
    values_to = "Loading"
  ) %>%
  dplyr::mutate(Abs_loading = abs(Loading))

pca_top_loadings <- pca_loadings_long %>%
  dplyr::group_by(PC) %>%
  dplyr::arrange(dplyr::desc(Abs_loading), .by_group = TRUE) %>%
  dplyr::slice_head(n = top_n_loadings) %>%
  dplyr::ungroup()

if (!is.null(input_objects$marker_info)) {
  marker_info <- input_objects$marker_info
  marker_col <- intersect(c("Marker", "marker", "SNP", "snp", "Name", "name"), names(marker_info))[1]
  if (!is.na(marker_col)) {
    marker_info <- marker_info %>% dplyr::rename(Marker = dplyr::all_of(marker_col))
    pca_top_loadings <- pca_top_loadings %>%
      dplyr::left_join(marker_info, by = "Marker")
  }
}

readr::write_tsv(pca_top_loadings, file.path(tables_dir, "PCA_marker_loadings_top_PC1_PC20.txt"))

################################################################################
# 9. Plot settings from config.R only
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

make_pca_plot <- function(scores, pc_x, pc_y, eigenvalues, title_text) {
  x_lab <- paste0(
    pc_x,
    " (",
    round(eigenvalues$Variance_percent[eigenvalues$PC == pc_x], 2),
    "%)"
  )
  y_lab <- paste0(
    pc_y,
    " (",
    round(eigenvalues$Variance_percent[eigenvalues$PC == pc_y], 2),
    "%)"
  )
  
  ggplot2::ggplot(
    scores,
    ggplot2::aes(
      x = .data[[pc_x]],
      y = .data[[pc_y]],
      colour = Population,
      shape = Population
    )
  ) +
    ggplot2::geom_point(size = 3.3, alpha = 0.95, stroke = 0.8) +
    ggplot2::scale_colour_manual(values = population_colors, drop = FALSE) +
    ggplot2::scale_shape_manual(values = population_shapes, drop = FALSE) +
    ggplot2::labs(
      title = title_text,
      x = x_lab,
      y = y_lab,
      colour = "Population",
      shape = "Population"
    ) +
    base_theme
}

################################################################################
# 10. PCA score plots without ellipses/ovals
################################################################################

plot_pairs <- list(
  c("PC1", "PC2"),
  c("PC1", "PC3"),
  c("PC2", "PC3")
)

for (pair in plot_pairs) {
  pc_x <- pair[1]
  pc_y <- pair[2]
  if (all(c(pc_x, pc_y) %in% names(pca_scores))) {
    p <- make_pca_plot(
      scores = pca_scores,
      pc_x = pc_x,
      pc_y = pc_y,
      eigenvalues = pca_eigenvalues,
      title_text = paste0("PCA: ", pc_x, " vs ", pc_y)
    )
    
    save_ggplot_both(
      plot_object = p,
      file_base = file.path(figures_dir, paste0("PCA_", pc_x, "_", pc_y)),
      width = 7.2,
      height = 5.6,
      dpi = 600
    )
  }
}

################################################################################
# 11. Scree plot for first 20 PCs
################################################################################

scree_df <- pca_eigenvalues %>%
  dplyr::slice_head(n = min(20, nrow(pca_eigenvalues))) %>%
  dplyr::mutate(
    PC = factor(PC, levels = PC),
    PC_number = seq_len(dplyr::n())
  )

p_scree <- ggplot2::ggplot(scree_df, ggplot2::aes(x = PC_number, y = Variance_percent)) +
  ggplot2::geom_col(width = 0.75, fill = "grey70", colour = "black", linewidth = 0.25) +
  ggplot2::geom_line(ggplot2::aes(group = 1), linewidth = 0.7) +
  ggplot2::geom_point(size = 2.2) +
  ggplot2::scale_x_continuous(
    breaks = scree_df$PC_number,
    labels = as.character(scree_df$PC)
  ) +
  ggplot2::labs(
    title = "PCA scree plot",
    x = "Principal component",
    y = "Explained variance (%)"
  ) +
  base_theme +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
  )

save_ggplot_both(
  plot_object = p_scree,
  file_base = file.path(figures_dir, "PCA_scree_first20"),
  width = 8.2,
  height = 5.2,
  dpi = 600
)

################################################################################
# 12. Loading distribution plot for PC1-PC20
################################################################################

loadings_plot_df <- pca_loadings_long %>%
  dplyr::mutate(
    PC_number = as.integer(gsub("PC", "", PC)),
    PC = factor(PC, levels = paste0("PC", seq_len(n_pc_loadings)))
  )

p_loadings <- ggplot2::ggplot(loadings_plot_df, ggplot2::aes(x = PC, y = Abs_loading)) +
  ggplot2::geom_boxplot(outlier.size = 0.45, linewidth = 0.35, fill = "grey85", colour = "black") +
  ggplot2::labs(
    title = "Absolute marker loadings for PC1-PC20",
    x = "Principal component",
    y = "Absolute loading"
  ) +
  base_theme +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
  )

save_ggplot_both(
  plot_object = p_loadings,
  file_base = file.path(figures_dir, "PCA_loadings_PC01_PC20"),
  width = 8.6,
  height = 5.4,
  dpi = 600
)

################################################################################
# 13. Save final RDS object
################################################################################

pca_results <- list(
  pca = pca,
  eigenvalues = pca_eigenvalues,
  scores = pca_scores,
  loadings = pca_loadings,
  top_loadings = pca_top_loadings,
  genotype_matrix_dimensions = dim(geno_matrix),
  population_colors = population_colors,
  population_shapes = population_shapes,
  input_rds = input_rds,
  genotype_file = genotype_file
)

saveRDS(pca_results, file.path(objects_dir, "pca_results.rds"))

message("[01_PCA] Done.")
message("[01_PCA] Tables saved to: ", tables_dir)
message("[01_PCA] Figures saved to: ", figures_dir)
message("[01_PCA] RDS saved to: ", file.path(objects_dir, "pca_results.rds"))

################################################################################
# End of 01_PCA.R
################################################################################
