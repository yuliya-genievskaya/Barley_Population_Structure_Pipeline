################################################################################
# 11_SNP_density.R
#
# Population Structure Pipeline
# SNP density plot by chromosome
#
# Input:
#   - config.R
#   - functions.R
#   - Results/Objects/marker_map_all.rds or Results/Objects/marker_map_clean.rds
#   - Input/Marker_information.txt
#
# Output:
#   Tables:
#     Results/Tables/SNP_density_windows.txt
#     Results/Tables/SNP_per_chromosome.txt
#
#   Figures:
#     Results/Figures/SNP_density_by_chromosome.tiff
#     Results/Figures/SNP_density_by_chromosome.pdf
#
#   Objects:
#     Results/Objects/SNP_density_results.rds
#
# Notes:
#   - Only barley chromosomes 1H-7H are shown.
#   - Chromosomes with NA / unknown names are removed.
#   - SNP density is calculated in fixed-size physical windows.
#   - Default window size is 1 Mb.
#   - The plot uses a three-colour gradient.
################################################################################

rm(list = ls())
gc()

message("[11_SNP_density] Starting SNP density analysis...")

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

required_packages <- c("ggplot2", "dplyr", "tidyr", "readr", "tibble", "data.table", "scales")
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
# Parameters
################################################################################

valid_chromosomes <- get_config_value(
  c("valid_chromosomes", "VALID_CHROMOSOMES", "barley_chromosomes", "BARLEY_CHROMOSOMES"),
  paste0(1:7, "H")
)

window_size_bp <- as.numeric(
  get_config_value(c("snp_density_window_bp", "SNP_DENSITY_WINDOW_BP"), 1000000)
)

if (is.na(window_size_bp) || window_size_bp <= 0) {
  window_size_bp <- 1000000
}

window_size_mb <- window_size_bp / 1e6

message("[11_SNP_density] Window size: ", window_size_mb, " Mb")
message("[11_SNP_density] Chromosomes included: ", paste(valid_chromosomes, collapse = ", "))

################################################################################
# Read marker map
################################################################################

marker_map_rds <- get_first_existing_file(c(
  file.path(objects_dir, "marker_map_all.rds"),
  file.path(objects_dir, "marker_map_clean.rds"),
  file.path("Results", "Objects", "marker_map_all.rds"),
  file.path("Results", "Objects", "marker_map_clean.rds")
))

if (!is.na(marker_map_rds)) {
  message("[11_SNP_density] Reading marker map RDS: ", marker_map_rds)
  marker_map <- readRDS(marker_map_rds)
} else {
  marker_map_txt <- get_first_existing_file(c(
    file.path(input_dir, "Marker_information.txt"),
    "Marker_information.txt"
  ))
  
  if (is.na(marker_map_txt)) {
    stop("Marker information file was not found. Expected Results/Objects/marker_map_all.rds or Input/Marker_information.txt.")
  }
  
  message("[11_SNP_density] Reading marker map text file: ", marker_map_txt)
  marker_map <- read_table_auto_local(marker_map_txt)
}

marker_map <- as.data.frame(marker_map, check.names = FALSE)

required_cols <- c("Marker", "Chromosome", "Position")
if (!all(required_cols %in% colnames(marker_map))) {
  stop(
    "Marker map must contain columns: ",
    paste(required_cols, collapse = ", ")
  )
}

marker_map <- marker_map %>%
  dplyr::select(Marker, Chromosome, Position) %>%
  dplyr::mutate(
    Marker = as.character(Marker),
    Chromosome = as.character(Chromosome),
    Position = suppressWarnings(as.numeric(Position))
  ) %>%
  dplyr::filter(
    !is.na(Marker),
    Marker != "",
    !is.na(Chromosome),
    Chromosome != "",
    !is.na(Position),
    Position > 0,
    Chromosome %in% valid_chromosomes
  )

if (nrow(marker_map) == 0) {
  stop("No valid markers remained after filtering chromosomes 1H-7H and removing NA positions.")
}

marker_map$Chromosome <- factor(marker_map$Chromosome, levels = valid_chromosomes)

message("[11_SNP_density] Markers retained: ", nrow(marker_map))

################################################################################
# Chromosome lengths and SNP counts
################################################################################

chromosome_summary <- marker_map %>%
  dplyr::group_by(Chromosome) %>%
  dplyr::summarise(
    SNPs = dplyr::n(),
    Min_position = min(Position, na.rm = TRUE),
    Max_position = max(Position, na.rm = TRUE),
    Length_Mb = Max_position / 1e6,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Chromosome = factor(as.character(Chromosome), levels = valid_chromosomes)
  ) %>%
  dplyr::arrange(Chromosome)

################################################################################
# Create windows
################################################################################

message("[11_SNP_density] Creating SNP density windows...")

window_list <- lapply(seq_len(nrow(chromosome_summary)), function(i) {
  chr <- as.character(chromosome_summary$Chromosome[i])
  max_pos <- chromosome_summary$Max_position[i]
  
  breaks <- seq(0, ceiling(max_pos / window_size_bp) * window_size_bp, by = window_size_bp)
  if (length(breaks) < 2) {
    breaks <- c(0, window_size_bp)
  }
  
  data.frame(
    Chromosome = chr,
    Window_start = breaks[-length(breaks)],
    Window_end = breaks[-1],
    stringsAsFactors = FALSE
  )
})

windows <- dplyr::bind_rows(window_list) %>%
  dplyr::mutate(
    Window_mid = (Window_start + Window_end) / 2,
    Window_start_Mb = Window_start / 1e6,
    Window_end_Mb = Window_end / 1e6,
    Window_mid_Mb = Window_mid / 1e6
  )

marker_windows <- marker_map %>%
  dplyr::mutate(
    Window_start = floor(Position / window_size_bp) * window_size_bp
  ) %>%
  dplyr::group_by(Chromosome, Window_start) %>%
  dplyr::summarise(
    SNPs = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Chromosome = as.character(Chromosome)
  )

density_windows <- windows %>%
  dplyr::left_join(
    marker_windows,
    by = c("Chromosome", "Window_start")
  ) %>%
  dplyr::mutate(
    SNPs = ifelse(is.na(SNPs), 0L, SNPs),
    Chromosome = factor(Chromosome, levels = valid_chromosomes)
  ) %>%
  dplyr::arrange(Chromosome, Window_start)

################################################################################
# Save tables and objects
################################################################################

message("[11_SNP_density] Saving tables and objects...")

readr::write_tsv(
  density_windows %>%
    dplyr::mutate(Chromosome = as.character(Chromosome)),
  file.path(tables_dir, "SNP_density_windows.txt")
)

readr::write_tsv(
  chromosome_summary %>%
    dplyr::mutate(Chromosome = as.character(Chromosome)),
  file.path(tables_dir, "SNP_per_chromosome.txt")
)

density_results <- list(
  marker_map = marker_map,
  chromosome_summary = chromosome_summary,
  density_windows = density_windows,
  window_size_bp = window_size_bp,
  valid_chromosomes = valid_chromosomes
)

saveRDS(density_results, file.path(objects_dir, "SNP_density_results.rds"))

################################################################################
# SNP density plot
################################################################################

message("[11_SNP_density] Building SNP density plot...")

max_density <- max(density_windows$SNPs, na.rm = TRUE)
if (!is.finite(max_density) || max_density <= 0) max_density <- 1

chromosome_summary_plot <- chromosome_summary %>%
  dplyr::mutate(
    Chromosome = factor(as.character(Chromosome), levels = valid_chromosomes),
    Label_x = Length_Mb + max(chromosome_summary$Length_Mb, na.rm = TRUE) * 0.01,
    Label = as.character(SNPs)
  )

x_max <- max(chromosome_summary$Length_Mb, na.rm = TRUE)
x_breaks <- scales::pretty_breaks(n = 8)(c(0, x_max))
x_breaks <- x_breaks[x_breaks >= 0 & x_breaks <= x_max * 1.05]

density_palette <- get_config_value(
  c("snp_density_palette", "SNP_DENSITY_PALETTE"),
  c("#F7F7F7", "#66BD63", "#006837")
)

if (length(density_palette) != 3) {
  density_palette <- c("#F7F7F7", "#66BD63", "#006837")
}

p_density <- ggplot2::ggplot() +
  ggplot2::geom_tile(
    data = density_windows,
    ggplot2::aes(
      x = Window_mid_Mb,
      y = Chromosome,
      width = window_size_mb,
      height = 0.65,
      fill = SNPs
    ),
    colour = NA
  ) +
  ggplot2::geom_text(
    data = chromosome_summary_plot,
    ggplot2::aes(
      x = Label_x,
      y = Chromosome,
      label = Label
    ),
    size = 4.4,
    colour = "black",
    hjust = 0
  ) +
  ggplot2::scale_fill_gradientn(
    colours = density_palette,
    limits = c(0, max_density),
    name = paste0("SNPs / ", window_size_mb, " Mb")
  ) +
  ggplot2::scale_x_continuous(
    position = "top",
    breaks = x_breaks,
    labels = paste0(round(x_breaks), " Mb"),
    expand = ggplot2::expansion(mult = c(0.01, 0.12))
  ) +
  ggplot2::scale_y_discrete(
    limits = rev(valid_chromosomes),
    expand = ggplot2::expansion(mult = c(0.03, 0.03))
  ) +
  ggplot2::labs(
    title = "SNP density across barley chromosomes",
    x = NULL,
    y = NULL
  ) +
  ggplot2::theme_bw(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      size = 18,
      face = "bold",
      hjust = 0.5,
      colour = "black"
    ),
    axis.title = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      size = 13,
      colour = "black",
      margin = ggplot2::margin(b = 6)
    ),
    axis.text.y = ggplot2::element_text(
      size = 14,
      colour = "black"
    ),
    axis.ticks.y = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank(),
    axis.line.x.top = ggplot2::element_line(colour = "black", linewidth = 0.6),
    legend.title = ggplot2::element_text(size = 12, colour = "black"),
    legend.text = ggplot2::element_text(size = 11, colour = "black"),
    legend.position = "right",
    plot.margin = ggplot2::margin(t = 15, r = 20, b = 15, l = 15)
  )

save_ggplot_both(
  plot_object = p_density,
  file_base = file.path(figures_dir, "SNP_density_by_chromosome"),
  width = 11,
  height = 6.2,
  dpi = 600
)

################################################################################
# Console output
################################################################################

cat("\n")
cat("=========================================\n")
cat(" SNP density analysis completed\n")
cat("=========================================\n")
cat("Markers retained       :", nrow(marker_map), "\n")
cat("Window size            :", window_size_mb, "Mb\n")
cat("Chromosomes included   :", paste(valid_chromosomes, collapse = ", "), "\n\n")

print(chromosome_summary)

message("[11_SNP_density] Done.")
message("[11_SNP_density] Tables saved to: ", tables_dir)
message("[11_SNP_density] Figures saved to: ", figures_dir)
message("[11_SNP_density] RDS saved to: ", file.path(objects_dir, "SNP_density_results.rds"))

################################################################################
# End of 11_SNP_density.R
################################################################################
