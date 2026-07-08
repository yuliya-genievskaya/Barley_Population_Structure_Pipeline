################################################################################
# 09_LD.R
#
# Population Structure Pipeline
# LD decay analysis based on PLINK LD output
#
# Input:
#   - config.R
#   - functions.R
#   - Input/LD.ld
#   - Results/Objects/marker_map_clean.rds or Input/Marker_information.txt
#
# Output:
#   Tables:
#     Results/Tables/LD_prepared.txt
#     Results/Tables/LD_GenomeWide_bins.txt
#     Results/Tables/LD_1H_bins.txt ... LD_7H_bins.txt
#     Results/Tables/LD_decay_summary.txt
#
#   Figures:
#     Results/Figures/LD_GenomeWide.tiff/pdf
#     Results/Figures/LD_1H.tiff/pdf ... LD_7H.tiff/pdf
#
#   Objects:
#     Results/Objects/LD_prepared.rds
#     Results/Objects/LD_bins.rds
#     Results/Objects/LD_decay_results.rds
#
# Notes:
#   - Plot appearance follows the previous LD script:
#       grey raw points, blue mean line, green median line, red r2 = 0.2 line,
#       theme_bw, no grid, no legend.
#   - Only barley chromosomes 1H-7H are retained.
################################################################################

rm(list = ls())
gc()

message("[09_LD] Starting LD decay analysis...")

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

required_packages <- c("data.table", "dplyr", "ggplot2", "readr", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install missing package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)
library(dplyr)
library(ggplot2)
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
# Project directories and input files
################################################################################

results_dir <- get_config_value(c("results_dir", "RESULTS_DIR", "dir_results"), "Results")
tables_dir  <- get_config_value(c("tables_dir", "TABLES_DIR", "dir_tables"), file.path(results_dir, "Tables"))
figures_dir <- get_config_value(c("figures_dir", "FIGURES_DIR", "dir_figures"), file.path(results_dir, "Figures"))
objects_dir <- get_config_value(
  c("objects_dir", "OBJECTS_DIR", "dir_objects", "rds_dir", "RDS_DIR", "dir_rds"),
  file.path(results_dir, "Objects")
)
input_dir <- get_config_value(c("input_dir", "INPUT_DIR", "dir_input"), "Input")
ld_dir <- get_config_value(c("ld_dir", "LD_DIR", "dir_ld"), file.path(input_dir, "LD"))

safe_dir_create_local(results_dir)
safe_dir_create_local(tables_dir)
safe_dir_create_local(figures_dir)
safe_dir_create_local(objects_dir)

ld_file_from_config <- get_config_value(
  c("ld_file", "LD_FILE", "plink_ld_file", "PLINK_LD_FILE"),
  NULL
)

ld_file <- get_first_existing_file(c(
  ld_file_from_config,
  file.path(input_dir, "LD.ld"),
  file.path(ld_dir, "LD.ld"),
  file.path(ld_dir, "barley_LD.ld"),
  file.path(input_dir, "barley_LD.ld"),
  "LD.ld",
  "barley_LD.ld"
))

if (is.na(ld_file)) {
  stop(
    "Could not find PLINK LD file. Expected one of: Input/LD.ld, Input/LD/LD.ld, ",
    "Input/LD/barley_LD.ld, or path from config.R."
  )
}

marker_map_rds <- get_first_existing_file(c(
  get_config_value(c("marker_map_clean_rds", "MARKER_MAP_CLEAN_RDS"), NULL),
  file.path(objects_dir, "marker_map_clean.rds"),
  file.path("Results", "Objects", "marker_map_clean.rds")
))

marker_file <- get_first_existing_file(c(
  get_config_value(c("marker_info_file", "MARKER_INFO_FILE", "marker_file", "MARKER_FILE"), NULL),
  file.path(input_dir, "Marker_information.txt"),
  file.path("Input", "Marker_information.txt"),
  "Marker_information.txt"
))

################################################################################
# Read and prepare LD data
################################################################################

message("[09_LD] Reading LD table: ", ld_file)

ld <- data.table::fread(
  ld_file,
  data.table = FALSE,
  showProgress = TRUE
)

message("[09_LD] LD pairs in raw file: ", nrow(ld))

required_ld_cols <- c("SNP_A", "SNP_B", "R2")
if (!all(required_ld_cols %in% colnames(ld))) {
  stop(
    "LD file must contain columns: ",
    paste(required_ld_cols, collapse = ", "),
    "\nFound columns: ", paste(colnames(ld), collapse = ", ")
  )
}

ld <- ld[, required_ld_cols]

################################################################################
# Read marker information
################################################################################

if (!is.na(marker_map_rds)) {
  message("[09_LD] Reading marker map from RDS: ", marker_map_rds)
  map <- readRDS(marker_map_rds)
} else if (!is.na(marker_file)) {
  message("[09_LD] Reading marker map from text file: ", marker_file)
  map <- read_table_auto_local(marker_file)
} else {
  stop("Could not find marker map. Expected Results/Objects/marker_map_clean.rds or Input/Marker_information.txt.")
}

required_map_cols <- c("Marker", "Chromosome", "Position")
if (!all(required_map_cols %in% colnames(map))) {
  stop(
    "Marker map must contain columns: ",
    paste(required_map_cols, collapse = ", "),
    "\nFound columns: ", paste(colnames(map), collapse = ", ")
  )
}

map <- map[, required_map_cols]
map$Marker <- as.character(map$Marker)
map$Chromosome <- as.character(map$Chromosome)
map$Position <- suppressWarnings(as.numeric(map$Position))

chromosomes <- c("1H", "2H", "3H", "4H", "5H", "6H", "7H")

map <- map %>%
  dplyr::filter(
    Chromosome %in% chromosomes,
    !is.na(Position),
    Position > 0
  )

message("[09_LD] Markers on chromosomes 1H-7H: ", nrow(map))

mapA <- map
colnames(mapA) <- c("SNP_A", "CHR_A", "BP_A")

mapB <- map
colnames(mapB) <- c("SNP_B", "CHR_B", "BP_B")

################################################################################
# Join coordinates and filter LD pairs
################################################################################

message("[09_LD] Joining SNP coordinates...")

ld <- ld %>%
  dplyr::left_join(mapA, by = "SNP_A") %>%
  dplyr::left_join(mapB, by = "SNP_B") %>%
  dplyr::filter(
    !is.na(CHR_A),
    !is.na(CHR_B),
    CHR_A == CHR_B
  ) %>%
  dplyr::mutate(
    Distance_bp = abs(BP_B - BP_A),
    Distance_Mb = Distance_bp / 1e6
  ) %>%
  dplyr::filter(
    Distance_bp > 0,
    !is.na(R2),
    R2 >= 0,
    R2 <= 1
  )

bin_size <- as.numeric(get_config_value(c("ld_bin_size", "LD_BIN_SIZE"), 100000))
if (is.na(bin_size) || bin_size <= 0) bin_size <- 100000

ld <- ld %>%
  dplyr::mutate(
    Bin = floor(Distance_bp / bin_size) * bin_size,
    Bin_Mb = Bin / 1e6,
    CHR_A = factor(CHR_A, levels = chromosomes)
  )

message("[09_LD] Remaining LD pairs: ", nrow(ld))
message("[09_LD] Chromosomes retained: ", paste(unique(as.character(ld$CHR_A)), collapse = ", "))
message("[09_LD] Maximum distance: ", round(max(ld$Distance_Mb, na.rm = TRUE), 2), " Mb")

if (nrow(ld) == 0) {
  stop("No LD pairs remained after filtering. Check marker names and chromosome labels.")
}

################################################################################
# Save prepared LD dataset
################################################################################

saveRDS(ld, file.path(objects_dir, "LD_prepared.rds"))
readr::write_tsv(ld, file.path(tables_dir, "LD_prepared.txt"))

################################################################################
# LD decay plot function -- exact visual style from previous script
################################################################################

plot_ld <- function(dat, title, file_base, width = 8, height = 6, dpi = 600) {
  
  ##########################################################
  ## Summary by bins
  ##########################################################
  
  bins <-
    
    dat %>%
    dplyr::group_by(Bin_Mb) %>%
    dplyr::summarise(
      
      Mean_R2 = mean(R2, na.rm = TRUE),
      
      Median_R2 = median(R2, na.rm = TRUE),
      
      N = dplyr::n(),
      
      .groups = "drop"
      
    ) %>%
    dplyr::arrange(Bin_Mb)
  
  ##########################################################
  ## Plot
  ##########################################################
  
  p <-
    
    ggplot() +
    
    geom_point(
      
      data = dat,
      
      aes(Distance_Mb, R2),
      
      colour = "grey70",
      
      alpha = 0.10,
      
      size = 0.25
      
    ) +
    
    geom_line(
      
      data = bins,
      
      aes(Bin_Mb, Mean_R2),
      
      colour = "#1f78b4",
      
      linewidth = 1.0
      
    ) +
    
    geom_line(
      
      data = bins,
      
      aes(Bin_Mb, Median_R2),
      
      colour = "#33a02c",
      
      linewidth = 1.2
      
    ) +
    
    geom_hline(
      
      yintercept = 0.2,
      
      colour = "red",
      
      linetype = 2,
      
      linewidth = 0.8
      
    ) +
    
    labs(
      
      title = title,
      
      x = "Physical distance (Mb)",
      
      y = expression(LD~(r^2))
      
    ) +
    
    coord_cartesian(
      
      ylim = c(0,1)
      
    ) +
    
    theme_bw(base_size = 15) +
    
    theme(
      
      plot.title = element_text(
        
        face = "bold",
        
        size = 18,
        
        hjust = 0.5
        
      ),
      
      axis.title = element_text(
        
        face = "bold",
        
        size = 16
        
      ),
      
      axis.text = element_text(
        
        colour = "black",
        
        size = 13
        
      ),
      
      panel.grid = element_blank(),
      
      legend.position = "none"
      
    )
  
  ##########################################################
  ## Save TIFF/PDF
  ##########################################################
  
  save_ggplot_both(
    plot_object = p,
    file_base = file_base,
    width = width,
    height = height,
    dpi = dpi
  )
  
  ##########################################################
  ## Return summary
  ##########################################################
  
  list(
    plot = p,
    bins = bins
  )
}

################################################################################
# Draw genome-wide and chromosome-specific LD plots
################################################################################

message("[09_LD] Drawing genome-wide LD plot...")

genome_plot <- plot_ld(
  dat = ld,
  title = "Genome-wide LD decay",
  file_base = file.path(figures_dir, "LD_GenomeWide")
)

bins_genome <- genome_plot$bins
summary_list <- list(Genome = bins_genome)
plot_list <- list(Genome = genome_plot$plot)

message("[09_LD] Drawing chromosome-specific LD plots...")

for (chr in chromosomes) {
  message("[09_LD] ", chr)
  
  tmp <- ld %>%
    dplyr::filter(CHR_A == chr)
  
  if (nrow(tmp) == 0) {
    warning("No LD pairs for chromosome ", chr, ". Skipping plot.")
    next
  }
  
  chr_plot <- plot_ld(
    dat = tmp,
    title = paste(chr, "LD decay"),
    file_base = file.path(figures_dir, paste0("LD_", chr))
  )
  
  summary_list[[chr]] <- chr_plot$bins
  plot_list[[chr]] <- chr_plot$plot
}

################################################################################
# Save binned summaries
################################################################################

readr::write_tsv(bins_genome, file.path(tables_dir, "LD_GenomeWide_bins.txt"))

for (chr in chromosomes) {
  if (!is.null(summary_list[[chr]])) {
    readr::write_tsv(
      summary_list[[chr]],
      file.path(tables_dir, paste0("LD_", chr, "_bins.txt"))
    )
  }
}

saveRDS(summary_list, file.path(objects_dir, "LD_bins.rds"))

################################################################################
# Estimate LD decay at r2 = 0.20
################################################################################

estimate_decay <- function(bins, chromosome, threshold = 0.20) {
  
  bins <- bins[order(bins$Bin_Mb), ]
  
  i_med <- which(bins$Median_R2 < threshold)[1]
  
  if (is.na(i_med) || i_med == 1) {
    med_decay <- NA_real_
  } else {
    x1 <- bins$Bin_Mb[i_med - 1]
    x2 <- bins$Bin_Mb[i_med]
    y1 <- bins$Median_R2[i_med - 1]
    y2 <- bins$Median_R2[i_med]
    
    med_decay <- x1 + (threshold - y1) * (x2 - x1) / (y2 - y1)
  }
  
  i_mean <- which(bins$Mean_R2 < threshold)[1]
  
  if (is.na(i_mean) || i_mean == 1) {
    mean_decay <- NA_real_
  } else {
    x1 <- bins$Bin_Mb[i_mean - 1]
    x2 <- bins$Bin_Mb[i_mean]
    y1 <- bins$Mean_R2[i_mean - 1]
    y2 <- bins$Mean_R2[i_mean]
    
    mean_decay <- x1 + (threshold - y1) * (x2 - x1) / (y2 - y1)
  }
  
  data.frame(
    Chromosome = chromosome,
    Median_decay_Mb = round(med_decay, 3),
    Mean_decay_Mb = round(mean_decay, 3),
    Threshold = threshold,
    stringsAsFactors = FALSE
  )
}

ld_threshold <- as.numeric(get_config_value(c("ld_decay_threshold", "LD_DECAY_THRESHOLD"), 0.20))
if (is.na(ld_threshold) || ld_threshold <= 0 || ld_threshold >= 1) ld_threshold <- 0.20

decay_results <- estimate_decay(bins_genome, "Genome", threshold = ld_threshold)

for (chr in chromosomes) {
  if (!is.null(summary_list[[chr]])) {
    decay_results <- rbind(
      decay_results,
      estimate_decay(summary_list[[chr]], chr, threshold = ld_threshold)
    )
  }
}

readr::write_tsv(decay_results, file.path(tables_dir, "LD_decay_summary.txt"))
saveRDS(
  list(
    prepared_ld = ld,
    bins = summary_list,
    decay_results = decay_results,
    threshold = ld_threshold,
    bin_size = bin_size,
    ld_file = ld_file,
    marker_map_rds = marker_map_rds,
    marker_file = marker_file
  ),
  file.path(objects_dir, "LD_decay_results.rds")
)

################################################################################
# Console output
################################################################################

cat("\n")
cat("========================================\n")
cat(" LD decay analysis completed\n")
cat("========================================\n")
cat("LD file          :", ld_file, "\n")
cat("LD pairs retained:", nrow(ld), "\n")
cat("Bin size         :", bin_size, "bp\n")
cat("Threshold        :", ld_threshold, "\n\n")

print(decay_results)

message("[09_LD] Done.")
message("[09_LD] Tables saved to: ", tables_dir)
message("[09_LD] Figures saved to: ", figures_dir)
message("[09_LD] RDS saved to: ", file.path(objects_dir, "LD_decay_results.rds"))

################################################################################
# End of 09_LD.R
################################################################################
