###############################################################
##
## Population Structure Pipeline
##
## File:
## config.R
##
## Purpose:
## Global project settings
##
## Author:
## Yuliya Genievskaya
##
###############################################################

###############################################################
## Project information
###############################################################

project_name <- "Population Structure Pipeline"

project_version <- "1.0"

author <- "Yuliya Genievskaya"

###############################################################
## Input folders
###############################################################

input_dir <- "Input"

###############################################################
## Output folders
###############################################################

results_dir <- "Results"

tables_dir <- file.path(results_dir, "Tables")

figures_dir <- file.path(results_dir, "Figures")

objects_dir <- file.path(results_dir, "Objects")

qc_dir <- file.path(results_dir, "QC")

logs_dir <- "Logs"

###############################################################
## Figure settings
###############################################################

figure_width <- 8

figure_height <- 6

figure_dpi <- 600

figure_compression <- "lzw"

###############################################################
## Point settings
###############################################################

point_size <- 3.5

point_alpha <- 0.90

point_stroke <- 0.6

###############################################################
## Publication theme
###############################################################

axis_title_size <- 16

axis_text_size <- 14

legend_title_size <- 15

legend_text_size <- 13

plot_title_size <- 18

###############################################################
## Population colours
###############################################################

population_colors <- c(
  
  AkAES  = "#8B0000",
  
  KaAES  = "#FFA500",
  
  KbAES  = "#4682B4",
  
  KRIAPG = "#228B22",
  
  KRIRG  = "#696969",
  
  KvAES  = "#BA55D3"
  
)

###############################################################
## Population shapes
###############################################################

population_shapes <- c(
  
  AkAES  = 16,
  
  KaAES  = 17,
  
  KbAES  = 15,
  
  KRIAPG = 18,
  
  KRIRG  = 3,
  
  KvAES  = 4
  
)

###############################################################
## Publication ggplot theme
###############################################################

theme_publication <-
  
  ggplot2::theme_bw() +
  
  ggplot2::theme(
    
    panel.grid = ggplot2::element_blank(),
    
    plot.title = ggplot2::element_text(
      
      size = plot_title_size,
      
      face = "bold",
      
      hjust = 0.5
      
    ),
    
    axis.title = ggplot2::element_text(
      
      size = axis_title_size
      
    ),
    
    axis.text = ggplot2::element_text(
      
      size = axis_text_size,
      
      colour = "black"
      
    ),
    
    legend.title = ggplot2::element_text(
      
      size = legend_title_size
      
    ),
    
    legend.text = ggplot2::element_text(
      
      size = legend_text_size
      
    ),
    
    panel.border = ggplot2::element_rect(
      
      colour = "black",
      
      fill = NA,
      
      linewidth = 0.8
      
    )
    
  )

###############################################################
## Image formats
###############################################################

save_pdf <- TRUE

save_tiff <- TRUE

save_png <- FALSE

###############################################################
## Random seed
###############################################################

random_seed <- 123
