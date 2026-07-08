###############################################################
##
## Population Structure Pipeline
##
## File:
## functions.R
##
## Purpose:
## Common utility functions
##
## Author:
## Yuliya Genievskaya
##
###############################################################

###############################################################
## Load project configuration
###############################################################

source("config.R")

###############################################################
## Pipeline header
###############################################################

pipeline_header <- function(script, analysis){
  
  cat("\n")
  cat("============================================================\n")
  cat(project_name, "\n")
  cat("============================================================\n")
  cat("Script   :", script, "\n")
  cat("Analysis :", analysis, "\n")
  cat("============================================================\n\n")
  
}

###############################################################
## Pipeline footer
###############################################################

pipeline_footer <- function(){
  
  cat("\n")
  cat("============================================================\n")
  cat("Analysis completed successfully\n")
  cat("============================================================\n\n")
  
}

###############################################################
## Check object
###############################################################

check_object <- function(object, name){
  
  if(is.null(object)){
    
    stop(
      paste0(
        "\nERROR:\nObject '",
        name,
        "' was not found.\n"
      ),
      call. = FALSE
    )
    
  }
  
}

###############################################################
## Save table
###############################################################

save_table <- function(x, filename){
  
  write.table(
    
    x,
    
    file = file.path(tables_dir, filename),
    
    sep = "\t",
    
    quote = FALSE,
    
    row.names = FALSE
    
  )
  
}

###############################################################
## Save R object
###############################################################

save_object <- function(x, filename){
  
  saveRDS(
    
    x,
    
    file = file.path(objects_dir, filename)
    
  )
  
}

###############################################################
## Save publication-quality figure
###############################################################

save_plot <- function(plot, filename){
  
  if(save_tiff){
    
    ggplot2::ggsave(
      
      filename = file.path(
        figures_dir,
        paste0(filename, ".tiff")
      ),
      
      plot = plot,
      
      width = figure_width,
      
      height = figure_height,
      
      dpi = figure_dpi,
      
      compression = figure_compression
      
    )
    
  }
  
  if(save_pdf){
    
    ggplot2::ggsave(
      
      filename = file.path(
        figures_dir,
        paste0(filename, ".pdf")
      ),
      
      plot = plot,
      
      width = figure_width,
      
      height = figure_height
      
    )
    
  }
  
  if(save_png){
    
    ggplot2::ggsave(
      
      filename = file.path(
        figures_dir,
        paste0(filename, ".png")
      ),
      
      plot = plot,
      
      width = figure_width,
      
      height = figure_height,
      
      dpi = figure_dpi
      
    )
    
  }
  
}

###############################################################
## Print summary line
###############################################################

summary_line <- function(name, value){
  
  cat(
    
    sprintf(
      
      "%-25s %s\n",
      
      paste0(name, ":"),
      
      value
      
    )
    
  )
  
}

###############################################################
## Create output folders
###############################################################

create_output_folders <- function(){
  
  dir.create(results_dir,
             recursive = TRUE,
             showWarnings = FALSE)
  
  dir.create(tables_dir,
             recursive = TRUE,
             showWarnings = FALSE)
  
  dir.create(figures_dir,
             recursive = TRUE,
             showWarnings = FALSE)
  
  dir.create(objects_dir,
             recursive = TRUE,
             showWarnings = FALSE)
  
  dir.create(qc_dir,
             recursive = TRUE,
             showWarnings = FALSE)
  
  dir.create(logs_dir,
             recursive = TRUE,
             showWarnings = FALSE)
  
}

###############################################################
## Save session information
###############################################################

save_session_info <- function(filename){
  
  writeLines(
    
    capture.output(sessionInfo()),
    
    file.path(logs_dir, filename)
    
  )
  
}

