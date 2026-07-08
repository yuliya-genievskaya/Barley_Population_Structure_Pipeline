###############################################################
## Population structure analysis in barley
##
## Script: 00_Prepare_data.R
##
## Purpose: Read, validate and prepare input datasets
##
## Author: Yuliya Genievskaya
##
###############################################################

rm(list = ls())

###############################################################
## 1. Load packages
###############################################################

required.packages <- c("data.table", "adegenet")

for(pkg in required.packages){
  if(!requireNamespace(pkg, quietly = TRUE)){
    stop(
      paste0(
        "\nERROR:\nPackage '", pkg, "' is required but not installed.\n",
        "Please install it before running this script.\n"
      )
    )
  }
}

library(data.table)
library(adegenet)

###############################################################
## 2. Helper functions
###############################################################

message_line <- function(){
  cat("------------------------------------------------------------\n")
}

normalize_marker_id <- function(x){
  ## In some files, R converts hyphens to dots in marker IDs.
  ## This restores canonical marker names used in Marker_information.txt.
  gsub("\\.", "-", x)
}

write_session_info <- function(path){
  writeLines(capture.output(sessionInfo()), con = path)
}

###############################################################
## 3. Create project folders
###############################################################

input.dir   <- "Input"
results.dir <- "Results"
logs.dir    <- "Logs"

folders <- c(
  input.dir,
  results.dir,
  file.path(results.dir, "Objects"),
  file.path(results.dir, "Tables"),
  file.path(results.dir, "Figures"),
  file.path(results.dir, "QC"),
  logs.dir
)

for(f in folders){
  dir.create(f, recursive = TRUE, showWarnings = FALSE)
}

###############################################################
## 4. Define input files
###############################################################

snp.file <- file.path(input.dir, "Input/SNP_numeric_sorted_QB.txt")
map.file <- file.path(input.dir, "Input/Marker_information.txt")

## Fallback: allow files in project root during testing.
if(!file.exists(snp.file) && file.exists("SNP_numeric_sorted_QB.txt")){
  snp.file <- "SNP_numeric_sorted_QB.txt"
}

if(!file.exists(map.file) && file.exists("Marker_information.txt")){
  map.file <- "Marker_information.txt"
}

if(!file.exists(snp.file)){
  stop(
    "\nERROR:\nSNP_numeric_sorted_QB.txt was not found.\n",
    "Please place it in the Input/ folder.\n"
  )
}

if(!file.exists(map.file)){
  stop(
    "\nERROR:\nMarker_information.txt was not found.\n",
    "Please place it in the Input/ folder.\n"
  )
}

###############################################################
## 5. Read input files
###############################################################

cat("Reading genotype matrix...\n")

dat <- fread(
  snp.file,
  header = TRUE,
  sep = "\t",
  data.table = FALSE,
  check.names = FALSE,
  na.strings = c("NA", "NaN", "", ".")
)

cat("Reading marker map...\n")

marker.map.raw <- fread(
  map.file,
  header = TRUE,
  sep = "\t",
  data.table = FALSE,
  check.names = FALSE,
  na.strings = c("NA", "NaN", "", ".")
)

###############################################################
## 6. Validate genotype matrix structure
###############################################################

if(ncol(dat) <= 2){
  stop("\nERROR:\nNo SNP marker columns were found in the genotype matrix.\n")
}

if(colnames(dat)[1] != "Population"){
  stop("\nERROR:\nThe first column must be named 'Population'.\n")
}

if(colnames(dat)[2] != "SampleID"){
  stop("\nERROR:\nThe second column must be named 'SampleID'.\n")
}

## Trim spaces in metadata.
dat$Population <- trimws(as.character(dat$Population))
dat$SampleID   <- trimws(as.character(dat$SampleID))

Population <- dat$Population
SampleID   <- dat$SampleID

if(any(is.na(Population)) || any(Population == "")){
  stop("\nERROR:\nMissing or empty values detected in the Population column.\n")
}

if(any(is.na(SampleID)) || any(SampleID == "")){
  stop("\nERROR:\nMissing or empty values detected in the SampleID column.\n")
}

## Check duplicated samples after trimming.
dup.samples <- SampleID[duplicated(SampleID)]

if(length(dup.samples) > 0){
  write.table(
    dat[SampleID %in% dup.samples, c("Population", "SampleID")],
    file = file.path(logs.dir, "Duplicated_SampleID.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  stop(
    "\nERROR:\nDuplicated SampleID detected.\n",
    "Details were saved to Logs/Duplicated_SampleID.txt\n"
  )
}

marker.names.original <- colnames(dat)[-(1:2)]

if(any(marker.names.original == "")){
  stop("\nERROR:\nEmpty SNP marker names detected in the genotype matrix.\n")
}

if(any(duplicated(marker.names.original))){
  duplicated.markers <- marker.names.original[duplicated(marker.names.original)]
  write.table(
    data.frame(Marker = duplicated.markers),
    file = file.path(logs.dir, "Duplicated_SNP_names.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  stop(
    "\nERROR:\nDuplicated SNP marker names detected in the genotype matrix.\n",
    "Details were saved to Logs/Duplicated_SNP_names.txt\n"
  )
}

###############################################################
## 7. Validate marker map
###############################################################

required.map.cols <- c("Marker", "Chromosome", "Position")

if(!all(required.map.cols %in% colnames(marker.map.raw))){
  stop(
    "\nERROR:\nMarker_information.txt must contain these columns:\n",
    "Marker, Chromosome, Position\n"
  )
}

marker.map.raw <- marker.map.raw[, required.map.cols]
marker.map.raw$Marker     <- trimws(as.character(marker.map.raw$Marker))
marker.map.raw$Chromosome <- trimws(as.character(marker.map.raw$Chromosome))
marker.map.raw$Position   <- suppressWarnings(as.numeric(marker.map.raw$Position))

if(any(is.na(marker.map.raw$Marker)) || any(marker.map.raw$Marker == "")){
  stop("\nERROR:\nMissing or empty marker IDs detected in Marker_information.txt.\n")
}

if(any(duplicated(marker.map.raw$Marker))){
  duplicated.map.markers <- marker.map.raw$Marker[duplicated(marker.map.raw$Marker)]
  write.table(
    data.frame(Marker = duplicated.map.markers),
    file = file.path(logs.dir, "Duplicated_markers_in_map.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  stop(
    "\nERROR:\nDuplicated markers detected in Marker_information.txt.\n",
    "Details were saved to Logs/Duplicated_markers_in_map.txt\n"
  )
}

if(any(is.na(marker.map.raw$Position))){
  warning(
    "Some marker positions are missing or non-numeric in Marker_information.txt.\n",
    "These markers will be retained in marker_map_all but excluded from marker_map_clean."
  )
}

###############################################################
## 8. Harmonize marker names
###############################################################

map.markers <- marker.map.raw$Marker

exact.matches <- sum(marker.names.original %in% map.markers)
marker.names.normalized <- normalize_marker_id(marker.names.original)
normalized.matches <- sum(marker.names.normalized %in% map.markers)

if(exact.matches == length(marker.names.original)){
  marker.names.final <- marker.names.original
  marker.name.mode <- "original marker names already match the marker map"
} else if(normalized.matches == length(marker.names.original)){
  marker.names.final <- marker.names.normalized
  marker.name.mode <- "marker names converted from dots to hyphens to match the marker map"
  colnames(dat)[-(1:2)] <- marker.names.final
} else {
  write.table(
    data.frame(
      Original_marker = marker.names.original,
      Normalized_marker = marker.names.normalized,
      Original_in_map = marker.names.original %in% map.markers,
      Normalized_in_map = marker.names.normalized %in% map.markers
    ),
    file = file.path(logs.dir, "Marker_name_matching_diagnostics.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  stop(
    "\nERROR:\nSNP marker names in the genotype matrix do not fully match Marker_information.txt.\n",
    "Exact matches: ", exact.matches, " / ", length(marker.names.original), "\n",
    "Matches after replacing dots with hyphens: ", normalized.matches, " / ", length(marker.names.original), "\n",
    "Diagnostics were saved to Logs/Marker_name_matching_diagnostics.txt\n"
  )
}

###############################################################
## 9. Create genotype matrix and validate genotype coding
###############################################################

geno.matrix <- as.matrix(dat[, -(1:2)])
storage.mode(geno.matrix) <- "numeric"
rownames(geno.matrix) <- SampleID

values <- unique(as.vector(geno.matrix))
values <- values[!is.na(values)]
wrong.values <- values[!(values %in% c(0, 1, 2))]

if(length(wrong.values) > 0){
  write.table(
    data.frame(Unexpected_value = wrong.values),
    file = file.path(logs.dir, "Unexpected_genotype_values.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  stop(
    "\nERROR:\nUnexpected genotype values detected.\n",
    "Allowed values are only 0, 1, 2 and NA.\n",
    "Unexpected values were saved to Logs/Unexpected_genotype_values.txt\n"
  )
}

###############################################################
## 10. Align marker map to genotype matrix
###############################################################

marker.map.all <- marker.map.raw[
  match(colnames(geno.matrix), marker.map.raw$Marker),
]

if(any(is.na(marker.map.all$Marker))){
  stop("\nERROR:\nSome genotype markers could not be aligned to Marker_information.txt.\n")
}

marker.order.ok <- identical(marker.map.all$Marker, colnames(geno.matrix))

if(!marker.order.ok){
  stop("\nERROR:\nMarker order in aligned marker map does not match genotype matrix.\n")
}

valid.chromosomes <- paste0(1:7, "H")

marker.map.clean <- marker.map.all[
  marker.map.all$Chromosome %in% valid.chromosomes &
    !is.na(marker.map.all$Position) &
    marker.map.all$Position > 0,
]

marker.map.clean <- marker.map.clean[
  order(
    factor(marker.map.clean$Chromosome, levels = valid.chromosomes),
    marker.map.clean$Position,
    marker.map.clean$Marker
  ),
]

###############################################################
## 11. Quality control summaries
###############################################################

n.ind <- nrow(geno.matrix)
n.snp <- ncol(geno.matrix)
populations <- unique(Population)
n.pop <- length(populations)

overall.missing <- round(
  100 * sum(is.na(geno.matrix)) / (n.ind * n.snp),
  4
)

missing.per.sample <- data.frame(
  Population = Population,
  SampleID = SampleID,
  Missing_count = rowSums(is.na(geno.matrix)),
  Missing_percent = round(100 * rowMeans(is.na(geno.matrix)), 4),
  stringsAsFactors = FALSE
)

missing.per.marker <- data.frame(
  Marker = colnames(geno.matrix),
  Missing_count = colSums(is.na(geno.matrix)),
  Missing_percent = round(100 * colMeans(is.na(geno.matrix)), 4),
  stringsAsFactors = FALSE
)

monomorphic <- apply(
  geno.matrix,
  2,
  function(x){
    ux <- unique(x[!is.na(x)])
    length(ux) <= 1
  }
)

marker.qc <- data.frame(
  Marker = colnames(geno.matrix),
  Missing_count = colSums(is.na(geno.matrix)),
  Missing_percent = round(100 * colMeans(is.na(geno.matrix)), 4),
  Monomorphic = monomorphic,
  stringsAsFactors = FALSE
)

population.sizes <- as.data.frame(table(Population), stringsAsFactors = FALSE)
colnames(population.sizes) <- c("Population", "N")

sample.info <- data.frame(
  Population = Population,
  SampleID = SampleID,
  stringsAsFactors = FALSE
)

chromosome.summary <- as.data.frame(table(marker.map.all$Chromosome), stringsAsFactors = FALSE)
colnames(chromosome.summary) <- c("Chromosome", "Markers")
chromosome.summary <- chromosome.summary[order(chromosome.summary$Chromosome), ]

chromosome.clean.summary <- as.data.frame(table(marker.map.clean$Chromosome), stringsAsFactors = FALSE)
colnames(chromosome.clean.summary) <- c("Chromosome", "Markers")
chromosome.clean.summary$Chromosome <- factor(chromosome.clean.summary$Chromosome, levels = valid.chromosomes)
chromosome.clean.summary <- chromosome.clean.summary[order(chromosome.clean.summary$Chromosome), ]
chromosome.clean.summary$Chromosome <- as.character(chromosome.clean.summary$Chromosome)

###############################################################
## 12. Create genlight object
###############################################################

cat("Creating genlight object...\n")

genlight.obj <- new(
  "genlight",
  geno.matrix,
  ploidy = 2,
  ind.names = SampleID,
  pop = as.factor(Population)
)

###############################################################
## 13. QC report
###############################################################

qc.report <- data.frame(
  Statistic = c(
    "Individuals",
    "Populations",
    "SNP_markers_total",
    "Markers_in_map_total",
    "Markers_on_1H_to_7H",
    "Overall_missing_percent",
    "Duplicated_samples",
    "Duplicated_SNP_names",
    "Monomorphic_markers",
    "Marker_order_aligned",
    "Marker_name_harmonization"
  ),
  Value = c(
    n.ind,
    n.pop,
    n.snp,
    nrow(marker.map.all),
    nrow(marker.map.clean),
    overall.missing,
    0,
    0,
    sum(monomorphic),
    marker.order.ok,
    marker.name.mode
  ),
  stringsAsFactors = FALSE
)

###############################################################
## 14. Save tables
###############################################################

write.table(sample.info, file.path(results.dir, "Tables", "Sample_information.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(population.sizes, file.path(results.dir, "Tables", "Population_sizes.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(marker.map.all, file.path(results.dir, "Tables", "Marker_information_all.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(marker.map.clean, file.path(results.dir, "Tables", "Marker_information_clean.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

write.table(missing.per.sample, file.path(results.dir, "QC", "Missing_per_sample.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(missing.per.marker, file.path(results.dir, "QC", "Missing_per_marker.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(marker.qc, file.path(results.dir, "QC", "Marker_QC.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(chromosome.summary, file.path(results.dir, "QC", "Chromosome_summary_all.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(chromosome.clean.summary, file.path(results.dir, "QC", "Chromosome_summary_clean.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(qc.report, file.path(results.dir, "QC", "QC_report.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

###############################################################
## 15. Save R objects
###############################################################

saveRDS(dat, file.path(results.dir, "Objects", "data.rds"))
saveRDS(geno.matrix, file.path(results.dir, "Objects", "geno_matrix.rds"))
saveRDS(sample.info, file.path(results.dir, "Objects", "sample_info.rds"))
saveRDS(Population, file.path(results.dir, "Objects", "population.rds"))
saveRDS(colnames(geno.matrix), file.path(results.dir, "Objects", "marker_names.rds"))
saveRDS(marker.map.all, file.path(results.dir, "Objects", "marker_map_all.rds"))
saveRDS(marker.map.clean, file.path(results.dir, "Objects", "marker_map_clean.rds"))
saveRDS(genlight.obj, file.path(results.dir, "Objects", "genlight.rds"))
saveRDS(population.sizes, file.path(results.dir, "Objects", "population_sizes.rds"))
saveRDS(levels(as.factor(Population)), file.path(results.dir, "Objects", "population_levels.rds"))

write_session_info(file.path(logs.dir, "sessionInfo_00_Prepare_data.txt"))

###############################################################
## 16. Console report
###############################################################

cat("\n")
cat("============================================================\n")
cat("Population structure pipeline: data preparation\n")
cat("============================================================\n\n")

cat("Input genotype file .......... ", snp.file, "\n", sep = "")
cat("Input marker map ............. ", map.file, "\n\n", sep = "")
cat("Individuals .................. ", n.ind, "\n", sep = "")
cat("SNP markers total ............ ", n.snp, "\n", sep = "")
cat("Populations .................. ", n.pop, "\n", sep = "")
cat("Markers on 1H-7H ............. ", nrow(marker.map.clean), "\n", sep = "")
cat("Overall missing (%) .......... ", overall.missing, "\n", sep = "")
cat("Monomorphic markers .......... ", sum(monomorphic), "\n", sep = "")
cat("Marker order aligned ......... ", marker.order.ok, "\n", sep = "")
cat("Marker name harmonization .... ", marker.name.mode, "\n\n", sep = "")

cat("Population sizes:\n")
print(population.sizes, row.names = FALSE)

cat("\nChromosome summary, clean map:\n")
print(chromosome.clean.summary, row.names = FALSE)

cat("\nSaved objects:\n")
cat("Results/Objects/data.rds\n")
cat("Results/Objects/geno_matrix.rds\n")
cat("Results/Objects/genlight.rds\n")
cat("Results/Objects/config.rds\n")
cat("Results/Objects/marker_map_all.rds\n")
cat("Results/Objects/marker_map_clean.rds\n")
cat("Results/Objects/sample_info.rds\n")
cat("Results/Objects/population.rds\n")
cat("Results/Objects/marker_names.rds\n")

cat("\nSaved QC tables in Results/QC/\n")
cat("Saved summary tables in Results/Tables/\n")
cat("Session information saved in Logs/sessionInfo_00_Prepare_data.txt\n\n")

cat("============================================================\n")
cat("Data preparation completed successfully.\n")
cat("============================================================\n")

