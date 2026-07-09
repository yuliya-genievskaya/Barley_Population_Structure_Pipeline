# Barley Population Structure Pipeline

## Overview

This repository contains a fully reproducible pipeline for population
genetic analyses of barley SNP datasets. The workflow integrates PLINK,
VCFtools and R to perform genetic diversity analyses, population
structure inference and population differentiation analyses from a
single SNP dataset.

The pipeline was developed for genome-wide SNP datasets encoded as
diploid genotypes (0/1/2) and is readily adaptable to other barley
collections.

\---

## Workflow

&#x20;   PLINK / VCFtools
│
▼
00\_External\_Analyses.ps1
│
▼
00\_Prepare\_data.R
│
▼
01\_Diversity.R
02\_PCA.R
03\_DAPC.R
04\_sNMF.R
05\_tree\_IBS.R
06\_kinship.R
07\_AMOVA.R
08\_FST.R
09\_LD.R
10\_Private\_SNPs.R

11\_SNP\_density



\---

Repository structure
00\_External\_Analyses.ps1
00\_Prepare\_data.R
config.R
functions.R
01\_Diversity.R
...
10\_Private\_SNPs.R

&#x20;   Input/
SNP\\\_numeric\\\_sorted\\\_QB.txt
Marker\\\_information.txt
QB CODE ВАЖНО.txt
IBS.mibs
IBS\\\_QB.mibs.id
LD.ld
FST/
PLINK/
VCF/
Populations/

&#x20;   Results/
        Figures/
        Tables/
        Objects/










\---

## Analyses included

Script              Analysis

\---

01\_Diversity.R      Genetic diversity indices
02\_PCA.R            Principal Component Analysis
03\_DAPC.R           Discriminant Analysis of Principal Components
04\_sNMF.R           Sparse Non-negative Matrix Factorization
05\_tree\_IBS.R       Neighbor-Joining tree from IBS distances
06\_kinship.R        Kinship matrix estimation
07\_AMOVA.R          Analysis of Molecular Variance
08\_FST.R            Pairwise weighted FST
09\_LD.R             Genome-wide and chromosome-specific LD decay
10\_Private\_SNPs.R   Identification of private SNPs

11\_SNP\_density.R    SNP density in genome

\---

## Software requirements

### External software

* PLINK 1.9 or later
* VCFtools
* PowerShell (Windows)

### R

R ≥ 4.3

Required packages include:

* adegenet
* LEA
* SNPRelate
* poppr
* pegas
* hierfstat
* ggplot2
* ComplexHeatmap
* circlize
* dplyr
* tidyr
* data.table
* readr
* ape
* vegan
* reshape2

\---

## Running the pipeline

### Step 1

Run external analyses:

``` powershell
.\\\\\\\\00\\\\\\\_External\\\\\\\_Analyses.ps1
```

### Step 2

Run the R scripts sequentially:

``` r
source("00\\\\\\\_Prepare\\\\\\\_data.R")

source("01\\\\\\\_Diversity.R")
source("02\\\\\\\_PCA.R")
source("03\\\\\\\_DAPC.R")
source("04\\\\\\\_sNMF.R")
source("05\\\\\\\_tree\\\\\\\_IBS.R")
source("06\\\\\\\_kinship.R")
source("07\\\\\\\_AMOVA.R")
source("08\\\\\\\_FST.R")
source("09\\\\\\\_LD.R")
source("10\\\\\\\_Private\\\\\\\_SNPs.R")

source("11\\\\\\\_SNP\\\\\\\_density.R")
```

\---

## Output

Results are automatically written to:

* Results/Figures/
* Results/Tables/
* Results/Objects/

Publication-quality figures are exported as TIFF (600 dpi) and PDF.

\---

## Input data

Required input files include:

* SNP genotype matrix
* Marker information
* PLINK binary files
* VCF file
* Population assignment files

\---

## Citation

\## Citation



If you use this pipeline in your research, please cite:



Genievskaya Y. (2026). \*Barley Population Structure Pipeline\* (Version 1.0.1). Zenodo. https://doi.org/10.5281/zenodo.21263004

\---

## License

This project is released under the MIT License.

