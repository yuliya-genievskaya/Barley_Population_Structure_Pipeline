# Input directory

This directory contains all input files required to run the pipeline.

## Root of Input

Place the following files directly into this folder:

- SNP_numeric_sorted_QB.txt
- Marker_information.txt
- QB CODE ВАЖНО.txt

## PLINK/

Place:
- barley.bed
- barley.bim
- barley.fam

These files are required for IBS and LD analyses.

## VCF/

Place one of:

- barley.vcf
- barley.vcf.gz

This file is required for pairwise FST estimation.

## Populations/

Place one text file for each population:

- AkAES.txt
- KaAES.txt
- KbAES.txt
- KRIAPG.txt
- KRIRG.txt
- KvAES.txt

Each file must contain one sample ID per line exactly as it appears in the VCF file.

## FST/

After running 00_External_Analyses.ps1 this directory will contain
all pairwise VCFtools *.log files.

## LD/

After running 00_External_Analyses.ps1 this directory will contain
LD.ld (or barley_LD.ld).

## Notes

Large genotype datasets are intentionally not distributed with this repository.
Users should place their own input datasets into this directory before running the pipeline.
