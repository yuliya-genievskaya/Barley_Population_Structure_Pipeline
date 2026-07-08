<#
===============================================================================
00_External_Analyses.ps1
Population Structure Pipeline - external PLINK / VCFtools analyses
===============================================================================

This script is the external-analysis step BEFORE the R pipeline.

This PowerShell script does NOT run the R scripts.
It prepares external files needed by later R scripts:
  - Input/IBS.mibs
  - Input/IBS.mibs.id
  - Input/IBS_QB.mibs.id
  - Input/FST/*.log
  - Input/LD/LD.ld

Required software in PATH:
  - plink
  - vcftools

Expected project structure:
  Project/
    config.R
    functions.R
    00_Prepare_data.R
    01_Diversity.R
    02_PCA.R
    03_DAPC.R
    04_sNMF.R
    05_tree_IBS.R
    06_kinship.R
    07_AMOVA.R
    08_FST.R
    09_LD.R
    10_Private_SNPs.R

    Input/
      SNP_numeric_sorted_QB.txt
      Marker_information.txt
      QB CODE ВАЖНО.txt

      PLINK/
        barley.bed
        barley.bim
        barley.fam

      VCF/
        barley.vcf or barley.vcf.gz

      Populations/
        AkAES.txt
        KaAES.txt
        KbAES.txt
        KRIAPG.txt
        KRIRG.txt
        KvAES.txt

      FST/
        *.log

      LD/
        LD.ld or barley_LD.ld

    Results/
      Objects/
      Tables/
      Figures/
      QC/

Population list files for VCFtools must contain sample IDs exactly as they appear
in the VCF file.

Default R pipeline order after this script:
  00_Prepare_data.R
  01_Diversity.R
  02_PCA.R
  03_DAPC.R
  04_sNMF.R
  05_tree_IBS.R
  06_kinship.R
  07_AMOVA.R
  08_FST.R
  09_LD.R
  10_Private_SNPs.R
===============================================================================
#>

param(
    [string]$ProjectDir = "G:\Work\Barley\50K SNP\QB from KAZ population structure",
    [string]$PlinkPrefix = "barley",
    [string]$VcfFile = "",
    [string[]]$Populations = @("AkAES", "KaAES", "KbAES", "KRIAPG", "KRIRG", "KvAES"),

    [bool]$RunIBS = $true,
    [bool]$RunFST = $true,
    [bool]$RunLD = $false,
    [bool]$ConvertIBSIds = $true,

    [int]$LDWindowKb = 10000,
    [int]$LDWindow = 99999,
    [double]$LDWindowR2 = 0
)

$ErrorActionPreference = "Stop"

function Write-Step {
    param([string]$Message)

    Write-Host ""
    Write-Host "============================================================" -ForegroundColor Cyan
    Write-Host $Message -ForegroundColor Cyan
    Write-Host "============================================================" -ForegroundColor Cyan
}

function Require-File {
    param([string]$Path)

    if (!(Test-Path $Path)) {
        throw "Required file not found: $Path"
    }
}

function Require-Command {
    param([string]$CommandName)

    if (!(Get-Command $CommandName -ErrorAction SilentlyContinue)) {
        throw "Command not found in PATH: $CommandName"
    }
}

function New-ProjectDir {
    param([string]$Path)

    if (!(Test-Path $Path)) {
        New-Item -ItemType Directory -Force -Path $Path | Out-Null
    }
}

Write-Step "Setting project directories"

if (!(Test-Path $ProjectDir)) {
    throw "Project directory was not found: $ProjectDir"
}

Set-Location $ProjectDir
Write-Host "Project directory: $ProjectDir"

$InputDir   = Join-Path $ProjectDir "Input"
$PlinkDir   = Join-Path $InputDir "PLINK"
$VcfDir     = Join-Path $InputDir "VCF"
$PopDir     = Join-Path $InputDir "Populations"
$FstDir     = Join-Path $InputDir "FST"
$LdDir      = Join-Path $InputDir "LD"

$ResultsDir = Join-Path $ProjectDir "Results"
$ObjectsDir = Join-Path $ResultsDir "Objects"
$TablesDir  = Join-Path $ResultsDir "Tables"
$FiguresDir = Join-Path $ResultsDir "Figures"
$QcDir      = Join-Path $ResultsDir "QC"
$LogsDir    = Join-Path $ProjectDir "Logs"

$AllDirs = @(
    $InputDir,
    $PlinkDir,
    $VcfDir,
    $PopDir,
    $FstDir,
    $LdDir,
    $ResultsDir,
    $ObjectsDir,
    $TablesDir,
    $FiguresDir,
    $QcDir,
    $LogsDir
)

foreach ($Dir in $AllDirs) {
    New-ProjectDir $Dir
}

Write-Step "Checking core pipeline files"

$RequiredScripts = @(
    "config.R",
    "functions.R",
    "00_Prepare_data.R",
    "01_Diversity.R",
    "02_PCA.R",
    "03_DAPC.R",
    "04_sNMF.R",
    "05_tree_IBS.R",
    "06_kinship.R",
    "07_AMOVA.R",
    "08_FST.R",
    "09_LD.R",
    "10_Private_SNPs.R"
)

foreach ($Script in $RequiredScripts) {
    Require-File (Join-Path $ProjectDir $Script)
}

Write-Host "All core R pipeline files were found."

Write-Step "Checking main input files"

Require-File (Join-Path $InputDir "SNP_numeric_sorted_QB.txt")
Require-File (Join-Path $InputDir "Marker_information.txt")

if ($ConvertIBSIds) {
    Require-File (Join-Path $InputDir "QB CODE ВАЖНО.txt")
}

Write-Host "Main input files were found."

Write-Step "Checking external software"

if ($RunIBS -or $RunLD) {
    Require-Command "plink"
}

if ($RunFST) {
    Require-Command "vcftools"
}

Write-Host "Required external tools were found."

$BedFile = Join-Path $PlinkDir "$PlinkPrefix.bed"
$BimFile = Join-Path $PlinkDir "$PlinkPrefix.bim"
$FamFile = Join-Path $PlinkDir "$PlinkPrefix.fam"

if ($RunIBS -or $RunLD) {
    Write-Step "Checking PLINK binary files"

    Require-File $BedFile
    Require-File $BimFile
    Require-File $FamFile

    Write-Host "PLINK files found:"
    Write-Host "  $BedFile"
    Write-Host "  $BimFile"
    Write-Host "  $FamFile"
}

if ($VcfFile -eq "") {
    $CandidateVcf = Join-Path $VcfDir "barley.vcf"
    $CandidateGzVcf = Join-Path $VcfDir "barley.vcf.gz"

    if (Test-Path $CandidateVcf) {
        $VcfFile = $CandidateVcf
    } elseif (Test-Path $CandidateGzVcf) {
        $VcfFile = $CandidateGzVcf
    }
}

if ($RunFST) {
    Write-Step "Checking VCF and population files"

    Require-File $VcfFile

    foreach ($Pop in $Populations) {
        Require-File (Join-Path $PopDir "$Pop.txt")
    }

    Write-Host "VCF file: $VcfFile"
    Write-Host "Population files found in: $PopDir"
}

if ($RunIBS) {
    Write-Step "Running PLINK IBS matrix"

    $OutPrefix = Join-Path $InputDir "IBS"

    & plink `
        --bfile (Join-Path $PlinkDir $PlinkPrefix) `
        --distance square ibs `
        --out $OutPrefix

    Require-File "$OutPrefix.mibs"
    Require-File "$OutPrefix.mibs.id"

    Write-Host "IBS files saved to:"
    Write-Host "  Input/IBS.mibs"
    Write-Host "  Input/IBS.mibs.id"
}

if ($ConvertIBSIds) {
    Write-Step "Converting IBS IDs to QB codes"

    $QbFile = Join-Path $InputDir "QB CODE ВАЖНО.txt"
    $IbsIdFile = Join-Path $InputDir "IBS.mibs.id"
    $IbsOutFile = Join-Path $InputDir "IBS_QB.mibs.id"

    Require-File $QbFile
    Require-File $IbsIdFile

    $qb = @{}

    Import-Csv $QbFile -Delimiter "`t" | ForEach-Object {
        if (-not $_.QB_old -or -not $_.QB_new) {
            throw "QB CODE table must contain columns QB_old and QB_new."
        }
        $qb[$_.QB_old] = $_.QB_new
    }

    Get-Content $IbsIdFile | ForEach-Object {
        $x = $_ -split "\s+"

        if ($x.Count -lt 2) {
            throw "Unexpected IBS.mibs.id line format: $_"
        }

        if ($qb.ContainsKey($x[1])) {
            "$($x[0])`t$($qb[$x[1]])"
        } else {
            throw "ID not found in QB CODE table: $($x[1])"
        }
    } | Set-Content $IbsOutFile -Encoding UTF8

    Write-Host "Converted IBS ID file saved to:"
    Write-Host "  Input/IBS_QB.mibs.id"
}

if ($RunFST) {
    Write-Step "Running pairwise VCFtools FST"

    $IsGzVcf = $VcfFile.ToLower().EndsWith(".gz")

    for ($i = 0; $i -lt $Populations.Count; $i++) {
        for ($j = $i + 1; $j -lt $Populations.Count; $j++) {

            $Pop1 = $Populations[$i]
            $Pop2 = $Populations[$j]

            $Pop1File = Join-Path $PopDir "$Pop1.txt"
            $Pop2File = Join-Path $PopDir "$Pop2.txt"

            $OutPrefix = Join-Path $FstDir "${Pop1}_vs_${Pop2}"

            Write-Host "FST: $Pop1 vs $Pop2"

            if ($IsGzVcf) {
                & vcftools `
                    --gzvcf $VcfFile `
                    --weir-fst-pop $Pop1File `
                    --weir-fst-pop $Pop2File `
                    --out $OutPrefix
            } else {
                & vcftools `
                    --vcf $VcfFile `
                    --weir-fst-pop $Pop1File `
                    --weir-fst-pop $Pop2File `
                    --out $OutPrefix
            }
        }
    }

    $LogFiles = Get-ChildItem $FstDir -Filter "*.log"
    $ExpectedFstLogs = $Populations.Count * ($Populations.Count - 1) / 2

    Write-Host "FST log files created: $($LogFiles.Count)"
    Write-Host "Expected log files: $ExpectedFstLogs"

    if ($LogFiles.Count -ne $ExpectedFstLogs) {
        Write-Warning "Unexpected number of FST log files. Please check Input/FST/."
    }
}

if ($RunLD) {
    Write-Step "Running PLINK LD"

    $OutPrefix = Join-Path $LdDir "barley_LD"

    & plink `
        --bfile (Join-Path $PlinkDir $PlinkPrefix) `
        --r2 `
        --ld-window $LDWindow `
        --ld-window-kb $LDWindowKb `
        --ld-window-r2 $LDWindowR2 `
        --out $OutPrefix

    $LdFile = "$OutPrefix.ld"

    Require-File $LdFile

    Copy-Item $LdFile (Join-Path $InputDir "LD.ld") -Force

    Write-Host "LD files saved to:"
    Write-Host "  Input/LD/barley_LD.ld"
    Write-Host "  Input/LD.ld"
}

Write-Step "External analyses completed"

Write-Host "Prepared files:"
Write-Host "  Input/IBS.mibs"
Write-Host "  Input/IBS.mibs.id"
Write-Host "  Input/IBS_QB.mibs.id"
Write-Host "  Input/FST/*.log"
Write-Host "  Input/LD.ld or Input/LD/barley_LD.ld"

Write-Host ""
Write-Host "Next recommended steps in R:"
Write-Host "  source('00_Prepare_data.R')"
Write-Host "  source('01_Diversity.R')"
Write-Host "  source('02_PCA.R')"
Write-Host "  source('03_DAPC.R')"
Write-Host "  source('04_sNMF.R')"
Write-Host "  source('05_tree_IBS.R')"
Write-Host "  source('06_kinship.R')"
Write-Host "  source('07_AMOVA.R')"
Write-Host "  source('08_FST.R')"
Write-Host "  source('09_LD.R')"
Write-Host "  source('10_Private_SNPs.R')"
