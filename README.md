# Colocalization and ML Analysis -- Reproducibility Package
# By Carter Clinton, Ph.D.

## Overview

This package contains all scripts, configuration files, Snakemake workflow
definitions, and conda environment specifications needed to reproduce the
multi-trait colocalization and ML analysis. The analysis studies shared
genetic architecture across five cardiometabolic/respiratory traits
(BMI, T2D, hypertension, asthma, stroke) in European and African ancestry
populations using GWAS summary statistics.

Figures and visualizations were produced using R (ggplot2, LocusZoom) and
Python (matplotlib, seaborn) but are not included in this package.

## Getting Started

### Prerequisites

- [Conda](https://docs.conda.io/) or [Mamba](https://mamba.readthedocs.io/)
- An HPC cluster with LSF or SLURM (for genome-wide batch jobs)
- Alternatively, the region-based pipeline can run locally with Snakemake

### Quick Setup

```bash
# 1. Clone this repository
git clone <REPO_URL>
cd coloc_ml_reproducibility_pkg

# 2. Install conda environments
mamba env create -f region_analysis/envs/snakemake_env.yml
mamba env create -f region_analysis/envs/r_stats_env.yml
mamba env create -f region_analysis/envs/plink_env.yml

# 3. Activate the main environment
conda activate la_multitrait

# 4. Run the region-based pipeline
cd region_analysis
bash run_snakemake.sh
```

Scripts auto-detect the project root from their own location. No path
configuration is needed if you run scripts from within the repository.

### HPC Scheduler Notes

Batch submission scripts use **LSF** (`#BSUB`) directives by default.
If your cluster uses **SLURM**, you will need to:

1. Replace `#BSUB` directives with `#SBATCH` equivalents in batch scripts
2. Replace `bsub <` with `sbatch` for job submission
3. The scripts already define `JOB_INDEX` from both `LSB_JOBINDEX` (LSF)
   and `SLURM_ARRAY_TASK_ID` (SLURM), so the job logic works on either system

**LSF to SLURM quick reference:**

| LSF (`#BSUB`)               | SLURM (`#SBATCH`)                    |
|-----------------------------|--------------------------------------|
| `-J job_name[1-N]`         | `--job-name=job_name --array=1-N`    |
| `-o logs/out_%I.out`       | `--output=logs/out_%a.out`           |
| `-e logs/err_%I.err`       | `--error=logs/err_%a.err`            |
| `-n 1`                     | `--ntasks=1`                         |
| `-R "rusage[mem=8GB]"`     | `--mem=8G`                           |
| `-W 1:00`                  | `--time=01:00:00`                    |
| `-q short`                 | `--partition=short`                  |

## Directory Structure

```
region_analysis/               # Region-based Snakemake analysis pipeline
  config/                      # Configuration files
    config.yaml                #   Traits, ancestries, paths, workflow params
    datasets.yaml              #   GWAS data sources, column mappings, URLs
    cluster_lsf.yaml           #   LSF resource allocation per rule
    regions_curated.csv        #   8 seed genomic loci
    regions_tiled.csv          #   ~200 tiled sub-regions (expanded from seed)
  envs/                        # Conda environment definitions
    snakemake_env.yml          #   Python 3.11, Snakemake 8, pandas, scipy, ...
    r_stats_env.yml            #   R, coloc, susieR, data.table, tidyverse, ...
    plink_env.yml              #   PLINK, bcftools
  workflow/                    # Snakemake workflow
    Snakefile                  #   Main orchestrator
    rules/                     #   Modular rule files
      sumstats.smk             #     Download & harmonize GWAS summary stats
      regions.smk              #     Convert curated loci to BED regions
      qc.smk                   #     QC of harmonized summary stats
      ld_reference.smk         #     Build LD reference from 1000 Genomes
      finemap.smk              #     Fine-mapping via SuSiE
      multitrait.smk           #     Multi-trait colocalization manifests
      pgs.smk                  #     PRS-CSx / LDpred2 scaffolding
      mr.smk                   #     Mendelian randomization design
  scripts/                     # Python, R, and shell analysis scripts
  genome_wide_analysis/        # Additional genome-wide analysis scripts
  README.md                    # Original project documentation
  run_snakemake.sh             # Workflow launcher
  setup_project.sh             # Full project bootstrapper

genome_wide/                   # Genome-wide colocalization analysis
  scripts/                     # Analysis, submission, monitoring scripts
  envs/                        # Conda environment definitions

ml/                            # ML-enhanced analysis
  scripts/                     # Machine learning interpretation scripts
```

## Analysis Pipeline

### Stage 1: Region-Based Analysis (region_analysis/)

A Snakemake-orchestrated pipeline for multi-trait genetic analysis across
curated genomic regions.

**Setup:**
```bash
# 1. Install conda environments
mamba env create -f region_analysis/envs/snakemake_env.yml
mamba env create -f region_analysis/envs/r_stats_env.yml
mamba env create -f region_analysis/envs/plink_env.yml

# 2. Activate the main environment
conda activate la_multitrait

# 3. Configure data paths in region_analysis/config/config.yaml
#    and dataset sources in region_analysis/config/datasets.yaml

# 4. Run the pipeline
cd region_analysis && snakemake --cores 4 --use-conda
```

**Workflow modules:**
- `sumstats.smk` -- Download and harmonize GWAS summary statistics
- `regions.smk` -- Convert curated loci to BED-format regions
- `qc.smk` -- Quality control of harmonized summary statistics
- `ld_reference.smk` -- Build LD reference panels from 1000 Genomes
- `finemap.smk` -- Fine-mapping via SuSiE
- `multitrait.smk` -- Multi-trait colocalization task manifests
- `pgs.smk` -- Polygenic score planning (PRS-CSx / LDpred2)
- `mr.smk` -- Mendelian randomization design

**Key scripts:**
- `harmonize_sumstats.py` / `dataset_config.py` -- Standardize GWAS columns
- `create_coloc_manifest.py` -- Generate colocalization task lists
- `run_coloc.R` / `run_susie_rss.R` / `run_hyprcoloc.R` -- Statistical engines
- `summarize_coloc_results.py` / `build_coloc_h4_reports.py` -- Result aggregation
- `pathway_enrichment_analysis.sh` -- GO/KEGG pathway analysis

**Batch launchers (LSF):**
- `run_afr_coloc_batch.sh` -- African ancestry colocalization
- `run_hypertension_coloc_batch.sh` -- Hypertension-focused analysis
- `liftover_asthma_afr.sh` -- Coordinate liftover for AFR asthma GWAS

### Stage 2: Genome-Wide Analysis (genome_wide/)

Expands colocalization to all genome-wide significant regions across all
trait pairs (~7,150 pairwise tests via LSF job arrays).

**Key scripts:**
- `harmonize_sumstats.py` -- Harmonize genome-wide GWAS files
- `identify_genomewide_regions.py` -- Extract significant regions from GWAS
- `create_coloc_manifest.py` -- Build ~7K pair-wise coloc manifest
- `run_coloc_genomewide.R` -- Run coloc for each pair
- `submit_genomewide_coloc.sh` -- Master LSF submission template
- `submit_coloc_chunk.sh` -- Chunk-based submission generator
- `aggregate_genomewide_results.py` -- Collect JSON results
- `annotate_genes.py` -- Add gene annotations to signals
- `compare_to_region_analysis.py` -- Cross-validate with region analysis
- `rerun_failed_jobs.sh` / `monitor_jobs.sh` -- Job management

**Running on an HPC cluster:**
```bash
# 1. Generate manifest
python scripts/create_coloc_manifest.py ...

# 2. Submit jobs (LSF)
bsub < scripts/submit_genomewide_coloc.sh

# 3. Monitor progress
bash scripts/monitor_jobs.sh

# 4. Rerun any failures
bash scripts/rerun_failed_jobs.sh

# 5. Aggregate results
python scripts/aggregate_genomewide_results.py ...
```

### Stage 3: ML-Enhanced Analysis (ml/)

Four machine-learning approaches applied to colocalization results.

**Scripts:**
- `recover_coloc_errors.py` -- Impute results for failed colocalization tests
- `characterize_coloc_errors.py` -- Assess bias from failed tests
- `cross_ancestry_prediction.py` -- Validate EUR->AFR signal replication
- `gene_prioritization.py` -- Rank candidate genes using constraint,
  expression, PPI, and druggability features
- `variant_effect_prediction.py` -- Classify regulatory vs coding mechanisms

**Dependencies:** pandas, numpy, scipy, scikit-learn. These scripts consume
outputs from Stages 1 and 2.

```bash
cd ml/
python3 scripts/characterize_coloc_errors.py
python3 scripts/cross_ancestry_prediction.py
python3 scripts/gene_prioritization.py
python3 scripts/variant_effect_prediction.py
```

## Data Requirements (not included)

This package does NOT include raw or processed data. To reproduce the
analysis, you will need:

1. **GWAS summary statistics** from public repositories:
   - GBMI asthma (EUR + AFR)
   - Yengo 2018 BMI (EUR)
   - DIAMANTE 2022 T2D (EUR + TRANS + AFR)
   - Evangelou 2018 blood pressure (EUR)
   - MEGASTROKE/GIGASTROKE stroke (EUR + AFR)

2. **1000 Genomes Phase 3 VCF files** (for LD reference panels)

Download URLs and column mappings are fully specified in
`region_analysis/config/datasets.yaml`. The Snakemake pipeline automates
downloads when run with `--use-conda`.

## Notes

- Both `region_analysis/` and `genome_wide/` contain their own copies of
  `harmonize_sumstats.py` and `run_coloc.R`. These are independent
  implementations tailored to each module's scope.

- Diagnostic/debug scripts, generated chunk submission scripts, compiled
  binaries, and snapshot publication packages were excluded from this
  package as they are not required for reproducibility.

- Figures and visualizations were generated using R (ggplot2) and Python
  (matplotlib) but are not included. See the manuscript for details.

- Scripts auto-detect their project root from their filesystem location
  using `Path(__file__).parents[N]` (Python), `dirname BASH_SOURCE`
  (shell), or `sys.frame(1)$ofile` (R). You can override this by setting
  the `PROJECT_ROOT` environment variable.
