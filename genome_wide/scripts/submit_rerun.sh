#!/bin/bash
# LSF job array for rerunning failed genome-wide coloc pairs
# By Carter Clinton, Ph.D.
# For SLURM: replace #BSUB with #SBATCH equivalents (see README)
#BSUB -J gw_coloc_rerun[1-1115]
#BSUB -o logs/rerun_%I.out
#BSUB -e logs/rerun_%I.err
#BSUB -n 1
#BSUB -R "rusage[mem=4GB]"
#BSUB -W 0:30
#BSUB -q <YOUR_QUEUE>

# Auto-detect project directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GENOME_WIDE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${GENOME_WIDE_DIR}"

# Activate conda environment
source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null || true
conda activate la_multitrait_r

# Scheduler-agnostic job index
JOB_INDEX="${LSB_JOBINDEX:-${SLURM_ARRAY_TASK_ID:-1}}"

PAIR_ID=$(sed -n "${JOB_INDEX}p" tmp/rerun_pairs.txt)
if [[ -z "$PAIR_ID" ]]; then
  exit 0
fi

OUTPUT_FILE="results/coloc/${PAIR_ID}.json"
if [[ -f "$OUTPUT_FILE" ]]; then
  exit 0
fi

echo "Rerunning: $PAIR_ID"
Rscript scripts/run_coloc_genomewide.R \
  --manifest config/genomewide_coloc_manifest.tsv \
  --pair-id "$PAIR_ID" \
  --output "$OUTPUT_FILE"
