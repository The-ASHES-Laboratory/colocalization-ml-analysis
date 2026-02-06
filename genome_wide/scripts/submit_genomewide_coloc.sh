#!/bin/bash
# LSF job array for genome-wide colocalization
# By Carter Clinton, Ph.D.
# For SLURM: replace #BSUB with #SBATCH equivalents (see README)
#BSUB -J gw_coloc[1-7150]
#BSUB -o logs/coloc_%I.out
#BSUB -e logs/coloc_%I.err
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

# Scheduler-agnostic job index: LSF uses LSB_JOBINDEX, SLURM uses SLURM_ARRAY_TASK_ID
JOB_INDEX="${LSB_JOBINDEX:-${SLURM_ARRAY_TASK_ID:-1}}"

# Get pair ID for this job
PAIR_ID=$(sed -n "${JOB_INDEX}p" config/coloc_pair_ids.txt)

if [[ -z "$PAIR_ID" ]]; then
  echo "No pair ID for index $JOB_INDEX"
  exit 0
fi

# Check if output already exists
OUTPUT_FILE="results/coloc/${PAIR_ID}.json"
if [[ -f "$OUTPUT_FILE" ]]; then
  echo "Output exists, skipping: $OUTPUT_FILE"
  exit 0
fi

echo "Processing: $PAIR_ID"
echo "Job index: $JOB_INDEX"
echo "Start time: $(date)"

# Run colocalization
Rscript scripts/run_coloc_genomewide.R \
  --manifest config/genomewide_coloc_manifest.tsv \
  --pair-id "$PAIR_ID" \
  --output "$OUTPUT_FILE"

echo "End time: $(date)"
