#!/bin/bash
# LSF job array for rerunning failed hypertension/T2D coloc pairs
# By Carter Clinton, Ph.D.
# For SLURM: replace #BSUB with #SBATCH equivalents (see README)
#BSUB -J htn_t2d_rerun[1-18]
#BSUB -o logs/htn_t2d_rerun_%I.out
#BSUB -e logs/htn_t2d_rerun_%I.err
#BSUB -n 1
#BSUB -R "rusage[mem=8GB]"
#BSUB -W 1:00
#BSUB -q <YOUR_QUEUE>

# Auto-detect project root
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${PROJECT_ROOT}"

# Activate conda environment (ensure conda is initialized in your shell)
source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null || true
conda activate la_multitrait_r

# Scheduler-agnostic job index: LSF uses LSB_JOBINDEX, SLURM uses SLURM_ARRAY_TASK_ID
JOB_INDEX="${LSB_JOBINDEX:-${SLURM_ARRAY_TASK_ID:-1}}"

# Get pair ID for this job
PAIR_ID=$(sed -n "${JOB_INDEX}p" results/multitrait/hypertension_rerun_pairs.txt)

echo "=================================================="
echo "Job ${JOB_INDEX}: Rerunning coloc for ${PAIR_ID}"
echo "=================================================="

# Run coloc
Rscript scripts/run_coloc.R \
  --manifest results/multitrait/coloc_manifest.tsv \
  --pair-id "$PAIR_ID" \
  --output "results/multitrait/coloc/${PAIR_ID}.json"

exit_code=$?
if [[ $exit_code -eq 0 ]]; then
  echo "SUCCESS: Coloc completed for ${PAIR_ID}"
else
  echo "FAILED: Coloc failed for ${PAIR_ID} with exit code $exit_code"
fi

exit $exit_code
