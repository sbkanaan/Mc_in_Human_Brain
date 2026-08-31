#!/bin/bash
#SBATCH --job-name=hla_phase
#SBATCH --partition=campus-new
#SBATCH --array=1-36%36
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams/hla_phase_%A_%a.out
#SBATCH --error=/fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams/hla_phase_%A_%a.err

set -euo pipefail

module purge
module load R/4.2.0-foss-2021b

## The R workflow is serial, so prevent linked numerical libraries
## from creating extra threads inside each array task.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

## Directory from which `sbatch` was submitted
SCRIPT_DIR="${SLURM_SUBMIT_DIR}"
R_SCRIPT="${SCRIPT_DIR}/run_hla_phasing_one_sample.R"

if [[ ! -f "$R_SCRIPT" ]]; then
  echo "R script not found: $R_SCRIPT" >&2
  exit 1
fi

echo "============================================================"
echo "Job ID       : ${SLURM_JOB_ID}"
echo "Array job ID : ${SLURM_ARRAY_JOB_ID}"
echo "Task ID      : ${SLURM_ARRAY_TASK_ID}"
echo "Node         : $(hostname)"
echo "Started      : $(date)"
echo "R script     : ${R_SCRIPT}"
echo "============================================================"

Rscript --vanilla "$R_SCRIPT" "$SLURM_ARRAY_TASK_ID"

echo "============================================================"
echo "Finished     : $(date)"
echo "============================================================"
