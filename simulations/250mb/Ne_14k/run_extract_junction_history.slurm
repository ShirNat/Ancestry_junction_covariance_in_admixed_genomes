#!/usr/bin/env bash
#SBATCH --job-name=extract_junc_14k
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=375G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/extract_junc_%A_%a.out
#SBATCH --error=logs/extract_junc_%A_%a.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
cd "${SCRIPT_DIR}"

mkdir -p extracted_outputs logs

REP="${SLURM_ARRAY_TASK_ID}"
TREES="tree_outputs/rep_${REP}/final_retention_2000.trees"
OUTDIR="extracted_outputs/rep_${REP}"
EXTRACTOR="${REPO_ROOT}/extraction/extract_junction_history.py"

python -u "${EXTRACTOR}" \
    --trees "${TREES}" \
    --outdir "${OUTDIR}" \
    --sampling-cycle 3899 \
    --source-cycle 1899 \
    --first-birth-cycle 1902 \
    --admixed-pop 2 \
    --source-pops 0 1 \
    --rep "${REP}"
