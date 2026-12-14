#!/usr/bin/env bash
#SBATCH --job-name=cross_gen_14k
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=250G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/cross_gen_%A_%a.out
#SBATCH --error=logs/cross_gen_%A_%a.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

./run_extract_cross_gen_pairs.sh "${SLURM_ARRAY_TASK_ID}"
