#!/usr/bin/env bash
#SBATCH --job-name=25mb_var_1400
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=logs/var_%A_%a.out
#SBATCH --error=logs/var_%A_%a.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

./run_scaled_time_variance.sh "${SLURM_ARRAY_TASK_ID}"
