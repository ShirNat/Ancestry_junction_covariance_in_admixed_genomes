#!/usr/bin/env bash
#SBATCH --job-name=co_born_Ne1400
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/co_born_Ne1400_%A_%a.out
#SBATCH --error=logs/co_born_Ne1400_%A_%a.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

./run_extract_co_born_pairs.sh "${SLURM_ARRAY_TASK_ID}"
