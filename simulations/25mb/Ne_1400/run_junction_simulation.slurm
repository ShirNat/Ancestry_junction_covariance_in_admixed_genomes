#!/usr/bin/env bash
#SBATCH --job-name=25mb_sim_1400
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=logs/sim_%A_%a.out
#SBATCH --error=logs/sim_%A_%a.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

./run_junction_simulation.sh "${SLURM_ARRAY_TASK_ID}"
