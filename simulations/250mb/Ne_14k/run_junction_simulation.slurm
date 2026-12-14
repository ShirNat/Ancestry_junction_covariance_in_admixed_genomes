#!/usr/bin/env bash
#SBATCH --job-name=250mb_sim_14k
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/sim_%A_%a.out
#SBATCH --error=logs/sim_%A_%a.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

mkdir -p tree_outputs extracted_outputs logs

REP="${SLURM_ARRAY_TASK_ID}"

echo "========================================"
echo "Running junction simulation"
echo "N=14000 | Rep=${REP}"
echo "Start=$(date)"
echo "========================================"

python -u run_junction_simulation.py --rep "${REP}"

echo "========================================"
echo "Simulation complete"
echo "N=14000 | Rep=${REP}"
echo "End=$(date)"
echo "========================================"
