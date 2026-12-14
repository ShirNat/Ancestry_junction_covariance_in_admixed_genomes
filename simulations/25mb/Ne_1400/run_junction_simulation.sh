#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

mkdir -p tree_outputs extracted_outputs logs

REP="${1:-}"

if [[ -z "${REP}" ]]; then
    echo "Usage: $0 <replicate>"
    echo "Example: $0 1"
    exit 1
fi

echo "========================================"
echo "Running junction simulation"
echo "N=1400 | Rep=${REP} | G/(2N)=5"
echo "Start=$(date)"
echo "========================================"

python -u run_junction_simulation.py --rep "${REP}"

echo "========================================"
echo "Simulation complete"
echo "N=1400 | Rep=${REP}"
echo "End=$(date)"
echo "========================================"
