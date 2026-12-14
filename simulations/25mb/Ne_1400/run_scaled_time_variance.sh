#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

REP="${1:-}"

if [[ -z "${REP}" ]]; then
    echo "Usage: $0 <replicate>"
    echo "Example: $0 1"
    exit 1
fi

TREES="tree_outputs/rep_${REP}/final_retention_14000.trees"
OUTDIR="extracted_outputs/rep_${REP}"

mkdir -p "${OUTDIR}" logs

python -u extract_scaled_time_variance.py \
    --trees "${TREES}" \
    --outdir "${OUTDIR}" \
    --sampling-cycle 15899 \
    --source-cycle 1899 \
    --first-birth-cycle 1902 \
    --admixed-pop 2 \
    --source-pops 0 1 \
    --rep "${REP}"
