#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
cd "${SCRIPT_DIR}"

mkdir -p extracted_outputs logs

REP="${1:-}"
if [[ -z "${REP}" ]]; then
    echo "Usage: $0 <replicate>"
    echo "Example: $0 1"
    exit 1
fi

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
