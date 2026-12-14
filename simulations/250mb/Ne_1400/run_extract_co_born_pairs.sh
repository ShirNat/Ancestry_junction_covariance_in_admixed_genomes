#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
cd "${SCRIPT_DIR}"

REP="${1:-}"
if [[ -z "${REP}" ]]; then
    echo "Usage: $0 <replicate>"
    echo "Example: $0 1"
    exit 1
fi

TREES="tree_outputs/rep_${REP}/final_retention_2000.trees"
BIRTHS="extracted_outputs/rep_${REP}/junction_births.csv"
OUTDIR="extracted_outputs/rep_${REP}"
EXTRACTOR="${REPO_ROOT}/extraction/extract_co_born_pairs.py"
SEED=$((20261014 + REP))

mkdir -p "${OUTDIR}" logs

python -u "${EXTRACTOR}" \
    --trees "${TREES}" \
    --births "${BIRTHS}" \
    --outdir "${OUTDIR}" \
    --sampling-cycle 3899 \
    --first-birth-cycle 1902 \
    --admixed-pop 2 \
    --rep "${REP}" \
    --sample-per-stratum 2000 \
    --seed "${SEED}" \
    --focal-ages 1,5,10,25,50,100 \
    --observation-mode all
