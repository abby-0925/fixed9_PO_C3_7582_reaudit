#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
OUT="${1:-$PWD/results_$(date +%Y%m%d_%H%M%S)}"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
conda run --no-capture-output -n r2sn python -Bu rebuild_clinical.py --out "$OUT/rebuild_inputs" 2>&1 | tee "$OUT/rebuild.log"
conda run --no-capture-output -n r2sn python -Bu export_reaudited.py --merged-dir "$OUT/rebuild_inputs" --out "$OUT/PO_input" 2>&1 | tee "$OUT/export.log"
conda run --no-capture-output -n po_test Rscript run_PO_primary.R "$OUT/PO_input" "$OUT/PO_results" 2>&1 | tee "$OUT/PO.log"
echo "FINISHED: $OUT"
