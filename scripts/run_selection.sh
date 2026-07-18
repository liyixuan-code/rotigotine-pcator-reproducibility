#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODE="${1:-locked}"
OUT="${2:-$ROOT/results/selection/$MODE}"
EXTRA=()
if [[ "$MODE" == "consensus" ]]; then
  EXTRA+=(--n-init 5 --jobs 4)
fi
python3 "$ROOT/scripts/select_conformers.py"   --feature-table "$ROOT/data/pca/feature_table.csv"   --sdf "$ROOT/data/conformers/initial_conformer_pool.sdf"   --output-dir "$OUT"   --mode "$MODE"   "${EXTRA[@]}"
if [[ "$MODE" == "locked" ]]; then
  python3 "$ROOT/scripts/validate_selection.py" "$OUT" --require-locked-set
else
  python3 "$ROOT/scripts/validate_selection.py" "$OUT"
fi
