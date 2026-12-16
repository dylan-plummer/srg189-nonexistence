#!/usr/bin/env bash
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} PYTHONDONTWRITEBYTECODE=1
if [ -n "${1:-}" ]; then data=$(cd "$1" && pwd); fi
work=$(mktemp -d)
echo "Detailed logs in $work"
cd "$work"
python "$R/roots.py"
python "$R/coef.py"
bash "$R/rank28/check.sh"
bash "$R/rank30/check.sh"
python "$R/rank30/witness.py"
if [ -n "${data:-}" ]; then
  bash "$R/rank30/scan.sh" "$data"
else
  echo "Rank 30 used saved catalogue extracts. Supply a folder with a.gz and b.gz to regenerate them."
fi
