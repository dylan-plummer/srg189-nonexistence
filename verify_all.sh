#!/usr/bin/env bash
# Replay of the computations in note/note.tex.
# Needs: bash, GNU coreutils, gzip, g++ (C++17, OpenMP), Python 3.10+ with numpy and sympy.
# Usage: OMP_NUM_THREADS=8 ./verify_all.sh            (saved rank-30 extracts; about 1.5 hours with 8 threads)
#        OMP_NUM_THREADS=8 ./verify_all.sh CATALOGUE   (also regenerate the extracts from the two
#                                                       Chenevier-Taibi files a.gz, b.gz in CATALOGUE)
# Every step exits nonzero on failure.
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
cd "$TMP"
echo "== replay (verify/run.sh)"
TMPDIR="$TMP" PATH="$(dirname "$(command -v $PY)"):$PATH" bash "$ROOT/verify/run.sh" ${1:+"$1"} | tee replay.txt
work=$(sed -n 's/^Detailed logs in //p' replay.txt)
for f in roots.txt coef.log inputs.log rank28.txt direct36.txt axes.txt; do
  if grep -vxFf replay.txt "$ROOT/verify/logs/$f" >/dev/null; then echo "MISMATCH against verify/logs/$f"; exit 1; fi
  echo "verify/logs/$f reproduced"
done
cmp "$work/tensor.log" "$ROOT/verify/logs/tensor.log"; echo "verify/logs/tensor.log reproduced"
grep -qx "All 36 hyperplane cases excluded." replay.txt
grep -qx "Seven exact left certificates over F_101 checked." replay.txt
echo "== independent theta lemma (verify/independent/theta_indep.py)"
$PY "$ROOT/verify/independent/theta_indep.py" > theta.txt; cmp theta.txt "$ROOT/verify/independent/logs/theta_indep.txt"
echo "theta_indep reproduces its recorded output"
echo "The remaining independent checks are slower; see verify/independent/README.md."
echo "ALL DONE"
