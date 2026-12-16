#!/usr/bin/env bash
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
for t in minimum xl split direct36; do
    g++ -march=native -fopenmp -O3 -std=c++17 "$R/$t.cpp" -o "$t"
done
python "$R/prepare.py"
./minimum
ids=($(seq 1 33) 36 37 38)
python "$R/symm.py" "${ids[@]}" >tensor.log
for i in "${ids[@]}"; do
    ./xl "s$i" 32000 2>"xl$i.log"
done
python "$R/audit.py" "${ids[@]}"
./direct36
echo "All 36 hyperplane cases excluded."
