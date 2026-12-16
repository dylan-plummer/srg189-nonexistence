#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
source_dir=$(cd "$(dirname "$0")" && pwd)
g++ -O3 -std=c++17 -march=native -fopenmp "$source_dir/axes30.cpp" -o axes30
for k in a b; do
    gzip -cd "$source_dir/$k.txt.gz" | ./axes30 | sort -n >"$k.results"
    cmp <(cut -d' ' -f1 "$k.results") <(gzip -cd "$source_dir/$k.txt.gz" |cut -d' ' -f1)
    awk -v list="$k" 'NF!=5 {exit 1} {m+=$2+$4; if($2+$4) print; p+=($3==1)+($5==1)} END{print list,NR,"pairs,",p,"immediate,",2*NR-p-m,"branched,",m,"modular";if(list=="a"?(NR!=78414||m!=0):(NR!=10952||m!=7)) exit 1}' "$k.results"
done
