#!/usr/bin/env bash
# Extraction and completeness checks for the rank-30 catalogue (Data and verification, "Scope").
# Usage: CATALOGUE=/path/with/a.gz,b.gz bash run.sh   (run from an empty scratch directory; needs gp, g++, gcc, zlib)
# 1. Pseudorandom sample (hash of the line number, seed 189) of file a (p = 0.000245) and of the empty-root entries
#    of file b (p = 0.0082). For every sampled lattice the number of characteristic norm-6 lines is computed twice:
#    by a copy of search30.cpp that reports the count for every lattice (search30_all.patch), and independently by
#    PARI as short vectors of 2N + Zc (charlines of ../slice.gp). The two counts must agree, and every sampled
#    lattice with two lines must be in the saved extract.
# 2. The BV invariants (last field of file a, field before v in file b) of all 82,323,107 empty-root entries
#    must be pairwise distinct; by Chenevier-Taibi, Theorem B, they then represent every class exactly once.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); R="$H/../../rank30"; C=${CATALOGUE:?set CATALOGUE}
export LC_ALL=C OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
prefix=$(python -c 'import sys;print(sys.prefix)')
g++ -O3 -std=c++17 -I"$prefix/include" "$R/prep30.cpp" -L"$prefix/lib" -lz -Wl,-rpath,"$prefix/lib" -o prep30
cp "$R/search30.cpp" search30_all.cpp; patch -s search30_all.cpp "$H/search30_all.patch"
g++ -O3 -std=c++17 -march=native -fopenmp search30_all.cpp -o search30_all
gcc -O2 "$H/pick.c" -o pick
./prep30 1 "$C/b.gz" | ./pick 0.0082 b_sample.txt | ./search30_all | sort -n > b_gpt.txt
./prep30 0 "$C/a.gz" | ./pick 0.000245 a_sample.txt | ./search30_all | sort -n > a_gpt.txt
n=$(grep -n "Mat(R)};" "$H/../slice.gp" | head -1 | cut -d: -f1)
for k in b a; do
  awk '{x="["; for(i=4;i<=33;i++) x=x $i (i<33?",":"]"); print "cnt(" $1 "," $2 "," $3 "," x ");"}' ${k}_sample.txt > ${k}_all.gp
  split -n l/$OMP_NUM_THREADS -d ${k}_all.gp ${k}_part
  for p in ${k}_part??; do (head -$n "$H/../slice.gp"; cat "$H/cnt.gp" $p) | gp -q > $p.out 2>/dev/null & done; wait
  cat ${k}_part??.out | sort -n > ${k}_pari.txt
  gzip -cd "$R/$k.txt.gz" | awk '{print $1}' | sort > ext_$k.txt
  join <(awk '{print $1, $4}' ${k}_gpt.txt | sort -k1,1) <(sort -k1,1 ${k}_pari.txt) |
    awk -v k=$k '{n++; d+=($2!=$3); c[$2]++} END{printf "%s: sampled %d, disagreements %d, lines 0/1/2: %d/%d/%d\n", k, n, d, c[0], c[1], c[2]}'
  echo "$k: two-line sampled lattices in the extract: $(awk '$2>=2{print $1}' ${k}_pari.txt | sort | comm -12 - ext_$k.txt | wc -l) of $(awk '$2>=2' ${k}_pari.txt | wc -l)"
done
gzip -cd "$C/a.gz" | awk -F, '{s=$NF; gsub(/[^0-9]/,"",s); print s}' > inv_a.txt
gzip -cd "$C/b.gz" | grep -F '""' | sed -E 's/.*\]\],(-?[0-9]+),\[[0-9]+,\[[^]]*\],[01]\]\][[:space:]]*$/\1/' > inv_b.txt
echo "invariants: a $(wc -l < inv_a.txt), b $(wc -l < inv_b.txt), distinct $(cat inv_a.txt inv_b.txt | sort -u -S 3G -T . | wc -l)"
