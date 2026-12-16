#!/usr/bin/env bash
# Independent determinant-nine check: for every extracted lattice rebuild N from (d,x,t),
# find the characteristic norm-6 lines with PARI, and test the full slice system by exact rank.
# Usage: bash d9.sh [workers]   (run from an empty scratch directory; needs gp on PATH)
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); R="$H/../rank30"; W=${1:-8}
for k in a b; do gzip -cd "$R/$k.txt.gz" | awk -v k=$k '{x="["; for(i=5;i<=34;i++) x=x $i (i<34?",":"]"); print "run(\"" k $1 "\"," $2 "," $3 "," x ");"}'; done > all.gp
split -n l/$W -d all.gp part
for p in part??; do (cat "$H/slice.gp" "$H/st2.gp" "$H/run2.gp" $p | gp -q > $p.out 2> $p.err) & done; wait
echo "lattices $(cat part??.out | grep -c ' L2 ')  other $(cat part??.out | grep -vc ' L2 315 315 INC INC' || true)"
