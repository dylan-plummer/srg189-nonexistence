#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
source_dir=$(cd "$(dirname "$0")" && pwd)
base=${1:?Provide the folder containing the two catalogue files}
echo "6cdab6cf89952d51dd717eb4c0254990cfc5dfe4b83f2f82e1e19f075558c78c  $base/a.gz" | sha256sum -c -
echo "54787467da3c9960479a8dae3039c949e18dd958a542a4a61913133e0023fc89  $base/b.gz" | sha256sum -c -
prefix=$(python -c 'import sys;print(sys.prefix)')
g++ -O3 -std=c++17 -I"$prefix/include" "$source_dir/prep30.cpp" -L"$prefix/lib" -lz -o prep30
g++ -O3 -std=c++17 -march=native -fopenmp "$source_dir/search30.cpp" -o search30
for k in b a; do
   m=0
   if [ "$k" = b ]; then m=1; fi
   ./prep30 "$m" "$base/$k.gz" | ./search30 | sort -n >"$k.rescan"
   cmp "$k.rescan" <(gzip -cd "$source_dir/$k.txt.gz")
   echo "$k matches the saved extract"
done
