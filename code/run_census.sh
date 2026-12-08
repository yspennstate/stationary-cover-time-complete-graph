#!/bin/bash
# Reproduces the census of Theorem 1.2 (Section 9).
# Requires nauty's geng (version 2.8.8 was used); set GENG to its path.
# Usage: GENG=/path/to/geng bash run_census.sh [outdir]

GENG=${GENG:-geng}
OUT=${1:-census_out}
mkdir -p "$OUT"
HERE=$(cd "$(dirname "$0")" && pwd)
g++ -O2 -std=c++17 -o "$OUT/census" "$HERE/simple_census.cpp"
# sanitized build: any signed overflow or other undefined behaviour aborts with a nonzero exit code
g++ -O1 -std=c++17 -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all \
    -o "$OUT/census_san" "$HERE/simple_census.cpp"
for n in 2 3 4 5 6 7 8 9; do
  "$GENG" -cq $n | "$OUT/census_san"; echo "rc=$?"
done > "$OUT/census_2_9.txt"
# n = 10 in 64 shards (each shard is independent; run them in parallel if desired)
for j in $(seq 0 63); do
  out=$("$GENG" -cq 10 $j/64 | "$OUT/census_san"); rc=$?
  echo -e "$j\t$rc\t$out"
done > "$OUT/census_10_shards.tsv"
