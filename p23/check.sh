#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B witness.py
if [ "${1:-full}" = quick ]; then exit 0; fi
"${CXX:-c++}" -O3 -std=c++17 ${OPENMP:-} symmetry.cpp -o "$tmp/symmetry"
"$tmp/symmetry" > "$tmp/results.txt"
diff -u expected.txt "$tmp/results.txt"
cat "$tmp/results.txt"
