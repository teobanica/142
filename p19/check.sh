#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B witness.py
if [ "${1:-full}" = quick ]; then exit 0; fi
"${CXX:-c++}" -O3 -std=c++17 ${OPENMP:-} qr.cpp -o "$tmp/qr"
"$tmp/qr" > "$tmp/qr.txt"
LC_ALL=C sort "$tmp/qr.txt" > "$tmp/sorted.txt"
diff -u expected.txt "$tmp/sorted.txt"
cat "$tmp/sorted.txt"
