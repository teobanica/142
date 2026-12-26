#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -O3 -std=c++17 check.cpp -o "$tmp/test"
"$tmp/test" > "$tmp/out"
diff -u expected.txt "$tmp/out"
cat "$tmp/out"
