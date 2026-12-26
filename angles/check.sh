#!/bin/sh
set -eu
cd "$(dirname "$0")"
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
c++ -O3 -std=c++17 degree.cpp -o "$t/degree"
"$t/degree" > "$t/output"
diff -u counts.txt "$t/output"
