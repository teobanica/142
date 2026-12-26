#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -O3 -std=c++17 certify.cpp -o "$tmp/subsets"
case "${1:-quick}" in
 quick) "$tmp/subsets" 59 > "$tmp/test"; sed '/^61/,$d' results.txt > "$tmp/ref"; diff -u "$tmp/ref" "$tmp/test";;
 full) "$tmp/subsets" > "$tmp/test"; diff -u results.txt "$tmp/test";;
 *) exit 2;;
esac
cat "$tmp/test"
