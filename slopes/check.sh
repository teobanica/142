#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -O3 -std=c++17 two_multipliers.cpp -o "$tmp/hankel"
case "${1:-quick}" in
 quick) "$tmp/hankel" 103 > "$tmp/test"; head -n 3 "$tmp/test" > "$tmp/out"; head -n 3 results.txt > "$tmp/ref"; diff -u "$tmp/ref" "$tmp/out";;
 full) "$tmp/hankel" 4095 > "$tmp/test"; diff -u results.txt "$tmp/test";;
 *) exit 2;;
esac
cat "$tmp/test"
"${CXX:-c++}" -O3 -std=c++17 powers.cpp -o "$tmp/powers"
if [ "${1:-quick}" = full ]; then
 "$tmp/powers" > "$tmp/pout"
 diff -u powers.txt "$tmp/pout"
else
 "$tmp/powers" 73 > "$tmp/pout"
 head -n 2 "$tmp/pout" > "$tmp/partial"
 head -n 2 powers.txt > "$tmp/pref"
 diff -u "$tmp/pref" "$tmp/partial"
fi
cat "$tmp/pout"
