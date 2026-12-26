#!/bin/sh
set -eu
cd "$(dirname "$0")"
t=$(mktemp)
trap 'rm -f "$t"' EXIT
python3 -B atlas.py > "$t"
diff -u expected.txt "$t"
cat "$t"
