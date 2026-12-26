#!/bin/sh
# The default is a short test. Use "sh check.sh full" to repeat all CPU searches.
set -eu
cd "$(dirname "$0")"
mode=${1:-quick}
if [ "$#" -gt 1 ]; then echo "Usage: sh check.sh [quick|full]" >&2; exit 2; fi
case "$mode" in
    quick|full) ;;
    *) echo "Usage: sh check.sh [quick|full]" >&2; exit 2 ;;
esac
export LC_ALL=C
unset PYTHONOPTIMIZE
echo "Checking stored totals and small cases directly."
python3 -B chirps.py
for folder in bistochastic p19 p23 slopes support gaps index cubic angles
do
    echo "Running $folder ($mode)"
    sh "$folder/check.sh" "$mode"
done
echo "Bistochastic checks passed ($mode). Use sh check.sh full for the full searches."
