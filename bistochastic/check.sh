#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# With Apple clang use the default. With GNU g++ optionally set OPENMP=-fopenmp.
mode=${1:-full}
run_check() {
    label=$1
    shift
    if [ "$mode" = quick ]; then
        set -- -DQUICK "$@"
        sed '/^p=17 /,$d' "$label" > "$work/expected"
        label="$work/expected"
    fi
    "${CXX:-c++}" -std=c++17 -O3 ${OPENMP:-} "$@" check.cpp -o "$work/check"
    "$work/check" > "$work/log"
    cat "$work/log"
    diff -u "$label" "$work/log"
}
run_check results.txt
run_check moment-results.txt -DMOMENT
echo "Both runs match the recorded results."
