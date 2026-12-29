#!/usr/bin/env bash
# Run atomic_transitions.py for one atom and a list of shells that get filled.
#
# Usage:   ./run_shells.sh ATOM WORKDIR SHELL [SHELL ...] [-- PROGRAM OPTIONS]
# Example: ./run_shells.sh Au ~/atomic_results K L2 L3 -- --orbitals final-hole
#
# ATOM     element symbol or atomic number
# SHELL    K, L1, L2, L3, M1 ... M5: the shell the electron ends up in
# Options after "--" are passed unchanged to every run.
# Set PYTHON or PROGRAM to override the interpreter or the program path.

set -u -o pipefail

usage() { sed -n '2,11s/^# \{0,1\}//p' "$0"; }

[ $# -ge 3 ] || { usage >&2; exit 2; }
atom=$1
workdir=$2
shift 2

shells=()
options=()
while [ $# -gt 0 ]; do
    if [ "$1" = "--" ]; then
        shift
        options=("$@")
        break
    fi
    shell=$(printf '%s' "$1" | tr '[:lower:]' '[:upper:]')
    case $shell in
        K|L[1-3]|M[1-5]) shells+=("$shell") ;;
        *) echo "error: unknown shell '$1' (use K, L1-L3, M1-M5)" >&2; exit 2 ;;
    esac
    shift
done
[ ${#shells[@]} -gt 0 ] || { echo "error: no shells given" >&2; exit 2; }

for option in ${options[@]+"${options[@]}"}; do
    case $option in
        --workdir*) echo "error: give the workdir as the second argument" >&2; exit 2 ;;
    esac
done

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
program=${PROGRAM:-$script_dir/atomic_transitions.py}
python=${PYTHON:-$(command -v python3 || command -v python)}
[ -f "$program" ] || { echo "error: program not found: $program" >&2; exit 2; }
[ -n "$python" ] || { echo "error: Python not found" >&2; exit 2; }

mkdir -p "$workdir/logs" || exit 2
batch="$workdir/logs/${atom}_$(date +%y%m%d_%H%M%S)_$$"
summary="${batch}_summary.txt"
failed=0

for shell in "${shells[@]}"; do
    log="${batch}_${shell}.log"
    echo "=== $atom $shell ==="
    if "$python" "$program" "$atom" "$shell" --workdir "$workdir" \
            ${options[@]+"${options[@]}"} 2>&1 | tee "$log"; then
        result=$(sed -n -e 's/^Full results: //p' -e 's/^Saved: //p' "$log" | tail -n 1)
        printf '%-3s ok      %s\n' "$shell" "${result%/*}" >> "$summary"
    else
        printf '%-3s FAILED  see %s\n' "$shell" "$log" >> "$summary"
        failed=$((failed + 1))
    fi
done

echo
echo "=== Summary for $atom ==="
cat "$summary"
echo "Saved to $summary"
[ "$failed" -eq 0 ]
