#!/bin/bash
### Ming Ge / Claude, Nov 2026
### Post-array-job sanity check: none of the job_array_get_*.pbs scripts (or any
### other array job) check exit codes across array indices after completion --
### a single year's silent fetch failure within a 36-37-job array would
### otherwise only be caught by a human manually checking every log. This greps
### every expected per-year log for common failure signatures and reports
### missing logs separately from logs that exist but look like they failed.
###
### Usage: ./check_array_logs.sh <job_name_prefix> <first_year> <last_year>
### Example: ./check_array_logs.sh get_upstream_pacific 1990 2025

set -euo pipefail

if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <job_name_prefix> <first_year> <last_year>" >&2
    echo "Example: $0 get_upstream_pacific 1990 2025" >&2
    exit 1
fi

PREFIX="$1"
FIRST_YEAR="$2"
LAST_YEAR="$3"
LOG_DIR=/glade/derecho/scratch/mingge/logs

missing=()
suspicious=()
ok_count=0

for year in $(seq "$FIRST_YEAR" "$LAST_YEAR"); do
    log="${LOG_DIR}/${PREFIX}_${year}.log"
    if [ ! -f "$log" ]; then
        missing+=("$year")
        continue
    fi
    if grep -qE 'Traceback \(most recent call last\)|Killed|OOM|CUDA out of memory|WARNING: no files found' "$log"; then
        suspicious+=("$year")
    else
        ok_count=$((ok_count + 1))
    fi
done

echo "=== ${PREFIX}: ${FIRST_YEAR}-${LAST_YEAR} ==="
echo "OK: ${ok_count}"
if [ "${#missing[@]}" -gt 0 ]; then
    echo "MISSING log file (job likely never ran or log path/name mismatch): ${missing[*]}"
else
    echo "MISSING: none"
fi
if [ "${#suspicious[@]}" -gt 0 ]; then
    echo "SUSPICIOUS (log exists but contains a traceback/kill/OOM/empty-fetch signature, inspect manually): ${suspicious[*]}"
else
    echo "SUSPICIOUS: none"
fi
