#!/bin/bash
# triage.sh -- compact post-mortem of the newest sdfconv job (or pass a job id).
# Everything needed to classify the failure, in one paste-able block:
# who killed it (sacct), how far it got (plan/converting lines), what it
# said (converter error lines), and whether it actually lied about failing
# (RESULT line + iteration count on disk).
set -uo pipefail
A=${A:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
cd "$A" || exit 1
log=$(ls -t sdfconv_*.out 2>/dev/null | head -1)
[[ -n ${1:-} ]] && log=sdfconv_$1.out
[[ -r $log ]] || { echo "no readable sdfconv_*.out in $A"; exit 1; }
id=${log#sdfconv_}; id=${id%.out}

echo "### log=$log job=$id"
echo "### 1. how it ended (CANCELLED=scancel/wall, FAILED=step died, 0:15=SIGTERM)"
sacct -j "$id" --format=JobID%16,State%12,ExitCode,Elapsed,MaxRSS --units=M 2>/dev/null | head -8

echo "### 2. did the launcher phases pass?"
grep -E 'probe ok|container ok|ALL LEGS|RESULT' "$log" | tail -6

echo "### 3. shard plan (proves the binary started and split the world)"
grep -h 'sdf2opmd: shard' "$log" | tail -4

echo "### 4. progress: converting lines per leg / last 3 overall"
printf 'converting total: %s / inputs listed: %s\n' \
    "$(grep -c 'converting' "$log")" \
    "$(grep -o "\-\-files [^ ]*" "$log" | tail -1 | awk -F: '{print NF}')"
grep 'converting' "$log" | tail -3

echo "### 5. converter/mpi error lines (first 3 + last 8; empty = no error said)"
grep -inE 'sdf2opmd: (ERROR|error)|terminate called|what\(\)|oom|killed|An error occurred|exceeded the retry' "$log" | head -3
grep -inE 'sdf2opmd: (ERROR|error)|terminate called|what\(\)|oom|killed|An error occurred|exceeded the retry' "$log" | tail -8

echo "### 6. ground truth on disk (what was actually produced)"
ROOT=${ROOT:-$A/../opmd_full}
for d in "$ROOT" "$ROOT"/*; do
    [[ -d $d ]] && printf '%s: %s .bp iterations, %s\n' "$d" \
        "$(find "$d" -maxdepth 1 -name '*.bp' 2>/dev/null | wc -l)" \
        "$(du -sh "$d" 2>/dev/null | cut -f1)"
done 2>/dev/null | sort -u | head -5

echo "### 7. raw tail"
tail -12 "$log"
