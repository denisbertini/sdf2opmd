#!/bin/bash
# validate_all.sh -- element-wise gate over a whole converted series,
# ONE validator process per SDF file: peak RSS = the largest single dump,
# never an accumulation, and a crash of one file cannot hide the others.
# Orion note: memory is accounted per CPU (cgroup caps MemPerCPU), so the
# step asks with --cpus-per-task x --mem-per-cpu, NOT bare --mem with 1 cpu.
#
#   sbatch scripts/validate_all.sh
#   sbatch --export=ALL,PAT='0000.sdf' scripts/validate_all.sh
#SBATCH --job-name=sdfvalid
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=8G          # -> 128 G step cgroup on Orion accounting
#SBATCH --time=04:00:00
#SBATCH --partition=long
#SBATCH --output=sdfvalid_%j.out
#SBATCH --error=sdfvalid_%j.err
set -uo pipefail

export CONT=${CONT:-/lustre/rz/dbertini2/mpiio_evolve/container/plasma_pp.sif}
export APPTAINER_BINDPATH=${APPTAINER_BINDPATH:-/lustre/rz}
export APPTAINER_CONFIGDIR=/tmp/$USER
export OMPI_MCA_io=romio341
export TMPDIR=${SLURM_TMPDIR:-/tmp}

A=${A:-/lustre/rz/dbertini/io-tests/sdf/sdf2opmd}
DATA=${DATA:-$A/../lwfa/data}
SERIES=${SERIES:-$A/../opmd}
PAT=${PAT:-'00[1-9][0-9].sdf'}
V=$A/bench/epoch-lwfa/validate_conversion.py
DUMP=$A/build/sdfdump

apptainer exec "$CONT" true || { echo "container unusable" >&2; exit 1; }
mapfile -t files < <(find "$DATA" -maxdepth 1 -name "$PAT" | sort)
(( ${#files[@]} > 0 )) || { echo "no '$PAT' in $DATA" >&2; exit 1; }

peak=0; nfail=0
for f in "${files[@]}"; do
    t0=$(date +%s)
    out=$(apptainer exec "$CONT" /usr/bin/time -f 'maxrss_kb=%M' \
            python3 "$V" "$f" --series "$SERIES" ${DUMP:+--sdfdump "$DUMP"} 2>&1)
    rc=$?
    line=$(grep -E '[0-9]+ comparisons passed' <<<"$out" | tail -1)
    rss=$(grep -oE 'maxrss_kb=[0-9]+' <<<"$out" | tail -1 | cut -d= -f2); rss=${rss:-0}
    peak=$(( rss > peak ? rss : peak ))
    printf '%-12s rc=%d  %-70s %ss\n' "${f##*/}" "$rc" "${line:-(see below)}" \
        "$(( $(date +%s) - t0 ))"
    (( rc == 0 )) || { nfail=$(( nfail + 1 )); sed 's/^/    | /' <<<"$out" | tail -15; }
done

echo "=================================================================="
echo "files=${#files[@]}  failed_files=$nfail  peak_rss_one_file=$(( peak / 1024 )) MiB"
(( nfail == 0 )) && echo "VALIDATION PASSED (all files)" || echo "VALIDATION FAILED"
exit $(( nfail > 0 ))
