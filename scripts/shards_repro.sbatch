#!/bin/bash
# shards_repro.sbatch -- fast, noisy bisect of the --shards failure.
# Same step type as the failing shard leg, but with PER-RANK stdout/stderr
# capture (--output/--error per task) and two attempts inside one job:
#   A) --shards 4 on a few fat files  (reproduces the crash, ~2 min)
#   B) --shards 1 same launch         (plain world: expected to work)
# The job prints the verdict and dumps every non-empty per-rank error file,
# so one paste of sdfshards_<id>.out is the whole diagnosis.
#SBATCH --job-name=sdfshards
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=0:30:00
#SBATCH --partition=long
#SBATCH --output=sdfshards_%j.out
#SBATCH --error=sdfshards_%j.err
set -uo pipefail
export CONT=${CONT-/lustre/rz/dbertini/io-tests/containers/rlx9_ompi_ucx.sif}
export APPTAINER_BINDPATH=${APPTAINER_BINDPATH-/lustre/rz}
export APPTAINER_CONFIGDIR=/tmp/$USER
export OMPI_MCA_io=romio341
A=${A:-/lustre/rz/dbertini/io-tests/sdf/sdf2opmd}
DATA=${DATA:-$A/../lwfa/data}
FULL=${FULL:-0}        # 1 = whole 100-file production list, attempt A only
LOGD=$A/shards-repro-logs.$SLURM_JOB_ID
rm -rf "$LOGD"; mkdir -p "$LOGD"

echo "== binary provenance"
cd "$A" && git log --oneline -1
ls -l build/sdf2opmd
apptainer exec "$CONT" build/sdf2opmd --help 2>&1 | grep -m1 shards || echo "!! NO --shards: rebuild!"

# 6 files: 2 fat (steps 0000,0005) + 4 lean -> crash reproduces early
if [[ $FULL == 1 ]]; then
    # production scale: every file, four groups of ~25 hammering one
    # output dir for minutes - what 16982/16983 actually ran
    FILES=$(find "$DATA" -maxdepth 1 -name '00[0-9][0-9].sdf' | sort | paste -sd:)
else
    FILES=$(echo "$DATA/0000.sdf" "$DATA/0005.sdf" "$DATA/0001.sdf" \
            "$DATA/0002.sdf" "$DATA/0003.sdf" "$DATA/0004.sdf" | tr ' ' ':')
fi

attempt() {                      # $1 = shards K, $2 = outdir
    local L="$LOGD/s$1"; rm -rf "$L"; mkdir -p "$L"
    echo "=================================================="
    echo "ATTEMPT --shards $1 -> $2"
    echo "=================================================="
    local t0=$(date +%s)
    srun --mpi=pmix --ntasks=128 --ntasks-per-node=32 \
        --output="$L/out_%j.%t.out" --error="$L/err_%j.%t.out" \
        apptainer exec "$CONT" build/sdf2opmd \
        -p "$DATA" -o "$2" --name 'simData_%04T.bp' --files "$FILES" \
        --shards "$1"
    local rc=$?
    echo "attempt rc=$rc after $(( $(date +%s) - t0 ))s"
    echo "-- non-empty per-rank STDERR for this attempt:"
    find "$L" -name 'err_*' -size +0c | while read -r f; do
        echo "--- ${f##*/}:"; tail -12 "$f"
    done
    echo "-- shard plan / progress lines seen:"
    local plans; plans=$(grep -h 'sdf2opmd' "$L"/out_*.out 2>/dev/null | sort -u)
    printf '%s\n' "$plans" | head -20     # capture-then-head: a bare
                                          # `sort | head` makes sort shout
                                          # "Broken pipe" when head quits
    echo "-- iterations produced: $(find "$2" -maxdepth 1 -name '*.bp' 2>/dev/null | wc -l) / 6"
    return $rc
}

mkdir -p "$A/../shards-repro-a" "$A/../shards-repro-b"
if [[ $FULL == 1 ]]; then
    rm -rf "$A/../shards-repro-full"
    attempt 4 "$A/../shards-repro-full"; ra=$?
    echo "=================================================="
    echo "VERDICT: full-list shards4 rc=$ra  (iterations: $(find "$A/../shards-repro-full" -maxdepth 1 -name '*.bp' | wc -l)/100)"
    if (( ra != 0 )); then echo "  -> CRASH REPRODUCED at production scale - the per-rank"
        echo "     STDERR block above (and its OMPI 'An error occurred' banner,"
        echo "     if any) names the killer; next step is per-shard output dirs"
    else echo "  -> full list passes too: production runs must be compared in detail"
    fi
else
    attempt 4 "$A/../shards-repro-a"; ra=$?
    attempt 1 "$A/../shards-repro-b"; rb=$?
    echo "=================================================="
    echo "VERDICT: shards4 rc=$ra   world(rc of shards1) rc=$rb"
    if (( ra != 0 && rb == 0 )); then echo "  -> fault isolated to the --shards split path"
    elif (( ra != 0 && rb != 0 )); then echo "  -> BOTH fail: not the split; step/env problem"
    elif (( ra == 0 && rb == 0 )); then echo "  -> BOTH pass on 6 files: rerun with --export=ALL,FULL=1"
    fi
fi
echo "per-rank logs kept in $LOGD"
