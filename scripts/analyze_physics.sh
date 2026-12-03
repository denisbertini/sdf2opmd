#!/bin/bash
# analyze_physics.sh -- PHYSICS validity of the conversion (the EOS/WarpX
# method for SDF -> openPMD): run the SAME backend-independent physics
# analysis twice -- once on the original EPOCH SDF dumps (via `sdfr`), once
# on the converted openPMD series (via `openpmd_api`) -- then compare the
# two JSON reports with a strict relative tolerance.
#
#   fields : shape, sum, sum of squares, |max| and its index, NaN count
#   grid   : origin, spacing, extent, uniformity per axis
#   species: n, sum of weights, centroid, mean/max/p95 gamma (EPOCH momenta
#            are p/mc, gamma = sqrt(1+p^2)), sum of gamma  -- all per species
#   meta   : time, dt per iteration
#
# This is deliberately independent of the element-wise gate (validate_all):
# bit-exactness proves fidelity; these invariants catch interpretation bugs
# (units, ordering, stagger, lost/duplicated particles) end-to-end.
#
#   sbatch scripts/analyze_physics.sh
#   sbatch --export=ALL,FIELDS='ex,ey,ez,bx,by,bz' scripts/analyze_physics.sh
#   sbatch --nodes=2 --tasks-per-node=8 scripts/analyze_physics.sh   # sharded:
#     TASKS auto = SLURM_NTASKS; each task analyzes files/i and iterations/i,
#     partial JSONs are merged by the comparator. Scale with nodes, not RAM.
#
# ORION MEMORY RULE: cgroups cap a task at cpus-per-task x MemPerCPU
# (2 G/core on the long partition). One openPMD task holds a WHOLE
# iteration: the fat LWFA dumps (537M macroparticles) peak ~55 GB, so
# tasks need >= ~28 CPUs at 2 G/core -> default here is 1 task x 48 cores
# (94 G) per node. --mem-per-cpu above 1989M is rejected at submit time.
#SBATCH --job-name=sdfphys
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=48
#SBATCH --mem-per-cpu=1960M         # Orion: memory is accounted per CPU
#SBATCH --time=04:00:00
#SBATCH --partition=long
#SBATCH --output=sdfphys_%j.out
#SBATCH --error=sdfphys_%j.err
set -uo pipefail

export CONT=${CONT:-/lustre/rz/dbertini/io-tests/containers/rlx9_ompi_ucx.sif}
export APPTAINER_BINDPATH=${APPTAINER_BINDPATH:-/lustre/rz}
export APPTAINER_CONFIGDIR=/tmp/$USER
export OMPI_MCA_io=romio341
export TMPDIR=${SLURM_TMPDIR:-/tmp}

A=${A:-/lustre/rz/dbertini/io-tests/sdf/sdf2opmd}
DATA=${DATA:-$A/../lwfa/data}
PAT=${PAT:-'00[1-9][0-9].sdf'}
SERIES=${SERIES:-$A/../opmd}
OUT=${OUT:-$A/../physics}
FIELDS=${FIELDS:-'ex,ey,ez,bx,by,bz,rho'}   # absent ones are skipped, noted
RTOL=${RTOL:-1e-12}
TASKS=${TASKS:-${SLURM_NTASKS:-1}}
SDFREADER=${SDFREADER:-sdfr}       # sdfr | sdfstats (MPI-IO, no whole-file RAM)
RESUME=${RESUME:-0}                # 1: keep existing stage JSONs, rerun only
                                   # the comparison (e.g. after comparator fixes)
B=$A/bench/epoch-lwfa

mkdir -p "$OUT"
# self-documenting: the 90-vs-100 confusion of Dec 2026 was a silent
# --export failure; never let a gate run without naming its inputs again
echo "== config: DATA=$DATA PAT=$PAT SERIES=$SERIES OUT=$OUT RTOL=$RTOL TASKS=$TASKS SDFREADER=$SDFREADER"
n_in=$(find "$DATA" -maxdepth 1 -name "$PAT" | wc -l)
[[ -d $SERIES ]] || { echo "SERIES not a directory: $SERIES" >&2; exit 1; }
echo "== inputs: $n_in SDF file(s); $(find "$SERIES" -maxdepth 1 -name '*.bp' | wc -l) iteration(s) in series"
apptainer exec "$CONT" true || { echo "container unusable" >&2; exit 1; }

have_stage() {                     # $1=prefix: completed report set on disk?
    local c
    c=$(ls "$OUT/$1"_*.json 2>/dev/null | wc -l)
    if [[ $1 == stats_sdf && $SDFREADER == sdfstats ]]; then
        [[ -f "$OUT/stats_sdf_000.json" ]]
    else
        (( c >= TASKS ))
    fi
}

# one analysis stage, sharded TASKS ways over the allocation's tasks
run_stage() {                      # $1=py script  $2=input dir/series  $3=prefix
    local tag=$1 src=$2 pre=$3
    local -a extra=()
    [[ $tag == analyze_sdf.py ]] && extra=(--pattern "$PAT")
    if (( TASKS > 1 )); then
        rm -f "$OUT/${pre}"_*.json
        srun --label \
            env A="$A" CONT="$CONT" PAT="$PAT" FIELDS="$FIELDS" SRC="$src" \
            TAG="$tag" SH="$TASKS" PRE="$pre" OD="$OUT" bash -c '
                set -f   # no globbing: PAT may contain [chars]
                pat=()
                [[ $TAG == analyze_sdf.py && -n $PAT ]] &&
                    pat=(--pattern "$PAT")
                apptainer exec "$CONT" python3 "$A/bench/epoch-lwfa/$TAG" \
                    "$SRC" "${pat[@]}" --fields "$FIELDS" \
                    --shard "$SLURM_PROCID/$SH" \
                    -o "$OD/${PRE}_$(printf %03d "$SLURM_PROCID").json"' \
            || { echo "stage $tag failed" >&2; return 1; }
    else
        apptainer exec "$CONT" python3 "$B/$tag" "$src" "${extra[@]}" \
            --fields "$FIELDS" -o "$OUT/${pre}_000.json" || return 1
    fi
}

echo "== analysis on ORIGINAL SDF ($SDFREADER) =="
if [[ $RESUME == 1 ]] && have_stage stats_sdf; then
    echo "   (resume: keeping existing $OUT/stats_sdf_*.json)"
elif [[ $SDFREADER == sdfstats ]]; then
    # one MPI world streams every block in chunks: bandwidth scales with
    # ranks, memory stays O(chunk) regardless of dump size
    rm -f "$OUT"/stats_sdf_*.json
    srun --label apptainer exec "$CONT" "$A/build/sdfstats" \
        -p "$DATA" -g "$PAT" --fields "$FIELDS" -o "$OUT/stats_sdf_000.json" \
        || exit 1
else
    run_stage analyze_sdf.py "$DATA" stats_sdf || exit 1
fi

echo "== analysis on CONVERTED openPMD (openpmd_api) =="
if [[ $RESUME == 1 ]] && have_stage stats_openpmd; then
    echo "   (resume: keeping existing $OUT/stats_openpmd_*.json)"
else
    run_stage analyze_openpmd.py "$SERIES" stats_openpmd || exit 1
fi

echo "== comparison, rtol=$RTOL, shards=$(ls "$OUT"/stats_sdf_*.json | wc -l)x2 =="
apptainer exec "$CONT" python3 "$B/compare_analysis.py" \
    --sdf "$OUT"/stats_sdf_*.json --opmd "$OUT"/stats_openpmd_*.json \
    --rtol "$RTOL" $([[ $SDFREADER == sdfstats ]] && echo --subset)
rc=$?
echo "physics comparison: rc=$rc   (reports in $OUT)"
exit $rc
