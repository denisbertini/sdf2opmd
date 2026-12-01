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
#SBATCH --job-name=sdfphys
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=8G          # Orion: memory is accounted per CPU
#SBATCH --time=04:00:00
#SBATCH --partition=long
#SBATCH --output=sdfphys_%j.out
#SBATCH --error=sdfphys_%j.err
set -uo pipefail

export CONT=${CONT:-/lustre/rz/dbertini2/mpiio_evolve/container/plasma_pp.sif}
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
B=$A/bench/epoch-lwfa

mkdir -p "$OUT"
apptainer exec "$CONT" true || { echo "container unusable" >&2; exit 1; }

echo "== analysis on ORIGINAL SDF (sdfr, all species discovered) =="
apptainer exec "$CONT" python3 "$B/analyze_sdf.py" "$DATA" \
    --pattern "$PAT" --fields "$FIELDS" -o "$OUT/stats_sdf.json" || exit 1

echo "== analysis on CONVERTED openPMD (openpmd_api) =="
apptainer exec "$CONT" python3 "$B/analyze_openpmd.py" "$SERIES" \
    --fields "$FIELDS" -o "$OUT/stats_openpmd.json" || exit 1

echo "== comparison, rtol=$RTOL =="
apptainer exec "$CONT" python3 "$B/compare_analysis.py" \
    "$OUT/stats_sdf.json" "$OUT/stats_openpmd.json" --rtol "$RTOL"
rc=$?
echo "physics comparison: rc=$rc   (reports in $OUT)"
exit $rc
