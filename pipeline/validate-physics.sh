#!/bin/bash
# validate-physics.sh -- curated entry point: GATE 2, same physics analysis
# through independent readers (SDF side + openPMD side), all checkpoints,
# compared at rtol=1e-12 with summation-noise-aware envelopes.
# Thin wrapper: logic lives in scripts/analyze_physics.sh.
#
#   pipeline/validate-physics.sh                                   # sdfr backend
#   pipeline/validate-physics.sh --export=ALL,SDFREADER=sdfstats   # streaming C++
#   pipeline/validate-physics.sh --export=ALL,RESUME=1             # comparison only
#
# Fast path without Slurm (stages already ran, e.g. after a comparator
# fix): the comparator is pure python-stdlib, ~5 s on a login node:
#   python3 bench/epoch-lwfa/compare_analysis.py \
#       --sdf physics/stats_sdf_*.json --opmd physics/stats_openpmd_*.json --subset
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
exec sbatch "$here/../scripts/analyze_physics.sh" "$@"
