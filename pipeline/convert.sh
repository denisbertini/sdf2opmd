#!/bin/bash
# convert.sh -- curated entry point: the conversion-benchmark matrix.
# Thin wrapper: all logic and Slurm headers live in scripts/submit_convert.sh.
#
#   pipeline/convert.sh [--nodes=4] [--export=ALL,OUT=...,LEGS=...]
#
# LEGS (default: full matrix): world:default shard:default world:stripe ...
# Emits one `RESULT backend=... layout=... secs=... GiBps=...` line per leg.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
exec sbatch "$here/../scripts/submit_convert.sh" "$@"
