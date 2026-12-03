#!/bin/bash
# validate-bitexact.sh -- curated entry point: GATE 1, element-wise rtol-0
# comparison of every SDF block vs its openPMD counterpart (completeness
# gated: unconverted fields/point-meshes FAIL, never silently skip).
# Thin wrapper: logic lives in scripts/validate_all.sh.
#
#   pipeline/validate-bitexact.sh [--nodes=...] [--export=ALL,OPMD=...,DATA=...]
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
exec sbatch "$here/../scripts/validate_all.sh" "$@"
