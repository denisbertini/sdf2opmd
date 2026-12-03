#!/bin/bash
# convert.sh -- friendly front end for scripts/submit_convert.sh (the timed
# SDF -> openPMD conversion matrix). Translates simple flags into sbatch
# --export pairs, so hand-written --export=ALL,... strings with their
# quoting/trailing-space hazards disappear. All other args pass through.
#
#   pipeline/convert.sh --nodes=4 --out=../opmd_full --legs="shard:default" \
#                       --pattern='00[0-9][0-9].sdf'
#   pipeline/convert.sh --dry ...        # legs print commands, convert nothing
#   SHOWCMD=1 pipeline/convert.sh ...    # print the sbatch line, do not submit
#
# Emits one `RESULT backend=... layout=... secs=... GiBps=...` line per leg.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

nodes=${NODES:-} out=${ROOT:-${OUT:-}} legs=${LEGS:-} pat=${PAT:-} dry=0
extra_kv=()
args=()
for a in "$@"; do
    case $a in
        --nodes=*)      nodes=${a#*=} ;;
        --out=*|--root=*) out=${a#*=} ;;
        --legs=*)       legs=${a#*=} ;;
        --workers=*)    extra_kv+=("SHARDS=${a#*=}") ;;
        --pattern=*)    pat=${a#*=} ;;
        --overlap)      extra_kv+=(OVERLAP=1) ;;
        --convt=*)      extra_kv+=("CONVT=${a#*=}") ;;
        --dry)          dry=1 ;;
        *)              args+=("$a") ;;
    esac
done

kv=(ALL)
if [[ -n $out  ]]; then kv+=("ROOT=$out"); fi
if [[ -n $legs ]]; then kv+=("LEGS=$legs"); fi
if [[ -n $pat  ]]; then kv+=("PAT=$pat"); fi
if [[ $dry == 1 ]]; then kv+=("DRY=1"); fi
export_str=$(IFS=,; echo "${kv[*]}")

cmd=(sbatch)
if [[ -n $nodes ]]; then cmd+=(--nodes="$nodes"); fi
cmd+=("--export=$export_str")
cmd+=("$here/../scripts/submit_convert.sh" ${args[@]+"${args[@]}"})

echo "+ ${cmd[*]}"
if [[ ${SHOWCMD:-0} == 1 ]]; then exit 0; fi
exec "${cmd[@]}"
