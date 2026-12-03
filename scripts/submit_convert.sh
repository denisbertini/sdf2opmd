#!/bin/bash
#SBATCH --job-name=sdfconv
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --partition=long
#SBATCH --output=sdfconv_%j.out
#SBATCH --error=sdfconv_%j.err
# submit_convert.sh -- the SDF -> openPMD conversion matrix in ONE sbatch job,
# so every number is a within-session comparison. Legs are "launch:placement"
# pairs, default matrix:
#
#   leg a  world:default  one MPI world over the allocation, MDT placement
#   leg b  shard:default  one srun step (own MPI world) per node, disjoint
#                        file slices, MDT placement
#                          -> a/b isolates the LAUNCH MECHANISM
#   leg c  world:stripe   one MPI world, 16-stripe output directory
#                          -> a/c isolates the OUTPUT LAYOUT
#
# Each leg reads its OWN equal-sized slice of the input files (COLD=rotate,
# the default) so no leg runs on page cache left by a previous leg; with
# COLD=same every leg reads the same inputs and legs b,c are cache-warm --
# then the comparison is about mechanism only, never about bandwidth.
#
# A layout self-check probes one file per leg directory up front and aborts if
# the striped leg is not $STRIPE or if the striped and default legs are
# identical (the MDT default layout can change cluster-wide -- verify, don't
# assume).
#
# Validation (bit-exact vs SDF inputs) can run AFTER each leg's measured
# window and gate the job - off by default, see VALIDATE below; the real
# gate is pipeline/validate-bitexact.sh with a proper memory reservation.
#
# Launch modes:
#   world  srun starts one task per rank, the task being
#          `apptainer exec $CONT sdf2opmd`; the MPI world bootstraps through
#          the PMI/PMIx Slurm hands down. Only mode that spreads ONE fat dump
#          over several nodes.
#   shard  concurrent per-node srun job steps (disjoint nodes), each an
#          independent world over its own file slice
#          over that node's file subset. No PMI/PMIx dependency at all.
#          Granularity is one file.
#   local  no Slurm (workstation rehearsal; legs run sequentially in-process)
#   Both cluster modes yield the same series: file-based openPMD output is one
#   self-contained .bp per iteration.
#
# Usage: sbatch scripts/submit_convert.sh
#        sbatch --nodes=2 --export=ALL,LEGS="world:default shard:default" \
#               scripts/submit_convert.sh
#        sbatch --export=ALL,PROBE=1,LEGS="world:default" scripts/submit_convert.sh
#        sbatch --export=ALL,DRY=1 scripts/submit_convert.sh
#        LOCAL rehearsal (no Slurm, no container):
#        CONT= LEGS="local:default local:stripe" DATA=/tmp/fx A=$PWD \
#        PYTHON=/path/to/venv/bin/python scripts/submit_convert.sh
set -uo pipefail

export CONT=${CONT-/lustre/rz/dbertini/io-tests/containers/rlx9_ompi_ucx.sif}
export APPTAINER_BINDPATH=${APPTAINER_BINDPATH-/lustre/rz}
export APPTAINER_SHARENS=true
export APPTAINER_CONFIGDIR=/tmp/$USER
export OMPI_MCA_io=romio341              # cf. the PIO matrix: same ROMIO
export TMPDIR=${SLURM_TMPDIR:-/tmp}      # sdfdump block staging on node NVMe

# ---- configuration (override with --export=ALL,VAR=...) ---------------------
A=${A:-/lustre/rz/dbertini/io-tests/sdf/sdf2opmd}    # repo clone with build/
DATA=${DATA:-$A/../lwfa/data}                        # SDF dumps - read side
ROOT=${ROOT:-${OUT:-$A/../conv-bench}}               # leg output root (OUT= alias)
PAT=${PAT:-'00[1-9][0-9].sdf'}                       # glob within DATA
NAME=${NAME:-'simData_%04T.bp'}
LEGS=${LEGS:-"world:default shard:default world:stripe"}
STRIPE=${STRIPE:-16}                                 # OSTs for ':stripe' legs
MPI_TAG=${MPI_TAG:-pmix}                             # srun --mpi= (or '')
PROBE=${PROBE:-1}                                    # cross-node MPI smoke test
COLD=${COLD:-rotate}                                 # rotate | same
DRY=${DRY:-0}
# Bit-exact gate after each leg. OFF by default: the gate is a separate
# campaign with a real memory budget (pipeline/validate-bitexact.sh ->
# validate_all.sh, 16 cpu x 8G); revalidating inside the timing job doubles
# the Lustre traffic and, before the VALCPUS/VALMEM step request existed,
# OOM-killed the job on fat dumps. Set VALIDATE=1 to gate each leg inline
# (small fixtures; adds ~2x read time).
VALIDATE=${VALIDATE:-0}
EXTRA=${EXTRA:-}
ENGINE_JSON=${ENGINE_JSON:-}
# ----------------------------------------------------------------------------

NODES=${SLURM_NNODES:-${NODES:-1}}
PPT=${SLURM_NTASKS_PER_NODE:-${PPT:-$(getconf _NPROCESSORS_ONLN)}}
NT=${SLURM_NTASKS:-$((NODES * PPT))}
SRUN=(srun); [[ -n ${MPI_TAG:-} ]] && SRUN+=(--mpi="$MPI_TAG")
sayrun() { echo "+ $*"; [[ $DRY == 1 ]] && return 0; "$@"; }
sec() { awk -v a="$1" -v b="$2" 'BEGIN{printf "%.2f", (b-a)/1e9}'; }

cd "$A" || exit 1
BIN=$A/build/sdf2opmd; VAL=$A/bench/epoch-lwfa/validate_conversion.py
[[ -x $BIN ]] || { echo "missing $BIN: cmake --build build -j4" >&2; exit 1; }
DUMP=(); [[ -x $A/build/sdfdump ]] && DUMP=(--sdfdump "$A/build/sdfdump") \
    || echo "note: no build/sdfdump -> blocks > 2 GiB cannot be validated" >&2

mapfile -t ALL < <(find "$DATA" -maxdepth 1 -name "$PAT" | sort)
(( ${#ALL[@]} > 0 )) || { echo "no '$PAT' files under $DATA" >&2; exit 1; }
read -r -a LEGS <<<"$LEGS"
nl=${#LEGS[@]}
if [[ $COLD == rotate && ${#ALL[@]} -lt $nl ]]; then
    echo "COLD=rotate needs >= $nl input files (have ${#ALL[@]}); using COLD=same" >&2
    COLD=same
fi

echo "job=${SLURM_JOB_ID:-local} nodes=$NODES ranks/node=$PPT ranks=$NT"
echo "inputs=${#ALL[@]}  pattern=$PAT  legs=${LEGS[*]}  cold=$COLD"
echo "read=$DATA  write root=$ROOT"

# ---- leg directories, layout set and PROBED ---------------------------------
leg_dir() { echo "$ROOT/${1%%:*}_${1##*:}"; }
stripes_of() {   # stripe count a file created inside $1 would get
    local d=$1 p
    command -v lfs >/dev/null 2>&1 || { echo "?"; return; }
    p=$d/.layout_probe
    dd if=/dev/zero of=$p bs=1M count=1 status=none 2>/dev/null
    lfs getstripe -c "$p" 2>/dev/null || echo "?"
    rm -f "$p"
}

declare -a OUTS PLACES SIZES
for ((i = 0; i < nl; ++i)); do
    spec=${LEGS[i]} place=${LEGS[i]##*:} out=$(leg_dir "$spec")
    OUTS[i]=$out; PLACES[i]=$place
    # equal slices, remainder to the first legs
    lo=$(( i * ${#ALL[@]} / nl )); hi=$(( (i + 1) * ${#ALL[@]} / nl ))
    SIZES[i]=$(( hi - lo ))
    if [[ $COLD == same ]]; then lo=0; hi=${#ALL[@]}; SIZES[i]=$hi; fi
    [[ $DRY == 1 ]] && continue
    rm -rf "$out"; mkdir -p "$out"
    [[ $place == stripe ]] && command -v lfs >/dev/null 2>&1 \
        && lfs setstripe -c "$STRIPE" "$out"
done

if [[ $DRY != 1 ]] && command -v lfs >/dev/null 2>&1; then
    n_stripe=0; def_dir=""
    for ((i = 0; i < nl; ++i)); do
        got=$(stripes_of "${OUTS[i]}")
        echo "layout: leg ${LEGS[i]} dir=${OUTS[i]##*/} stripes=$got"
        if [[ ${PLACES[i]} == stripe ]]; then
            n_stripe=$(( n_stripe + 1 ))
            [[ $got == "$STRIPE" ]] \
                || { echo "ABORT: striped leg ${LEGS[i]} has $got, want $STRIPE" >&2; exit 1; }
        elif [[ -z $def_dir ]]; then
            def_dir=${OUTS[i]}; def_stripes=$got
        fi
    done
    if (( n_stripe > 0 )) && [[ -n ${def_dir:-} && ${def_stripes:-?} == "$STRIPE" \
         && ${LAYOUT_STRICT:-1} == 1 ]]; then
        echo "ABORT: MDT default is already stripes=$STRIPE, so the :default and" >&2
        echo "       :stripe legs would measure the same layout (LAYOUT_STRICT=0" >&2
        echo "       to run anyway, and read the numbers accordingly)" >&2
        exit 1
    fi
fi

# ---- containers: verify + warm ONCE PER NODE before the world starts -------
# Orion's rootless apptainer mounts the image per instance (squashfuse_ll).
# Launching 32 cold instances per node simultaneously - which is exactly what
# a per-rank `apptainer exec` step does - is a measured stall point: instances
# fail with dbus/squashfuse timeouts and the MPI world dies behind them
# (scripts/mpi_probe_diag.sbatch reproduces both failure and fix; after one
# warm-up launch per node, the identical 128-rank world comes up in ~7 s).
# One instance per node first: names the broken node in seconds, warms the
# node's image cache for every rank that follows. NEVER add `--bind /dev/shm`
# to make the container "see" sm memory: it pushes rootless apptainer into a
# cgroups/dbus path that fails outright on Orion. The plain config works.
cluster_leg=0
for spec in "${LEGS[@]}"; do [[ $spec != local:* ]] && cluster_leg=1; done
wrap=(); [[ -n ${CONT:-} ]] && wrap=(apptainer exec "$CONT")
if [[ $DRY != 1 && $cluster_leg == 1 && -n ${CONT:-} ]]; then
    echo "warming $CONT once per node"
    t0=$(date +%s)
    srun --ntasks="$NODES" --ntasks-per-node=1 --label \
        timeout "${CONT_T:-300}" "${wrap[@]}" true \
        || { echo "ABORT: container did not start on every node" >&2; exit 1; }
    echo "container ok on $NODES node(s) in $(( $(date +%s) - t0 ))s"
fi

# ---- can the MPI world bootstrap? (hard timeout: a stall dies as rc=124 in
# ---- PROBE_T seconds, never as a job someone has to scancel) ---------------
need_probe=0
for spec in "${LEGS[@]}"; do [[ $spec == world:* ]] && need_probe=1; done
if [[ $PROBE == 1 && $DRY != 1 && $need_probe == 1 ]]; then
    echo "probing MPI world: ${ALL[0]##*/} --info on $NT rank(s) / $NODES node(s), timeout ${PROBE_T:-180}s"
    t0=$(date +%s)
    "${SRUN[@]}" --ntasks="$NT" --ntasks-per-node="$PPT" --label \
        bash -c "log=/tmp/sdfprobe.\$SLURM_JOB_ID.\$SLURM_PROCID
                 timeout ${PROBE_T:-180} ${wrap[*]:-} '$BIN' --info -p '$DATA' -f '${ALL[0]}' >/dev/null 2>\$log
                 rc=\$?; (( rc > 1 )) && { echo \"rank \$SLURM_PROCID on \$(hostname) rc=\$rc:\" >&2; tail -5 \$log >&2; }
                 echo \"probe rank \$SLURM_PROCID ok\"; rm -f \$log" \
        || { cat >&2 <<'EOF'
ABORT: the MPI world did not come up under srun.
  rc=124 = the probe hit its timeout (bootstrap stall); the rank logs above
           say who got stuck. The usual cause is container-launch contention:
           raise CONT_T/PROBE_T or check that the warm-up above passed.
  - other plugins:      --export=ALL,MPI_TAG=pmi2   (or pmix_v3, or '')
  - what the image has: apptainer exec $CONT ompi_info | grep -iE 'pmix|pmi|slurm'
  - or drop the world legs:  --export=ALL,LEGS="shard:default shard:stripe"
EOF
              exit 1; }
    echo "probe ok in $(( $(date +%s) - t0 ))s: MPI world spans $NODES node(s)"
fi

# ---- one leg ---------------------------------------------------------------
run_leg() {
    local spec=$1 idx=$2 launch place out conv wrap lo hi list
    launch=${spec%%:*}; place=${spec##*:}; out=${OUTS[idx]}
    if [[ $COLD == rotate ]]; then
        lo=$(( idx * ${#ALL[@]} / nl )); hi=$(( (idx + 1) * ${#ALL[@]} / nl ))
    else
        lo=0; hi=${#ALL[@]}
    fi
    local -a slice=( "${ALL[@]:lo:hi-lo}" )
    list=$(printf '%s:' "${slice[@]}"); list=${list%:}
    conv=(-p "$DATA" -o "$out" --name "$NAME" $EXTRA)
    [[ -n $ENGINE_JSON ]] && conv+=(--engine "$ENGINE_JSON")
    wrap=(); [[ -n ${CONT:-} && $launch != local ]] && wrap=(apptainer exec "$CONT")

    echo "==============================================================="
    echo "LEG $spec  slice=$(( hi - lo )) file(s)  placement=$place  out=${out##*/}"
    echo "==============================================================="
    local t0=$(date +%s%N) rc=0
    case $launch in
    world)
        # CONVT=<seconds> puts a hard ceiling on the measured window: an MPI
        # stall then ends the leg with rc=124 instead of eating the wall limit
        local -a to=(); [[ -n ${CONVT:-} ]] && to=(timeout "$CONVT")
        sayrun "${SRUN[@]}" --ntasks="$NT" --ntasks-per-node="$PPT" --label \
            "${to[@]}" "${wrap[@]}" "$BIN" "${conv[@]}" --files "$list" || rc=1 ;;
    shard)
        # One INDEPENDENT MPI world per node, each on a disjoint file
        # slice, launched as concurrent per-node srun steps (same pmix
        # mechanism the world leg uses; steps use disjoint nodes, which
        # Slurm admits concurrently). Nested `mpirun` inside the batch is
        # NOT usable here: the container's PRTE follows SLURM_JOB_NODELIST
        # and spawns daemons across nodes, whose rendezvous then fails
        # ("daemon failed to report back", exit 255) - and a per-node
        # nested world would all be handed the same full file list,
        # quadrupling the work anyway.
        local -a nodelist=()
        [[ -n ${SLURM_JOB_NODELIST:-} ]] &&
            mapfile -t nodelist < <(scontrol show hostnames "$SLURM_JOB_NODELIST")
        if (( ${#nodelist[@]} == 0 )); then
            echo "shard leg: no SLURM_JOB_NODELIST, single step over full slice" >&2
            sayrun "${SRUN[@]}" --ntasks="$PPT" --ntasks-per-node="$PPT" --label \
                "${wrap[@]}" "$BIN" "${conv[@]}" --files "$list" || rc=1
        else
            local -a step_pids=() ovl=()
            [[ ${OVERLAP:-0} == 1 ]] && ovl=(--overlap)  # if the cluster's
            # step checker serializes even disjoint-node steps, add
            # --export=ALL,OVERLAP=1 to permit concurrency explicitly
            # NB: loop vars must NOT collide with the matrix loop's `i`
            # (bash for-loop vars are global; clobbering it skipped the
            # third leg on job 16976 while still reporting ALL LEGS PASSED)
            #
            # Byte-balanced assignment, greedy LPT (longest-processing-time
            # first): sort this leg's files by size descending and hand each
            # to the currently least-loaded node. File COUNT balance is
            # meaningless on bimodal dumps (fat EPOCH dumps are ~20000x the
            # lean test-particle dumps; round-robin gave shards 42 s..101 s
            # on job 16976). LPT bounds the slowest shard at 4/3 of optimal
            # for any N and any fat/lean mix, usually far less.
            local -a nslice_str=() nslice_load=()
            local sz fid min
            for ((nid = 0; nid < ${#nodelist[@]}; nid++)); do
                nslice_str[nid]=""; nslice_load[nid]=0
            done
            while read -r sz fid; do
                min=0
                for ((nid = 1; nid < ${#nodelist[@]}; nid++)); do
                    (( nslice_load[nid] < nslice_load[min] )) && min=$nid
                done
                if [[ -z ${nslice_str[min]} ]]; then nslice_str[min]=$fid
                else nslice_str[min]+=:$fid; fi
                nslice_load[min]=$(( nslice_load[min] + sz ))
            done < <(for fid in "${slice[@]}"; do
                         printf '%s %s\n' "$(stat -c %s "$fid")" "$fid"
                     done | sort -rn)
            for ((nid = 0; nid < ${#nodelist[@]}; nid++)); do
                local nlist=${nslice_str[nid]}
                [[ -n $nlist ]] || continue   # fewer files than nodes
                echo "shard $nid ${nodelist[nid]}: $(awk -F: '{print NF}' <<<"$nlist") file(s), $(awk -v b="${nslice_load[nid]}" 'BEGIN{printf "%.1f GiB", b/1073741824}')"
                sayrun "${SRUN[@]}" --label --job-name="shard$nid" "${ovl[@]}" \
                    --nodelist="${nodelist[i]}" --nodes=1 \
                    --ntasks="$PPT" --ntasks-per-node="$PPT" \
                    "${wrap[@]}" "$BIN" "${conv[@]}" --files "$nlist" &
                step_pids+=($!)
            done
            for pid in "${step_pids[@]}"; do wait "$pid" || rc=1; done
        fi ;;
    local)
        sayrun "$BIN" "${conv[@]}" --files "$list" || rc=1 ;;
    *) echo "unknown launch '$launch' in leg '$spec'" >&2; return 2 ;;
    esac
    local win; win=$(sec "$t0" "$(date +%s%N)")
    if [[ $DRY == 1 ]]; then echo "LEG $spec DRY"; return 0; fi

    local n=$(find "$out" -maxdepth 1 -name '*.bp' | wc -l)
    local b=$(du -sb "$out" | cut -f1)
    awk -v s="$spec" -v f=$(( hi - lo )) -v i="$n" -v bb="$b" -v w="$win" -v n="$NT" \
        'BEGIN{printf "RESULT   leg=%-16s files=%d iterations=%d bytes=%d wall=%.2fs %.1f MB/s %.2fs/file %.1f MB/s/rank\n", s, f, i, bb, w, bb/1e6/w, w/f, bb/1e6/w/n}'
    if (( rc != 0 )); then echo "LEG $spec FAILED (rc=$rc)" >&2; return 1; fi
    if (( n != hi - lo )); then
        echo "LEG $spec FAILED: $(( hi - lo )) inputs, $n iterations" >&2; return 1; fi
    if (( VALIDATE )); then
        local t2=$(date +%s%N)
        # validate exactly the files THIS leg converted: with COLD=rotate the
        # other slices were never written into this leg's series.
        # MEMORY: the validator peaks at the largest single dump (multi-GB
        # float64 upcasts); Orion caps step RAM at cpus x mem-per-cpu, so the
        # step must NOT inherit this job's 1-cpu conversion header - that is
        # an instant OOM kill on a fat dump (job 16974 steps .3/.8).
        if [[ $launch == local ]]; then
            "${PYTHON:-python3}" "$VAL" "${slice[@]}" \
                --series "$out" "${DUMP[@]}" || return 1
        else
            "${SRUN[@]}" --ntasks=1 --ntasks-per-node=1 --label \
                --cpus-per-task="${VALCPUS:-16}" --mem-per-cpu="${VALMEM:-8G}" \
                "${wrap[@]}" "${PYTHON:-python3}" "$VAL" "${slice[@]}" \
                --series "$out" "${DUMP[@]}" || return 1
        fi
        echo "         validated in $(sec "$t2" "$(date +%s%N)")s (outside the window)"
    fi
    return 0
}

# ---- run the matrix ---------------------------------------------------------
fail=0 ran=0
for ((i = 0; i < nl; ++i)); do
    run_leg "${LEGS[i]}" $i || { echo "leg ${LEGS[i]} failed"; fail=1; }
    ran=$(( ran + 1 ))
done
# a loop that silently executed fewer legs than requested is a FAILURE,
# never a green run (guards against loop-variable clobbering, cf. job 16976)
if (( ran != nl )); then
    echo "ABORT: ran $ran of $nl legs" >&2; fail=1
fi

echo "==============================================================="
echo "matrix legs=${#LEGS[@]}  cold=$COLD  ranks=$NT  nodes=$NODES"
echo "  (each line above: RESULT leg=... ; grep RESULT this file to plot)"
[[ $fail == 0 ]] && echo "ALL LEGS PASSED" || echo "AT LEAST ONE LEG FAILED"
exit $fail
