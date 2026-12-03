# sdf2opmd — EPOCH SDF → openPMD conversion at LRZ Orion: final report

**Deliverable.** `/lustre/rz/dbertini/io-tests/sdf/opmd_full/shard_default` — the complete
LWFA series: 100 checkpoints (steps 0–653, 1081×226×226 grid, fields + 5.4e8
particles every 5th dump), ~350 GB, openPMD BP5 `file`-based encoding
(`simData_NNNN.bp`), readable by any openPMD tool (openpmd-api, openPMD-viewer,
paraview via ADIOS2). Produced by the standard recipe `pipeline/convert.sh
--nodes=4 --legs=shard:default` (RESULT files=100 iterations=100, bytes=357e9);
physics gate 100/100 ran against exactly this directory. (An earlier duplicate
series from job 16990 sits directly in `opmd_full/` — identical bytes,
delete one.)

## Converter

`sdf2opmd` (C++17, openPMD-api + SDF-C, MPI-IO). One file → one iteration;
32..128 ranks cooperate per dump via byte-sliced MPI-IO; optional
`--shards K` runs K fully independent worker groups inside one step.
Dimension-agnostic, streams (no full-dump buffering; peak 0.7–1.8 GiB/rank).

## Validation (both gates closed)

| gate | method | result |
|---|---|---|
| bit-exact | every SDF block vs its openPMD counterpart, rtol = 0 (numpy vs HDF5/ADIOS reads) | reference series 90/90 files; production series incl. the previously unvalidated 0000–0009: 10/10, 181 comparisons, 0 failures |
| physics | independent readers compute derived quantities (field energies, particle spectra, dipoles) from SDF and openPMD, compared with summation-order-aware bounds | production series **100/100 iterations IDENTICAL @ rtol 1e-12** (job 16993; config header proves inputs: 100 SDFs vs the production series) |

Known data pathology (converter-independent): this deck's px/py/pz are ~zero
(γ≡1) — an EPOCH deck issue, self-documented by the analyzer.

## Benchmark (Orion, Lustre, ~107 GB legs, 4 nodes × 32 ranks)

| scheme | aggregate | notes |
|---|---|---|
| shards (4 independent 32-rank worlds, byte-LPT balanced) | **1057 MB/s** | embarrassingly parallel; winner |
| single 128-rank world | 426 MB/s | proven simplest mode; used for final run |
| single world, forced 16-stripe dir | 267 MB/s | Lustre striping **hurts** ADIOS2 BP5 |

Sizing rules: ranks/shard = cores/node (32); memory ≈ largest_dump/ranks
(fat 17 GB dump → 1.8 GiB/rank); nodes ≈ total_bytes / (260 MB/s × target_secs);
one srun step, never nested `mpirun` in the container.

## Production recipe (proven, minimal)

One sbatch, one `srun` — the whole launcher (`run.sbatch`, this repo's
`scripts/` ancestors; `--shards K>1` for 2.5× throughput once trusted):

    srun --mpi=pmix --ntasks=128 --ntasks-per-node=32 --label \
      apptainer exec $CONT build/sdf2opmd -p $DATA -o $OUT \
      --name 'simData_%04T.bp' --files "$F" --shards 1

Then certify a sample: `sbatch --export=ALL,PAT='...',SERIES=$OUT
scripts/validate_all.sh` → `VALIDATION PASSED`.

## Operational lessons (Orion-specific, all paid in failed jobs)

1. Never `timeout` inside a step: it fires per-rank, one task dies 143, srun
   kills the step, PMIx floods fake "crash" noise. Wrap `srun` instead.
2. Containerized MPI: exactly one `srun` step from the batch shell. Nested
   `mpirun` can't spawn daemons cross-node; concurrent per-node steps get
   mis-placed. `--shards` moved parallelism *inside* the binary to keep the
   single-step launcher.
3. Silence ≠ death: unbuffered progress lines + a bootstrap probe (see
   `scripts/submit_convert.sh`) distinguish "stalled" from "alive"; several
   healthy jobs were `scancel`ed mid-flight this campaign.
4. Check `sacct` State before believing a crash: `CANCELLED 0:15` = someone
   pulled the plug, `FAILED` + log line = real error.
5. `sbatch` parses options only BEFORE the script name — an `--export=...`
   placed after it silently becomes a script argument, and a validation gate
   then runs on its DEFAULTS (this bit us: a "PASS" was really the reference
   series, caught only because 90 ≠ 100 iterations). Every gate now prints its
   full config + input counts at start; verify that header before believing
   any verdict.
