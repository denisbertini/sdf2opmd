# Converting an EPOCH run to openPMD — step by step

Who this is for: you have an EPOCH output directory full of `0000.sdf …
0099.sdf` (or `dump_0100.sdf`, any naming) and you want the analysis-ready
openPMD series, verified. Total time for a 100-dump, 350 GB campaign on 4
cluster nodes: ~10 min conversion + ~1 h validation.

Everything below assumes `sdf2opmd` is built (see the
[README build section](../README.md#build)) and its dependencies resolve at
run time (ADIOS2/openPMD shared libraries on `LD_LIBRARY_PATH`, or run inside
the container you used for building).

## 0. Know your input

```sh
./build/sdf2opmd --info -p /path/to/epoch_run -f 0000.sdf
```

This opens the file, prints every block it finds — meshes and their grids,
field ids, species with their arrays, run constants — and exits without
converting. Read this output carefully:

- **Field ids** decide your `E`/`B`/`J` vector records: `ex, ey, ez, bx..bz,
  jx..jz` are grouped automatically; everything else becomes its own scalar
  record.
- **Species names** here are exactly the names you get in the openPMD output
  (`it.particles["electron"]`) and the strings for `-s`.
- Blocks listed as *skipped* (`run_info`, `cpu/…`) are SDF internal
  bookkeeping; they are not physics data.

Also useful: `./build/sdfstats -p DIR -g '00*.sdf' -o stats.json` streams
per-dump inventories and physics sums over MPI without loading whole files.

## 1. Convert

### Small runs (laptop, one fat dump ≤ a few GB)

```sh
mpirun -n 4 ./build/sdf2opmd -p /path/to/epoch_run -o /path/to/series
```

All `*.sdf` in `-p` are picked up in sorted order. Ranks cooperate on each
dump sequentially; more ranks than one dump can use is fine (they split the
next dumps round-robin). Watch the two final lines: per-phase timings and
peak RSS per rank.

Useful filters to keep output small while experimenting:

```sh
-f 0100.sdf:0150.sdf        # only these dumps (colon-separated)
-g '0[0-9]0.sdf'            # glob over the directory scan
-m ex:ey:ez:bz:rho          # exact SDF field ids only
-s electron                 # one species only
-o /scratch/me/series       # WHERE — omitting -o writes into the data dir!
```

### Large campaigns (cluster)

Two rules that come from measured failures, not style:

1. **One launcher step.** `srun`/`sbatch` the whole conversion as a *single*
   parallel step (`srun ... ./sdf2opmd ...`). Never nest `mpirun` inside a
   container job and never launch speculative per-node steps — Slurm's
   placement and the containerized MPI runtime fight every such scheme.
2. **Many dumps → `--shards`.** `--shards K` (K must divide the rank count)
   splits the launch into K fully independent worker groups; each group takes
   a size-balanced slice of the dump list (big dumps spread across groups)
   and converts it with no cross-group communication. On Orion this measured
   1058 MB/s vs 426 MB/s single-world. Use K = number of nodes; memory per
   rank ≈ biggest dump ÷ ranks-per-group.

Slurm example (4 nodes × 32 ranks, containers):

```bash
#!/bin/bash
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=4:00:00
export APPTAINER_BINDPATH=/lustre/rz
export APPTAINER_CONFIGDIR=/tmp/$USER
export OMPI_MCA_io=romio341
D=/lustre/me/epoch_run; O=/lustre/me/series
F=$(find "$D" -maxdepth 1 -name '*.sdf' | sort | paste -sd:)
srun --mpi=pmix --ntasks=128 --ntasks-per-node=32 --label \
  apptainer exec /path/to/env.sif /path/to/sdf2opmd \
    -p "$D" -o "$O" --files "$F" --shards 4
echo "iterations: $(find "$O" -maxdepth 1 -name '*.bp' | wc -l) / $(find "$D" -name '*.sdf' | wc -l)"
```

The `--label` prefix shows which rank group speaks; per-rank `shard k: N
file(s), X GiB` lines are the in-binary work plan, printed at start — if a
run looks silent, look for those before reaching for `scancel`
stdout is line-buffered; silence < ~1 min means nothing, a dead run prints
an `sdf2opmd: ERROR` line).

A complete worked campaign (conversion + both gates + benchmark, LRZ Orion):
`pipeline/` wrappers and [REPORT.md](../REPORT.md).

## 2. Sanity-check the output structure

```sh
ls /path/to/series            # simData_<step>.bp, one per dump
python3 -c "
import openpmd_api as io
s = io.Series('/path/to/series', io.Access.read_only)
print(sorted(s.iterations.keys()))"
```

Expect the EPOCH **step numbers** as iteration keys. Each `*.bp` entry is a
*directory* (BP5 format); that is normal — point tools at the series
directory, never at one `.bp` path with a filename glob.

## 3. Validate (do not skip — but never take a PASS on faith either)

### Gate 1 — element-wise bit-exactness

```sh
python3 bench/epoch-lwfa/validate_conversion.py --sdf-dir /path/to/epoch_run \
    --series /path/to/series [--sdfdump ./build/sdfdump]
```

Compares every field, axis, grid and particle array between SDF and openPMD
at rtol 0 (with `--rtol` you can relax). Completeness is part of the gate:
physics data present in the SDF but absent from the series fails. One line
per file with a comparison count; the run ends `VALIDATION PASSED (all
files)` or lists the offenders. ~1 min per multi-GB dump, single process —
on Slurm, shard it with `scripts/validate_all.sh` (which also prints its
`== config:` header naming the exact SERIES/PAT it validated — always glance
at it before believing a verdict).

### Gate 2 — physics invariants

```sh
sbatch --export=ALL,DATA=/path/to/epoch_run,SERIES=/path/to/series,PAT='*.sdf' \
    scripts/analyze_physics.sh
```

Recomputes observables twice — from the SDFs (`analyze_sdf.py` or the
streaming C++ `sdfstats`) and from the BP5 series (`analyze_openpmd.py` via
openpmd-api) — then compares per iteration at rtol 1e-12 with
summation-order-aware envelopes: field sums, Σ|E|², Σ|B|², peak amplitudes
and their coordinates, NaN counts; macroparticle counts N, Σw, weighted
centroids, spatial extents, max |p|, γ statistics. Every checkpoint must
print `iteration N: IDENTICAL (rtol 1e-12)`; the verdict line counts them —
**check that count equals your dump count.** (Two classic near-misses on
record: a `--export` placed after the script name in `sbatch` is silently
dropped — options go *before* the script — and a PASS over the wrong series
looks identical until you count.)

Both gates together mean: every number is identical, *and* two independent
physics pipelines agree — there is no "subtly wrong" state left to hide in.

## 4. Work with it

```python
import openpmd_api as io
import numpy as np
s = io.Series("/path/to/series", io.Access.read_only)

it = s.iterations[200]                       # EPOCH step 200
t, dt = it.time, it.time_step_size           # SI (s)
Ex = it.meshes["E"]["x"]
print(Ex.grid_spacing, Ex.grid_global_offset, Ex.position)  # Yee-aware grid
pos = it.particles["electron"]["position"]["x"]
px = it.particles["electron"]["momentum"]["x"]              # u_x = p/(m_e c)
py = it.particles["electron"]["momentum"]["y"]
pz = it.particles["electron"]["momentum"]["z"]
w   = it.particles["electron"]["weighting"][io.Record_Component.SCALAR]

chunks = {k: k.load_chunk() for k in (Ex, pos, px, py, pz, w)}
s.flush()
Ex, pos, px, py, pz, w = (chunks[k] for k in (Ex, pos, px, py, pz, w))
gamma = np.sqrt(1 + px**2 + py**2 + pz**2)  # EPOCH momenta are u = p/(m_e c)
                                            # per macroparticle; weights scale
                                            # counts/charge, never momenta
```

Conventions worth remembering:

- **Iteration key = EPOCH `step`**, file pattern `simData_<step>.bp`;
  `it.attribute("sdf_source")` names the original `.sdf`.
- **Momenta are p/(mₑc)**; `unitSI` is 1 by design (EPOCH stores SI, the
  converter never rescales) — the normalization above is the one case where
  "SI" needs care.
- Mesh `position` encodes the Yee stagger (0 = on-grid, 0.5 = half-cell off);
  raw codes remain in `sdf_stagger`/`sdf_units`.

ParaView/ADIOS2, VisualPIC and openPMD-viewer take the series directory the
same way; yt's openPMD backend also works (single-chunk particles per
iteration — fine for analysis; the `particlePatches` reconstruction for
tiled in-situ style access is on the roadmap).

## Troubleshooting

| symptom | meaning / fix |
|---|---|
| `no .sdf files found` | `-p`/`-g`/`-f` select nothing; check names (`--info` first) |
| `--shards must divide the rank count` | rank count / K must be integral; e.g. 128 ranks with `--shards 4` |
| output landed in the data directory | `-o` defaults to `-p`; pass `-o` explicitly |
| `note: skipped block 'cpu/...'` etc. | expected; internal SDF bookkeeping, not data |
| `note: species ...: unsupported point mesh datatype` | that array is skipped and named; everything else converts |
| job silent at submit | look for `shard k: ...` / `converting ...` lines in the log *before* cancelling; a real failure prints an `sdf2opmd:` error |
| validation PASS but wrong file count | the gate analyzed a different series: check its `== config:` header, rerun with explicit `SERIES=`/`PAT=` (and for `sbatch`, `--export` *before* the script path) |
