# sdf2opmd — EPOCH SDF → openPMD converter

`sdf2opmd` converts EPOCH simulation dumps (`.sdf`, the
[Self-Describing Format](https://wwarwick.github.io/www-sdf/)) into the
community-standard [openPMD](https://www.openpmd.org) format written through
ADIOS2 BP5. The result loads directly in openPMD-aware tools — openpmd-api
(Python), openPMD-viewer, yt, VisualPIC, ParaView/ADIOS2 — with no merge step
and no precision loss: every value is written **bit-for-bit as EPOCH stored
it** (float32 stays float32, int64 ids stay int64).

It is a single MPI program built for production-sized Particle-in-Cell output:
multi-gigabyte 1D–3D dumps are streamed in parallel over MPI-IO into one
self-describing iteration file per dump (`simData_<step>.bp`), reaching ~1 GB/s
aggregate on Lustre with embarrassingly parallel worker groups
(benchmark: [REPORT.md](REPORT.md)).

**Getting started:** build below, then follow
[docs/converting.md](docs/converting.md) — inspect → convert → validate →
read, end to end.

## What the conversion guarantees

- **Bit-exact data.** No rescaling, no dtype changes, no hidden transposes.
  Two independent gates (CI fixtures + full physics campaign) verify it; see
  [Validation](#validation).
- **Geometry preserved exactly.** `gridSpacing`, `gridGlobalOffset`, axis
  labels, non-uniform axes, and the Yee sub-cell stagger of every field are
  carried over; the SDF stagger bitfield is additionally translated into the
  standard openPMD mesh `position` attribute (e.g. cell-centred → ½ offset on
  every axis) so visualization tools place fields correctly.
- **Units documented, never silently altered.** EPOCH stores SI values, so
  `unitSI = 1.0` is set for standard records and the openPMD
  `unitDimension` is filled in for the known ones (E, B, J, rho, position,
  momentum, velocity, mass). The raw SDF unit strings and stagger codes are
  kept verbatim as `sdf_units` / `sdf_stagger` attributes.
  ⚠️ **EPOCH momenta are normalized: `px` = p / (mₑc)**, so Lorentz
  γ = √(1 + px² + py² + pz²) — multiply by mₑc (2.731×10⁻¹⁰ kg m/s) if you
  want SI momentum.
- **Nothing is dropped silently.** Every SDF block is either converted or
  reported and skipped with a one-line note (see
  [SDF coverage](#sdf-coverage-v1)).

## EPOCH → openPMD mapping

| EPOCH SDF | openPMD object | notes |
|---|---|---|
| `ex, ey, ez` | vector mesh record `E` (components `x, y, z`) | Yee stagger → `position`; `unitDimension` of electric field |
| `bx..bz`, `jx..jz` | vector mesh records `B`, `J` | same treatment |
| any other field (`rho`, `ekbar`, `number_density`, …) | scalar mesh record under its own name | `rho*` gets charge-density `unitDimension`; two equal component sets on *different* meshes are disambiguated as `<record>_<mesh_id>` |
| mesh grids | axis metadata of the record | plus full axis arrays as `sdf_axis_<label>` attributes (covers non-uniform grids) |
| `x/y/z/<spec>` (or `_spec` on EPOCH < 1.3) | particle `position` `{x,y,z}` | grouped per species |
| `px/py/pz/<spec>` | particle `momentum` `{x,y,z}` | ⚠️ normalized p/(mₑc), see above |
| `vx/vy/vz/<spec>` | particle `velocity` `{x,y,z}` | |
| `weight/<spec>`, `w/<spec>` | particle `weighting` | macroparticle weight |
| `id/<spec>` | particle `id` | int preserved |
| any other particle variable | same-named scalar particle record | custom diagnostics survive |
| header `step`, `time`, constant `dt` | iteration index, iteration `time`, iteration `dt` | **the openPMD iteration key is the EPOCH *step number***, not the file index |
| `constant`/`namevalue` run metadata | iteration attributes `sdf_<name>` | incl. `sdf_source` (original file path) |
| `run_info`, `cpu/…` (CPU split), `stations`, datablocks, stitched/contiguous tensors, materials | *(skipped, logged)* | v1 scope; skipped blocks are printed, never fatal |

Every record also carries provenance attributes: `sdf_id`, `sdf_units`,
`sdf_stagger`, `sdf_multiplier`, `sdf_mesh_id`, per-mesh
`sdf_nonuniform_grid`/`sdf_grid_dtype`, and per-species `sdf_species`.

## Quick start

```sh
# 0. build (see Build for dependencies)
git submodule update --init
./scripts/build-openpmd.sh                    # or point at your own openPMD
cmake -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DopenPMD_DIR=deps/openpmd/lib/cmake/openPMD
cmake --build build -j

# 1. look first: blocks, species, grids, step/time of one dump
./build/sdf2opmd --info -p /path/to/epoch_run -f 0100.sdf

# 2. convert the whole directory, 48 MPI ranks cooperating per dump
mpirun -n 48 ./build/sdf2opmd -p /path/to/epoch_run -o /path/to/series

# 3. or a subset: two dumps, four fields, one species
mpirun -n 8 ./build/sdf2opmd -p /path/to/epoch_run \
    -f 0100.sdf:0200.sdf -m ex:ey:bz:rho -s electron -o /path/to/series
```

Output: a *file-based* openPMD series — one directory `simData_<step>.bp` per
dump (BP5 iterations are directories, not files; give readers the **series
directory** path).

### Reading the result (Python)

```python
import openpmd_api as io

series = io.Series("/path/to/series", io.Access.read_only)   # the directory
it = series.iterations[100]          # key = EPOCH step number, e.g. 100

Ex = it.meshes["E"]["x"]                       # shape follows EPOCH grid
px = it.particles["electron"]["momentum"]["x"] # normalized p/(m_e c)!
w  = it.particles["electron"]["weighting"][io.Record_Component.SCALAR]
data = {Ex: Ex.load_chunk(), px: px.load_chunk(), w: w.load_chunk()}
series.flush()                                 # triggers the actual reads
E_x = data[Ex]                                 # numpy, dtype as stored
```

`time`, `dt`, and `sdf_*` provenance live on `it`
(`it.time`, `it.time_step_size`, `it.attribute("sdf_…")`).

## Command line

| flag | meaning |
|---|---|
| `-p, --dir DIR` | directory containing `.sdf` dumps |
| `-f, --files A:B:C` | explicit colon-separated subset (default: all `*.sdf` in `--dir`) |
| `-g, --pattern GLOB` | glob filter on the `--dir` scan, e.g. `'0[0-9]0.sdf'` |
| `-o, --outdir DIR` | output series directory — **defaults to `--dir`**, pass it explicitly unless you mean it |
| `-n, --name PATTERN` | iteration file pattern, must contain `%T`; default `simData_%04T.bp` (`.bp` → ADIOS2; other extensions follow your openPMD-api build) |
| `-m, --fields IDS` | colon-separated exact SDF field ids to keep (default all) |
| `-s, --species NAMES` | colon-separated exact species names to keep (default all) |
| `--shards K` | run K independent worker groups inside one MPI launch (K must divide the rank count); each group converts its own size-balanced slice of the dump list — the throughput mode for many-dump campaigns |
| `--info` | print block inventory of the selected files and exit |
| `--author / --machine` | openPMD provenance attributes |
| `--engine JSON` | raw ADIOS2 engine config fragment (advanced tuning) |
| `--quiet` | per-file progress notes off (timings still printed) |

On completion each (sub-)world prints wall-clock timings (metadata / reads /
engine flush) and peak RSS per rank.

## Validation

Three levels, all in this repo:

1. **CI round-trip** — `ctest --test-dir build`: synthetic 3D and 2D dumps are
   generated by an independent pure-Python SDF writer, converted at 3 and 2
   ranks, read back and checked value-for-value against the fixture truth.
2. **Element-wise bit-exactness on your data** —
   `bench/epoch-lwfa/validate_conversion.py` (or `pipeline/validate-bitexact.sh`
   on Slurm): reads every converted file next to its SDF original and compares
   every field, axis, grid, particle array and id at **rtol = 0**; anything
   missing on either side is a hard FAIL, never a silent skip.
3. **End-to-end physics invariants** — `pipeline/validate-physics.sh`
   (jobs: `analyze_sdf.py`/`sdfstats` on the SDFs, `analyze_openpmd.py` via
   openpmd-api on the series, `compare_analysis.py` between them, rtol 1e-12
   with summation-order-aware envelopes): field energies Σ|E|², Σ|B|², sums,
   peak amplitudes and positions, NaN counts; macroparticle counts, Σw,
   centroids, spatial extents, max momentum and γ statistics — computed
   through *completely independent* readers on both sides.

Production track record on LRZ Orion (real 100-dump LWFA campaign, ~350 GB
out): bit-exact 100/100 and physics 100/100 IDENTICAL at rtol 1e-12 — see
[REPORT.md](REPORT.md).

## Build

Requirements: MPI (OpenMPI/MPICH/Intel MPI), an **MPI-enabled ADIOS2**,
CMake ≥ 3.22, a C++20 compiler, Python 3 (fixtures/validation only). SDF_C is
vendored as a submodule (`extern/sdf`).

```sh
git submodule update --init
ADIOS2_DIR=/path/to/adios2-build ./scripts/build-openpmd.sh   # installs deps/openpmd (BP5-only, pinned v0.17.0)
cmake -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DopenPMD_DIR=deps/openpmd/lib/cmake/openPMD
cmake --build build -j
ctest --test-dir build
```

Or use a system openPMD-api (≥ 0.16, MPI + ADIOS2):
`cmake -B build -DopenPMD_DIR=<its cmake dir> …`.

Auxiliary tools built alongside: `sdfdump`/`sdfstats` (SDF inspector and
streaming MPI-IO statistics), `readback` (openPMD value checker used by CI).

## Running on HPC clusters

The one rule that matters: **one `srun`/launcher step per conversion** —
nested `mpirun` inside a container and speculative multi-step launches fail in
place-setting systems; parallelism for many dumps belongs *inside* the tool
(`--shards`). Sizing rules that held at 1 GB/s on Lustre, and a complete
Slurm/container worked example (LRZ Orion), are in
[pipeline/README.md](pipeline/README.md) and `scripts/`:

- ranks per dump: cores-per-node (32) is plenty; memory ≈ largest dump ÷ ranks
  (17 GB dump → 1.8 GiB/rank);
- many-dump campaigns: `--shards = nodes`, one worker group per node, each
  converting a byte-balanced slice of the dump list (greedy LPT, computed in
  the binary); measured 1058 MB/s vs 426 MB/s single-world, vs 267 MB/s with
  forced Lustre striping — striping *hurts* BP5, leave the default;
- verify the gate scripts' config header (`== config: …`) before believing
  any validation verdict.

## SDF coverage (v1)

Converted: `plain_mesh`, `plain_variable`, `point_mesh`, `point_variable`,
`constant`, `namevalue`, meshes/species/material references. Reported and
skipped: `run_info`, `cpu_split` (`cpu/…`), `stations`, data blocks,
stitched/contiguous tensors. A point mesh with an unsupported datatype logs a
note and skips only the affected arrays. Not yet emitted: grid-level
`particlePatches` (single-chunk particle data is valid openPMD and reads
fine; patches are on the roadmap below).

## Repository layout

```
src/            converter: sdf_file (RAII + MPI-IO), blockmap, mapping, convert, cli
tests/          end-to-end fixture test (ctest target `fixture_roundtrip`)
scripts/        fixture writer, cluster job scripts (worked examples)
pipeline/       thin sbatch wrappers used for the campaign (convert, gates)
bench/epoch-lwfa/  real-data fixtures, validators, physics analyzers, EPOCH deck
docs/converting.md step-by-step physicist walkthrough
REPORT.md       campaign report: validation + benchmark numbers
```

## Roadmap

`particlePatches` reconstruction · `cpu_split`-aware reads · stitched tensor
blocks · optional `--dtype` upconversion and downsampling filters.

[Self-Describing Format]: https://wwarwick.github.io/www-sdf/
[SDF C library]: https://github.com/epochpic/SDF_C
[EPOCH]: https://github.com/epochpic/epoch
[openPMD-api]: https://github.com/openPMD/openPMD-api
