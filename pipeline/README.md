# pipeline/ -- what you actually run

Three entry points, one campaign. Everything else in the repo is engine
or development material; nothing here contains logic - they are thin
`sbatch` wrappers, so headers/env knobs stay in `scripts/`.

```sh
pipeline/convert.sh --nodes=4 --out=../opmd_full --legs="shard:default" --pattern='00[0-9][0-9].sdf'
pipeline/validate-bitexact.sh                      # gate 1: rtol-0 arrays
pipeline/validate-physics.sh                       # gate 2: observables
```

`convert.sh` flags map to sbatch `--export` pairs for you (`--nodes`,
`--out`/`--root`, `--legs`, `--pattern`, `--dry`; unknown args pass
through to sbatch; `SHOWCMD=1` prints the command without submitting).
Never hand-write multi-line `--export=ALL,...` continuations - a trailing
space after `\` silently drops every parameter and the job runs on defaults
(this ate two benchmark submissions).

| step | runs | verdict line |
|---|---|---|
| `convert.sh` | timed conversion matrix (`scripts/submit_convert.sh` + `convert_srun.sbatch`): legs `world:default`, `shard:default`, `world:stripe`, ... | `RESULT backend=... layout=... secs=... GiBps=...` per leg |
| `validate-bitexact.sh` | `scripts/validate_all.sh` -> `bench/epoch-lwfa/validate_conversion.py`: every field/particle axis/grid rtol-0 SDF vs BP5, completeness-gated | `VALIDATION PASSED (all files)` |
| `validate-physics.sh` | `scripts/analyze_physics.sh` -> `analyze_sdf.py` / `sdfstats` + `analyze_openpmd.py` + `compare_analysis.py`: same observables via independent readers, 90 checkpoints | `VALIDATION PASSED: N iteration(s) match within rtol=1e-12` |

Knob cheat-sheet (via `--export=ALL,K=V`):

- convert: `ROOT=` (alias `OUT=`) - leg output root, default `../conv-bench`;
  `LEGS="world:default shard:default"`, `PROBE=1`, `DRY=1`,
  `VALIDATE=1` (gate each leg inline; needs `VALCPUS`/`VALMEM`, default 16x8G -
  normally run the gate separately instead)
- bitexact: `DATA=`, `OPMD=`
- physics: `SDFREADER=sdfr|sdfstats` (sdfstats: C++ MPI-IO streaming, fast,
  flat RAM, drops p95/id_unique -> comparator auto-`--subset`),
  `RESUME=1` (reuse stage JSONs, rerun only the comparison), `FIELDS=`, `RTOL=`

Orion allocation notes (see headers): memory is capped at `cpus-per-task x
mem-per-cpu` (~2 G/core); the streaming analyzers need ~10 GB/task worst
case, so any 8+ CPU layout fits. Never launch the fat backends from
`ccdev` login/dev nodes.

## The rest of the repo

- `src/`, `CMakeLists.txt` -- the converter (what we're benchmarking).
- `scripts/` -- the real job scripts above plus development/diagnostic:
  `make_fixture.py` (synthetic SDFs mirroring production layout, used by
  local e2e), `mpi_probe_diag.sbatch` (one-off MPI-IO probe),
  `build-openpmd.sh` (openPMD-api in-container build).
- `bench/epoch-lwfa/` -- the analysis kit (`analysis_core.py`, the two
  analyzers, validator, comparator - used by the gates) plus deck-era
  development scripts (`make_bench_sdf.py`, `decks/`, `epoch_job.sh`,
  `run_epoch.sh`, `probe_layout.py`, `run_analysis.sh`,
  `run_local_smoke.sh`, `convert_job.sh` [superseded by `submit_convert.sh`]).
- `tests/sdfstats.cpp` -- C++ streaming SDF stats (physics gate backend).
