# sdf2opmd

Fast, physics-validated converter from **EPOCH SDF** dumps
([Self-Describing Format](https://wwarwick.github.io/www-sdf/)) to
**openPMD** (ADIOS2 BP5). One MPI program: streams multi-GB 1D–3D PIC dumps
over MPI-IO into one iteration file per dump (~1 GB/s on Lustre), bit-exact
by construction and provable afterward with the bundled validation gates.
Output reads directly in openpmd-api / openPMD-viewer / yt / VisualPIC /
ParaView.

> **📖 Full documentation — install, conversion walkthrough, data model &
> units, validation, HPC playbook, FAQ:**
> **<https://denisbertini.github.io/sdf2opmd-docs/>**

## 60 seconds

```sh
git clone --recursive https://github.com/denisbertini/sdf2opmd && cd sdf2opmd
ADIOS2_DIR=/path/to/adios2 ./scripts/build-openpmd.sh
cmake -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DopenPMD_DIR=deps/openpmd/lib/cmake/openPMD && cmake --build build -j

./build/sdf2opmd --info -p /path/to/epoch_run -f 0000.sdf        # inspect
mpirun -n 48 ./build/sdf2opmd -p /path/to/epoch_run -o /path/to/series
```

```python
import openpmd_api as io
s = io.Series("/path/to/series", io.Access.read_only)
it = s.iterations[200]                    # key = EPOCH step number
Ex = it.meshes["E"]["x"]                  # Yee stagger in Ex.position
px = it.particles["electron"]["momentum"]["x"]   # u = p/(m_e c) — see docs
```

## Proven

| | |
|---|---|
| bit-exactness | every array vs the SDF originals at rtol 0 — 100/100 files, real LWFA campaign |
| physics invariants | independent readers, both formats, rtol 1e-12 — 100/100 iterations |
| throughput | shards 1058 MB/s · single world 426 · Lustre-striped 267 (striping hurts) |

Campaign report with commands, job history and lessons: [REPORT.md](REPORT.md).

## Repository layout

```
src/                 converter (sdf_file, blockmap, mapping, convert, cli)
tests/               ctest fixture round-trip (independent Python SDF writer)
scripts/             openPMD builder, fixtures, cluster job examples
pipeline/            thin sbatch wrappers used by the campaign
bench/epoch-lwfa/    validators, physics analyzers, real-data deck
```

Docs source for the site above: <https://github.com/denisbertini/sdf2opmd-docs>.

[Self-Describing Format]: https://wwarwick.github.io/www-sdf/
[EPOCH]: https://github.com/epochpic/epoch
[openPMD-api]: https://github.com/openPMD/openPMD-api
