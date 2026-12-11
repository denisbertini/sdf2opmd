# sdf2opmd

[![docs](https://img.shields.io/badge/docs-sdf2opmd--docs-blue)](https://denisbertini.github.io/sdf2opmd-docs/) [![License: GPL-3.0-only](https://img.shields.io/badge/License-GPL--3.0--only-blue.svg)](LICENSE) [![release](https://img.shields.io/github/v/tag/denisbertini/sdf2opmd?label=release&sort=semver)](https://github.com/denisbertini/sdf2opmd/tags) [![OpenSSF Scorecard](https://api.securityscorecards.dev/projects/github.com/denisbertini/sdf2opmd/badge)](https://securityscorecards.dev/#/?repository=github.com%2Fdenisbertini%2Fsdf2opmd)

**sdf2opmd converts [EPOCH](https://github.com/epochpic/epoch) output files
(`.sdf`) into the standard [openPMD](https://www.openpmd.org) format
(ADIOS2 BP5).** After that, any openPMD tool can read your runs:
openpmd-api, openPMD-viewer, yt, VisualPIC, ParaView.

It is one MPI program for big runs: it reads multi-GB 1D–3D dumps with many
ranks at once and writes one output file per dump (~1 GB/s on Lustre). It
changes no numbers — and it ships with test programs that **prove** the
output matches the input.

> **📖 Full documentation (install, step-by-step conversion, units, tests,
> cluster guide): <https://denisbertini.github.io/sdf2opmd-docs/>**

## Get started

```sh
git clone --recursive https://github.com/denisbertini/sdf2opmd && cd sdf2opmd
ADIOS2_DIR=/path/to/adios2 ./scripts/build-openpmd.sh
cmake -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DopenPMD_DIR=deps/openpmd/lib/cmake/openPMD && cmake --build build -j

./build/sdf2opmd --info -p /path/to/epoch_run -f 0000.sdf      # look first
mpirun -n 48 ./build/sdf2opmd -p /path/to/epoch_run -o /path/to/series
```

```python
import openpmd_api as io
s = io.Series("/path/to/series", io.Access.read_only)   # the folder
it = s.iterations[200]                                  # EPOCH step number
Ex = it.meshes["E"]["x"]
px = it.particles["electron"]["momentum"]["x"]   # u = p/(m_e c), see docs
```

Docs source (the site above): <https://github.com/denisbertini/sdf2opmd-docs>.

## License

GPL-3.0-only — see [LICENSE](LICENSE). Copyright (c) 2026 Denis Bertini.

[EPOCH]: https://github.com/epochpic/epoch
[openPMD]: https://www.openpmd.org
