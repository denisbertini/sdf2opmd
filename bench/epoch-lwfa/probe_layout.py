#!/usr/bin/env python3
"""Dump what sdfr and openpmd-api actually expose for ONE real dump.

Debug aid for the physics analyzers: real EPOCH naming/structure differs
from the synthetic fixtures the analyzers were developed against, so this
prints the raw inventory (header, id_dict, bp series contents) that the
analyzers have to key off. Output is a few hundred lines of text.

usage (inside the container, on a compute node):
    probe_layout.py PATH/0010.sdf [PATH/../opmd]
"""
import os
import sys

import numpy as np


def brief(b):
    """Metadata of one sdfr block, without reading big arrays."""
    dims = getattr(b, "dims", None)
    dtype = getattr(b, "dtype", None)
    val = ""
    if dims is not None and int(np.prod(dims)) <= 8:
        try:
            val = " value=" + repr(np.asarray(b.data).ravel()[:8])
        except Exception as exc:  # noqa: BLE001
            val = f" <data: {exc}>"
    return (f"type={type(b).__name__} name={getattr(b, 'name', None)!r} "
            f"dims={dims} dtype={dtype}{val}")


def probe_sdf(path):
    import sdfr
    print(f"sdfr module: {getattr(sdfr, '__file__', '?')} "
          f"version={getattr(sdfr, '__version__', '?')}")
    try:
        import sdfr._commit_info as ci
        print("sdfr commit:", {k: v for k, v in vars(ci).items()
                               if not k.startswith("_")})
    except Exception:
        pass

    f = sdfr.read(path, derived=False)
    print(f"\n== SDFData public attrs ==\n  "
          f"{[a for a in dir(f) if not a.startswith('_')]}")

    print("\n== Header ==")
    for k, v in f.Header.items():
        print(f"  {str(k)!r}: {str(v)[:100]}")

    ids = f.id_dict
    print(f"\n== id_dict: {len(ids)} keys ==")
    for k in sorted(map(str, ids))[:400]:
        print(f"  {k!r}: {brief(ids[k])}")
    if len(ids) > 400:
        print(f"  ... {len(ids) - 400} more")

    try:
        print(f"\n== name_dict keys == {sorted(map(str, f.name_dict))[:200]}")
    except Exception:
        pass


def probe_bp(path):
    os.environ.setdefault("OPENPMD_DEFER_ITERATION_PARSING", "1")
    import openpmd_api as opmd
    print(f"\nopenpmd-api version: {opmd.__version__}")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from analyze_openpmd import open_series  # same discovery as analyzer
    series = open_series(path)
    steps = sorted(int(s) for s in series.iterations)
    print(f"open_series() found {len(steps)} iterations: "
          f"{steps[:5]} ... {steps[-3:]}")

    for step in (steps[0], steps[-1]):
        it = series.iterations[step]
        if hasattr(it, "open"):
            it.open()
        print(f"\n== iteration {step} ==")
        print(f"  time={it.time!r} time_SI={it.time_unit_SI!r}")
        print(f"  contains_attribute('dt')={it.contains_attribute('dt')} "
              f"it.dt={it.dt!r}")
        print(f"  iteration attributes: {list(it.attributes)}")
        for name in ("sdf_source", "sdf_step"):
            if it.contains_attribute(name):
                print(f"  {name} = {it.get_attribute(name)!r}")
        print(f"  meshes: {list(it.meshes)}")
        for mname, mesh in it.meshes.items():
            comps = [str(c) for c in mesh]
            print(f"  mesh {mname!r}: components={comps} "
                  f"shape={[mesh[c].shape for c in mesh]}")
            print(f"      attrs={list(mesh.attributes)}")
            if mesh.contains_attribute("gridGlobalOffset"):
                print(f"      offset={list(mesh.grid_global_offset)} "
                      f"spacing={list(mesh.grid_spacing)} "
                      f"labels={list(mesh.axis_labels)}")
        print(f"  particles: {list(it.particles)}")
        for sp, e in it.particles.items():
            print(f"  species {sp!r}: "
                  f"{{{', '.join(f'{r}: {list(e[r])}' for r in e)}}}")


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print(f"probe: sdf={sys.argv[1]} bp={sys.argv[2] if len(sys.argv) > 2 else '-'}")
    probe_sdf(sys.argv[1])
    if len(sys.argv) > 2:
        probe_bp(sys.argv[2])


if __name__ == "__main__":
    main()
