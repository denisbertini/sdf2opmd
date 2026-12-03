#!/usr/bin/env python3
"""LWFA benchmark analysis reading the ORIGINAL EPOCH SDF dumps.

Uses the pure-python EPOCH SDF reader `sdfr` (pip install sdfr). Emits a
JSON report of deterministic per-iteration statistics (grid geometry,
field stats, particle distributions per species) directly comparable with
analyze_openpmd.py output.

Real EPOCH ids (SDF_C >= 1.3) use '/' separators and keep particle
positions inside the point-mesh block ('grid/electron': x, y, z axis
arrays), momenta as 'px/electron', weights as 'weight/electron'; pre-1.3
files use '_' separators and plain point variables. Both are handled.

usage:
    analyze_sdf.py SDF_DIR -o stats_sdf.json [--pattern 'normal_*.sdf']
                     [--fields rho,ex,ey,bz] [--species electron,electront]
                     [--shard k/n]     # task k of n: this process reads
                                       # files k, k+n, k+2n... (srun -n N,
                                       # compare_analysis merges the parts)
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np

from analysis_core import array_stats, grid_stats, particle_stats

try:
    import sdfr
except ImportError:  # pragma: no cover
    sys.exit("the 'sdfr' module is required: pip install sdfr")

# trailing-separator form: 'px/electron' or legacy 'px_electron'
VAR_RE = re.compile(
    r"^(?P<var>px|py|pz|vx|vy|vz|weight|w|x|y|z|id|temperature_[a-z]+)"
    r"[_/](?P<sp>.+)$")

# canonical variable aliases, matching the converter's particleTarget()
VAR_ALIAS = {"weight": "w"}

# SDF datatype -> numpy (matches the validator's mapping)
SDF_NP = {1: "<i4", 2: "<i8", 3: "<f4", 4: "<f8"}


def raw_array(blk, path):
    """Block data via direct file read with 64-bit offsets.

    sdfr materialises block data through int32-buffered np.frombuffer,
    which overflows (negative-offset ValueError) for blocks lying beyond
    2 GiB - routine for EPOCH dumps with hundreds of millions of
    particles. Metadata still comes from sdfr; only the byte slice is
    ours. The Fortran-order reshape matches sdfr's own view exactly, so
    downstream argmax-index semantics stay identical."""
    raw = getattr(blk, "_contents", None)
    np_dt = SDF_NP.get(int(raw.datatype)) if raw is not None else None
    if np_dt is None:
        return np.asarray(blk.data)
    dims = [int(d) for d in (blk.dims or ())]
    n = int(np.prod(dims)) if dims else int(raw.nelements)
    a = np.fromfile(path, dtype=np_dt, count=n,
                    offset=int(raw.data_location))
    if len(dims) > 1:
        a = a.reshape(dims, order="F")
    return a


def raw_grid_axes(blk, path):
    """Grid node arrays (plain mesh): concatenated axes split by dims."""
    raw = getattr(blk, "_contents", None)
    np_dt = SDF_NP.get(int(raw.datatype)) if raw is not None else None
    if np_dt is None:
        return [np.asarray(a) for a in blk.data]
    dims = [int(d) for d in (blk.dims or ())]
    flat = np.fromfile(path, dtype=np_dt, count=int(np.prod(dims)),
                       offset=int(raw.data_location))
    out, off = [], 0
    for d in dims:
        out.append(flat[off:off + d])
        off += d
    return out


def normalize(name):
    return re.sub(r"[^0-9a-zA-Z]", "_", name)


def block_class(b):
    return type(b).__name__


def discover_species(ids, meshes):
    """species -> {var: id}, grouped by the sanitizer-normalized species
    name (same naming the converter gives openPMD particle groups).
    Point-mesh species ids win as group keys: they are untruncated, while
    variable ids are cut at 32 chars and may only carry a prefix."""
    species = {}

    def group_for(rest_norm):
        for g in meshes:
            if g == rest_norm or g.startswith(rest_norm):
                return g
        return rest_norm

    for bid in ids:
        m = VAR_RE.match(str(bid))
        if not m:
            continue
        var = VAR_ALIAS.get(m.group("var"), m.group("var"))
        key = normalize(m.group("sp"))
        if str(bid)[m.end("var")] == "/":
            key = group_for(key)
        species.setdefault(key, {})[var] = bid
    return species


def find_grid_mesh(ids):
    """The general_grid PLAIN_MESH block, preferring EPOCH's modern id."""
    best = None
    for bid, blk in ids.items():
        if block_class(blk) != "BlockPlainMesh":
            continue
        bid = str(bid)
        if bid in ("grid", "general_grid"):
            return blk
        if best is None and not bid.endswith("_mid"):
            best = blk
    return best


def find_species_meshes(ids):
    """normalized species name -> POINT_MESH block (holds x,y,z arrays)."""
    out = {}
    for blk in ids.values():
        if block_class(blk) != "BlockPointMesh":
            continue
        sp = getattr(blk, "species_id", None)
        if sp is not None:
            out[normalize(sp)] = blk
    return out


def positions_from_mesh(mesh, path):
    """Real-valued point meshes store the three position axes contiguously;
    legacy int8 meshes (cell indices) carry no positions. Sliced via
    numpy.fromfile: sdfr's own point-mesh materialisation uses int32
    buffer offsets and overflows beyond 2 GiB (real EPOCH species)."""
    if block_class(mesh) != "BlockPointMesh":
        return None
    raw = getattr(mesh, "_contents", None)
    dt = int(raw.datatype) if raw is not None else -1
    if dt not in (3, 4):  # SDF real4/real8
        return None
    np_dt = {3: np.dtype("<f4"), 4: np.dtype("<f8")}[dt]
    dims = [int(d) for d in mesh.dims][:int(raw.ndims)]
    off = int(raw.data_location)
    axes = []
    for n in dims:
        axes.append(np.fromfile(path, dtype=np_dt, count=n, offset=off))
        off += n * np_dt.itemsize
    axes = [np.asarray(a, dtype=np.float64) for a in axes]
    if len(axes) == 2:  # 2D deck: same zeros-z rule as the openPMD side
        axes.append(np.zeros_like(axes[0]))
    return axes if len(axes) == 3 else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path", help="directory containing .sdf files")
    ap.add_argument("-o", "--out", default="stats_sdf.json")
    ap.add_argument("--pattern", default="*.sdf")
    ap.add_argument("--fields", default="rho,ex,ey,bz")
    ap.add_argument("--species", default="",
                    help="limit species (default: all discovered)")
    ap.add_argument("--shard", default="0/1", metavar="K/N",
                    help="handle files[i] where i %% N == K")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.path, args.pattern)))
    if not files:
        sys.exit(f"no files matching {args.path}/{args.pattern}")
    k, _, n = args.shard.partition("/")
    k, n = int(k), int(n)
    files = files[k::n]

    want_fields = [f for f in args.fields.split(",") if f]
    want_species = [s for s in args.species.split(",") if s]

    report = {"backend": "sdfr", "source": os.path.abspath(args.path),
              "shard": args.shard, "iterations": {}}
    for fname in files:
        f = sdfr.read(fname, derived=False)
        ids = f.id_dict
        step = int(f.Header["step"])
        entry = {"time": float(f.Header["time"]), "dt": None, "grid": None,
                 "fields": {}, "species": {}}

        grid = find_grid_mesh(ids)
        if grid is not None:
            entry["grid"] = grid_stats(raw_grid_axes(grid, fname))

        for fld in want_fields:
            if fld in ids:
                entry["fields"][fld] = array_stats(raw_array(ids[fld], fname))

        dtblk = ids.get("dt")
        if dtblk is not None and block_class(dtblk) == "BlockConstant":
            entry["dt"] = float(np.asarray(dtblk.data).ravel()[0])

        meshes = find_species_meshes(ids)
        species = discover_species(ids, meshes)
        for sp in sorted(species):
            if want_species and sp not in want_species:
                continue
            vs = species[sp]

            def var(v):
                return np.asarray(raw_array(ids[vs[v]], fname))

            pos = None
            mesh = meshes.get(sp)
            if mesh is not None:
                pos = positions_from_mesh(mesh, fname)
            if pos is None and "x" in vs and "y" in vs:
                # legacy x/y/z point variables (pre-1.3 style)
                pos = [var("x"), var("y"),
                       var("z") if "z" in vs else np.zeros_like(var("x"))]
            if pos is None:
                print(f"  note: species '{sp}' has no positions, skipped")
                continue
            if {"px", "py", "pz"} <= set(vs):
                mom = [var(v) for v in ("px", "py", "pz")]
                if not max(float(np.abs(m).max()) for m in mom):
                    print(f"  WARNING: species '{sp}' momentum stored but "
                          f"ALL ZERO (deck/output pathology, not conversion)",
                          flush=True)
            else:
                mom = None
                print(f"  note: species '{sp}' has NO px/py/pz ids: gamma "
                      f"falls back to 1 on both sides", flush=True)
            entry["species"][sp] = particle_stats(
                pos, mom, var("w"),
                var("id") if "id" in vs else None)

        if str(step) in report["iterations"]:
            sys.exit(f"duplicate step {step} across files "
                     f"({args.pattern}); convert output-block files "
                     f"separately")
        report["iterations"][str(step)] = entry
        print(f"step {step}: t={entry['time']:.6e} "
              f"fields={len(entry['fields'])} "
              f"species={ {s: e['n'] for s, e in entry['species'].items()} }",
              flush=True)  # redirected stdout is block-buffered: without
                           # this, shards stay silent until they exit

    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
