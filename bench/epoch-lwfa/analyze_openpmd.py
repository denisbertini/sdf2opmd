#!/usr/bin/env python3
"""LWFA benchmark analysis reading the CONVERTED openPMD series.

Uses `openpmd_api` (pip install openpmd-api). Produces the same JSON
structure as analyze_sdf.py from the original SDF dumps, so
compare_analysis.py can validate the conversion.

Memory: all reductions are fed by fixed-size chunks (particles sliced
[start]:[start+count], fields sliced along axis 0), so no whole-array
buffer ever exists. The two order/exactness-sensitive statistics
(p95_gamma, id_unique) are kept exact by concatenating only the gamma
(float64) and id (int64) streams - chunkwise concat reproduces the full
arrays bitwise, so these observables remain exactly comparable to the
SDF side at rtol=1e-12 without loading positions/momenta. Worst case
(537M particles): ~2 x 4.3 GB concatenated + ~0.6 GB chunk buffers
=> ~10 GB per task, any Slurm layout works.

usage:
    analyze_openpmd.py SERIES_DIR -o stats_openpmd.json \
        [--fields rho,ex,ey,bz] [--species electron,electront] \
        [--chunk-particles N] [--chunk-field-elems N]

SERIES_DIR is the output directory passed to sdf2opmd -o (contains
simData_*.bp) or a single *.bp directory.
"""
import argparse
import json
import os
import re
import sys

import numpy as np

from analysis_core import grid_stats

# 90-iteration series: eager metadata parsing OOM-killed steps on Orion.
# Must be set BEFORE openpmd_api import; iterations are opened one by one.
os.environ.setdefault("OPENPMD_DEFER_ITERATION_PARSING", "1")

try:
    import openpmd_api as opmd
except ImportError:  # pragma: no cover
    sys.exit("the 'openpmd_api' module is required: pip install openpmd-api")


def access_read_only():
    for name in ("READ_ONLY", "read_only"):
        acc = getattr(opmd.Access, name, None)
        if acc is not None:
            return acc
    raise RuntimeError("cannot find read-only access enum in openpmd_api")


def open_series(path):
    """Accept a series directory (auto-detect pattern) or exact pattern."""
    if os.path.isdir(path):
        cands = sorted(f for f in os.listdir(path) if f.endswith(".bp"))
        if not cands:
            sys.exit(f"no .bp found under {path}")
        first = cands[0]
        if "%T" in first or "%0" in first:  # already a pattern
            base = path
        else:  # rebuild file-based pattern: simData_0001.bp -> %04T
            m = re.search(r"(\d+)", first)
            if m:
                digits = m.group(1)
                pat = first[:m.start()] + f"%0{len(digits)}T" + first[m.end():]
                base = os.path.join(path, pat)
            else:
                base = os.path.join(path, first)
        return opmd.Series(base, access_read_only())
    return opmd.Series(path, access_read_only())


def iterate_particles(it):
    """Yield (name, species) across openpmd-api binding versions."""
    cont = it.particles
    if hasattr(cont, "items"):
        yield from cont.items()
        return
    for item in cont:
        if isinstance(item, tuple) and len(item) == 2:
            yield item
        else:  # iteration yields names only
            yield item, cont[item]


def read_chunk(series, rc, offset, extent):
    """Load one chunk, flush its engine request, return owned numpy view."""
    fut = rc.load_chunk(list(offset), list(extent))
    series.flush()
    return np.array(fut)


class FieldStream:
    """array_stats() computed from axis-0 slabs. Slabs follow C order, so
    absmax first-occurrence and first-NaN semantics reproduce numpy exactly:
    full-array np.argmax returns the FIRST NaN flat index when any NaN is
    present, else the first occurrence of the max (NaN never substituted -
    sum/sumsq keep NaN-poisoning semantics identical to analysis_core)."""

    def __init__(self, shape):
        self.shape = list(shape)
        self.inner = int(np.prod(self.shape[1:])) if len(self.shape) > 1 \
            else 1
        self.sum = 0.0
        self.sumsq = 0.0
        self.nan = 0
        self.best = -np.inf
        self.best_flat = 0
        self.nanhit = False
        self.done = 0

    def update(self, block):
        rows = block.shape[0]
        a = block.reshape(-1, self.inner)
        base_flat = self.done * self.inner
        self.sum += float(a.sum(dtype=np.float64))
        self.sumsq += float(np.multiply(a, a, dtype=np.float64)
                            .sum(dtype=np.float64))
        self.nan += int(np.isnan(a).sum())
        ab = np.abs(a)
        flat = int(ab.argmax(axis=None))
        lm = float(ab.reshape(-1)[flat])
        if self.nanhit:
            pass                      # first NaN already recorded, beats all
        elif np.isnan(lm):            # this slab holds the first NaN (argmax
            self.nanhit = True        # returns it), max semantics now fixed
            self.best = lm
            self.best_flat = base_flat + flat
        elif lm > self.best:          # strict: keep first occurrence
            self.best = lm
            self.best_flat = base_flat + flat
        self.done += rows

    def result(self):
        return {
            "shape": self.shape,
            "sum": self.sum,
            "absmax": self.best if self.best != -np.inf else 0.0,
            "absmax_index": [int(i) for i in
                             np.unravel_index(self.best_flat, self.shape)],
            "sumsq": self.sumsq,
            "nan_count": self.nan,
        }


class SpeciesStream:
    """particle_stats() fed by particle chunks. Same acceptance rules and
    same float64 expressions as analysis_core.particle_stats: per-element
    gamma arithmetic is bitwise order-free, so concatenating chunk gammas
    rebuilds the full array exactly -> p95_gamma identical; ids likewise
    -> id_unique identical. Sum reductions accumulate per chunk (pairwise
    grouping differs from one big np.sum by ~1 ulp; rtol 1e-12 covers it).
    """

    def __init__(self, has_mom):
        self.mom = has_mom
        self.n = 0
        self.sumw = 0.0
        self.cen = [0.0, 0.0, 0.0]
        self.sumg = 0.0
        self.maxg = 1.0 if not has_mom else -np.inf
        self.maxp = 0.0
        self.ext = [[np.inf, -np.inf] for _ in range(3)]
        self.idsum = 0
        self.idmin = None
        self.idmax = None
        self.has_ids = False
        self.gammas = []   # float64 chunk views, concatenated at the end
        self.ids = []      # int64 chunk views

    def update(self, pos, mom, w, ids):
        n = w.size
        if not n:
            return
        self.n += int(n)
        self.sumw += float(w.sum(dtype=np.float64))
        for d in range(3):
            self.cen[d] += float((pos[d] * w).sum(dtype=np.float64))
            mn, mx = float(pos[d].min()), float(pos[d].max())
            if mn < self.ext[d][0]:
                self.ext[d][0] = mn
            if mx > self.ext[d][1]:
                self.ext[d][1] = mx
        if self.mom:
            # exact expression order of analysis_core.particle_stats
            g = np.sqrt(1.0 + mom[0] * mom[0] + mom[1] * mom[1]
                        + mom[2] * mom[2])
            self.gammas.append(g)
            p = np.sqrt(mom[0] * mom[0] + mom[1] * mom[1] + mom[2] * mom[2])
            self.maxp = max(self.maxp, float(p.max()))
            self.sumg += float(g.sum(dtype=np.float64))
            self.maxg = max(self.maxg, float(g.max()))
        else:
            self.sumg += float(n)  # gamma == 1 per particle, exact
        if ids is not None:
            self.has_ids = True
            ii = ids.astype(np.int64)
            self.ids.append(ii)
            self.idsum += int(ii.sum())
            mn, mx = int(ii.min()), int(ii.max())
            self.idmin = mn if self.idmin is None else min(self.idmin, mn)
            self.idmax = mx if self.idmax is None else max(self.idmax, mx)

    def result(self):
        n = self.n
        inv = 1.0 / n if n else 0.0
        out = {
            "n": n,
            "momentum": self.mom,
            "max_p": self.maxp if self.mom else None,
            "sum_w": self.sumw,
            "mean_w": self.sumw * inv,
            "centroid": self.cen,
            "mean_pos": [c / self.sumw if self.sumw else 0.0 for c in self.cen],
            "mean_gamma": self.sumg * inv,
            "max_gamma": self.maxg if self.maxg != -np.inf else 0.0,
            "sum_gamma": self.sumg,
            "extent": [[e[0] if e[1] > e[0] else 0.0,
                        e[1] if e[1] > e[0] else 0.0] for e in self.ext],
        }
        if self.mom:
            gcat = np.concatenate(self.gammas) if self.gammas \
                else np.zeros(0, dtype=np.float64)
            out["p95_gamma"] = float(np.quantile(gcat, 0.95)) if n else 0.0
            del gcat
        else:
            out["p95_gamma"] = 1.0 if n else 0.0
        if self.has_ids:
            icat = np.concatenate(self.ids)
            out["id_sum"] = self.idsum
            out["id_min"] = self.idmin or 0
            out["id_max"] = self.idmax or 0
            out["id_unique"] = int(np.unique(icat).size)
            del icat
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("-o", "--out", default="stats_openpmd.json")
    ap.add_argument("--fields", default="rho,ex,ey,bz")
    ap.add_argument("--species", default="")
    ap.add_argument("--shard", default="0/1", metavar="K/N",
                    help="analyze iterations[i] where i %% N == K")
    ap.add_argument("--chunk-particles", type=int, default=8 << 20,
                    help="particles per streaming chunk (default 8 Mi)")
    ap.add_argument("--chunk-field-elems", type=int, default=8 << 20,
                    help="field elements per streaming chunk")
    args = ap.parse_args()

    series = open_series(args.path)
    want_fields = [f for f in args.fields.split(",") if f]
    want_species = [s for s in args.species.split(",") if s]
    k, _, n = args.shard.partition("/")
    k, n = int(k), int(n)

    # EPOCH field id -> openPMD (record, component); see src/mapping.cpp
    field_map = {"ex": ("E", "x"), "ey": ("E", "y"), "ez": ("E", "z"),
                 "bx": ("B", "x"), "by": ("B", "y"), "bz": ("B", "z"),
                 "jx": ("J", "x"), "jy": ("J", "y"), "jz": ("J", "z")}
    scalar = opmd.Record_Component.SCALAR

    report = {"backend": "openpmd_api", "source": os.path.abspath(args.path),
              "shard": args.shard, "iterations": {}}
    all_steps = sorted(int(s) for s in series.iterations)
    for idx, step in enumerate(all_steps):
        if idx % n != k:
            continue
        it = series.iterations[step]
        if hasattr(it, "open"):
            it.open()  # deferred parsing: metadata is empty until opened
        entry = {"time": float(it.time),
                 "dt": float(it.get_attribute("sdf_dt"))
                 if it.contains_attribute("sdf_dt") else None,
                 "grid": None, "fields": {}, "species": {}}

        # grid geometry: exact SDF node axes, kept as array attributes
        for name, mesh in it.meshes.items():
            if mesh.contains_attribute("gridGlobalOffset"):
                axes = []
                for lbl in mesh.axis_labels:
                    key = f"sdf_axis_{lbl}"
                    if mesh.contains_attribute(key):
                        axes.append(np.asarray(
                            mesh.get_attribute(key), dtype=np.float64))
                if axes:
                    entry["grid"] = grid_stats(axes)
                else:
                    entry["grid"] = {
                        "origin": [float(v) for v in mesh.grid_global_offset],
                        "spacing": [float(v) for v in mesh.grid_spacing],
                        "end": None, "shape": None, "nonuniformity": None}
                break
        # mesh-less dumps: the converter stamps the exact axes on the
        # iteration instead (mirrors analyze_sdf's grid handling)
        if entry["grid"] is None and it.contains_attribute(
                "sdf_axis_labels"):
            labels = [str(s) for s in it.get_attribute("sdf_axis_labels")]
            axes = [np.asarray(it.get_attribute(f"sdf_axis_{lbl}"),
                               dtype=np.float64)
                    for lbl in labels
                    if it.contains_attribute(f"sdf_axis_{lbl}")]
            if axes:
                entry["grid"] = grid_stats(axes)

        # ---- fields: axis-0 slab streaming, one live slab at a time ----
        for f in want_fields:
            rec, comp = field_map.get(f, (f, None))
            rc = None
            if rec in it.meshes:
                mrec = it.meshes[rec]
                if comp is not None and comp in mrec:
                    rc = mrec[comp]
                elif scalar in mrec:
                    rc = mrec[scalar]
            elif f in it.meshes and scalar in it.meshes[f]:
                rc = it.meshes[f][scalar]  # scalar record named by SDF id
            if rc is None:
                continue
            shape = [int(s) for s in rc.shape]
            inner = int(np.prod(shape[1:])) if len(shape) > 1 else 1
            rows = max(1, args.chunk_field_elems // max(inner, 1))
            acc = FieldStream(shape)
            off0 = 0
            while off0 < shape[0]:
                cnt = min(rows, shape[0] - off0)
                block = read_chunk(series, rc,
                                   [off0] + [0] * (len(shape) - 1),
                                   [cnt] + shape[1:])
                acc.update(np.asarray(block, dtype=np.float64))
                off0 += cnt
            entry["fields"][f] = acc.result()

        # ---- particles: chunk streaming per species ----
        for sp, e in iterate_particles(it):
            if want_species and sp not in want_species:
                continue
            # same acceptance rules as analyze_sdf: positions x,y (+z if
            # 3D) and a weighting are required; momentum is all-or-none so
            # gamma is computed identically on both sides
            if "position" not in e or "x" not in e["position"] \
                    or "y" not in e["position"] \
                    or "weighting" not in e \
                    or scalar not in e["weighting"]:
                print(f"  note: species '{sp}' incomplete, skipped",
                      flush=True)
                continue
            pos_r = [e["position"]["x"], e["position"]["y"]]
            has_z = "z" in e["position"]
            if has_z:
                pos_r.append(e["position"]["z"])
            mom_r = [e["momentum"][c] for c in "xyz"] \
                if "momentum" in e and all(c in e["momentum"] for c in "xyz") \
                else []
            if not mom_r:
                print(f"  note: species '{sp}' has NO momentum record: "
                      f"gamma falls back to 1 on both sides", flush=True)
            w_r = e["weighting"][scalar]
            id_r = e["id"][scalar] if "id" in e and scalar in e["id"] else None
            total = int(w_r.shape[0])
            acc = SpeciesStream(bool(mom_r))
            off = 0
            while off < total:
                cnt = min(args.chunk_particles, total - off)
                pos = [np.asarray(read_chunk(series, r, [off], [cnt]),
                                  dtype=np.float64) for r in pos_r]
                if not has_z:  # 2D: same zeros-z rule as analyze_sdf
                    pos.append(np.zeros_like(pos[0]))
                mom = [np.asarray(read_chunk(series, r, [off], [cnt]),
                                  dtype=np.float64) for r in mom_r] or None
                w = np.asarray(read_chunk(series, w_r, [off], [cnt]),
                               dtype=np.float64)
                ids = read_chunk(series, id_r, [off], [cnt]) \
                    if id_r is not None else None
                acc.update(pos, mom, w, ids)
                off += cnt
            entry["species"][sp] = acc.result()
            if mom_r and acc.maxp == 0.0:
                print(f"  WARNING: species '{sp}' momentum stored but ALL "
                      f"ZERO (deck/output pathology, not conversion)",
                      flush=True)

        report["iterations"][str(step)] = entry
        print(f"step {step}: t={entry['time']:.6e} "
              f"fields={len(entry['fields'])} "
              f"species={ {s: e['n'] for s, e in entry['species'].items()} }",
              flush=True)
        if hasattr(it, "close"):
            it.close()  # releases per-iteration engine buffers

    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
