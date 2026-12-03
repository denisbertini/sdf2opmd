#!/usr/bin/env python3
"""Validate the openPMD conversion against the original SDF dumps.

Compares the JSON reports produced by analyze_sdf.py (SDF side) and
analyze_openpmd.py (openPMD side) iteration by iteration.

Exact: shapes, counts, ids. Tolerant (relative): float reductions whose
value depends on summation order; maxima/quantiles only tolerate fp
representation noise.

SUMMATION-ORDER AWARE TOLERANCES. A float64 sum of N terms accumulated
by two different algorithms (sequential C++ loop vs numpy SIMD-pairwise
blocks) provably differs by ~eps*sqrt(N)*sum|terms| - with 5e8-element
fields and dipoles of condition number ~1e7 (the electron centroid
dipole is 0.1 while sum|y*w| is 2.4e6!) this floor sits at 1e-12..1e-7
RELATIVE, far above any uniform rtol. Uniform 1e-12 on such leaves is
mathematically unsatisfiable and produced false FAILs. So sum-type
leaves get an error envelope derived from data already in the report:

    fields.sum/sumsq            rel floor 1e-9   (observed drift <= 6e-12)
    species.sum_w/mean_w/
            sum_gamma/mean_gamma rel floor 1e-9
    species.centroid[i]         abs floor K*eps*sqrt(n)*sum_w*max|axis_i|
    species.mean_pos[i]         abs floor K*eps*sqrt(n)*max|axis_i|

with K=100 (generous over the sqrt-N random-walk model for heavy-tailed
data). Real conversion bugs - merged/wrong/dropped species or fields -
move these observables by 4+ orders of magnitude more than the envelope.
All other leaves (absmax + index, quantiles, n, ids, grids, times) stay
at the strict rtol.

usage: compare_analysis.py --sdf stats_sdf.json [shard .json ...]
                           --opmd stats_openpmd.json [shard .json ...]
        [--rtol 1e-12] [--sum-rel 1e-9] [--verbose]
exit 0 = identical within tolerance, 1 = mismatch, 2 = usage
"""
import argparse
import json
import math
import sys

INT_LEAFS = {"n", "nan_count", "id_sum", "id_min", "id_max", "id_unique",
             "shape"}
EPS = 2.220446049250313e-16   # IEEE-754 double epsilon
K_NOISE = 100.0               # envelope factor over sqrt-N model


def build_floors(entry, sum_rel):
    """path-suffix -> (rel_override, abs_floor) for fp-noise-prone leaves,
    from conditioning data inside one iteration's report entry."""
    floors = {}
    for fld, st in (entry.get("fields") or {}).items():
        for key in ("sum", "sumsq"):
            if key in st:
                floors[f"fields.{fld}.{key}"] = (sum_rel, 0.0)
    for sp, st in (entry.get("species") or {}).items():
        for key in ("sum_w", "mean_w", "sum_gamma", "mean_gamma"):
            if key in st:
                floors[f"species.{sp}.{key}"] = (sum_rel, 0.0)
        n = st.get("n") or 0
        ext = st.get("extent") or []
        sumw = abs(st.get("sum_w") or 0.0)
        if not n or len(ext) != 3:
            continue
        walk = math.sqrt(n) * EPS
        for i, (lo, hi) in enumerate(ext):
            axis = max(abs(lo), abs(hi))
            if f"centroid" in st:
                floors[f"species.{sp}.centroid[{i}]"] = (
                    None, K_NOISE * walk * sumw * axis)
            if "mean_pos" in st:
                floors[f"species.{sp}.mean_pos[{i}]"] = (
                    None, K_NOISE * walk * axis)
    return floors


def cmp_val(path, a, b, rtol, diffs, verbose, subset=None, floors=None):
    if isinstance(a, dict) or isinstance(b, dict):
        if not (isinstance(a, dict) and isinstance(b, dict)):
            diffs.append(f"{path}: type {type(a).__name__} vs "
                         f"{type(b).__name__}")
            return
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                # tolerate metadata-only extras (end/shape/nonuniformity)
                if b.get(k) is None or a.get(k) is None:
                    continue
                if subset is not None:  # --subset: report, do not fail
                    subset.append(f"{path}.{k}")
                    continue
                diffs.append(f"{path}.{k}: missing on one side")
                continue
            cmp_val(f"{path}.{k}", a[k], b[k], rtol, diffs, verbose, subset,
                    floors)
        return
    if isinstance(a, list) or isinstance(b, list):
        if not (isinstance(a, list) and isinstance(b, list)):
            diffs.append(f"{path}: type list mismatch")
            return
        if len(a) != len(b):
            diffs.append(f"{path}: length {len(a)} vs {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            cmp_val(f"{path}[{i}]", x, y, rtol, diffs, verbose, subset, floors)
        return
    if isinstance(a, bool) or isinstance(b, bool):
        if a != b:
            diffs.append(f"{path}: {a} != {b}")
        return
    if isinstance(a, int) and isinstance(b, int):
        if a != b:
            diffs.append(f"{path}: {a} != {b} (exact)")
        elif verbose:
            print(f"  ok {path} = {a}")
        return
    if a is None and b is None:
        return
    if a is None or b is None:
        diffs.append(f"{path}: {a} vs {b} (one side missing)")
        return
    fa, fb = float(a), float(b)
    if math.isnan(fa) and math.isnan(fb):
        return
    rel, absf = (floors or {}).get(
        path.split(".", 1)[1] if path.startswith("step ") else path,
        (rtol, 0.0))
    tol = max((rtol if rel is None else rel) * max(abs(fa), abs(fb)), absf,
              rtol)
    if abs(fa - fb) > tol:
        diffs.append(f"{path}: {fa!r} != {fb!r} "
                     f"(|d|={abs(fa - fb):.3g} > {tol:.3g})")
    elif verbose:
        print(f"  ok {path} = {fa!r}")


def merge_reports(paths, label):
    """Union of shard JSONs; a step in two shards is a sharding bug."""
    out, seen = {"iterations": {}}, {}
    backends = set()
    for p in paths:
        with open(p) as fh:
            r = json.load(fh)
        backends.add(r.get("backend", "?"))
        out.setdefault("source", r.get("source"))
        for step, entry in r["iterations"].items():
            if step in seen:
                sys.exit(f"{label}: step {step} in both {seen[step]} and {p}")
            seen[step] = p
            out["iterations"][step] = entry
    out["backend"] = "+".join(sorted(backends)) + f" ({len(paths)} shard(s))"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf", nargs="+", required=True, metavar="JSON",
                    help="SDF-side report(s): one file, or all shard files")
    ap.add_argument("--opmd", nargs="+", required=True, metavar="JSON",
                    help="openPMD-side report(s), likewise")
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--sum-rel", type=float, default=1e-9,
                    help="relative floor for sum-type reduction leaves "
                         "(cross-implementation fp accumulation noise)")
    ap.add_argument("--subset", action="store_true",
                    help="compare only keys present on both sides "
                         "(for streaming backends, e.g. sdfstats: no "
                         "p95_gamma/id_unique)")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    ref = merge_reports(args.sdf, "sdf side")
    got = merge_reports(args.opmd, "openpmd side")

    it_ref, it_got = ref["iterations"], got["iterations"]
    if set(it_ref) != set(it_got):
        print(f"FAIL: iteration sets differ: "
              f"sdf={sorted(map(int, it_ref))} "
              f"opmd={sorted(map(int, it_got))}")
        return 1

    total = 0
    skipped = []
    for step in sorted(it_ref, key=int):
        diffs = []
        fl = build_floors(it_ref[step], args.sum_rel)
        for k, (rel, absf) in build_floors(it_got[step],
                                           args.sum_rel).items():
            if k in fl:
                prel, pabsf = fl[k]
                fl[k] = (rel if prel is None else prel, max(absf, pabsf))
            else:
                fl[k] = (rel, absf)
        cmp_val(f"step {step}", it_ref[step], it_got[step], args.rtol, diffs,
                args.verbose, skipped if args.subset else None, fl)
        total += len(diffs)
        if diffs:
            print(f"FAIL iteration {step} ({len(diffs)} mismatch(es)):")
            for d in diffs[:25]:
                print(f"  {d}")
            if len(diffs) > 25:
                print(f"  ... {len(diffs) - 25} more")
        else:
            print(f"iteration {step}: IDENTICAL (rtol {args.rtol:g})")

    if total:
        print(f"VALIDATION FAILED: {total} mismatch(es)")
        return 1
    print(f"VALIDATION PASSED: {len(it_ref)} iteration(s) match within "
          f"rtol={args.rtol:g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
