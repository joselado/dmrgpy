"""The comparisons of the size ladder (ladder.py), from its .npz files
only. Every error is in units of the peak of the reference curve, on the
fixed grid of ladder.py, in three measures: the whole curve, the curve
below a cut in |w| (default 0.1, the measure of M3 in mps_gpu_plan.md)
and the zero-bias value alone.

usage:
    python ladder_compare.py [FOLDER] [--below 0.1] [--b B] [--json]

    FOLDER   the folder of the .npz files (default runs)
    --below  the cut of the second measure
    --b      recompute every curve from the stored poles with this
             broadening (nrgspectral.curve at the T of the run) instead of
             reading the stored curves at b = 0.5; the numbers of the
             plan's section 8 (0.42% and 0.40%) were read at b = 0.6
    --json   one JSON line per comparison as well

What it prints, per cluster (size, model, seed, T, z) and tip:

1. The exact route against keep: per keep (and store, and number of
   tips, so that a lean and a disk run of the same keep are both shown)
   ecut_next of shell 1, A(0), the time and the three errors against the
   largest keep; then the pairwise matrix between all keeps of the
   whole-curve error and of the error below the cut. The matrix is what
   separates a floor from a reference that is itself off: if 10000
   against 14000 is as large as both against 20000, the curve moves
   with keep, and if it is small while both are 0.4% off 20000, the
   largest keep is the odd one.
2. The head route against the exact one: per (maxm, keep) the sector of
   the head, chi, the three errors of the joined curve (tail and TASK)
   against the exact route at the largest keep, the same against the
   exact route at the same keep when there is one, the error of the tail
   alone below w_join/2 (the measure of M2) and the certificates
   (basis_change, handover_change, ecut_next_min, task_missing,
   converged).
"""

import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(folder):
    runs = []
    for f in sorted(glob.glob(os.path.join(folder, "*.npz"))):
        if ".tmp" in os.path.basename(f):
            continue
        z = np.load(f)
        meta = json.loads(str(z["meta"]))
        arr = {k: z[k] for k in z.files if k != "meta"}
        runs.append((meta, arr))
    return runs


def tips_of(arr, prefix=""):
    return sorted(k[len(prefix) + 2:] for k in arr
                  if k.startswith(prefix + "A_"))


def curve_of(meta, arr, key, prefix="", b=None):
    if b is None:
        return arr[prefix + "A_" + key]
    from dmrgpy import nrgspectral
    return nrgspectral.curve(arr["es"], arr[prefix + "om_" + key],
                             arr[prefix + "w_" + key], T=meta["T"], b=b)


def errors(A, ref, es, below):
    peak = float(np.max(np.abs(ref)))
    d = np.abs(A - ref)/peak
    i0 = int(np.argmin(np.abs(es)))
    return dict(whole=float(d.max()),
                below=float(d[np.abs(es) < below].max()),
                zero=float(d[i0]))


def group_key(meta):
    return (meta["ns"], meta["model"], meta["seed"], meta["T"], meta["z"])


def pct(x):
    return "   -   " if x is None else "%6.2f%%" % (100.0*x)


def label(meta):
    return "%d%s%s" % (meta["keep"], "d" if meta.get("store") == "disk"
                       else ("f" if meta.get("store") == "full" else ""),
                       "" if len(meta.get("tips", [])) != 1 else "'")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("folder", nargs="?", default="runs")
    p.add_argument("--below", type=float, default=0.1)
    p.add_argument("--b", type=float, default=None)
    p.add_argument("--json", action="store_true")
    a = p.parse_args()
    if a.b is not None:
        sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "src"))
    runs = [r for r in load(a.folder) if "error" not in r[0]]
    exact, head = {}, {}
    for meta, arr in runs:
        (exact if meta["route"] == "exact" else head).setdefault(
            group_key(meta), []).append((meta, arr))
    out = []
    print("errors in units of the peak of the reference; below = |w| < %g; "
          "b = %s; keep labels: d disk store, ' one tip"
          % (a.below, "0.5 (stored)" if a.b is None else a.b))
    for g in sorted(set(exact) | set(head)):
        ns, model, seed, T, z = g
        ex = sorted(exact.get(g, []),
                    key=lambda r: (r[0]["keep"], r[0].get("store", ""),
                                   -len(r[0].get("tips", []))))
        print("\n=== %s, %d orbitals, seed %d, T %g, z %g ===" % (
            model, ns, seed, T, z))
        if ex:
            c = ex[0][0]["cluster"]
            print("cluster: %d states, no %d, mu %.5f, ground %s, edges "
                  "+%.4g/%.4g" % (c["nstates"], c["no"], c["mu"],
                                  c["ground"], c["add_edge"],
                                  c["removal_edge"]))
        refs = {}
        keys = sorted(set().union(*[tips_of(arr) for _, arr in ex])) \
            if ex else []
        for key in keys:
            rows = [(m, arr) for m, arr in ex if "A_" + key in arr]
            if not rows:
                continue
            es = rows[0][1]["es"]
            mref, aref = rows[-1]
            ref = curve_of(mref, aref, key, b=a.b)
            refs[key] = (mref, ref, {m["keep"]: (m, arr) for m, arr in rows})
            i0 = int(np.argmin(np.abs(es)))
            print("\n-- exact route, %s, against keep %s --" % (key,
                                                               label(mref)))
            print("  keep     ecut1    A(0)     time   whole    below "
                  "   zero")
            Acur = []
            for m, arr in rows:
                A = curve_of(m, arr, key, b=a.b)
                Acur.append(A)
                e = errors(A, ref, es, a.below)
                ec = m.get("ecut_next") or [None, None]
                print("  %-7s %6s %8.4f %7.0fs %s %s %s" % (
                    label(m), "-" if len(ec) < 2 or ec[1] is None
                    else "%.2f" % ec[1], A[i0], m["time"], pct(e["whole"]),
                    pct(e["below"]), pct(e["zero"])))
                out.append(dict(kind="exact_vs_largest", group=g, tip=key,
                                keep=m["keep"], store=m.get("store"),
                                ref_keep=mref["keep"], **e))
            if len(rows) > 2:
                labs = [label(m) for m, _ in rows]
                for name, sel in (("whole", None), ("below", a.below)):
                    print("  pairwise, %s (row against column, units of "
                          "the peak of the column):" % name)
                    print("  %8s" % "" + "".join("%9s" % x for x in labs))
                    for i, Ai in enumerate(Acur):
                        line = "  %8s" % labs[i]
                        for j, Aj in enumerate(Acur):
                            e = errors(Ai, Aj, es, a.below)
                            line += "%9s" % pct(e["whole" if sel is None
                                                  else "below"])
                        print(line)
        hd = sorted(head.get(g, []),
                    key=lambda r: (r[0]["maxm"], r[0]["k0"], r[0]["keep"]))
        if not hd:
            continue
        for key in sorted(set().union(*[tips_of(arr) for _, arr in hd])):
            if key not in refs:
                print("\n-- head route, %s: no exact run to compare --" % key)
                continue
            mref, ref, byk = refs[key]
            print("\n-- head route, %s, against the exact route at keep %s "
                  "(and at the same keep) --" % (key, label(mref)))
            print("  maxm k0  keep sector     chi    whole    below     zero"
                  " | same keep: whole  zero | tail<w_join/2 | basis "
                  "handover ecut_min task_miss conv   time")
            for m, arr in hd:
                if "A_" + key not in arr:
                    continue
                es = arr["es"]
                A = curve_of(m, arr, key, b=a.b)
                e = errors(A, ref, es, a.below)
                same = byk.get(m["keep"])
                es_same = (None, None)
                if same is not None:
                    Rs = curve_of(same[0], same[1], key, b=a.b)
                    x = errors(A, Rs, es, a.below)
                    es_same = (x["whole"], x["zero"])
                At = curve_of(m, arr, key, prefix="tail_", b=a.b)
                peak = float(np.max(np.abs(ref)))
                sel = np.abs(es) < 0.5*m["w_join"]
                et = float(np.max(np.abs(At - ref)[sel]))/peak
                inf = m.get("info") or {}

                def cert(name):
                    x = inf.get(name)
                    if isinstance(x, dict):
                        x = x.get(key, x.get("max"))
                    if x == "inf": # a check that raised (ladder.plain)
                        return float("inf")
                    return x if isinstance(x, (int, float)) else None
                tm = inf.get("task_missing") or {}
                sec = m["sector"]
                print("  %4d %2d %5d %3d,%-3d %7d %s %s %s |   %s %s |  %s  |"
                      " %s %s %6s %s %5s %6.0fs" % (
                          m["maxm"], m["k0"], m["keep"], sec["Nf"],
                          sec["Sz"], m["chi"], pct(e["whole"]),
                          pct(e["below"]), pct(e["zero"]),
                          pct(es_same[0]), pct(es_same[1]), pct(et),
                          pct(cert("basis_change")),
                          pct(cert("handover_change")),
                          "-" if inf.get("ecut_next_min") is None
                          else "%.2f" % inf["ecut_next_min"],
                          pct(tm.get(key)), inf.get("converged"),
                          m["time"]))
                out.append(dict(kind="head_vs_exact", group=g, tip=key,
                                maxm=m["maxm"], k0=m["k0"], keep=m["keep"],
                                sector=sec, chi=m["chi"],
                                ref_keep=mref["keep"], **e,
                                same_keep_whole=es_same[0],
                                same_keep_zero=es_same[1],
                                tail_below_half_wjoin=et,
                                basis_change=cert("basis_change"),
                                handover_change=cert("handover_change"),
                                ecut_next_min=inf.get("ecut_next_min"),
                                converged=inf.get("converged")))
    if a.json:
        for row in out:
            print(json.dumps(row))


if __name__ == "__main__":
    main()
