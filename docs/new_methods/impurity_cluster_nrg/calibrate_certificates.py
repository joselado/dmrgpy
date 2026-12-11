"""Calibration of the certificates of nrgclustermps.head_tail_poles
(step 4 of mps_gpu_plan.md, section 7) on the synthetic clusters M2 and
M3 of section 5. For every (maxm, k0, keep) it runs head_tail_poles with
info=True and prints one JSON line with the certificates and the error
of the curve against the exact-shell route at keep 2400 (shell 0 whole,
nrgspectral.impurity_poles), so that each bound can be read against the
error it is meant to flag.

usage:
    python calibrate_certificates.py MODEL MAXMS K0S KEEPS [VERSION] [BASIS] [TASK] [SEED]

    MODEL    M2 or M3
    MAXMS    comma list, e.g. 64,128,256
    K0S      comma list, e.g. 2,4
    KEEPS    comma list, e.g. 400,1200
    VERSION  3 (default) or python
    BASIS    joined (default), plain or enriched
    TASK     1 (default) or 0
    SEED     the seed of numpy before every head solve, default 0

Run it from a folder under $WRKDIR/calculations: the reference curves are
cached there in ref_<MODEL>.pkl, written once and shared by the tasks.

The models, as the prototype of the plan built them (synth.py, conv2.py,
keepscan.py, headscan.py of the night of 2026-12-11), all at D = 0.5,
Lambda = 2, the zp mesh, z = 0, T = 4e-4, b = 0.5, cluster energies at the
eV scale times 0.25:

- M2: a Hubbard cluster of four orbitals with random real hoppings (seed 3),
  3 electrons, the removal edge 0.04 below the Fermi level, Gamma = 0.02,
  14 Wilson sites in the head; the charge scan should find Nf = 17.
- M3: one correlated orbital on a band of four orbitals (seed 2), 5
  electrons, mu in the middle of the two charge gaps (edges at 0.003),
  Gamma = 0.03, 12 Wilson sites in the head; the scan finds Nf = 16 with
  Nf = 17 only 5e-4 above, so check the sector printed on each line.

Both put the bath and the first tip on orbital 0, a second tip on the last
orbital, and orbital 0 next to the Wilson chain (order reversed).

Expected cost, from the timings of section 5 (one v3 sector solve of the
17 to 18 sites: 77, 111 and 173 s at maxm 64, 128 and 256; a tail at keep
1500: 16 to 20 s; less at keep 400):

- per (MODEL, maxm), the heads, done once: the charge scan, three sectors
  at maxm 32 (about 20 to 40 s each, not measured at 30 sweeps); the
  lowest sector at maxm; at T > 0 the two other sectors at maxm
  (states="auto"); and for basis_change the three sectors again at
  maxm//2. That is about 9 minutes at maxm 64, 11 at 128 and 16 at 256.
- per (k0, keep): three tails (the result, the head at maxm//2, the
  hand-over at k0 + 1), about 1 minute at keep 1200 and 10 to 20 s at
  keep 400, and TASK on the head at maxm and at maxm//2, which is not
  measured on a fermionic cluster head (section 12) and may take minutes
  at maxm 256. TASK=0 leaves it out.

So one (MODEL, maxm) with k0 in (2, 4) and keep in (400, 1200) is about 15
to 25 minutes plus TASK. For array tasks of at least 30 minutes, group
maxm 64 and 128 in one task and run 256 alone, for each model: four tasks,

    python calibrate_certificates.py M2 64,128 2,4 400,1200
    python calibrate_certificates.py M2 256 2,4 400,1200
    python calibrate_certificates.py M3 64,128 2,4 400,1200
    python calibrate_certificates.py M3 256 2,4 400,1200

with MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 and one core each.
"""

import numpy as np # before dmrgpy: on Triton scipy.optimize breaks otherwise

import json
import os
import pickle
import sys
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "src"))

from dmrgpy import nrgclustermps, nrgspectral, wilsonchain

T, D, LAMBDA, B = 4e-4, 0.5, 2.0, 0.5
KEEP_REF = 2400
SCALE = 0.25
NWILSON = 40 # the Wilson chain of the tail and of the reference
ES = np.concatenate([-np.logspace(np.log10(0.4), -5, 120),
                     np.logspace(-5, np.log10(0.4), 120)])
MODELS = {
    # kind, orbitals, seed, delta (< 0: mu in the middle of the gaps),
    # Gamma, Wilson sites of the head, electrons of the cluster
    "M2": dict(kind="hub", ns=4, seed=3, delta=0.04, Gamma=0.02, nh=14,
               ne=3),
    "M3": dict(kind="and", ns=5, seed=2, delta=-1.0, Gamma=0.03, nh=12,
               ne=5),
}


def modes(nm):
    """Jordan-Wigner annihilation operators of nm modes, dense (as
    tests/test_impurity_cluster_nrg.py)."""
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def synthetic(kind, ns, seed):
    """The random clusters of the prototype (keepscan.py), draw for draw."""
    rng = np.random.default_rng(seed)
    if kind == "and":
        e = np.concatenate([[0.0], rng.uniform(-1.5, 1.5, ns - 1)])
        U = np.zeros(ns)
        U[0] = rng.uniform(2.5, 4.0)
        hop = {(0, j): rng.uniform(-0.8, 0.8) for j in range(1, ns)}
        for i in range(1, ns - 1):
            hop[(i, i + 1)] = rng.uniform(-1.0, 1.0)
        e[0] = -0.5*U[0]
    else:
        e = rng.uniform(-0.3, 0.3, ns)
        U = rng.uniform(1.5, 3.0, ns)
        hop = {(i, j): rng.uniform(-0.6, 0.6) for i in range(ns)
               for j in range(i + 1, ns)}
        for i in range(ns - 1):
            hop[(i, i + 1)] = rng.choice([-1, 1])*rng.uniform(0.8, 1.5)
    return dict(e=list(SCALE*e), U=list(SCALE*U),
                hop={k: SCALE*x for k, x in hop.items()})


def dense_h(cu, cd, model):
    no = len(model["e"])
    n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(no)]
    H = sum(model["e"][i]*n[i]
            + model["U"][i]*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i])
            for i in range(no))
    for (i, j), t in model["hop"].items():
        for c in (cu, cd):
            h = c[i].T @ c[j]
            H = H + t*(h + h.T)
    return H


def hcluster(model):
    """The same cluster as a MultiOperator, for cluster_head_chain."""
    def h(fc, pos):
        out = 0
        for i in range(len(model["e"])):
            p = pos[i]
            if model["e"][i] != 0.0:
                out = out + model["e"][i]*(fc.Nup[p] + fc.Ndn[p])
            if model["U"][i] != 0.0:
                out = out + model["U"][i]*fc.Nup[p]*fc.Ndn[p]
        for (i, j), tt in model["hop"].items():
            out = out + tt*nrgclustermps._hop(fc, pos[i], pos[j])
        return out
    return h


def setup(name):
    p = MODELS[name]
    ns = p["ns"]
    model = synthetic(p["kind"], ns, p["seed"])
    tips = {"o0": 0, "o%d" % (ns - 1): ns - 1}
    v = [1.0] + [0.0]*(ns - 1)
    c = modes(2*ns)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        E, F, ops = nrgspectral.dense_cluster_blocks(
            dense_h(c[0::2], c[1::2], model), c[0::2], c[1::2], v=v,
            tips=tips)
    E0 = {}
    for (n, s2), x in E.items():
        E0[n] = min(E0.get(n, np.inf), x[0])
    no = p["ne"]
    if p["delta"] < 0: # the middle of the two charge gaps
        mu = 0.5*(E0[no + 1] - E0[no - 1])
    else: # the removal edge delta below the Fermi level
        mu = (E0[no] - E0[no - 1]) + p["delta"]
    return p, model, tips, v, mu, E, F, ops


def reference(name, E, F, ops, mu, Gamma):
    """The curves of the exact-shell route at KEEP_REF, shell 0 whole,
    cached in ref_<name>.pkl of the current folder."""
    f = "ref_%s.pkl" % name
    if os.path.exists(f):
        with open(f, "rb") as fh:
            return pickle.load(fh)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)
        r = nrgspectral.impurity_poles(start, Gamma, n=NWILSON, Lambda=LAMBDA,
                                       D=D, z=0.0, mesh="zp", keep=KEEP_REF,
                                       T=T, keep0=None)
    A = {k: nrgspectral.curve(ES, o, w, T=T, b=B)
         for k, (o, w) in r.by_operator.items()}
    out = dict(A=A, time=time.time() - t0,
               ecut_next=[float(x) for x in np.asarray(r.ecut_next)[:8]])
    tmp = "%s.%d.tmp" % (f, os.getpid())
    with open(tmp, "wb") as fh:
        pickle.dump(out, fh)
    os.replace(tmp, f)
    return out


def plain(x):
    """x with numpy numbers as Python ones and NaN as None, for JSON."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [plain(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        if np.isnan(x):
            return None
        return float(x) if np.isfinite(x) else str(float(x)) # "inf": failed
    return x


def errors(r, Aref, w_join):
    """Per tip: the error of the curve of the result against the
    reference over the whole grid, below 0.1 (M3's measure) and below
    w_join/2 (the tail alone, M2's measure), in units of the peak of the
    reference, and the zero-bias value."""
    i0 = int(np.argmin(np.abs(ES - 1e-5)))
    out = {}
    for k, ref in Aref.items():
        peak = float(np.max(np.abs(ref)))
        A = nrgspectral.curve(ES, *r.by_operator[k], T=T, b=B)
        At = nrgspectral.curve(ES, *r.tail.by_operator[k], T=T, b=B)
        d, dt = np.abs(A - ref)/peak, np.abs(At - ref)/peak
        out[k] = dict(err_all=float(d.max()),
                      err_below_0p1=float(d[np.abs(ES) < 0.1].max()),
                      err_tail_below_half=float(
                          dt[np.abs(ES) < 0.5*w_join].max()),
                      A0=float(A[i0]), A0_ref=float(ref[i0]))
    return out


def main(argv):
    name = argv[1]
    maxms = [int(x) for x in argv[2].split(",")]
    k0s = [int(x) for x in argv[3].split(",")]
    keeps = [int(x) for x in argv[4].split(",")]
    version = argv[5] if len(argv) > 5 else "3"
    version = "python" if version == "python" else int(version)
    basis = argv[6] if len(argv) > 6 else "joined"
    task = bool(int(argv[7])) if len(argv) > 7 else True
    seed = int(argv[8]) if len(argv) > 8 else 0
    p, model, tips, v, mu, E, F, ops = setup(name)
    ref = reference(name, E, F, ops, mu, p["Gamma"])
    print("# %s: reference at keep %d (%.0f s), ecut_next %s" % (
        name, KEEP_REF, ref["time"], np.round(ref["ecut_next"], 2)),
        flush=True)
    eps, t = wilsonchain.wilson_chain(NWILSON, Lambda=LAMBDA, band=(-D, D),
                                      z=0.0, mesh="zp")
    tD = nrgspectral.bath_hopping(p["Gamma"], D=D, Lambda=LAMBDA, mesh="zp")
    nh, ns = p["nh"], p["ns"]
    for maxm in maxms:
        np.random.seed(seed)
        fc = nrgclustermps.cluster_head_chain(
            hcluster(model), v, tD, eps[:nh], t[:nh - 1], mu=mu,
            order=list(range(ns - 1, -1, -1)), itensor_version=version,
            maxm=maxm, nsweeps=30)
        t0 = time.time()
        try:
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                c, e0, en = nrgclustermps.charge_scan(fc, ne=p["ne"])
        except Exception as err: # one failure must not end the task
            print(json.dumps(dict(model=name, maxm=maxm, stage="charge_scan",
                                  error="%s: %s" % (type(err).__name__,
                                                    err))), flush=True)
            continue
        msgs = sorted(set(str(w.message)[:160] for w in wl
                          if "xperimental" not in str(w.message)))
        print("# %s maxm %d: sector %s, E0 %.10f, scan %s, %.0f s, "
              "warnings %s" % (name, maxm, c.head_sector, e0,
                               {str(k): e for k, e in en.items()},
                               time.time() - t0, msgs), flush=True)
        for k0 in k0s:
            for keep in keeps:
                t0 = time.time()
                try:
                    with warnings.catch_warnings(record=True) as wl:
                        warnings.simplefilter("always")
                        r, info = nrgclustermps.head_tail_poles(
                            c, k0, tips, wilson=(eps, t), keep=keep, T=T,
                            basis=basis, task=task, Lambda=LAMBDA,
                            info=True)
                except Exception as err:
                    print(json.dumps(dict(
                        model=name, maxm=maxm, k0=k0, keep=keep,
                        stage="head_tail_poles", time=time.time() - t0,
                        error="%s: %s" % (type(err).__name__, err))),
                        flush=True)
                    continue
                row = dict(model=name, version=str(version), basis=basis,
                           task=task, seed=seed, maxm=maxm, k0=k0, keep=keep,
                           sector=c.head_sector, chi=r.chi, w_join=r.w_join,
                           time=time.time() - t0,
                           warnings=sorted(set(
                               str(w.message)[:200] for w in wl
                               if "xperimental" not in str(w.message))),
                           info=info, error=errors(r, ref["A"], r.w_join))
                print(json.dumps(plain(row)), flush=True)


if __name__ == "__main__":
    main(sys.argv)
