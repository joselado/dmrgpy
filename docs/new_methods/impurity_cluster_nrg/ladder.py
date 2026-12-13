"""The size ladder of step 6 of mps_gpu_plan.md: the exact-shell route
and the MPS-head route on synthetic clusters of 5, 6 and 7 orbitals
(1024, 4096 and 16384 cluster states), one Hubbard-like ("hub") and one
Anderson-like ("and") cluster per size. Every run prints one JSON line and
writes one .npz with the binned poles of every tip, the curve on the
fixed log grid ES below and the same JSON record as the string "meta".
ladder_compare.py reads the .npz files and does every comparison.

usage:
    python ladder.py ROUTE NS MODEL [key=value ...]

    ROUTE  cluster: only build the cluster and print its ground sector at
                    mu and both charge edges (cheap, for the login node
                    before submitting: check that every seed gives the
                    doublet it should)
           exact:   nrgspectral.impurity_poles with the whole cluster in
                    shell 0 (keep0=None), one run per keep
           head:    nrgclustermps.head_tail_poles(info=True) on the head
                    of cluster_head_chain and charge_scan, one head per
                    maxm, one run per keep
    NS     comma list of cluster sizes, e.g. 5,6,7
    MODEL  comma list of hub, and

    keys (default):
    keeps    comma list (exact 1500,3000,6000,10000; head 1200,3000)
    maxms    comma list, head only (128,256)
    k0, nh   the hand-over site and the Wilson sites of the head (2, 14)
    T, z     temperature and twist (4e-4, 0)
    device   exact only: host or torch (host); torch aborts when PyTorch
             has no CUDA card, since nrgspectral would fall back to the
             host with only a warning
    store    exact only: lean, disk or full (lean)
    spill    exact only: the folder of store=disk; a tmpfs or ramfs is
             refused, since its files are memory of the job
    tips     2: the bath orbital 0 and the last orbital, 1: orbital 0
             only (2)
    version  head only: 3 or python (3)
    nsweeps  head only: the sweeps of every sector solve (30, as
             calibrate_certificates.py)
    basis    head only: joined, plain or enriched (joined)
    task     head only: 1 or 0, TASK on the head above w_join (1)
    seed     overrides the seed of the model (hub 3, and 2)
    dmrg_seed  the seed of numpy before every head (0)
    out      the folder of the .npz files, under the current one (runs)

The models. Both are random_cluster of tests/test_impurity_cluster_nrg.py
draw for draw, at the eV scale times 0.25, with the bath and the first tip
on orbital 0 and mu in the middle of the two charge gaps of the odd
electron number no = ns (ns odd) or ns - 1 (ns even), so that the cluster
alone has a doublet ground state. "hub" is ns Hubbard orbitals with random
real hoppings, seed 3, Gamma = 0.02: at ns = 4 it is the cluster M2 of the
plan up to its mu, and at ns = 6 it is the six-orbital timing cluster of
the plan's section 8 (synth.cluster(ns=6) of the prototype, the same draws,
no = 5 and the same mu), on which keep 10000, 14000 and 20000 differed by
0.4%. "and" is one correlated orbital (e0 = -U/2) on a band of the
others, seed 2, Gamma = 0.03: at ns = 5 it is M3. The exact route passes
flip=True (B = 0 by construction), as devprof.py did, since the auto test
of nrgspectral compares the spectra of (Ne, 2Sz) and (Ne, -2Sz) to 1e-13
and two blocks diagonalized apart may differ by more. The cluster is built
sparse and diagonalized by (Ne, 2Sz) block, as synth.py does (the largest
block at ns = 7 has 1225 states), since dense mode matrices of 16384
states would take 2 GB each. The same model dict feeds the head through
hcluster, with the same mu, ne = no and the same tips. The head puts
orbital 0 next to the Wilson chain (order reversed), as
calibrate_certificates.py.

Common to both routes: D = 0.5, Lambda = 2, the zp mesh, a Wilson chain
of 40 sites (stopped at T/100 at T > 0), b = 0.5 for the stored curve.

Run it from a folder under $WRKDIR/calculations; the .npz go to its
subfolder out=. Cost and memory per run are in the job scripts
ladder_gpu.sbatch and ladder_cpu.sbatch, kept out of git since they carry
the paths of the cluster account.
"""

import numpy as np # before dmrgpy: on Triton scipy.optimize breaks otherwise

import json
import os
import resource
import socket
import sys
import time
import traceback
import warnings

import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "src"))

from dmrgpy import nrgclustermps, nrgspectral, wilsonchain

D, LAMBDA, B = 0.5, 2.0, 0.5
SCALE = 0.25
NWILSON = 40
# the fixed grid of the stored curves: 150 points per sign evenly in
# log|w| from 1e-6 to the band edge, and w = 0 in the middle (index 150)
ES = np.concatenate([-np.logspace(np.log10(D), -6, 150), [0.0],
                     np.logspace(-6, np.log10(D), 150)])
MODELS = {"hub": dict(seed=3, Gamma=0.02), "and": dict(seed=2, Gamma=0.03)}
DEFAULTS = dict(keeps=None, maxms="128,256", k0="2", nh="14", T="4e-4",
                z="0", device="host", store="lean", spill=None, tips="2",
                version="3", nsweeps="30", basis="joined", task="1",
                seed=None, dmrg_seed="0", out="runs")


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
        return float(x) if np.isfinite(x) else str(float(x))
    return x


def emit(row):
    print(json.dumps(plain(row)), flush=True)


def maxrss_gb():
    """The peak resident set of this process so far (Linux: kB)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6


# ---------------------------------------------------------------------------
# the clusters
# ---------------------------------------------------------------------------

def synthetic(kind, ns, seed):
    """random_cluster of tests/test_impurity_cluster_nrg.py, draw for draw
    (and synth.cluster, keepscan.synthetic of the prototype for "hub")."""
    rng = np.random.default_rng(seed)
    if kind == "hub":
        e = rng.uniform(-0.3, 0.3, ns)
        U = rng.uniform(1.5, 3.0, ns)
        hop = {(i, j): rng.uniform(-0.6, 0.6) for i in range(ns)
               for j in range(i + 1, ns)}
        for i in range(ns - 1):
            hop[(i, i + 1)] = rng.choice([-1, 1])*rng.uniform(0.8, 1.5)
    elif kind == "and":
        e = np.concatenate([[0.0], rng.uniform(-1.5, 1.5, ns - 1)])
        U = np.zeros(ns)
        U[0] = rng.uniform(2.5, 4.0)
        e[0] = -U[0]/2
        hop = {(0, j): rng.uniform(-0.8, 0.8) for j in range(1, ns)}
        for i in range(1, ns - 1):
            hop[(i, i + 1)] = rng.uniform(-1.0, 1.0)
    else:
        raise ValueError("MODEL must be hub or and, got %r" % (kind,))
    return dict(e=[SCALE*float(x) for x in e], U=[SCALE*float(x) for x in U],
                hop={k: SCALE*float(x) for k, x in hop.items()})


def electrons(ns):
    """The odd electron number of random_cluster: ns or ns - 1."""
    return ns if ns % 2 else ns - 1


def sparse_modes(nm):
    """Jordan-Wigner annihilation operators of nm modes, sparse (synth.py)."""
    Z = sp.diags([1.0, -1.0])
    a = sp.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))
    I = sp.identity(2)
    out = []
    for j in range(nm):
        m = sp.identity(1, format="csr")
        for o in [Z]*j + [a] + [I]*(nm - j - 1):
            m = sp.kron(m, o, format="csr")
        out.append(m)
    return out


def tip_dict(ns, ntips):
    tips = {"o0": 0}
    if ntips >= 2 and ns > 1:
        tips["o%d" % (ns - 1)] = ns - 1
    return tips


def build_cluster(model, tips, with_ops=True):
    """The cluster of model by (Ne, 2Sz) block: E {(Ne, 2Sz): energies},
    and with with_ops F (d = orbital 0) and ops {name_up: (1, blocks,
    1.0)}, as fermion_impurity_shell takes them; mu in the middle of the
    charge gaps of no electrons; the ground labels at mu and both edges."""
    ns = len(model["e"])
    c = sparse_modes(2*ns)
    cu, cd = c[0::2], c[1::2]
    nu = [x.T @ x for x in cu]
    nd = [x.T @ x for x in cd]
    dim = 4**ns
    H = sp.csr_matrix((dim, dim))
    for i in range(ns):
        H = H + model["e"][i]*(nu[i] + nd[i]) + model["U"][i]*(nu[i] @ nd[i])
    for (i, j), t in model["hop"].items():
        for cc in (cu, cd):
            h = cc[i].T @ cc[j]
            H = H + t*(h + h.T)
    H = H.tocsr()
    Ne = np.rint(sum(x.diagonal() for x in nu)
                 + sum(x.diagonal() for x in nd)).astype(int)
    s2 = np.rint(sum(x.diagonal() for x in nu)
                 - sum(x.diagonal() for x in nd)).astype(int)
    labs = sorted(set(zip(Ne.tolist(), s2.tolist())))
    idx = {lab: np.where((Ne == lab[0]) & (s2 == lab[1]))[0] for lab in labs}
    E, V = {}, {}
    for lab, ix in idx.items():
        Hb = H[ix][:, ix].toarray()
        if with_ops:
            E[lab], V[lab] = np.linalg.eigh(Hb)
        else:
            E[lab] = np.linalg.eigvalsh(Hb)
    E0 = {}
    for (n, _), x in E.items():
        E0[n] = min(E0.get(n, np.inf), float(x[0]))
    no = electrons(ns)
    mu = 0.5*(E0[no + 1] - E0[no - 1])
    K = {lab: float(E[lab][0]) - mu*lab[0] for lab in labs}
    k0 = min(K.values())
    ground = sorted(lab for lab in labs if K[lab] - k0 < 1e-10)
    above = sorted(K[lab] - k0 for lab in labs if K[lab] - k0 >= 1e-10)
    info = dict(nstates=dim, no=no, mu=mu,
                add_edge=E0[no + 1] - E0[no] - mu,
                removal_edge=E0[no] - E0[no - 1] - mu,
                ground=[list(g) for g in ground],
                doublet=sorted(ground) == [(no, -1), (no, 1)],
                next_label_above=(above[0] if above else None),
                largest_block=max(len(ix) for ix in idx.values()))
    if not with_ops:
        return E, None, None, info

    def blocks(A, s):
        out = {}
        for up in labs:
            lo = (up[0] - 1, up[1] - s)
            if lo in idx:
                M = A[idx[lo]][:, idx[up]].toarray()
                if np.any(M):
                    out[(lo, up)] = V[lo].T @ M @ V[up]
        return out
    F = {1: blocks(cu[0], 1), -1: blocks(cd[0], -1)}
    ops = {}
    for name, k in tips.items():
        ops[name + "_up"] = (1, F[1] if k == 0 else blocks(cu[k], 1), 1.0)
    return E, F, ops, info


def hcluster(model):
    """The same cluster as a MultiOperator, for cluster_head_chain
    (calibrate_certificates.py)."""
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


# ---------------------------------------------------------------------------
# the runs
# ---------------------------------------------------------------------------

def fs_type(path):
    """The file system type of the mount that holds path (/proc/mounts)."""
    path = os.path.realpath(path)
    best, kind = "", None
    try:
        with open("/proc/mounts") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 3:
                    continue
                mnt = parts[1].replace("\\040", " ")
                if (path == mnt or path.startswith(mnt.rstrip("/") + "/")
                        or mnt == "/") and len(mnt) >= len(best):
                    best, kind = mnt, parts[2]
    except OSError:
        pass
    return kind


def curves(by_op, T):
    out = {}
    for k, (om, wt) in by_op.items():
        out[k] = nrgspectral.curve(ES, om, wt, T=T, b=B)
    return out


def save(opt, tag, row, arrays):
    os.makedirs(opt["out"], exist_ok=True)
    f = os.path.join(opt["out"], tag + ".npz")
    row["npz"] = f
    tmp = f + ".%d.tmp.npz" % os.getpid()
    np.savez(tmp, es=ES, meta=np.array(json.dumps(plain(row))), **arrays)
    os.replace(tmp, f)


def pole_arrays(by_op, A, prefix=""):
    out = {}
    for k, (om, wt) in by_op.items():
        out[prefix + "om_" + k] = np.asarray(om, dtype=float)
        out[prefix + "w_" + k] = np.asarray(wt, dtype=float)
        out[prefix + "A_" + k] = A[k]
    return out


def summary(A):
    i0 = len(ES)//2
    return dict(A0={k: float(a[i0]) for k, a in A.items()},
                peak={k: float(np.max(np.abs(a))) for k, a in A.items()})


def kept_warnings(wl):
    return sorted(set(str(w.message)[:240] for w in wl
                      if "xperimental" not in str(w.message)))


class Card(object):
    """The card of device=torch: aborts without one, and reads its peak."""

    def __init__(self, device):
        self.torch = None
        self.name = None
        if device is None:
            return
        import torch
        if device == "torch" and not torch.cuda.is_available():
            emit(dict(stage="device", error="device=torch but "
                      "torch.cuda.is_available() is False (torch %s); "
                      "nrgspectral would run on the host" % torch.__version__))
            sys.exit(2)
        self.torch = torch
        if device == "torch":
            self.name = torch.cuda.get_device_name(0)
        self.version = torch.__version__

    def reset(self):
        if self.name is not None:
            self.torch.cuda.reset_peak_memory_stats()

    def peak(self):
        if self.name is None:
            return None
        return dict(allocated_gb=self.torch.cuda.max_memory_allocated()/1e9,
                    reserved_gb=self.torch.cuda.max_memory_reserved()/1e9)


def base_row(route, ns, kind, opt, model_seed, info):
    return dict(route=route, ns=ns, model=kind, seed=model_seed,
                Gamma=MODELS[kind]["Gamma"], T=opt["T"], z=opt["z"], D=D,
                Lambda=LAMBDA, n=NWILSON, b=B, cluster=info,
                host=socket.gethostname())


def run_cluster(ns, kind, opt):
    seed = opt["seed"] if opt["seed"] is not None else MODELS[kind]["seed"]
    t0 = time.time()
    model = synthetic(kind, ns, seed)
    _, _, _, info = build_cluster(model, tip_dict(ns, opt["tips"]),
                                  with_ops=False)
    row = base_row("cluster", ns, kind, opt, seed, info)
    row.update(time=time.time() - t0, model_params=dict(
        e=model["e"], U=model["U"],
        hop={"%d,%d" % k: x for k, x in model["hop"].items()}))
    emit(row)


def run_exact(ns, kind, opt, card):
    seed = opt["seed"] if opt["seed"] is not None else MODELS[kind]["seed"]
    Gamma = MODELS[kind]["Gamma"]
    tips = tip_dict(ns, opt["tips"])
    t0 = time.time()
    model = synthetic(kind, ns, seed)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        E, F, ops, info = build_cluster(model, tips)
        start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=info["mu"])
    info["build_time"] = time.time() - t0
    info["build_warnings"] = kept_warnings(wl)
    del E, F, ops
    device = None if opt["device"] == "host" else opt["device"]
    spill = opt["spill"]
    fs = None
    if opt["store"] == "disk":
        if spill is None:
            raise ValueError("store=disk needs spill=FOLDER")
        os.makedirs(spill, exist_ok=True)
        fs = fs_type(spill)
        if fs in ("tmpfs", "ramfs"):
            emit(dict(stage="spill", spill=spill, fs=fs, error="the spill "
                      "folder is on a %s, whose files are memory of the "
                      "job; give a folder on a disk" % fs))
            sys.exit(2)
    for keep in opt["keeps"]:
        row = base_row("exact", ns, kind, opt, seed, info)
        row.update(keep=keep, keep0=None, device=opt["device"],
                   store=opt["store"], spill=spill, spill_fs=fs,
                   tips=sorted(tips), card=card.name,
                   torch=getattr(card, "version", None))
        tag = "exact_%s%d_s%d_k%d_%s_t%d_z%g_T%g" % (
            kind, ns, seed, keep, opt["store"], len(tips), opt["z"], opt["T"])
        card.reset()
        t1 = time.time()
        try:
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                r = nrgspectral.impurity_poles(
                    start, Gamma, n=NWILSON, Lambda=LAMBDA, D=D, z=opt["z"],
                    mesh="zp", keep=keep, T=opt["T"], keep0=None,
                    flip=True, device=device, store=opt["store"],
                    spill_dir=spill)
        except Exception as err: # one failure must not end the list
            row.update(time=time.time() - t1, maxrss_gb=maxrss_gb(),
                       card_peak=card.peak(),
                       error="%s: %s" % (type(err).__name__, err),
                       traceback=traceback.format_exc()[-1500:])
            emit(row)
            continue
        dt = time.time() - t1
        A = curves(r.by_operator, opt["T"])
        row.update(time=dt, maxrss_gb=maxrss_gb(), card_peak=card.peak(),
                   nshells=r.nshells, stop=r.stop, flip=r.flip,
                   E0=r.E0, nkept=r.nkept,
                   ecut_next=r.ecut_next, ecut_omega=r.ecut_omega,
                   emax_kept=r.emax_kept, omega_n=r.omega_n,
                   stored_bytes=r.stored_bytes, total=r.total,
                   sum_rule=r.sum_rule, share=r.share,
                   start_cut=dict(dropped=r.start_cut["dropped"],
                                  nstates=r.start_cut["nstates"]),
                   warnings=kept_warnings(wl), **summary(A))
        save(opt, tag, row, pole_arrays(r.by_operator, A))
        emit(row)
        del r


def run_head(ns, kind, opt):
    seed = opt["seed"] if opt["seed"] is not None else MODELS[kind]["seed"]
    Gamma = MODELS[kind]["Gamma"]
    tips = tip_dict(ns, opt["tips"])
    t0 = time.time()
    model = synthetic(kind, ns, seed)
    _, _, _, info = build_cluster(model, tips, with_ops=False)
    info["build_time"] = time.time() - t0
    eps, t = wilsonchain.wilson_chain(NWILSON, Lambda=LAMBDA, band=(-D, D),
                                      z=opt["z"], mesh="zp")
    tD = nrgspectral.bath_hopping(Gamma, D=D, Lambda=LAMBDA, mesh="zp")
    nh, k0 = opt["nh"], opt["k0"]
    version = opt["version"]
    v = [1.0] + [0.0]*(ns - 1)
    for maxm in opt["maxms"]:
        np.random.seed(opt["dmrg_seed"])
        head = dict(maxm=maxm, nsweeps=opt["nsweeps"], version=str(version),
                    nh=nh)
        t1 = time.time()
        try:
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                fc = nrgclustermps.cluster_head_chain(
                    hcluster(model), v, tD, eps[:nh], t[:nh - 1],
                    mu=info["mu"], order=list(range(ns - 1, -1, -1)),
                    itensor_version=version, maxm=maxm,
                    nsweeps=opt["nsweeps"])
                c, e0, en = nrgclustermps.charge_scan(fc, ne=info["no"])
        except Exception as err:
            row = base_row("head", ns, kind, opt, seed, info)
            row.update(head=head, stage="charge_scan",
                       time=time.time() - t1, maxrss_gb=maxrss_gb(),
                       error="%s: %s" % (type(err).__name__, err),
                       traceback=traceback.format_exc()[-1500:])
            emit(row)
            continue
        head.update(sector=c.head_sector, E0=e0,
                    scan={"%d,%d" % k: x for k, x in en.items()},
                    scan_time=time.time() - t1, scan_warnings=kept_warnings(wl))
        for keep in opt["keeps"]:
            row = base_row("head", ns, kind, opt, seed, info)
            row.update(head=head, maxm=maxm, k0=k0, nh=nh, keep=keep,
                       basis=opt["basis"], task=opt["task"],
                       dmrg_seed=opt["dmrg_seed"], tips=sorted(tips),
                       sector=c.head_sector)
            tag = "head_%s%d_s%d_m%d_k0%d_nh%d_k%d_%s_task%d_d%d_z%g_T%g" % (
                kind, ns, seed, maxm, k0, nh, keep, opt["basis"],
                int(opt["task"]), opt["dmrg_seed"], opt["z"], opt["T"])
            t2 = time.time()
            try:
                with warnings.catch_warnings(record=True) as wl:
                    warnings.simplefilter("always")
                    r, inf = nrgclustermps.head_tail_poles(
                        c, k0, tips, wilson=(eps, t), keep=keep, T=opt["T"],
                        basis=opt["basis"], task=opt["task"], Lambda=LAMBDA,
                        info=True)
            except Exception as err:
                row.update(stage="head_tail_poles", time=time.time() - t2,
                           maxrss_gb=maxrss_gb(),
                           error="%s: %s" % (type(err).__name__, err),
                           traceback=traceback.format_exc()[-1500:])
                emit(row)
                continue
            dt = time.time() - t2
            A = curves(r.by_operator, opt["T"])
            At = curves(r.tail.by_operator, opt["T"])
            st = summary(At)
            row.update(time=dt, maxrss_gb=maxrss_gb(), chi=r.chi,
                       w_join=r.w_join, window=r.window, omega_k0=r.omega_k0,
                       states=r.states, sector_energies=r.sector_energies,
                       tail_weight=r.tail_weight,
                       tail=dict(nshells=r.tail.nshells, flip=r.tail.flip,
                                 nkept=r.tail.nkept,
                                 ecut_next=r.tail.ecut_next,
                                 omega_n=r.tail.omega_n,
                                 A0=st["A0"], peak=st["peak"]),
                       info=inf, warnings=kept_warnings(wl), **summary(A))
            arrays = pole_arrays(r.by_operator, A)
            arrays.update(pole_arrays(r.tail.by_operator, At, prefix="tail_"))
            save(opt, tag, row, arrays)
            emit(row)


def options(argv):
    opt = dict(DEFAULTS)
    for a in argv:
        if "=" not in a:
            raise ValueError("options are key=value, got %r" % (a,))
        k, x = a.split("=", 1)
        if k not in opt:
            raise ValueError("unknown option %r; known: %s"
                             % (k, ", ".join(sorted(opt))))
        opt[k] = x
    return opt


def main(argv):
    if len(argv) < 4:
        print(__doc__)
        sys.exit(1)
    route = argv[1]
    if route not in ("cluster", "exact", "head"):
        raise ValueError("ROUTE must be cluster, exact or head, got %r"
                         % (route,))
    sizes = [int(x) for x in argv[2].split(",")]
    kinds = argv[3].split(",")
    for k in kinds:
        if k not in MODELS:
            raise ValueError("MODEL must be hub or and, got %r" % (k,))
    opt = options(argv[4:])
    if opt["keeps"] is None:
        opt["keeps"] = "1200,3000" if route == "head" else \
            "1500,3000,6000,10000"
    opt["keeps"] = [int(x) for x in opt["keeps"].split(",")]
    opt["maxms"] = [int(x) for x in opt["maxms"].split(",")]
    for k in ("k0", "nh", "tips", "nsweeps", "dmrg_seed"):
        opt[k] = int(opt[k])
    opt["seed"] = None if opt["seed"] is None else int(opt["seed"])
    opt["T"], opt["z"] = float(opt["T"]), float(opt["z"])
    opt["task"] = bool(int(opt["task"]))
    opt["version"] = "python" if opt["version"] == "python" else \
        int(opt["version"])
    if opt["device"] not in ("host", "torch", "torch:cpu"):
        raise ValueError("device must be host, torch or torch:cpu")
    if opt["store"] not in ("lean", "disk", "full"):
        raise ValueError("store must be lean, disk or full")
    card = Card(None if (route != "exact" or opt["device"] == "host")
                else opt["device"])
    for ns in sizes:
        for kind in kinds:
            if route == "cluster":
                run_cluster(ns, kind, opt)
            elif route == "exact":
                run_exact(ns, kind, opt, card)
            else:
                run_head(ns, kind, opt)


if __name__ == "__main__":
    main(sys.argv)
