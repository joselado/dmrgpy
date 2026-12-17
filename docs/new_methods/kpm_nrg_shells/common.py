"""Shared pieces of the KPM feasibility study of the NRG shells
(README.md of this folder): the two models, the forward pass of
nrgspectral with timers, the exact T = 0 poles of one shell, and the
same poles from Chebyshev moments (the KPM of part (b)).

Run the scripts with PYTHONPATH pointing at the src/ of this checkout.
"""

import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "impurity_cluster_nrg"))

import ladder # noqa: E402  (the hub cluster, draw for draw)
from dmrgpy import nrgspectral as nrg # noqa: E402
from dmrgpy import wilsonchain # noqa: E402
from dmrgpy.nrgthermo import _components, _block_hamiltonian # noqa: E402

D, LAMBDA = 0.5, 2.0
B = 0.5 # the log-Gaussian width of the stored curves of ladder.py
ES = ladder.ES # 150 points per sign in log|w| from 1e-6 to D, and w = 0


# ---------------------------------------------------------------------------
# models
# ---------------------------------------------------------------------------

def start_shell(model, ns=6, U=0.3):
    """The start shell and Gamma of a model: "hub" is the six-orbital
    Hubbard cluster of ladder.py (seed 3, Gamma 0.02, one tip on orbital
    0), "anderson" a single level at e0 = -U/2 with U = 0.3 and
    Gamma = 0.02 (half filling)."""
    if model == "hub":
        m = ladder.synthetic("hub", ns, 3)
        Gamma = 0.02
    elif model == "anderson":
        m = dict(e=[-0.5*U], U=[U], hop={})
        Gamma = 0.02
        ns = 1
    else:
        raise ValueError(model)
    E, F, ops, info = ladder.build_cluster(m, ladder.tip_dict(ns, 1))
    start = nrg.fermion_impurity_shell(E, F, ops, mu=info["mu"])
    return start, Gamma


def chain(start, Gamma, n=40, z=0.0):
    """The StartShell, onsite energies and hoppings of impurity_poles
    (zp mesh, Lambda = 2, D = 0.5): shell k > 0 adds the Wilson site k-1."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=LAMBDA, band=(-D, D), z=z,
                                      mesh="zp")
    tD = nrg.bath_hopping(Gamma, D=D, Lambda=LAMBDA, mesh="zp")
    st = nrg.StartShell(start.E, start.F, start.ops, start.shift,
                        anti=start.anti, omega=D, info=start.info)
    return st, eps, np.concatenate([[tD], t])


# ---------------------------------------------------------------------------
# the forward pass of nrgspectral.iterate with timers (no stop rule, flip
# average on, keep0=None), which keeps only the current shell
# ---------------------------------------------------------------------------

def forward(st, eps, hops, keep, flip=True, dump=(), on_shell=None):
    """iterate's loop, timing the build of the blocks, their eigh, _carry
    and _site_f. dump: the shell numbers n (1 = the first added site)
    whose inputs are handed to on_shell(n, data): the kept energies and
    F of shell n-1, eps, t, the kept-kept operator blocks of shell n-1,
    the components and the kept numbers of shell n, and its energies.
    Returns one row per shell."""
    e0 = min(v[0] for v in st.E.values() if len(v))
    erel = {lab: np.asarray(v) - e0 for lab, v in st.E.items()}
    sh = dict(e=erel, nk=nrg._truncate(erel, None, st.omega), ops=st.ops,
              omega=st.omega)
    F = st.F
    rows = []
    for j, (ek, tk) in enumerate(zip(eps, hops)):
        n = j + 1
        nk = sh["nk"]
        kE = {lab: sh["e"][lab][:k] for lab, k in nk.items() if k > 0}
        kF = {s: {key: M[:nk[key[0]], :nk[key[1]]]
                  for key, M in F[s].items()
                  if key[0] in kE and key[1] in kE}
              for s in (1, -1)}
        comps = _components(kE)
        old = {"E": kE, "F": kF}
        tb = te = 0.0
        eig = {}
        for new, (cl, d) in comps.items():
            t0 = time.perf_counter()
            H = _block_hamiltonian(old, cl, d, ek, "hop", tk)
            t1 = time.perf_counter()
            eig[new] = np.linalg.eigh(H)
            t2 = time.perf_counter()
            tb += t1 - t0
            te += t2 - t1
        if flip:
            nrg._flip_average(eig)
        emin = min(e[0] for e, _ in eig.values())
        erel = {lab: e - emin for lab, (e, _) in eig.items()}
        omega = abs(tk) if tk != 0.0 else sh["omega"]
        nk_new = nrg._truncate(erel, keep, omega)
        U = {lab: V for lab, (_, V) in eig.items()}
        kept_ops = {}
        t0 = time.perf_counter()
        ops = {}
        for name, blocks in sh["ops"].items():
            kept = {key: M for key, M in blocks.items()
                    if nk.get(key[0], 0) > 0 and nk.get(key[1], 0) > 0}
            kept_ops[name] = kept
            ops[name] = nrg._carry(kept, nk, comps, U, st.shift[name])
        t1 = time.perf_counter()
        F = nrg._site_f(comps, U, nk_new)
        t2 = time.perf_counter()
        dims = {lab: d for lab, (cl, d) in comps.items()}
        rows.append(dict(n=n, omega=omega, build=tb, eigh=te, carry=t1 - t0,
                         site_f=t2 - t1, nstates=int(sum(dims.values())),
                         nkept=int(sum(nk_new.values())),
                         dmax=int(max(dims.values())),
                         sum_d3=float(sum(d**3 for d in dims.values())),
                         sum_d2=float(sum(d**2 for d in dims.values())),
                         dims=dims, nk=dict(nk_new)))
        if n in dump and on_shell is not None:
            on_shell(n, dict(kE=kE, kF=kF, ek=ek, tk=tk, ops=kept_ops,
                             shift=dict(st.shift), comps=comps, nk=nk_new,
                             e=erel, omega=omega))
        sh = dict(e=erel, nk=nk_new, ops=ops, omega=omega)
        del eig, U
    return rows


# ---------------------------------------------------------------------------
# the T = 0 poles of one shell, exact and from Chebyshev moments
# ---------------------------------------------------------------------------

def lean_shells(st, eps, hops, keep, flip=True):
    """nrgspectral's lean forward and backward pass at T = 0: the trimmed
    shells (energies, kept numbers, the kept-discarded and
    discarded-kept blocks of every operator) and RK[n], R^n on the kept
    states, with RN on the last shell."""
    lean = nrg._Lean(0.0)
    shells = nrg.iterate(st, eps, hops, keep=keep, flip=flip, keep0=None,
                         _lean=lean)
    RK, RD, RN, logC = nrg._lean_density(shells, 0.0, nrg.DEG_TOL)
    return shells, RK, RN


def shell_poles(shells, RK, RN, n, name, col):
    """Add the exact T = 0 poles of shell n to the collector col, as
    _lean_poles forms them: the hole part (kept lo, discarded li) and the
    electron part (discarded lo, kept li); every pair on the last shell."""
    sh = shells[n]
    N = len(shells) - 1
    if n == N:
        for (lo, li), M in sh.ops[name].items():
            W = M*(M @ RN[li] + RN[lo] @ M)
            col.add((sh.e[lo][:, None] - sh.e[li][None, :]).ravel(),
                    W.ravel())
        return
    st = nrg._stored(sh)
    for (lo, li), (KD, DK, DD) in st["ops"][name].items():
        ko, ki = sh.nk[lo], sh.nk[li]
        elo, eli = sh.e[lo], sh.e[li]
        if KD.size:
            col.add((elo[:ko, None] - eli[None, ki:]).ravel(),
                    (KD*(RK[n][lo] @ KD)).ravel())
        if DK.size:
            col.add((elo[ko:, None] - eli[None, :ki]).ravel(),
                    (DK*(DK @ RK[n][li])).ravel())


def jackson(M):
    m = np.arange(M)
    q = np.pi/(M + 1)
    return ((M - m + 1)*np.cos(q*m) + np.sin(q*m)/np.tan(q))/(M + 1)


def cut_density(R, rcut):
    """R with its eigenvalues below rcut dropped (R^n on the kept states
    of one label), and the number of eigenvalues kept."""
    if R.size == 0:
        return R, 0
    p, V = np.linalg.eigh(R)
    sel = p > rcut
    return (V[:, sel]*p[sel]) @ V[:, sel].T, int(np.sum(sel))


def kpm_part(x, Wd, eshift, sign, M, kernel, guard, emin, emax, nq=None):
    """Pseudo-poles of one part of one block pair from Chebyshev moments.

    x: the energies of the discarded states of the block in which the
    recursion runs (ascending), Wd: (len(x), nkept) the weight of the pair
    (d, k) (the exact weights with the cut R), eshift: the kept energies,
    sign +1 for the electron part (pole x_d - E_k) and -1 for the hole
    part (E_k - x_d). The Chebyshev interval is [emin, emax], the whole
    spectrum of that block, as a recursion on H would need. The moments
    nu_m[k] = sum_d T_m(x_d) Wd[d, k] are exactly those of the recursion
    <phi_k| T_m(H) |psi_k> in exact arithmetic. guard: the lowest guard
    discarded states are kept as exact poles. Returns (w, W): the exact
    guard poles and, for each kept state k, nq pseudo-poles at the
    Chebyshev nodes with the weights that reproduce the truncated (and
    kernel-damped) expansion: sum_j W_jk f(x_j) = sum_m g_m nu_m[k] c_m(f)
    for every f, c_m its discrete Chebyshev coefficients on nq nodes."""
    nq = 2*M if nq is None else nq
    live = np.sum(np.abs(Wd), axis=0) > 0.0 # kept states that carry weight
    Wd, eshift = Wd[:, live], eshift[live]
    ws, Ws = [], []
    g = min(guard, len(x))
    if g:
        ws.append((sign*(x[:g, None] - eshift[None, :])).ravel())
        Ws.append(Wd[:g].ravel())
    xr, Wr = x[g:], Wd[g:]
    if len(xr):
        c = 0.5*(emax + emin)
        a = 0.5*(emax - emin)*1.01 + 1e-300
        xt = np.clip((xr - c)/a, -1.0, 1.0)
        T = np.cos(np.outer(np.arange(M), np.arccos(xt))) # M x nd
        nu = T @ Wr # M x nk
        gm = jackson(M) if kernel == "jackson" else np.ones(M)
        th = np.pi*(np.arange(nq) + 0.5)/nq
        C = np.cos(np.outer(th, np.arange(M)))*gm[None, :]
        C[:, 1:] *= 2.0
        C /= nq
        Wq = C @ nu # nq x nk
        xq = c + a*np.cos(th)
        ws.append((sign*(xq[:, None] - eshift[None, :])).ravel())
        Ws.append(Wq.ravel())
    if not ws:
        return np.zeros(0), np.zeros(0)
    return np.concatenate(ws), np.concatenate(Ws)


def shell_kpm(shells, RK, n, name, M, col, rcut=0.0, kernel="none",
              guard=0, nq=None):
    """Add to col the poles of shell n < N from Chebyshev moments of M
    terms, R^n cut at rcut (absolute: its trace is 1), guard discarded
    states per block exact. Returns the rank of the cut R^n and the
    number of kept states."""
    sh = shells[n]
    st = nrg._stored(sh)
    ranks, cuts = [], {}
    for lab, R in RK[n].items():
        cuts[lab], r = cut_density(R, rcut)
        ranks.append(r)
    for (lo, li), (KD, DK, DD) in st["ops"][name].items():
        ko, ki = sh.nk[lo], sh.nk[li]
        elo, eli = sh.e[lo], sh.e[li]
        if KD.size: # hole: recursion in li over its discarded states
            Wd = (KD*(cuts[lo] @ KD)).T # (nd_li, ko)
            col.add(*kpm_part(eli[ki:], Wd, elo[:ko], -1.0, M, kernel,
                              guard, eli[0], eli[-1], nq))
        if DK.size: # electron: recursion in lo over its discarded states
            Wd = DK*(DK @ cuts[li]) # (nd_lo, ki)
            col.add(*kpm_part(elo[ko:], Wd, eli[:ki], 1.0, M, kernel,
                              guard, elo[0], elo[-1], nq))
    return dict(rank=int(sum(ranks)), nkept=int(sum(sh.nk.values())))


def collector(omega_N, w_max, bins_per_decade=200):
    """The binned collector of spectral_poles at T = 0."""
    return nrg._Collector(bins_per_decade, 1e-4*omega_N, w_max)


def broadened(col, omega_N, b=B, es=ES):
    """The curve of nrgspectral at T = 0 (omega0 = omega_N, floor
    30 omega_N) of the binned poles of col."""
    om, wt = col.poles()
    return nrg.curve(es, om, wt, T=0.0, omega_N=omega_N, b=b)
