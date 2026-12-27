"""The exact-shell NRG of nrgspectral on spin multiplets (SU(2)).

nrgspectral labels the states of a shell by (Q, 2Sz) and diagonalizes
every block, so each member of a multiplet is found again in a block of
its own. When the Hamiltonian commutes with the total spin, the states
of a shell are multiplets |Q S M; i> with one energy, and the block
(Q, S) of the highest-weight states holds all of them. This module runs
the iteration of nrgspectral (the same truncation, the same complete
basis of Anders and Schiller, the same full density matrix of
Weichselbaum and von Delft) on these blocks, with reduced matrix
elements in place of matrices (Toth, Moca, Legeza and Zarand, PRB 78,
245109; Weichselbaum, Ann. Phys. 327, 2972). The derivation and the
checks are in docs/new_methods/su2_nrg/README.md.

Conventions. A label is (Q, 2S), integers. A spin-1/2 tensor operator
T has the reduced matrix elements

    <Q' S' M'|T_q|Q S M> = <S M; 1/2 q|S' M'> <Q' S'||T||Q S>,

Clebsch-Gordan coefficients of Condon and Shortley (cg). f^dag_s of a
site is such an operator with q = s/2. A shell n+1 is shell n times one
spinful site, coupled as |(l a) S M> = sum <S_l m_l; s_a m_a|S M>
|l m_l>|a m_a>, the old shell first, with the site multiplets a = 0
(empty), 1 (the doublet) and 2 (double occupancy). An operator of the
site carries the parity (-1)^Q of the old state, as in nrgspectral.

The start shell is any StartShell of nrgspectral that also holds the
total S^+ between its eigenstates (start.Sp, the builders of this
module add it). multiplets checks that H, S^+ and the operators have
the symmetry, and refuses a shell that has not (a Zeeman field).

What is returned is directly that of nrgspectral.spectral_poles: the
poles of the component of each operator that the start shell holds,
with keep counted in states (sum of 2S+1), so the two routes keep the
same states and give the same poles. At zero field the abelian spectra
of a component q = +1/2 and q = -1/2 are equal, and a pole of the pair
of multiplets (a, b) carries (2S_a+1)/2 times the reduced weight.

Two baths (a start shell with start.F2, the annihilator of the last
site of a second channel) run as on the abelian route, step="pair" or
"interleaved": one site per step, the hopping of a site to the reduced
f^dag of the last site of its own chain, and that of the other chain
carried as an operator of the old shell (iterate). The three
coefficients of one site serve both channels. Three baths (start.F3)
run the same way on step="interleaved", with the f^dag of both other
chains carried.

Not offered here: the device route and the storage modes of
nrgspectral (one lean storage). nrgspectral.impurity_poles and
impurity_didv take this route by default (su2="auto") when the shell
allows it, with one, two or three baths. The gapped bath of nrgpairing
(Route A) runs here too: spectral_poles takes env_eps, the mesh of a
gapped bath and the subgap peaks between bound multiplets. So does its
Route B, the physical chain with the pairing: a start shell that records
charge_mod = 2 has the labels (Q mod 2, 2S), the charges add modulo 2,
and iterate(delta=) puts the pairing of each added site into the step as
delta times the identity between its empty and its doubly occupied
singlet, with env_logz for the full density matrix at T > 0.

The slopes of adaptive broadening (docs/adaptive_broadening_plan.md,
phase 3) run here with one, two and three baths: dH/dx is a spin scalar
with dQ = 0, so its block is carried by multiplet like H, with the
reduced elements of the site terms and no new coefficient
(_shell_slopes), and a pole of a pair of multiplets has one sensitivity.
Not with a gapped bath or a pairing, as on the abelian route.
"""

import functools
import math
import warnings
from fractions import Fraction

import numpy as np

from . import capabilities, nrgspectral, wilsonchain
from .nrgthermo import _CLOC, _shifted
from .nrgspectral import (DEG_TOL, KEEP0_SAME, NRGSpectrum, StartShell,
                          _Collector, _check_keep, _last_omega, _logsumexp,
                          _nbytes, _start_keep)

SU2_TOL = 1e-8 # the symmetry checks of multiplets, relative (multiplets)
HW_CUT = 0.5 # S^- S^+ below this: highest weight (it is 0 or at least 2)


class SU2Error(ValueError):
    """The start shell does not have the spin symmetry the route needs."""


# ---------------------------------------------------------------------------
# Clebsch-Gordan coefficients and the coefficients of one step
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def cg(j1, m1, j2, m2, J, M):
    """<j1 m1; j2 m2|J M>, Condon-Shortley, every argument doubled (an
    integer): cg(1, 1, 1, -1, 0, 0) is <1/2 1/2; 1/2 -1/2|0 0>. Racah's
    formula in exact fractions, then one square root."""
    if m1 + m2 != M or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return 0.0
    if (j1 + m1) % 2 or (j2 + m2) % 2 or (J + M) % 2:
        return 0.0
    if J < abs(j1 - j2) or J > j1 + j2 or (j1 + j2 + J) % 2:
        return 0.0
    f = math.factorial
    a, b, c = (J + j1 - j2)//2, (J - j1 + j2)//2, (j1 + j2 - J)//2
    pre = Fraction((J + 1)*f(a)*f(b)*f(c), f((j1 + j2 + J)//2 + 1))
    pre *= (f((J + M)//2)*f((J - M)//2)*f((j1 - m1)//2)*f((j1 + m1)//2)
            *f((j2 - m2)//2)*f((j2 + m2)//2))
    s = Fraction(0)
    for k in range(c + 1):
        args = (k, c - k, (j1 - m1)//2 - k, (j2 + m2)//2 - k,
                (J - j2 + m1)//2 + k, (J - j1 - m2)//2 + k)
        if min(args) < 0:
            continue
        p = 1
        for x in args:
            p *= f(x)
        s += Fraction(-1 if k % 2 else 1, p)
    if s == 0:
        return 0.0
    return math.copysign(math.sqrt(float(pre*s*s)), float(s))


def _members(s2):
    """The doubled M of a multiplet of doubled spin s2, highest first."""
    return range(s2, -s2 - 1, -2)


# the multiplets of one spinful site: a = 0 (|0>), 1 (|up>, |dn>), 2
# (|up dn>), their charge and doubled spin, and their members in the
# basis of nrgthermo (|0>, |up>, |dn>, |up dn>)
_LOC_N = (0, 1, 2)
_LOC_S2 = (0, 1, 0)
_LOC_IDX = {(0, 0): 0, (1, 1): 1, (1, -1): 2, (2, 0): 3}


def _local_c():
    c = {}
    for s in (1, -1):
        m = np.zeros((4, 4))
        for (a1, a2), v in _CLOC[s].items():
            m[a1, a2] = v
        c[s] = m
    return c


_C = _local_c() # c_q of the site, q = +1 (up) and -1 (dn)


@functools.lru_cache(maxsize=None)
def hop_coef(sl, a, slp, ap, s):
    """The hopping sum_q f^dag_{q} (old shell) c_{q} (site) between the
    coupled states |(l' a') S S> and |(l a) S S> per unit of the reduced
    element <l'||f^dag||l>, without the parity (-1)^{Q_l}: sl, slp the
    doubled spins of l and l', a and ap = a - 1 the site multiplets, s the
    doubled spin of the block. It is a scalar, so M = S is enough."""
    sa, sap = _LOC_S2[a], _LOC_S2[ap]
    tot = 0.0
    for q in (1, -1):
        for ml in _members(sl):
            ma = s - ml
            c1 = cg(sl, ml, sa, ma, s, s)
            if c1 == 0.0:
                continue
            mlp, map_ = ml + q, ma - q # f^dag raises m_l, c lowers m_a
            if abs(mlp) > slp or abs(map_) > sap:
                continue
            c2 = cg(slp, mlp, sap, map_, s, s)
            we = cg(sl, ml, 1, q, slp, mlp)
            loc = _C[q][_LOC_IDX[(ap, map_)], _LOC_IDX[(a, ma)]]
            tot += c1*c2*we*loc
    return tot


@functools.lru_cache(maxsize=None)
def new_coef(sl, a, ap, s, sp):
    """<(l ap) S'||c^dag (site)||(l a) S>, the reduced element of f^dag of
    the added site, ap = a + 1, without the parity (-1)^{Q_l}; read at
    M' = S', q = +1/2."""
    sa, sap = _LOC_S2[a], _LOC_S2[ap]
    Mp, q = sp, 1
    M = Mp - q
    tot = 0.0
    for ml in _members(sl):
        ma = M - ml
        c1 = cg(sl, ml, sa, ma, s, M)
        if c1 == 0.0:
            continue
        map_ = ma + q
        if abs(map_) > sap:
            continue
        c2 = cg(sl, ml, sap, map_, sp, Mp)
        loc = _C[q][_LOC_IDX[(a, ma)], _LOC_IDX[(ap, map_)]] # <a'|c^dag|a>
        tot += c1*c2*loc
    return tot/cg(s, M, 1, q, sp, Mp)


@functools.lru_cache(maxsize=None)
def old_coef(sl, slp, a, s, sp):
    """<(l' a) S'||O||(l a) S> per unit of <l'||O||l>, for a spin-1/2
    tensor operator O of the old shell (carried as O x 1, no sign); read
    at M' = S', q = +1/2."""
    sa = _LOC_S2[a]
    Mp, q = sp, 1
    M = Mp - q
    tot = 0.0
    for ml in _members(sl):
        ma = M - ml
        c1 = cg(sl, ml, sa, ma, s, M)
        if c1 == 0.0:
            continue
        mlp = ml + q
        if abs(mlp) > slp:
            continue
        tot += c1*cg(slp, mlp, sa, ma, sp, Mp)*cg(sl, ml, 1, q, slp, mlp)
    return tot/cg(s, M, 1, q, sp, Mp)


@functools.lru_cache(maxsize=None)
def carry_coef(sl, slp, a, s, sp, k2):
    """old_coef for a tensor operator O of the old shell of any rank
    k2/2 (k2 doubled, 2 for a spin): <(l' a) S'||O||(l a) S> per unit of
    <l'||O||l>, carried as O x 1, no sign. It is read at the member pair
    (M', q) of the largest |<S M; k q|S' M'>|, since for k = 1 the pair
    M' = S' of old_coef can have a zero coefficient; 0 when S and S' are
    not coupled by rank k. A scalar (k2 = 0) does not change the spins,
    and its coefficient is exactly 1 for S = S' and S_l = S_l' (the sum
    of the squares of one column of Clebsch-Gordan coefficients)."""
    if k2 == 0:
        return 1.0 if (sl == slp and s == sp) else 0.0
    sa = _LOC_S2[a]
    best = (0.0, None, None)
    for q in range(-k2, k2 + 1, 2):
        for Mp in _members(sp):
            c = cg(s, Mp - q, k2, q, sp, Mp)
            if abs(c) > abs(best[0]) + 1e-14:
                best = (c, Mp, q)
    den, Mp, q = best
    if den == 0.0:
        return 0.0
    M = Mp - q
    tot = 0.0
    for ml in _members(sl):
        ma = M - ml
        c1 = cg(sl, ml, sa, ma, s, M)
        if c1 == 0.0:
            continue
        mlp = ml + q
        if abs(mlp) > slp:
            continue
        tot += c1*cg(slp, mlp, sa, ma, sp, Mp)*cg(sl, ml, k2, q, slp, mlp)
    return tot/den


# ---------------------------------------------------------------------------
# start shells with S^+, and their multiplets
# ---------------------------------------------------------------------------

def _shell_with_spin(start, Sp):
    """start (a StartShell) with Sp attached: {(lab, up): <up|S^+|lab>}."""
    return StartShell(start.E, start.F, start.ops, start.shift,
                      anti=start.anti, omega=start.omega, info=start.info,
                      F2=getattr(start, "F2", None), Sp=Sp,
                      F3=getattr(start, "F3", None),
                      obs=getattr(start, "obs", None))


def _dense_spin_shell(H, labels, c, ops, shift, Splus, omega, info,
                      mod=None, **extra):
    """nrgspectral._shell_from_dense with the total S^+ (dense, Splus) in
    the eigenbasis as well: it goes in as one more operator of shift
    (0, 2) and comes out as start.Sp. mod=2 is the shell of a pairing,
    with the labels (Q mod 2, 2Sz) (Route B of nrgpairing). extra (c2,
    c3, obs) goes to _shell_from_dense."""
    key = "__S+"
    kw = dict(extra) if mod is None else dict(extra, mod=mod)
    st = nrgspectral._shell_from_dense(H, labels, c, dict(ops, **{key: Splus}),
                                       dict(shift, **{key: (0, 2)}), omega,
                                       info=info, **kw)
    Sp = {(li, lo): M for (lo, li), M in st.ops.pop(key).items()}
    st.shift.pop(key)
    st.anti.pop(key)
    return _shell_with_spin(st, Sp)


@capabilities.experimental("stm.nrg_cluster")
def cluster_shell(Hc, s2, Sz, Sp, spin, JK=0.2, U=0.0, eps0=0.0, omega=1.0,
                  operators="tip", info=None, spins=None):
    """nrgspectral.cluster_shell with the total S^+ of the shell: spin is
    the total S^+ of the cluster in the basis of Hc (Sz, Sp are those of
    the spin under the tip, as there). The StartShell is that of
    nrgspectral.cluster_shell, term for term, with Sp attached;
    operators="spin" gives S^z and S^+ of the spin under the tip, "Sz" and
    "S+", the components q = 0 and +1 of a rank-1 tensor operator, and
    "spins" those of every spin of spins (nrgspectral.cluster_shell)."""
    ops_all = nrgspectral._spin_ops_all(operators, spins)
    m = Hc.shape[0]
    I4 = np.eye(4)
    cl = nrgspectral._local_site()
    c = {s: np.kron(np.eye(m), cl[s]) for s in (1, -1)}
    nloc = c[1].T @ c[1] + c[-1].T @ c[-1]
    szl = 0.5*(c[1].T @ c[1] - c[-1].T @ c[-1])
    spl = c[1].T @ c[-1] # s^+ = f^dag_up f_dn
    S_z, S_p = np.kron(Sz, I4), np.kron(Sp, I4)
    S_m = S_p.T
    H = np.kron(Hc, I4) + eps0*nloc
    H = H + JK*(S_z @ szl + 0.5*(S_p @ spl.T + S_m @ spl))
    one = np.eye(4*m)
    cd = {s: c[s].T for s in (1, -1)}
    if operators == "spin":
        ops, shift = nrgspectral.spin_operators(S_z, S_p)
    elif operators == "spins":
        ops, shift = ops_all(I4)
    else:
        if operators == "tip":
            ops = {"up": 0.5*(cd[1] @ (U*one + S_z) + cd[-1] @ S_p),
                   "dn": 0.5*(cd[1] @ S_m + cd[-1] @ (U*one - S_z))}
        else:
            ops = {"up": cd[1], "dn": cd[-1]}
        shift = {"up": (1, 1), "dn": (1, -1)}
    labels = [(nrgspectral._NLOC[a], int(s2[k]) + nrgspectral._S2LOC[a])
              for k in range(m) for a in range(4)]
    Splus = np.kron(np.asarray(spin, dtype=float), I4) + spl
    return _dense_spin_shell(H, labels, c, ops, shift, Splus, omega, info)


@capabilities.experimental("stm.nrg_cluster")
def spin_cluster_shell(ns=1, site=None, Js=0.5, JK=0.2, B=0.0, U=0.0,
                       eps0=0.0, omega=1.0, operators="tip", S=None):
    """nrgspectral.spin_cluster_shell (without project and Dz) with the
    total S^+ attached. B != 0 gives a shell that multiplets refuses."""
    ns = int(ns)
    if not 1 <= ns <= nrgspectral.MAX_START_SPINS:
        raise ValueError("spin_cluster_shell: 1 <= ns <= %d, got %r"
                         % (nrgspectral.MAX_START_SPINS, ns))
    if site is None:
        site = ns - 1
    if site != int(site) or not 0 <= site < ns:
        raise ValueError("site must be one of the spins 0..%d, got %r"
                         % (ns - 1, site))
    site = int(site)
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(ns, Js, B, S=S)
    return cluster_shell(Hc, s2, Sz[site], Sp[site], sum(Sp), JK=JK, U=U,
                         eps0=eps0, omega=omega, operators=operators,
                         info=dict(ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
                                   eps0=eps0, operators=operators,
                                   project=None, S=S),
                         spins=list(zip(Sz, Sp)))


@capabilities.experimental("stm.nrg_cluster")
def dense_cluster_blocks(H, cup, cdn, v=None, tips=None, tol=1e-10):
    """nrgspectral.dense_cluster_blocks, with the total S^+ of the cluster
    between its eigenstates as well: returns (E, F, ops, Sp), Sp
    {(lab, up): <up|S^+|lab>} with up = (Ne, 2Sz + 2), the input of
    fermion_impurity_shell here. Sp is the E.Sp of nrgspectral."""
    E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=v, tips=tips,
                                                 tol=tol)
    return E, F, ops, E.Sp


@capabilities.experimental("stm.nrg_cluster")
def fermion_impurity_shell(E, F, ops=None, Sp=None, **kwargs):
    """nrgspectral.fermion_impurity_shell(E, F, ops, Sp=Sp, **kwargs),
    which needs Sp here: the total S^+ between the eigenstates of E, as
    dense_cluster_blocks gives it, or E.Sp. It is relabeled and cut as
    the shell (the window keeps whole multiplets, which multiplets
    checks)."""
    if Sp is None:
        Sp = getattr(E, "Sp", None)
    if Sp is None:
        raise ValueError("fermion_impurity_shell of nrgsu2 needs Sp, the "
                         "total S^+ between the eigenstates of the cluster")
    return nrgspectral.fermion_impurity_shell(E, F, ops, Sp=Sp, **kwargs)


class SU2Start(object):
    """The start shell in multiplets (multiplets).

    E: {(Q, 2S): energies of the highest-weight states, ascending}.
    F: {(out, in): <out||f^dag||in>} of the last site of the shell, out =
    in + (1, +-1), between all multiplets, and F2 and F3 the same for
    the last site of a second and a third bath (None without them). ops: {name: {(out, in):
    reduced matrix}}, q: {name: +1 or -1}, the component of each operator
    that the abelian shell holds, and shift {name: dQ}. start is the
    abelian StartShell it came from (for the sum rule), members
    {(Q, 2S): {2M: vectors}} the members of every multiplet in the
    abelian blocks (Q, 2M), and checks the largest relative residual of
    each symmetry check."""

    def __init__(self, **kw):
        self.__dict__.update(kw)

    def with_omega(self, omega):
        out = SU2Start(**self.__dict__)
        out.omega = float(omega)
        return out


def _as_array(M):
    """M as a float array, or as a complex one when it is complex (a shell
    with a pairing with a phase); a float array is returned as it is."""
    return np.asarray(M, dtype=complex if np.iscomplexobj(M) else float)


def _complex_su2(start):
    """Whether an SU2Start holds a complex block (the reduced f of a bath
    channel or an operator), as the shell of a junction with a phase
    gives it."""
    blocks = [M for F in (start.F, getattr(start, "F2", None),
                          getattr(start, "F3", None)) if F is not None
              for M in F.values()]
    blocks += [M for b in start.ops.values() for M in b.values()]
    return any(np.iscomplexobj(M) for M in blocks)


def _spread(E):
    allE = np.concatenate([np.asarray(e, dtype=float) for e in E.values()])
    s = float(np.max(allE) - np.min(allE)) if allE.size else 0.0
    return s if s > 0.0 else max(1.0, float(np.max(np.abs(allE), initial=0.0)))


def _reduced(T, q, dQ, mem, E, mod=None, k2=1):
    """The reduced matrix elements of the spin-1/2 tensor operator whose
    q component (+1 or -1) has the abelian blocks T {(out, in): matrix},
    between the multiplet blocks of mem (members). Read at one member
    pair per block pair. mod: the charges are added modulo it (a shell
    of a pairing, the labels (Q mod 2, 2S)). k2=2 is a rank-1 operator
    (a spin), q its doubled component (-2, 0 or 2): _reduced_rank1."""
    if k2 != 1:
        return _reduced_rank1(T, q, dQ, mem, mod, k2)
    red = {}
    for b in mem:
        for sa in (b[1] + 1, b[1] - 1):
            a = (_shifted(b, (dQ, 0), mod)[0], sa)
            if sa < 0 or a not in mem:
                continue
            for ma in _members(sa):
                mb = ma - q
                if abs(mb) <= b[1] and cg(b[1], mb, 1, q, sa, ma) != 0.0:
                    break
            else: # cannot happen for |S_a - S_b| = 1/2
                raise RuntimeError("no member pair of %r and %r" % (a, b))
            key = ((a[0], ma), (b[0], mb))
            M = T.get(key)
            Xa, Xb = mem[a][ma], mem[b][mb]
            if M is None:
                r = np.zeros((Xa.shape[1], Xb.shape[1]))
            else:
                r = (Xa.conj().T @ M @ Xb)/cg(b[1], mb, 1, q, sa, ma)
            red[(a, b)] = r
    return red


def _reduced_rank1(T, q, dQ, mem, mod, k2):
    """_reduced for a tensor operator of rank k2/2 (k2 = 2, a spin), its
    component q doubled: S' runs over S - k ... S + k, and the member
    pair read is the one of the largest Clebsch-Gordan coefficient. A
    pair that rank k cannot couple (two singlets for k = 1) has no
    reduced element."""
    red = {}
    for b in mem:
        for sa in range(b[1] - k2, b[1] + k2 + 1, 2):
            a = (_shifted(b, (dQ, 0), mod)[0], sa)
            if sa < 0 or a not in mem:
                continue
            best = (0.0, None, None)
            for ma in _members(sa):
                mb = ma - q
                if abs(mb) <= b[1]:
                    c = cg(b[1], mb, k2, q, sa, ma)
                    if abs(c) > abs(best[0]) + 1e-14:
                        best = (c, ma, mb)
            c, ma, mb = best
            if c == 0.0:
                continue
            M = T.get(((a[0], ma), (b[0], mb)))
            Xa, Xb = mem[a][ma], mem[b][mb]
            if M is None:
                red[(a, b)] = np.zeros((Xa.shape[1], Xb.shape[1]))
            else:
                red[(a, b)] = (Xa.conj().T @ M @ Xb)/c
    return red


def _rebuild_error(T, q, red, mem, k2=1):
    """max|T - the blocks rebuilt from red by Wigner-Eckart|, over every
    abelian block of T and every block that red reaches; k2 the doubled
    rank of the operator."""
    rebuilt = {}
    for (a, b), r in red.items():
        for mb in _members(b[1]):
            ma = mb + q
            c = cg(b[1], mb, k2, q, a[1], ma)
            if c == 0.0:
                continue
            key = ((a[0], ma), (b[0], mb))
            X = c*(mem[a][ma] @ r @ mem[b][mb].conj().T)
            rebuilt[key] = rebuilt[key] + X if key in rebuilt else X
    err = 0.0
    for key in set(T) | set(rebuilt):
        A = T.get(key)
        Bm = rebuilt.get(key)
        if A is None:
            err = max(err, float(np.max(np.abs(Bm), initial=0.0)))
        elif Bm is None:
            err = max(err, float(np.max(np.abs(A), initial=0.0)))
        else:
            err = max(err, float(np.max(np.abs(A - Bm), initial=0.0)))
    return err


@capabilities.experimental("stm.nrg_cluster")
def multiplets(start, tol=SU2_TOL):
    """The multiplets of a StartShell that holds the total S^+ (start.Sp,
    from the builders of this module): an SU2Start.

    Checks, each relative, raising SU2Error above tol: S^+ is a spin
    raising operator ([S^+, S^-] = 2 S^z on every block); H commutes with
    it (|E_a - E_b| <S^+>_ab against the spread of the energies), which a
    Zeeman field breaks; the number of highest-weight states is
    d(Q, 2S) - d(Q, 2S + 2) in every block; and f^dag of the last site
    (of each bath, start.F2 and start.F3 for a second and a third one)
    and every operator are
    spin-1/2 tensor operators (their abelian blocks rebuilt from the
    reduced elements by Wigner-Eckart).

    A shell that records its field (info["B"], set by the shell builders)
    is refused unless that field is exactly 0: a field the builder kept
    (B != 0, or None for flip=False or a detected flip gap) is far below
    tol relative to the spread of a cluster and still polarizes a free
    moment at T = 0, so no spectral tolerance decides it (hole hunt of
    2026-12-18)."""
    info = getattr(start, "info", None) or {}
    mod = info.get("charge_mod") # a shell of a pairing (Route B)
    if "B" in info and info["B"] != 0.0:
        raise SU2Error("the start shell records a field (info['B'] = %r), "
                       "which the route on spin multiplets drops; it takes "
                       "the abelian route" % (info["B"],))
    Sp = getattr(start, "Sp", None)
    if Sp is None:
        raise ValueError("the start shell holds no total S^+ (start.Sp): "
                         "build it with the shell builders of nrgsu2")
    E = {lab: np.asarray(e, dtype=float) for lab, e in start.E.items()}
    dim = {lab: len(e) for lab, e in E.items()}
    for (lo, up), M in Sp.items():
        if up != (lo[0], lo[1] + 2) or lo not in E or up not in E:
            raise ValueError("Sp block %r is not between two blocks of the "
                             "shell that differ by 2Sz = 2" % ((lo, up),))
        if np.shape(M) != (dim[up], dim[lo]):
            raise ValueError("Sp block %r has shape %r, the blocks hold %d "
                             "and %d states" % ((lo, up), np.shape(M),
                                                dim[up], dim[lo]))

    def sp(lab):
        up = (lab[0], lab[1] + 2)
        if up not in E:
            return np.zeros((0, dim[lab]))
        M = Sp.get((lab, up))
        return np.zeros((dim[up], dim[lab])) if M is None else M

    checks = {}
    # S^+ raises the spin: [S^+, S^-] = 2 S^z
    smax = max(abs(lab[1]) for lab in E)
    err = 0.0
    for lab in E:
        dn = (lab[0], lab[1] - 2)
        A = -sp(lab).conj().T @ sp(lab) - lab[1]*np.eye(dim[lab])
        if dn in E:
            A = A + sp(dn) @ sp(dn).conj().T
        err = max(err, float(np.max(np.abs(A), initial=0.0)))
    checks["raising"] = err/max(1.0, smax**2)
    if checks["raising"] > tol:
        raise SU2Error("start.Sp is not the total S^+: [S^+, S^-] - 2S^z "
                       "is %.3g" % err)
    # H commutes with S^+
    spread = _spread(E)
    err = 0.0
    for lab in E:
        up = (lab[0], lab[1] + 2)
        if up in E:
            M = sp(lab)
            err = max(err, float(np.max(np.abs(
                (E[up][:, None] - E[lab][None, :])*M), initial=0.0)))
    checks["commutator"] = err/spread
    if checks["commutator"] > tol:
        raise SU2Error("the start shell is not spin symmetric: [H, S^+] is "
                       "%.3g of the spread of its energies (a magnetic "
                       "field?); use nrgspectral" % checks["commutator"])
    # highest-weight states and their members
    hw = {}
    for lab in sorted(E):
        if lab[1] < 0:
            continue
        nup = dim.get((lab[0], lab[1] + 2), 0)
        if nup > dim[lab]:
            raise SU2Error("block %r has %d states and %r has %d: not "
                           "multiplets" % (lab, dim[lab],
                                           (lab[0], lab[1] + 2), nup))
        M = sp(lab)
        if M.shape[0]:
            w, X = np.linalg.eigh(M.conj().T @ M)
            null = X[:, w < HW_CUT]
        else:
            null = np.eye(dim[lab])
        if null.shape[1] != dim[lab] - nup:
            raise SU2Error("block %r: %d highest-weight states for %d "
                           "multiplets" % (lab, null.shape[1], dim[lab] - nup))
        if null.shape[1] == 0:
            continue
        e, W = np.linalg.eigh((null*E[lab][:, None]).conj().T @ null)
        hw[lab] = (e, null @ W)
    mem = {}
    for lab, (e, V) in hw.items():
        q0, s2 = lab
        out = {s2: V}
        cur = V
        for m2 in list(_members(s2))[:-1]:
            dn = (q0, m2 - 2)
            if dn not in E:
                raise SU2Error("the member 2M = %d of %r is missing" % (m2 - 2,
                                                                       lab))
            norm = 0.5*math.sqrt(s2*(s2 + 2) - m2*(m2 - 2))
            cur = (sp(dn).conj().T @ cur)/norm
            out[m2 - 2] = cur
        mem[lab] = out
    # f^dag of the last site (of each channel) and the operators: reduced
    # elements, checked
    def last_site(F, key, what):
        scale_f = 0.0
        Td = {1: {}, -1: {}}
        for s in (1, -1):
            for (lo, up), M in F[s].items():
                Td[s][(up, lo)] = _as_array(M).conj().T
                scale_f = max(scale_f, float(np.max(np.abs(M), initial=0.0)))
        red = _reduced(Td[1], 1, 1, mem, E, mod)
        err = max(_rebuild_error(Td[s], s, red, mem) for s in (1, -1))
        checks[key] = err/max(scale_f, 1e-300)
        if checks[key] > tol:
            raise SU2Error("f^dag of the last site %sof the start shell is "
                           "not a spin-1/2 tensor operator (%.3g)"
                           % (what, checks[key]))
        return red

    Fred = last_site(start.F, "f", "")
    F2 = getattr(start, "F2", None)
    F2red = None if F2 is None else last_site(F2, "f2", "of channel 2 ")
    F3 = getattr(start, "F3", None)
    F3red = None if F3 is None else last_site(F3, "f3", "of channel 3 ")
    ops, q, shift, rank = {}, {}, {}, {}
    for name, blocks in start.ops.items():
        dQ, s = start.shift[name]
        # an odd operator is a spin-1/2 tensor operator (a fermion), an
        # even one a spin scalar (rank 0: a charge, a pair) or a component
        # of a rank-1 operator (a spin), which its blocks decide
        k2 = 2 if nrgspectral._even(start.shift[name]) else 1
        if k2 == 1 and s not in (1, -1):
            raise SU2Error("operator %r changes 2Sz by %r, not by +-1"
                           % (name, s))
        if k2 == 2 and s not in (-2, 0, 2):
            raise SU2Error("operator %r keeps the fermion parity and changes "
                           "2Sz by %r, not by 0 or +-2" % (name, s))
        T = {key: _as_array(M) for key, M in blocks.items()}
        scale = max([float(np.max(np.abs(M), initial=0.0))
                     for M in T.values()] + [1e-300])
        red = None
        if k2 == 2 and s == 0:
            # S^z and a scalar have the same shift. A scalar is diagonal
            # in S with one element for all members, the q = 0 component
            # of rank 1 goes as M, so a nonzero operator passes at most
            # one of the two rebuilds
            red0 = _reduced(T, 0, dQ, mem, E, mod, k2=0)
            err = _rebuild_error(T, 0, red0, mem, k2=0)/scale
            if err <= tol:
                red, k2 = red0, 0
        if red is None:
            red = _reduced(T, s, dQ, mem, E, mod, k2=k2)
            err = _rebuild_error(T, s, red, mem, k2=k2)/scale
        checks["op %s" % (name,)] = err
        if err > tol:
            what = {1: "a component of a spin-1/2 tensor operator",
                    2: "a component of a rank-1 tensor operator"
                    + (" or a spin scalar" if s == 0 else "")}[k2]
            raise SU2Error("operator %r is not %s (%.3g)" % (name, what, err))
        ops[name], q[name], shift[name], rank[name] = red, s, dQ, k2
    return SU2Start(E={lab: e for lab, (e, V) in hw.items()}, F=Fred,
                    F2=F2red, F3=F3red, ops=ops, q=q, shift=shift, omega=start.omega,
                    info=dict(start.info), start=start, members=mem,
                    checks=checks, rank=rank)


# ---------------------------------------------------------------------------
# the forward pass
# ---------------------------------------------------------------------------

class _Shell(object):
    """One shell: e {(Q, 2S): multiplet energies relative to the shell
    ground state}, e0, de, nk (kept multiplets per label), U, comps, ops
    {name: {(out, in): reduced}}, omega; after _Lean.trim, store."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def _truncate(e, keep, omega):
    """Kept multiplets per label: nrgspectral._truncate on the states, each
    multiplet repeated 2S+1 times, so keep counts states and the cut is
    the same as on the abelian route."""
    rep = {lab: np.repeat(v, lab[1] + 1) for lab, v in e.items()}
    nk = nrgspectral._truncate(rep, keep, omega)
    return {lab: n//(lab[1] + 1) for lab, n in nk.items()}


def _components(E, mod=None):
    """For every label of the next shell, the list of (old label, site
    multiplet a, offset, size) of its product basis, and its dimension.
    mod: the charges are added modulo it (Route B, a pairing), so the
    empty and the doubly occupied site join one block."""
    comps = {}
    for lab in sorted(E):
        q0, s2 = lab
        for a, news in ((0, (s2,)), (1, (s2 + 1, s2 - 1)), (2, (s2,))):
            for ns2 in news:
                if ns2 >= 0:
                    q = _shifted(lab, (_LOC_N[a], 0), mod)[0]
                    comps.setdefault((q, ns2), []).append([lab, a])
    out = {}
    for new, cl in comps.items():
        d = 0
        for c in cl:
            k = len(E[c[0]])
            c += [d, k]
            d += k
        out[new] = (cl, d)
    return out


def _block_hamiltonian(E, F, cl, d, s2, eps, t, mod=None, delta=None,
                       dtype=None):
    """H of the block (Q, 2S = s2) of the next shell in its product basis:
    the old energies, eps n_site and t sum_q (f^dag_{old q} c_q + h.c.),
    F the reduced f^dag of the old last site between kept multiplets.
    mod: the charges are added modulo it (Route B). delta adds the
    pairing delta (c^dag_up c^dag_dn + h.c.) of the new site: a scalar
    that maps its empty singlet to its doubly occupied one with the
    coefficient 1 (|up dn> = c^dag_up c^dag_dn |0>), so in the coupled
    basis it is delta times the identity between the components (l, 0)
    and (l, 2) of every old multiplet l, which have the spin of l, with
    no Clebsch-Gordan coefficient and no sign: the tables of the normal
    case without the charge label (the SPSU2 symmetry of NRG Ljubljana).
    A complex delta (a phase) is delta from (l, 0) to (l, 2) and
    conj(delta) back, the term delta c^dag_up c^dag_dn + conj(delta)
    c_dn c_up, a spin scalar for any phase; dtype=complex makes H complex
    Hermitian (nrgspectral.iterate), and the default is the real H, bit
    for bit."""
    H = np.zeros((d, d), dtype=float if dtype is None else dtype)
    where = {}
    for lab, a, o, k in cl:
        H[np.arange(o, o + k), np.arange(o, o + k)] = E[lab] + eps*_LOC_N[a]
        where[(lab, a)] = (o, k)
    for lab2, a2, o2, k2 in cl:
        if a2 == 0:
            continue
        for ds in (1, -1):
            lab1 = _shifted(lab2, (1, ds), mod)
            if (lab1, a2 - 1) not in where or (lab1, lab2) not in F:
                continue
            c = hop_coef(lab2[1], a2, lab1[1], a2 - 1, s2)
            if c == 0.0:
                continue
            o1, k1 = where[(lab1, a2 - 1)]
            sign = -1.0 if lab2[0] % 2 else 1.0
            blk = (t*c*sign)*F[(lab1, lab2)]
            H[o1:o1+k1, o2:o2+k2] += blk
            H[o2:o2+k2, o1:o1+k1] += blk.conj().T
    if delta is not None and delta != 0.0:
        for lab, a, o, k in cl:
            if a == 0 and (lab, 2) in where:
                o3 = where[(lab, 2)][0]
                idx = np.arange(k)
                H[o3 + idx, o + idx] += delta # delta c^dag_up c^dag_dn
                H[o + idx, o3 + idx] += np.conj(delta)
    return H


def _site_f(comps, U, nk, mod=None):
    """<out||f^dag||in> of the site just added, between kept multiplets,
    with the parity (-1)^Q of the old state; stacked row slices of the
    eigenvectors, as nrgspectral._site_f. mod: the charges are added
    modulo it (Route B)."""
    F = {}
    for lab, k in nk.items():
        if k == 0:
            continue
        cl, d = comps[lab]
        for ds in (1, -1):
            lab2 = _shifted(lab, (1, ds), mod)
            k2 = nk.get(lab2, 0)
            if k2 == 0:
                continue
            pos2 = {(l, a): o for l, a, o, kk in comps[lab2][0]}
            left, right = [], []
            for l, a, o, kk in cl:
                if a == 2 or (l, a + 1) not in pos2:
                    continue
                c = new_coef(l[1], a, a + 1, lab[1], lab2[1])
                if c == 0.0:
                    continue
                if l[0] % 2:
                    c = -c
                o1 = pos2[(l, a + 1)]
                left.append(c*U[lab2][o1:o1+kk, :k2])
                right.append(U[lab][o:o+kk, :k])
            if left:
                F[(lab2, lab)] = (np.concatenate(left, axis=0).conj().T
                                  @ np.concatenate(right, axis=0))
    return F


def _carry(blocks, comps, U, dQ, kept_next=None, mod=None, kr=1):
    """A spin-1/2 tensor operator of the first sites, O x 1, between all
    multiplets of the next shell, from its reduced blocks between the kept
    multiplets of the previous one (old_coef per piece), as
    nrgspectral._carry, kept_next (the kept multiplets per label of the
    next shell, for a shell that _Lean.trim cuts at T = 0) included.
    mod: the charges are added modulo it (Route B). kr=2, the doubled
    rank, is a rank-1 operator (a spin): S changes by -1, 0 or 1
    (carry_coef per piece)."""
    out = {}
    pos = {lab: {(l, a): (o, k) for l, a, o, k in cl}
           for lab, (cl, d) in comps.items()}
    steps = (1, -1) if kr == 1 else tuple(range(-kr, kr + 1, 2))
    for li, (cl, d) in comps.items():
        for ds in steps:
            lo = _shifted(li, (dQ, ds), mod)
            if lo not in comps:
                continue
            left, right = [], []
            for l, a, o, k in cl:
                for dsl in steps:
                    lp = _shifted(l, (dQ, dsl), mod)
                    if (lp, a) not in pos[lo] or (lp, l) not in blocks:
                        continue
                    c = (old_coef(l[1], lp[1], a, li[1], lo[1]) if kr == 1
                         else carry_coef(l[1], lp[1], a, li[1], lo[1], kr))
                    if c == 0.0:
                        continue
                    o2, k2 = pos[lo][(lp, a)]
                    left.append(U[lo][o2:o2+k2])
                    right.append(c*(blocks[(lp, l)][:k2, :k] @ U[li][o:o+k]))
            if left and kept_next is not None: # T = 0, to be trimmed
                out[(lo, li)] = nrgspectral._without_discarded_pairs(
                    np.concatenate(left, axis=0),
                    np.concatenate(right, axis=0),
                    kept_next.get(lo, 0), kept_next.get(li, 0))
                continue
            if left:
                out[(lo, li)] = (np.concatenate(left, axis=0).conj().T
                                 @ np.concatenate(right, axis=0))
    return out


def _levels(e, omega, nlev):
    """nrgspectral._levels on multiplets: the lowest nlev states, each
    multiplet repeated 2S+1 times, in units of omega."""
    allE = np.sort(np.concatenate([np.repeat(v, lab[1] + 1)
                                   for lab, v in e.items()]))
    return allE[:nlev]/omega


def _start_slopes(su2, seed):
    """dH/dx on the start shell by multiplet, {(Q, 2S): matrix}: the seed
    of nrgspectral._start_slopes (sum_a seed[a] N_a of the last site of
    each bath channel) on the abelian shell, read on the highest-weight
    member of each multiplet. dH/dx is a spin scalar, so that member
    gives its reduced block. Zero with seed None."""
    D = {lab: np.zeros((len(e), len(e))) for lab, e in su2.E.items()}
    if seed is None:
        return D
    Dab = nrgspectral._start_slopes(su2.start, seed)
    for lab in D:
        X = su2.members[lab][lab[1]]
        D[lab] = X.T @ Dab[(lab[0], lab[1])] @ X
    return D


def _shell_slopes(comps, U, raw, kE, kF, DK, ek, tk, dek, dtk, nk_new, e,
                  omega, delta=None):
    """nrgspectral._shell_slopes on multiplets. dH/dx is a spin scalar
    with dQ = 0, so in the coupled basis of a block (Q, 2S) its old part
    is the reduced kept block DK of the previous shell on the diagonal
    components (l, a), and its site part is that of H with the derivative
    coefficients: dH/dx = BD + diag(dek N - c h0) + c H with c = dtk/tk,
    and H U = U diag(raw). No new coefficient, and no flip average (the
    members of a multiplet share one slope). Returns d {lab: slopes of
    the multiplets}, the kept block for the next shell, both centered on
    the ground multiplet, and the slope ambiguity of the shell."""
    d, DKn, amb = {}, {}, 0.0
    for lab, (cl, dim) in comps.items():
        V, ev, k = U[lab], raw[lab], nk_new[lab]
        Z = np.empty((dim, V.shape[1])) # BD V
        for l, a, o, kk in cl:
            np.matmul(DK[l], V[o:o+kk], out=Z[o:o+kk])
        nl = np.concatenate([np.full(kk, float(_LOC_N[a]))
                             for l, a, o, kk in cl])
        if tk != 0.0:
            c = dtk/tk
            h0 = np.concatenate([kE[l] + ek*_LOC_N[a] for l, a, o, kk in cl])
            Z += V*((dek*nl - c*h0)[:, None] + c*ev[None, :])
            if delta: Z -= c*nrgspectral._pair_times(cl, V, delta, 2)
        else: # a decoupled site: the hopping is not in H, so it is built
            zero = {l: np.zeros(len(M)) for l, M in DK.items()}
            Hop = _block_hamiltonian(zero, kF, cl, dim, lab[1], 0.0, 1.0,
                                     mod=None if delta is None else 2)
            Z += (dek*nl)[:, None]*V + dtk*(Hop @ V)
        d[lab] = np.einsum("ij,ij->j", V, Z)
        M = V[:, :k].T @ Z[:, :k]
        DKn[lab] = 0.5*(M + M.T)
        amb = max(amb, nrgspectral._ambiguity(e[lab], V, Z, omega))
    nrgspectral._center_slopes(d, DKn, e)
    return d, DKn, amb


def iterate(start, eps, t, keep=400, keep0=KEEP0_SAME, stop_omega=None,
            stop_tol=None, stop_nlev=16, stop_extra=4, step="pair",
            channels=None, _lean=None, delta=None, dz=None, seed=None):
    """The forward pass of nrgspectral.iterate on multiplets: start an
    SU2Start (multiplets), one site per (eps[k], t[k]), keep and keep0
    counted in states. stop_omega, stop_tol, stop_nlev and stop_extra
    are the stop rules of nrgspectral.iterate, with the levels counted in
    states, so the two routes stop at the same shell. Returns the list of
    _Shell, start first; the last records why it stopped ("omega",
    "fixed point" or "chain").

    Two channels (start.F2, the reduced f^dag of the last site of a
    second bath): step and channels are those of nrgspectral.iterate,
    with its refusals (nrgspectral._channel_plan). Each site is one step
    of the one-channel code: the hopping of a site of channel c goes to
    the reduced f^dag of the last site of chain c, the f^dag of the new
    site becomes that of its chain (_site_f, with the parity of the old
    state), and that of the other chain is carried as an operator of the
    old shell, O x 1 with no sign (_carry, between kept multiplets). On
    step="pair" the shell after a site of channel 0 is not cut and reads
    no stop rule. Three channels (start.F3) run the same way on
    step="interleaved", with the f^dag of both other chains carried, and
    a chain whose last site has been added is no longer carried
    (nrgspectral.iterate).

    delta (Route B of nrgpairing, a pairing): one value per added site,
    on a start shell with the labels (Q mod 2, 2S), as in
    nrgspectral.iterate; the pairing of a site is _block_hamiltonian's.
    Without delta the pass is the one of the labels (Q, 2S), bit for
    bit.

    dz = (deps, dt) and seed are the slopes of adaptive broadening, as in
    nrgspectral.iterate: dH/dx is carried by multiplet (_shell_slopes),
    and each shell gets d = {(Q, 2S): <a|dH/dx|a>} of its multiplets and
    slope_ambiguity, relative to its ground multiplet. The seed acts on
    the last site of each bath channel of the start shell
    (_start_slopes)."""
    if len(eps) != len(t):
        raise ValueError("iterate needs one hopping per added site")
    if dz is not None:
        deps, dts = (np.asarray(x, dtype=float) for x in dz)
        if deps.shape != np.shape(eps) or dts.shape != np.shape(t):
            raise ValueError("dz=(deps, dt) needs one derivative per added "
                             "site and per hopping, %d each" % len(eps))
    mod = nrgspectral._pairing_mod(start, eps, delta, None)
    # a pairing with a phase runs the complex pass (nrgspectral.iterate);
    # a real one, and phases 0 and pi, the real pass bit for bit
    delta, cplx = nrgspectral._pairing_values(delta)
    cplx = cplx or _complex_su2(start)
    pm = {} if mod is None else {"mod": mod}
    ranks = getattr(start, "rank", None) or {} # 2 for a spin (multiplets)
    _check_keep(keep)
    k0 = _start_keep(keep, keep0)
    chan, cut = nrgspectral._channel_plan(start, len(eps), stop_tol, None,
                                          step, channels)
    later = nrgspectral._later_hoppings(t)
    e0 = min(v[0] for v in start.E.values() if len(v))
    erel = {lab: np.asarray(v) - e0 for lab, v in start.E.items()}
    sh = _Shell(e=erel, e0=e0, de=0.0, nk=_truncate(erel, k0, start.omega),
                U=None, comps=None, ops=start.ops, omega=start.omega)
    if cplx:
        sh.complex = True # read by the density matrices
    if dz is not None:
        D0 = _start_slopes(start, seed)
        sl = {lab: np.diag(M).copy() for lab, M in D0.items()}
        DK = {lab: np.array(M[:sh.nk[lab], :sh.nk[lab]])
              for lab, M in D0.items()}
        amb = max(nrgspectral._ambiguity(erel[lab], np.eye(len(M)), M,
                                         start.omega)
                  for lab, M in D0.items())
        nrgspectral._center_slopes(sl, DK, erel)
        sh.d, sh.slope_ambiguity = sl, amb
    if _lean is not None and len(eps):
        sh = _lean.trim(sh, 0) # the slopes go with it (_Lean.trim)
    shells = [sh]
    F = start.F
    Fc = nrgspectral._baths(start)
    if len(Fc) == 1:
        Fc = None
    else: # several channels: the site after which each chain has ended
        ends = {c: j for j, c in enumerate(chan)}
    why = "chain"
    conv, countdown = [], None
    for j, (ek, tk) in enumerate(zip(eps, t)):
        if Fc is not None:
            F = Fc[chan[j]] # the last site of the chain of this site
        nk = sh.nk
        kE = {lab: sh.e[lab][:k] for lab, k in nk.items() if k > 0}
        kF = {key: M[:nk[key[0]], :nk[key[1]]] for key, M in F.items()
              if key[0] in kE and key[1] in kE}
        comps = _components(kE, **pm)
        pk = pm if delta is None else dict(pm, delta=delta[j])
        if cplx:
            pk = dict(pk, dtype=complex)
        eig = {}
        for new, (cl, d) in comps.items():
            H = _block_hamiltonian(kE, kF, cl, d, new[1], ek, tk, **pk)
            eig[new] = nrgspectral._eigh(H)
        e0 = min(e[0] for e, _ in eig.values())
        erel = {lab: e - e0 for lab, (e, _) in eig.items()}
        omega = abs(tk) if tk != 0.0 else sh.omega # a decoupled site
        nk_new = _truncate(erel, keep if cut[j] else None, omega)
        U = {lab: V for lab, (_, V) in eig.items()}
        if dz is not None:
            sl, DK, amb = _shell_slopes(
                comps, U, {lab: e for lab, (e, _) in eig.items()}, kE, kF,
                DK, ek, tk, deps[j], dts[j], nk_new, erel, omega,
                None if delta is None else delta[j])
        # the stop rules of nrgspectral.iterate, read off the energies of
        # the new shell, so known before its carry
        stop = None
        if not cut[j]:
            pass # the first site of a pair: no stop inside a step
        elif (stop_omega is not None and omega <= stop_omega
                and later[j] <= stop_omega):
            stop = "omega"
        else:
            if (stop_tol is not None and countdown is None
                    and len(shells) >= 2):
                a = _levels(erel, omega, stop_nlev)
                b = _levels(shells[-2].e, shells[-2].omega, stop_nlev)
                m = min(len(a), len(b))
                conv.append(m > 0 and float(np.max(np.abs(a[:m] - b[:m])))
                            < stop_tol)
                if len(conv) >= 2 and conv[-1] and conv[-2]:
                    countdown = int(stop_extra)
            if countdown is not None:
                if countdown <= 0:
                    stop = "fixed point"
                else:
                    countdown -= 1
        done = stop is not None
        # at T = 0 a shell that _Lean.trim cuts (every one but the last)
        # is read without its discarded-discarded blocks, so _carry does
        # not form them; the last shell is read whole
        kept_next = None
        if (_lean is not None and _lean.T == 0.0 and not done
                and j < len(eps) - 1):
            kept_next = nk_new
        ops = {}
        for name, blocks in sh.ops.items():
            kept = {key: M for key, M in blocks.items()
                    if nk.get(key[0], 0) > 0 and nk.get(key[1], 0) > 0}
            # the rank of a spin, only when it is one, so that the calls of
            # the spin-1/2 operators are those of before
            rk = {} if ranks.get(name, 1) == 1 else {"kr": ranks[name]}
            if kept_next is not None:
                ops[name] = _carry(kept, comps, U, start.shift[name],
                                   kept_next=kept_next, **pm, **rk)
                continue
            ops[name] = _carry(kept, comps, U, start.shift[name], **pm, **rk)
        if _lean is not None:
            sh.ops = None # its kept-kept blocks, read by _carry just above
        F = _site_f(comps, U, nk_new, **pm)
        if Fc is not None:
            # the other chains: their last sites, carried, as long as a
            # later site hops to them
            Uk = None
            for o in range(len(Fc)):
                if o == chan[j] or Fc[o] is None:
                    continue
                if ends.get(o, -1) < j:
                    Fc[o] = None # the chain has ended
                    continue
                if Uk is None:
                    Uk = {lab: V[:, :nk_new[lab]] for lab, V in U.items()}
                Fc[o] = _carry({key: M for key, M in Fc[o].items()
                                if nk.get(key[0], 0) > 0
                                and nk.get(key[1], 0) > 0}, comps, Uk, 1,
                               **pm)
            Fc[chan[j]] = F if ends.get(chan[j], -1) > j else None
        sh = _Shell(e=erel, e0=sh.e0 + e0, de=e0, nk=nk_new, U=U, comps=comps,
                    ops=ops, omega=omega)
        if cplx:
            sh.complex = True
        if dz is not None:
            sh.d, sh.slope_ambiguity = sl, amb
        shells.append(sh)
        if done:
            why = stop
        if _lean is not None and not done and j < len(eps) - 1:
            sh = shells[-1] = _lean.trim(sh, len(shells) - 1)
        if done:
            break
    shells[-1].stop = why
    return shells


# ---------------------------------------------------------------------------
# the storage, the backward pass and the Lehmann sum
# ---------------------------------------------------------------------------

def _factor(new, old):
    """(2S+1)/(2S_l+1): the weight of a component of the block new in the
    partial trace over the added site, on the old label."""
    return (new[1] + 1)/(old[1] + 1)


def _pole_factor(out, k2=1):
    """The abelian weight of one component q of a pair of multiplets per
    unit of its reduced weight: sum over the members = (2S_out+1)/2 for a
    spin-1/2 tensor operator, and (2S_out+1)/(2k+1) for rank k = k2/2,
    (2S_out+1)/3 for a spin, since sum_{M M'} <S M; k q|S' M'>^2 =
    (2S'+1)/(2k+1) for every q."""
    if k2 == 1:
        return 0.5*(out[1] + 1)
    return (out[1] + 1)/(k2 + 1.0)


class _Lean(object):
    """The storage of nrgspectral._Lean on multiplets: a shell but the last
    keeps UK (the kept columns of its eigenvectors), at T > 0 Z {l: the
    discarded part of the backward step, with the factors of _factor},
    and per operator block the kept-discarded and discarded-kept blocks;
    the discarded-discarded ones are binned here at T > 0 when the mesh
    is known (unscaled, with the factor of _pole_factor), else kept.
    With the slopes (iterate's dz) the trimmed shell keeps d and
    slope_ambiguity, and with cells the discarded pairs are binned in
    (frequency, r) cells (nrgspectral._Lean), r = 1 on a shell below
    floor_omega, summed at the end of trim. The discarded pairs of an
    even operator (even, {name: its doubled rank}, 2 for a spin and 0 for
    a scalar) are binned in the three sums of nrgspectral._sums, with the
    pole factor of its rank."""

    def __init__(self, T, mesh=None, cells=False, floor_omega=0.0, even=None,
                 pairs=()):
        self.T, self.mesh = float(T), mesh
        self.cells, self.floor_omega = cells, floor_omega
        self.even = dict(even or {})
        self.pairs = tuple(pairs) # cross spectra, binned as nrgspectral's
        self.bins = {}
        self.bytes = 0

    def trim(self, sh, n):
        T, nk, e = self.T, sh.nk, sh.e
        x, emin = None, None
        if T > 0.0:
            ed = [v[nk[lab]:] for lab, v in e.items() if len(v) > nk[lab]]
            if ed:
                emin = min(float(np.min(v)) for v in ed)
                x = {lab: np.exp(-(v[nk[lab]:] - emin)/T)
                     for lab, v in e.items()}
        UK, Z = None, None
        if sh.U is not None:
            UK = {lab: np.array(U[:, :nk[lab]]) for lab, U in sh.U.items()}
            if x is not None:
                Z = {}
                for lab, (cl, d) in sh.comps.items():
                    UD = sh.U[lab][:, nk[lab]:]
                    if UD.shape[1] == 0:
                        continue
                    A = UD*x[lab][None, :]
                    for l, a, o, k in cl:
                        if k == 0:
                            continue
                        blk = _factor(lab, l)*(A[o:o+k]
                                               @ UD[o:o+k].conj().T)
                        Z[l] = Z[l] + blk if l in Z else blk
        kk, lean = {}, {}
        idx = {}
        for name, blocks in sh.ops.items():
            kk[name], lean[name] = {}, {}
            for (lo, li), M in blocks.items():
                ko, ki = nk[lo], nk[li]
                if ko and ki:
                    kk[name][(lo, li)] = np.array(M[:ko, :ki])
                DD = None
                if x is not None and M.shape[0] > ko and M.shape[1] > ki:
                    D = M[ko:, ki:]
                    if self.mesh is None:
                        DD = np.array(D)
                    else:
                        if name in self.even:
                            f = _pole_factor(lo, self.even[name])
                            Ws = nrgspectral._halves(
                                name, f*D*(D*x[li][None, :]),
                                f*(x[lo][:, None]*D*D))
                        else: # (f D)*X as before, Re conj(f D) X
                            Ws = {name: nrgspectral._weight(
                                _pole_factor(lo)*D,
                                D*x[li][None, :] + x[lo][:, None]*D)}
                        W = Ws[name]
                        for key in Ws: # mesh[2:]: the gap of a gapped bath
                            if (n, key) not in self.bins:
                                self.bins[(n, key)] = _Collector(
                                    self.mesh[0], self.mesh[1], None,
                                    *self.mesh[2:], cells=self.cells)
                        col = self.bins[(n, name)]
                        if (lo, li) not in idx or len(idx[(lo, li)]) != W.size:
                            w = e[lo][ko:, None] - e[li][None, ki:]
                            if self.cells:
                                r = (np.ones(w.shape)
                                     if sh.omega < self.floor_omega else
                                     nrgspectral._pair_sens(
                                         sh.d[lo][ko:], sh.d[li][ki:], w))
                                idx[(lo, li)] = col.cell_set(w.ravel(),
                                                             r.ravel())
                            else:
                                idx[(lo, li)] = col.index(w.ravel())
                        for key, Wk in Ws.items():
                            self.bins[(n, key)].add_indexed(idx[(lo, li)],
                                                            Wk.ravel())
                lean[name][(lo, li)] = (np.array(M[:ko, ki:]),
                                        np.array(M[ko:, :ki]), DD)
        if x is not None and self.mesh is not None:
            for pair in self.pairs: # no cells: refused with pairs
                A, B = pair
                for (lo, li), MA in sh.ops[A].items():
                    MB = sh.ops[B].get((lo, li))
                    ko, ki = nk[lo], nk[li]
                    if (MB is None or MA.shape[0] <= ko
                            or MA.shape[1] <= ki):
                        continue
                    f = _pole_factor(lo, self.even[A])
                    Ws = nrgspectral._cross_halves(
                        pair, f*MA[ko:, ki:], MB[ko:, ki:], x[li], x[lo])
                    for key in Ws:
                        if (n, key) not in self.bins:
                            self.bins[(n, key)] = _Collector(
                                self.mesh[0], self.mesh[1], None,
                                *self.mesh[2:])
                    W = Ws[pair]
                    if (lo, li) not in idx or len(idx[(lo, li)]) != W.size:
                        w = e[lo][ko:, None] - e[li][None, ki:]
                        idx[(lo, li)] = self.bins[(n, pair)].index(w.ravel())
                    for key, Wk in Ws.items():
                        self.bins[(n, key)].add_indexed(idx[(lo, li)],
                                                        Wk.ravel())
        store = dict(UK=UK, Z=Z, ops=lean)
        self.bytes += _nbytes(store)
        if self.cells: # the cells of this shell are complete
            for (m, name), col in self.bins.items():
                if m == n and col.cells is not None:
                    col.cells.flush()
        out = _Shell(e=e, e0=sh.e0, de=sh.de, nk=nk, comps=sh.comps,
                     omega=sh.omega, ops=kk, U=None, emin=emin, store=store)
        if getattr(sh, "complex", False):
            out.complex = True
        if getattr(sh, "d", None) is not None:
            out.d, out.slope_ambiguity = sh.d, sh.slope_ambiguity
        return out


def _discarded_weights(shells, T, deg_tol):
    """nrgspectral._discarded_weights on multiplets: RD[n] = {lab: the
    weight of each member of a discarded multiplet of shell n} (all of the
    last shell), and logC, with Z and the ground manifold counted in
    states (2S+1 per multiplet). The environment of shell n is that of
    nrgspectral._environment: (N-n) ln 4, or the partition functions of
    the later sites when the shells carry env_eps or env_logz
    (spectral_poles; env_logz is the whole site of a gapped bath)."""
    N = len(shells) - 1
    RD, logC = [], None
    if T > 0.0:
        env = nrgspectral._environment(shells, T)
        de = np.array([getattr(sh, "de", 0.0) for sh in shells])
        rel = -np.concatenate([np.cumsum(de[::-1])[::-1][1:], [0.0]])
        logs = []
        for n, sh in enumerate(shells):
            d = {}
            for lab, e in sh.e.items():
                k = sh.nk[lab] if n < N else 0
                d[lab] = env[n] - (e[k:] + rel[n])/T
                if len(d[lab]):
                    logs.append(d[lab] + np.log(lab[1] + 1.0))
            RD.append(d)
        logZ = _logsumexp(np.concatenate(logs))
        RD = [{lab: np.exp(v - logZ) for lab, v in d.items()} for d in RD]
        logC = [env[n] - rel[n]/T - logZ for n in range(N + 1)]
    else:
        last = shells[N]
        tol = deg_tol*last.omega
        g = sum(int(np.sum(e <= tol))*(lab[1] + 1)
                for lab, e in last.e.items())
        for n, sh in enumerate(shells):
            if n < N:
                RD.append({lab: np.zeros(len(e) - sh.nk[lab])
                           for lab, e in sh.e.items()})
            else:
                RD.append({lab: (e <= tol)/float(g)
                           for lab, e in sh.e.items()})
    return RD, logC


def _density(shells, T, deg_tol):
    """The backward pass: RK[n] {lab: reduced R^n on the kept multiplets},
    RD, RN (the last shell) and logC. R^n = sum over the components (l, a)
    of the blocks of shell n+1 of (2S+1)/(2S_l+1) times their slice."""
    N = len(shells) - 1
    RD, logC = _discarded_weights(shells, T, deg_tol)
    RN = {lab: np.diag(v) for lab, v in RD[N].items()}
    RK = [None]*(N + 1)
    dt = nrgspectral._shells_dtype(shells) # complex with a phase
    for n in range(N - 1, -1, -1):
        sh, nxt = shells[n], shells[n + 1]
        acc = {lab: np.zeros((k, k), dtype=dt) for lab, k in sh.nk.items()}
        if n + 1 == N:
            for lab, (cl, d) in nxt.comps.items():
                U = nxt.U[lab]
                Y = (U*RD[N][lab][None, :]) @ U.conj().T
                for l, a, o, k in cl:
                    acc[l] += _factor(lab, l)*Y[o:o+k, o:o+k]
        else:
            st = nxt.store
            for lab, (cl, d) in nxt.comps.items():
                U = st["UK"][lab]
                if U.shape[1] == 0:
                    continue
                A = U @ RK[n + 1][lab]
                for l, a, o, k in cl:
                    if k:
                        acc[l] += _factor(lab, l)*(A[o:o+k]
                                                   @ U[o:o+k].conj().T)
            if st["Z"]:
                c = np.exp(logC[n + 1] - nxt.emin/T)
                for l, Zl in st["Z"].items():
                    acc[l] += c*Zl
            st["UK"] = st["Z"] = None
        RK[n] = {lab: 0.5*(M + M.conj().T) for lab, M in acc.items()}
    return RK, RD, RN, logC


def _poles(shells, start, lean, T, deg_tol, bins_per_decade, w_min, w_max,
           gap=0.0, gap_bins=0, bound=None, slopes=None, cells=False,
           pairs=(), xcols=None):
    """The Lehmann sum on the trimmed shells, as nrgspectral._lean_poles,
    each weight times _pole_factor of its out label. gap, gap_bins: the
    mesh of a gapped bath; bound: the subgap peaks between two bound
    multiplets of the last shell (nrgspectral._take_peaks, with the
    labels (Q, 2S) of the multiplets). slopes and cells: the
    sensitivities r of adaptive broadening, from the slopes of the two
    multiplets of each pole, which every member shares (raw poles carry
    r, binned ones go to the cells of nrgspectral._Collector). pairs and
    xcols: the cross spectra (nrgspectral._cross_halves), each weight
    times the pole factor of the common rank of the pair. Returns
    (by_op, allc, R0, RD)."""
    N = len(shells) - 1
    RK, RD, RN, logC = _density(shells, T, deg_tol)
    binned = bins_per_decade is not None
    sens = nrgspectral._sens
    sums = nrgspectral._sums(start.ops, start.shift)
    by_op = {key: _Collector(bins_per_decade, w_min, w_max, gap, gap_bins,
                             cells=cells)
             for key, name, part in sums}
    names = [name for key, name, part in sums if key == name]
    # the doubled rank of every even operator: 2 for a spin, 0 for a scalar
    even = {name: start.rank[name] for name in names
            if nrgspectral._even(start.shift[name])}
    for n, sh in enumerate(shells):
        idx, near = {}, {}
        d = getattr(sh, "d", None)
        if n == N:
            counts = None if bound is None else bound(sh.e)
            for name in names:
                for (lo, li), M in sh.ops[name].items():
                    if name in even:
                        f = _pole_factor(lo, even[name])
                        Ws = nrgspectral._halves(name, f*M*(M @ RN[li]),
                                                 f*M*(RN[lo] @ M))
                    else:
                        Ws = {name: nrgspectral._weight(
                            _pole_factor(lo)*M, M @ RN[li] + RN[lo] @ M)}
                    w = sh.e[lo][:, None] - sh.e[li][None, :]
                    for k, W in Ws.items():
                        col = by_op[k]
                        if counts is not None:
                            W = nrgspectral._take_peaks(col, sh.e, lo, li, W,
                                                        counts)
                        if not binned:
                            r = sens(d, n, lo, li, w, slopes)
                            col.add(w.ravel(), W.ravel(),
                                    None if r is None else r.ravel())
                            continue
                        if (lo, li) not in idx or len(idx[(lo, li)]) != W.size:
                            if cells:
                                r = sens(d, n, lo, li, w, slopes)
                                idx[(lo, li)] = col.cell_set(w.ravel(),
                                                             r.ravel())
                            else:
                                idx[(lo, li)] = col.index(w.ravel())
                        col.add_indexed(idx[(lo, li)], W.ravel())
            for pair in pairs:
                A, B = pair
                for (lo, li), MA in sh.ops[A].items():
                    MB = sh.ops[B].get((lo, li))
                    if MB is None:
                        continue
                    f = _pole_factor(lo, even[A])
                    Ws = nrgspectral._cross_halves(pair, f*MA, MB, RN[li],
                                                   RN[lo])
                    if binned and len(idx.get((lo, li), ())) == MA.size:
                        w = None # its bins are those of the operators
                    else:
                        w = (sh.e[lo][:, None] - sh.e[li][None, :]).ravel()
                        if binned:
                            idx[(lo, li)] = xcols[pair].index(w)
                    for key, W in Ws.items():
                        if binned:
                            xcols[key].add_indexed(idx[(lo, li)], W.ravel())
                        else:
                            xcols[key].add(w, W.ravel())
            continue
        st = sh.store
        for name in names:
            for (lo, li), (KD, DK, DD) in st["ops"][name].items():
                ko, ki = sh.nk[lo], sh.nk[li]
                elo, eli = sh.e[lo], sh.e[li]
                rlo, rli = RD[n][lo], RD[n][li]
                if name in even:
                    f = _pole_factor(lo, even[name])
                    P2 = f*DK*(DK @ RK[n][li])
                    H2 = f*DK*(rlo[:, None]*DK)
                    if DD is not None:
                        P2 = np.hstack([P2, f*DD*(DD*rli[None, :])])
                        H2 = np.hstack([H2, f*DD*(rlo[:, None]*DD)])
                    Ws = nrgspectral._halves(name, np.concatenate([
                        (f*KD*(KD*rli[None, :])).ravel(), P2.ravel()]),
                        np.concatenate([(f*KD*(RK[n][lo] @ KD)).ravel(),
                                        H2.ravel()]))
                    if (lo, li) not in near:
                        near[(lo, li)] = nrgspectral._near_pairs(
                            elo, eli, ko, ki, DD is not None, T)
                    nrgspectral._balance(Ws, name, near[(lo, li)])
                else:
                    f = _pole_factor(lo)
                    wt = nrgspectral._weight # (f M)*X, Re conj(f M) X
                    W1 = wt(f*KD, KD*rli[None, :] + RK[n][lo] @ KD)
                    W2 = wt(f*DK, DK @ RK[n][li] + rlo[:, None]*DK)
                    if DD is not None:
                        W2 = np.hstack([W2, wt(f*DD, DD*rli[None, :]
                                               + rlo[:, None]*DD)])
                    Ws = {name: np.concatenate([W1.ravel(), W2.ravel()])}
                W = Ws[name]
                key = (lo, li, DD is not None)
                if binned and key in idx and len(idx[key]) == W.size:
                    for k, Wk in Ws.items():
                        by_op[k].add_indexed(idx[key], Wk)
                    continue
                w1 = elo[:ko, None] - eli[None, ki:]
                if DD is not None:
                    w2 = elo[ko:, None] - eli[None, :]
                else:
                    w2 = elo[ko:, None] - eli[None, :ki]
                w = np.concatenate([w1.ravel(), w2.ravel()])
                rr = None
                if slopes is not None and (cells or not binned):
                    r1 = sens(d, n, lo, li, w1, slopes, slice(None, ko),
                              slice(ki, None))
                    r2 = sens(d, n, lo, li, w2, slopes, slice(ko, None),
                              slice(None) if DD is not None
                              else slice(None, ki))
                    rr = np.concatenate([r1.ravel(), r2.ravel()])
                col = by_op[name]
                if binned:
                    idx[key] = (col.cell_set(w, rr) if cells
                                else col.index(w))
                    for k, Wk in Ws.items():
                        by_op[k].add_indexed(idx[key], Wk)
                else:
                    for k, Wk in Ws.items():
                        by_op[k].add(w, Wk, rr)
        for pair in pairs:
            A, B = pair
            for (lo, li), (KDA, DKA, DDA) in st["ops"][A].items():
                if (lo, li) not in st["ops"][B]:
                    continue
                KDB, DKB, DDB = st["ops"][B][(lo, li)]
                ko, ki = sh.nk[lo], sh.nk[li]
                elo, eli = sh.e[lo], sh.e[li]
                rlo, rli = RD[n][lo], RD[n][li]
                f = _pole_factor(lo, even[A])
                W1 = nrgspectral._cross_halves(pair, f*KDA, KDB, rli,
                                               RK[n][lo])
                W2 = nrgspectral._cross_halves(pair, f*DKA, DKB, RK[n][li],
                                               rlo)
                if DDA is not None:
                    W3 = nrgspectral._cross_halves(pair, f*DDA, DDB, rli,
                                                   rlo)
                    W2 = {k: np.hstack([W2[k], W3[k]]) for k in W2}
                Ws = {k: np.concatenate([W1[k].ravel(), W2[k].ravel()])
                      for k in W1}
                if (lo, li) not in near:
                    near[(lo, li)] = nrgspectral._near_pairs(
                        elo, eli, ko, ki, DDA is not None, T)
                nrgspectral._balance(Ws, pair, near[(lo, li)])
                key = (lo, li, DDA is not None)
                if not (binned and len(idx.get(key, ())) == Ws[pair].size):
                    w1 = elo[:ko, None] - eli[None, ki:]
                    if DDA is not None:
                        w2 = elo[ko:, None] - eli[None, :]
                    else:
                        w2 = elo[ko:, None] - eli[None, :ki]
                    w = np.concatenate([w1.ravel(), w2.ravel()])
                    if binned:
                        idx[key] = xcols[pair].index(w)
                for k, Wk in Ws.items():
                    if binned:
                        xcols[k].add_indexed(idx[key], Wk)
                    else:
                        xcols[k].add(w, Wk)
        for key, col in (xcols or {}).items():
            dd = lean.bins.get((n, key))
            if dd is not None:
                col.absorb(dd, np.exp(logC[n] - sh.emin/T))
        st["ops"] = None
        for name, col in by_op.items():
            dd = lean.bins.get((n, name))
            if dd is not None:
                col.absorb(dd, np.exp(logC[n] - sh.emin/T))
    allc = _Collector(bins_per_decade, w_min, w_max, gap, gap_bins,
                      cells=cells)
    for name in names: # the halves of an even operator stay out of it
        col = by_op[name]
        if binned:
            allc.absorb(col, 1.0)
        else:
            allc.w += col.w
            allc.W += col.W
            allc.r += col.r
    if N == 0:
        R0 = RN
    else:
        R0 = {}
        for lab, e in shells[0].e.items():
            k = shells[0].nk[lab]
            M = np.zeros((len(e), len(e)),
                         dtype=nrgspectral._shells_dtype(shells))
            M[:k, :k] = RK[0][lab]
            M[k:, k:] = np.diag(RD[0][lab])
            R0[lab] = M
    return by_op, allc, R0, RD


def _abelian_density(su2, R0):
    """R0 of the start shell in its abelian blocks (Q, 2Sz): the members
    of every multiplet carry its reduced R."""
    out = {}
    for lab, R in R0.items():
        for m2, X in su2.members[lab].items():
            key = (lab[0], m2)
            Y = X @ R @ X.conj().T
            out[key] = out[key] + Y if key in out else Y
    return out


@capabilities.experimental("stm.nrg_cluster")
def spectral_poles(start, eps, t, keep=400, T=0.0, bins_per_decade=200,
                   w_min=None, deg_tol=DEG_TOL, stop_omega=None,
                   keep0=KEEP0_SAME, stop_tol=None, stop_nlev=16,
                   stop_extra=4, device=None, tol=SU2_TOL, step="pair",
                   channels=None, env_eps=None, gap=0.0, gap_bins=None,
                   bound=None, env_logz=None, delta=None, adaptive=False,
                   dz=None, seed=None, pairs=None):
    """nrgspectral.spectral_poles on multiplets. start: an SU2Start, or a
    StartShell with start.Sp (converted by multiplets with tol). eps, t,
    keep (states), T, bins_per_decade, w_min, deg_tol, stop_omega,
    stop_tol, stop_nlev, stop_extra, keep0, and for a start of two
    channels step and channels, mean what they mean there, and the result
    is the NRGSpectrum of nrgspectral with the same
    fields: poles and weights of each operator as the abelian route gives
    them, nkept in states, and spectrum and labels per state in the
    layout of the abelian route, labels (Q, 2Sz) (member_spectrum).
    device is not offered here and raises. The storage is nrgspectral's
    "lean"; stored_bytes is what the shells held at the end of the
    forward pass.

    env_eps, gap, gap_bins and bound are those of
    nrgspectral.spectral_poles, for the gapped bath of nrgpairing: the
    onsite energies of the added sites that the full density matrix
    counts in the environment, the mesh of a gapped bath, and the subgap
    peaks. bound reads the energies of the last shell by multiplet,
    {(Q, 2S): energies}, and returns the bound multiplets of each label;
    the peaks carry the labels (Q, 2S) of the two multiplets, and their
    weights are those of the component the abelian shell holds. The
    result also holds levels, the energies of every shell in the layout
    of the abelian route ({(Q, 2Sz): energies, ascending},
    member_levels), multiplets, the same by multiplet ({(Q, 2S):
    energies}, which the indices of the peaks read), and peaks. None of
    the four (the default) is the route of before bit for bit.

    env_logz and delta are those of nrgspectral.spectral_poles for Route
    B of nrgpairing: the log of the partition function of every added
    site at T, and one pairing per added site on a start shell with the
    labels (Q mod 2, 2Sz), whose multiplets are then (Q mod 2, 2S).

    adaptive, dz and seed are those of nrgspectral.spectral_poles: the
    sensitivity r = |d_a - d_b|/|w| of every pole (sens, sens_by_operator
    and slopes on the result), with the slopes carried by multiplet
    (iterate); the members of a multiplet share its slope, so a pole of a
    pair of multiplets has one r. Binned, the poles go to the
    (frequency, r) cells. Without dz every pole takes r = 1, with a
    warning; a gapped bath (gap, bound) refuses it, as on the abelian
    route.

    pairs gives the cross spectra of nrgspectral.spectral_poles. The two
    operators of a pair are the same component q of two tensor operators
    of the same rank, so a pole of a pair of multiplets carries the pole
    factor of one of them times the product of their reduced elements;
    a pair of two ranks (S^z and a charge) is refused, since its cross
    spectrum vanishes at zero field by the symmetry."""
    if device is not None:
        raise ValueError("nrgsu2 has no device route; use device=None, or "
                         "nrgspectral.spectral_poles for the device")
    slopes = None
    if adaptive:
        if (gap and float(gap) > 0.0) or bound is not None:
            raise ValueError("adaptive=True does not take the mesh of a "
                             "gapped bath or its subgap peaks (gap=, "
                             "bound=) yet")
        if dz is None:
            warnings.warn("nrgsu2.spectral_poles: adaptive=True without the "
                          "derivatives of the chain (dz, or wilson_dz with "
                          "wilson=); every pole takes r = 1, the fixed "
                          "kernel", RuntimeWarning, stacklevel=2)
            slopes = dict(slope_ambiguity=None, floor_shell=0)
        else:
            slopes = dict(floor_shell=None)
    elif dz is not None or seed is not None:
        raise ValueError("dz and seed are the derivatives of adaptive=True")
    if slopes is None or dz is None:
        dz = seed = None
    cells = dz is not None and bins_per_decade is not None
    eps, t = np.asarray(eps, dtype=float), np.asarray(t, dtype=float)
    if T < 0.0:
        raise ValueError("T must be >= 0, got %r" % (T,))
    gap = float(gap)
    if gap < 0.0:
        raise ValueError("gap must be >= 0, got %r" % (gap,))
    extra = {} # the keywords of a gapped bath, only when used
    if gap > 0.0 and bins_per_decade is not None:
        if (isinstance(gap_bins, bool) or not isinstance(
                gap_bins, (int, np.integer)) or gap_bins < 2):
            raise ValueError("a gap needs gap_bins, the number of linear "
                             "bins inside it (an integer >= 2), got %r"
                             % (gap_bins,))
        extra.update(gap=gap, gap_bins=int(gap_bins))
    if bound is not None:
        extra["bound"] = bound
    if env_eps is not None:
        if env_logz is not None:
            raise ValueError("give env_eps or env_logz, not both")
        env_eps = np.asarray(env_eps, dtype=float)
        if env_eps.shape != eps.shape:
            raise ValueError("env_eps needs one energy per added site, %d, "
                             "got shape %r" % (len(eps), env_eps.shape))
        env_logz = nrgspectral._eps_logz(env_eps)
    su2 = start if isinstance(start, SU2Start) else multiplets(start, tol=tol)
    even = {name: su2.rank[name] for name in su2.ops
            if nrgspectral._even(su2.shift[name])}
    pairs = nrgspectral._check_pairs(su2.start, pairs)
    if nrgspectral._pairing_values(delta)[1] or _complex_su2(su2):
        nrgspectral._check_complex_route(su2.start, pairs, adaptive, None)
    for A, B in pairs:
        if su2.rank[A] != su2.rank[B]:
            raise ValueError("the pair %r holds operators of rank %d and %d, "
                             "whose cross spectrum vanishes at zero field; "
                             "the abelian route (su2=False) gives it"
                             % ((A, B), su2.rank[A]//2, su2.rank[B]//2))
    if pairs and adaptive:
        raise ValueError("cross spectra (pairs=) are offered with the fixed "
                         "kernel, not with adaptive=True")
    if even:
        nrgspectral._check_even_route(gap, bound, delta, su2.info,
                                      [su2.shift[name] for name in even])
    # the refusals of two channels first, and the shells the stop reads
    cut = nrgspectral._channel_plan(su2, len(t), stop_tol, None, step,
                                    channels)[1]
    mesh = None
    # the discarded pairs are binned in the forward pass at T > 0 when the
    # mesh is known before it, which the stop rule of the fixed point is
    # not (nrgspectral.spectral_poles)
    if T > 0.0 and bins_per_decade is not None and (
            w_min is not None or stop_tol is None):
        wm = w_min
        if wm is None:
            wm = 1e-4*min(_last_omega(su2.omega, t, stop_omega, cut), T)
        mesh = (bins_per_decade, wm)
        if "gap" in extra:
            mesh = mesh + (extra["gap"], extra["gap_bins"])
    lean = (_Lean(T, mesh=mesh, even=even, pairs=pairs) if not cells else
            _Lean(T, mesh=mesh, cells=True,
                  floor_omega=nrgspectral.SLOPE_FLOOR*su2.omega, even=even))
    sl = {} if dz is None else dict(dz=dz, seed=seed)
    shells = iterate(su2, eps, t, keep=keep, keep0=keep0,
                     stop_omega=stop_omega, stop_tol=stop_tol,
                     stop_nlev=stop_nlev, stop_extra=stop_extra, step=step,
                     channels=channels, _lean=lean,
                     **({} if delta is None else dict(delta=delta)), **sl)
    nrgspectral._mark_environment(shells, env_logz, T)
    nrgspectral._slope_floor(shells, slopes, dz)
    last = shells[-1]
    stored = lean.bytes + _nbytes(last.U) + _nbytes(last.ops)
    spread = max(float(max(np.max(e) for e in sh.e.values()))
                 for sh in shells)
    if w_min is None:
        w_min = 1e-4*(min(last.omega, T) if T > 0 else last.omega)
    if mesh is not None and mesh[1] != w_min:
        raise RuntimeError("nrgsu2.spectral_poles: the mesh of the forward "
                           "pass (w_min %r) is not that of the shells (%r)"
                           % (mesh[1], w_min))
    if slopes is not None:
        extra["slopes"] = slopes
    if cells:
        extra["cells"] = True
    xcols = {}
    if pairs:
        xcols = {key: _Collector(bins_per_decade, w_min, 2.0*spread + w_min)
                 for pair in pairs for key in nrgspectral._halves(pair, 0, 0)}
        extra.update(pairs=pairs, xcols=xcols)
    cols, allc, R0, RD = _poles(shells, su2, lean, T, deg_tol,
                                bins_per_decade, w_min, 2.0*spread + w_min,
                                **extra)
    wD = np.array([sum(float(np.sum(v))*(lab[1] + 1) for lab, v in d.items())
                   for d in RD])
    r = _result(su2, shells, T, R0, wD, cols, allc, keep, keep0, stored,
                slopes, xcols=xcols, pairs=pairs)
    r.cut_ratio = nrgspectral._cut_ratio(shells, t)
    return r


def member_spectrum(e):
    """The spectrum of a shell of multiplets, e {(Q, 2S): energies}, in
    the layout of the abelian route (the spectrum and labels of
    nrgspectral.spectral_poles): one state per member, the labels
    (Q, 2Sz) in sorted order, and in each label its energies in
    ascending order. A multiplet (Q, 2S) has one member in each
    (Q, 2Sz), 2Sz = -2S, -2S+2, ..., 2S, at its energy. Returns
    (spectrum, labels), one entry per state."""
    blocks = {}
    for (q, s2), v in e.items():
        for m2 in range(-int(s2), int(s2) + 1, 2):
            blocks.setdefault((int(q), m2), []).append(np.asarray(v))
    labs = sorted(blocks)
    es = [np.sort(np.concatenate(blocks[lab])) for lab in labs]
    spectrum = np.concatenate(es) if es else np.zeros(0)
    labels = [lab for lab, x in zip(labs, es) for _ in range(len(x))]
    return spectrum, labels


def member_levels(e):
    """The energies of a shell of multiplets, e {(Q, 2S): energies}, in
    the layout of the levels of the abelian route: {(Q, 2Sz): energies,
    ascending}, one entry per member (member_spectrum by label)."""
    blocks = {}
    for (q, s2), v in e.items():
        for m2 in range(-int(s2), int(s2) + 1, 2):
            blocks.setdefault((int(q), m2), []).append(np.asarray(v))
    return {lab: np.sort(np.concatenate(x)) for lab, x in blocks.items()}


def _result(su2, shells, T, R0, wD, cols, allc, keep, keep0, stored,
            slopes=None, xcols=None, pairs=()):
    trace = sum(float(np.trace(M).real)*(lab[1] + 1)
                for lab, M in R0.items())
    by_op, total, extra = nrgspectral._operator_poles(cols)
    om, wt = allc.poles()
    sum_rule = None
    anti = su2.start.anti
    if anti is not None:
        R0a = _abelian_density(su2, R0)
        sum_rule = 0.0
        for name, blocks in anti.items():
            for lab, M in blocks.items():
                if lab in R0a:
                    sum_rule += float(np.sum(R0a[lab]*M.conj()).real)
    if extra: # the totals of the halves and the means, on the abelian
        # start shell
        R0a = _abelian_density(su2, R0)
        extra["half_rules"] = nrgspectral._half_rules(su2.start, R0a)
        extra["means"] = nrgspectral._means(su2.start, R0a)
        extra.update(nrgspectral._cross_fields(xcols, su2.start, R0a,
                                               pairs))
    if getattr(su2.start, "obs", None): # on the abelian start shell
        extra["expectation"] = nrgspectral._expectation(
            su2.start.obs, _abelian_density(su2, R0))
    last = shells[-1]
    spectrum, labels = member_spectrum(last.e)
    return NRGSpectrum(
        omega=om, weight=wt, by_operator=by_op, store="lean",
        stored_bytes=int(stored), sum_rule=sum_rule, total=total, T=T,
        trace=trace, omega_n=np.array([sh.omega for sh in shells]),
        E0=np.array([sh.e0 for sh in shells]),
        nkept=np.array([sum(k*(lab[1] + 1) for lab, k in sh.nk.items())
                        for sh in shells]),
        nkept_multiplets=np.array([sum(sh.nk.values()) for sh in shells]),
        emax_kept=np.array([nrgspectral._emax_kept(sh) for sh in shells]),
        discarded_weight=wD,
        spectrum=spectrum, labels=labels,
        keep=keep, keep0=keep0, flip=None, su2=True,
        checks=su2.checks, stop=getattr(last, "stop", "chain"),
        nshells=len(shells),
        peaks={name: list(col.peaks) for name, col in cols.items()
               if not nrgspectral._is_half(name, cols)},
        levels=[member_levels(sh.e) for sh in shells],
        multiplets=[{lab: np.asarray(v) for lab, v in sh.e.items()}
                    for sh in shells],
        **nrgspectral._sens_fields(cols, allc, slopes), **extra)


@capabilities.experimental("stm.nrg_cluster")
def impurity_poles(start, Gamma, n=None, Lambda=2.0, D=0.5, z=0.0, mesh="zp",
                   keep=2000, T=0.0, wilson=None, **kwargs):
    """nrgspectral.impurity_poles on multiplets: start a shell of
    fermion_impurity_shell of this module (or its SU2Start), the same
    chain, n, tD, start_cut and keep0 default (None, the whole cluster);
    extra keywords go to spectral_poles of this module. A start of two
    baths (start.F2) is nrgspectral.impurity_poles on this route (su2 the
    multiplets of start), which builds the two chains (Gamma a pair, step,
    dos as there). adaptive=True builds the derivatives of the chain as
    nrgspectral.impurity_poles does (or takes wilson_dz with wilson), and
    returns dz_checks."""
    if getattr(start, "F2", None) is not None:
        if not isinstance(start, SU2Start):
            start = multiplets(start, tol=kwargs.pop("tol", SU2_TOL))
        kwargs.pop("tol", None)
        return nrgspectral.impurity_poles(start.start, Gamma, n=n,
                                          Lambda=Lambda, D=D, z=z, mesh=mesh,
                                          keep=keep, T=T, wilson=wilson,
                                          su2=start, **kwargs)
    n = nrgspectral._default_sites(n, T, Lambda, D, wilson,
                                   kwargs.get("stop_omega"))
    if wilson is None:
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                          z=z, mesh=mesh)
    else:
        eps, t = (np.asarray(x, dtype=float) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
    wilson_dz = kwargs.pop("wilson_dz", None) # adaptive with wilson
    checks = None
    if kwargs.get("adaptive"): # the hopping tD does not depend on z
        dch, checks = nrgspectral._chain_derivatives(
            1, n, Lambda, D, z, mesh, wilson, wilson_dz)
        if dch is not None:
            kwargs["dz"], kwargs["seed"] = nrgspectral._site_dz(dch, None,
                                                                True)
    tD = nrgspectral.bath_hopping(Gamma, D=D, Lambda=Lambda, mesh=mesh)
    if T > 0.0:
        kwargs.setdefault("stop_omega", T/100.0)
    if isinstance(start, SU2Start):
        su2 = start.with_omega(D)
    else:
        su2 = multiplets(start, tol=kwargs.pop("tol", SU2_TOL)).with_omega(D)
    keep0 = kwargs.setdefault("keep0", None)
    ab = su2.start
    st = StartShell(ab.E, ab.F, ab.ops, ab.shift, anti=ab.anti, omega=D,
                    info=ab.info)
    cut = nrgspectral.start_cut(st, keep, keep0, D=D, Gamma=Gamma)
    nrgspectral._warn_start_cut(cut, keep, keep0, nrgspectral.START_CUT_TOL)
    hops = np.concatenate([[tD], t])
    r = spectral_poles(su2, eps, hops, keep=keep, T=T, **kwargs)
    r.start_cut = cut
    r.dz_checks = checks
    r.tD, r.eps, r.t = tD, eps, t
    r.Gamma, r.D, r.Lambda, r.z, r.mesh = Gamma, D, Lambda, z, mesh
    r.share = (r.total/r.sum_rule if r.sum_rule else None)
    emax = np.array(r.emax_kept)
    nxt = np.full(len(emax), np.nan)
    m = min(len(hops), len(emax))
    nxt[:m] = np.abs(hops[:m])
    with np.errstate(divide="ignore", invalid="ignore"):
        r.ecut_next = emax/nxt
        r.ecut_omega = emax/r.omega_n
    nrgspectral._warn_cut(r.cut_ratio, keep, "impurity_poles", stacklevel=4)
    return r
