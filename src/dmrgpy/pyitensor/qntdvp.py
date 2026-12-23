"""Block-sparse two-site TDVP, from a dense H and a dense state.

When H conserves a charge (the S^z of a spin chain, the particle number of
a fermionic or bosonic one) and the state has one value of it, every
tensor of the evolution is zero outside its charge blocks. The dense step
of tdvp.py multiplies those zeros. This module makes the same step on the
blocks only: the same half-sweeps, the same Krylov exponential, the same
truncation rule. It is a route of tdvp.tdvp_step, which takes it by itself
and hands back an ordinary dense MPS, so nothing changes for a caller, and
the chain needs no conserved sector.

The way we do this is by reading the charges off the tensors:

  * H. An MPO is an MPS whose site states are the pairs (out, in), with
    the charge q_out - q_in. A sweep that splits each site inside its
    charge blocks (grading.block_svd) gives channels of definite charge,
    and what is left on the last site outside the charge zero is the part
    of H that changes the charge. A charge is used only where that part is
    rounding (MPO_TOL).
  * The state. The same sweep, without a cut, gives the weight of the
    state in every total charge. The state is taken in the block form of
    the heaviest one only when the weight outside is at most LEAK_CUTOFFS
    times the cutoff, and never above LEAK_MAX. A dense DMRG ground state
    of 20 to 40 sites has 1e-20 to 1e-10 outside. A state with more of it
    (Sx|GS>, a product state along x) is evolved by the dense route. The
    small admixtures also open directions of their own on every bond, so
    the block form is cut by the rule of the step.

The candidate charges are those of the site types (candidate_charges), and
on a chain of spinless fermion sites also the difference between even and
odd modes, which is the S^z of the interleaved spinful chain.

The block form, the environments and the split are those of qndmrg.py.
With LW and RW the block operators of the two sites of a bond, the forward
step uses LW and RW and the backward one-site step uses the new left
environment with RW (or LW with the new right environment). The operators
LW of the left-to-right half-sweep are those of the right-to-left one, and
RW of a step those of the next, so each is built once per step.

Not served, and dense as before: METTS (small bonds, and every second
sample has no definite charge), a non-Hermitian generator (the reason is
at tdvp.IN_PLACE_HERMITIAN), one-site steps, padded bonds, and a device
backend, where many small kernels cost more than one large one.
"""

import numpy as np

from . import backend as bk
from . import qndmrg as _qn
from .grading import block_svd
from .index import Index
from .mpscontainer import _link_at
from .svd import _truncate, thin_svd
from . import tdvp
from .tdvp import _lanczos_expm_multiply, _shifted
from .tensor import ITensor

# False sends every step to the dense route, the reference of
# tests/test_block_tdvp.py; "always" skips the cost estimate.
ENABLED = True
# The part of H that changes a charge, relative to H in the Frobenius
# norm, below which H conserves it. The MPO of a conserving H has 1e-16.
MPO_TOL = 1e-13
# The largest weight outside its charge that a state may lose here.
LEAK_MAX = 1e-9
LEAK_CUTOFFS = 100
# The same for cutoff=0: rounding of a state of definite charge.
LEAK_ROUND = 1e-18
# Zeros of an exact split, relative to the largest singular value.
_ZERO = 1e-15
# The cost of one term of the block matvec beyond its products, in complex
# multiplications (5 to 8 microseconds at 5e9 per second).
TERM_COST = 3.0e4
# Below this largest bond the dense step is taken without an estimate.
MIN_BOND = 16


# -- charges ----------------------------------------------------------------

def candidate_charges(sites):
    """{name: per-site integer arrays} of the charges H may conserve: the
    quantities the site types carry, and "staggered" on spinless fermion
    sites, +1 on odd and -1 on even sites (1-based), the 2S^z of the
    interleaved spinful chain."""
    n = sites.length()
    names = []
    for i in range(1, n + 1):
        for k in sites.site_type(i).qn_names():
            if k not in names:
                names.append(k)
    out = {}
    for k in names:
        out[k] = [np.array([sites.state_charge(i, s, (k,))[0]
                            for s in range(1, sites.dim(i) + 1)],
                           dtype=np.int64) for i in range(1, n + 1)]
    if (names == ["Nf"] and n % 2 == 0
            and all(sites.dim(i) == 2 for i in range(1, n + 1))):
        out["staggered"] = [q*(1 if i % 2 == 0 else -1)
                            for i, q in enumerate(out["Nf"])]
    return out


def _packed(tables):
    """One integer key per site state for several charges: mixed radix,
    wide enough that sums over the chain stay distinct."""
    keys = [np.zeros_like(q) for q in tables[0]]
    stride = 1
    for t in tables:
        for k, q in zip(keys, t):
            k += stride*q
        stride *= 4*int(sum(np.max(np.abs(q)) for q in t)) + 3
    return keys


# -- H ----------------------------------------------------------------------

def _site_array(chain, i, mpo):
    """(array, phys index) of site i: (left, in, out, right) of an MPO,
    (left, site, right) of an MPS, open ends of length 1."""
    T = chain.A(i)
    s = next(x for x in T.inds if x.hastags("Site") and x.plev == 0)
    left, right = _link_at(chain, i, i - 1), _link_at(chain, i, i + 1)
    phys = [s, s.prime(1)] if mpo else [s]
    arr = np.asarray(T.transpose_to([x for x in [left] + phys + [right]
                                     if x is not None]))
    return arr.reshape((1 if left is None else left.dim,)
                       + tuple(x.dim for x in phys)
                       + (1 if right is None else right.dim,)), s


def _forward(X, rest, keys):
    """The left-to-right split of a chain with its centre on the first
    site: each centre tensor, its rows labelled by the charge of the block
    to their left, is split inside its charge blocks with nothing cut.
    rest are the arrays of the other sites, keys the charges of the
    physical legs flattened. Returns (sites, labels, last tensor, labels
    of its rows and physical leg)."""
    ql = np.zeros(1, dtype=np.int64)
    sites, labels = [], [ql]
    for k, B in enumerate(rest):
        a, r = X.shape[0], X.shape[-1]
        rq = (ql[:, None] + keys[k][None, :]).reshape(-1)
        U, Vh, s, keep, _, rep = block_svd(X.reshape(-1, r), rq, None,
                                           floor=_ZERO)
        sites.append(U.reshape((a,) + X.shape[1:-1] + (keep,)))
        ql = rq[rep]
        labels.append(ql)
        X = np.tensordot(np.asarray(s[:keep])[:, None]*Vh, B, axes=(1, 0))
    return sites, labels, X, (ql[:, None] + keys[-1][None, :])


def block_operator(H, keys):
    """The qndmrg.BlockMPO of a dense MPO H for the site charges keys, or
    None when H does not conserve them."""
    n = H.length()
    Ws = [_site_array(H, i, True)[0] for i in range(1, n + 1)]
    for k in range(n - 1, 0, -1): # the centre to the first site
        a, d, _, b = Ws[k].shape
        q, r = np.linalg.qr(Ws[k].reshape(a, d*d*b).conj().T)
        Ws[k] = q.conj().T.reshape(-1, d, d, b)
        Ws[k - 1] = np.tensordot(Ws[k - 1], r.conj().T, axes=(3, 0))
    pair = [(k[None, :] - k[:, None]).reshape(-1) for k in keys] # (in, out)
    sites, labels, X, q = _forward(Ws[0], Ws[1:], pair)
    ok = (q == 0).reshape(X.shape[:-1] + (1,))
    total = np.linalg.norm(X)
    if not total > 0 or np.linalg.norm(np.where(ok, 0, X)) > MPO_TOL*total:
        return None
    sites.append(np.where(ok, X, 0))
    labels.append(np.zeros(1, dtype=np.int64))
    where = [{int(q): np.nonzero(c == q)[0] for q in np.unique(c)}
             for c in labels]
    blocks = []
    for i, W in enumerate(sites):
        out = {}
        for qa, ia in where[i].items():
            for qb, ib in where[i + 1].items():
                w = np.ascontiguousarray(
                    W[ia][:, :, :, ib].transpose(0, 3, 2, 1))
                nz = np.any(w != 0, axis=(0, 1))
                if nz.any():
                    out[(qa, qb)] = (w, [(int(t), int(s)) for t, s
                                         in zip(*np.nonzero(nz))])
        blocks.append(out)
    groups = [{q: len(ix) for q, ix in g.items()} for g in where]
    return _qn.BlockMPO(groups, blocks, False)


# -- the state --------------------------------------------------------------

def block_state(psi, keys, tol, cutoff):
    """(the qndmrg._BlockState of psi, its site indices) with the centre
    on site 1, or None when more than tol of its weight lies outside its
    heaviest charge, or when the cut of the bonds drops more than that
    beyond the cutoff of each bond. psi has its centre on site 1."""
    n = psi.length()
    arrs, phys = zip(*[_site_array(psi, i, False) for i in range(1, n + 1)])
    sites, labels, X, q = _forward(arrs[0], arrs[1:], keys)
    w = np.sum(np.abs(X)**2, axis=-1).reshape(-1)
    q = q.reshape(-1)
    total = float(w.sum())
    if not total > 0:
        return None
    values = np.unique(q)
    weights = np.array([w[q == v].sum() for v in values])
    target = int(values[np.argmax(weights)])
    if total - float(weights.max()) > tol*total:
        return None
    sites.append(X)
    labels.append(np.array([target], dtype=np.int64))
    where = [{int(v): np.nonzero(c == v)[0] for v in np.unique(c)}
             for c in labels]
    qs = [None] + [[int(v) for v in k] for k in keys]
    A = [None]
    for i in range(1, n + 1):
        blocks = {}
        for qa, ia in where[i - 1].items():
            for s, qv in enumerate(qs[i]):
                ib = where[i].get(qa + qv)
                if ib is not None:
                    blocks[(qa, s)] = np.asarray(
                        sites[i - 1][ia[:, None], s, ib[None, :]],
                        dtype=complex)
        A.append(blocks)
    st = _qn._BlockState(n, qs, [{v: len(ix) for v, ix in g.items()}
                                 for g in where], A, np.dtype(complex))
    # no bond wider than the dense one it comes from
    lost = _right_canonicalize(st, cutoff, [a.shape[2] for a in arrs])
    if lost > (tol + (n - 1)*cutoff)*total:
        return None
    return st, list(phys)


def _right_canonicalize(st, cutoff, widths):
    """Sites 2..n right-orthonormal with the norm on site 1, bond j cut by
    the rule of the step to at most widths[j - 1] states. Returns the
    weight dropped."""
    lost = 0.0
    for j in range(st.n, 1, -1):
        layR = _qn._right_layout(st.bonds[j], st.qs[j])
        # the sites to the left are left-orthonormal, so these are the
        # Schmidt values of the bond
        parts, dropped = _split({Q: st.right_fused(j, Q, layR)
                                 for Q in st.bonds[j - 1] if Q in layR},
                                cutoff, widths[j - 2])
        lost += dropped
        US = {Q: u*s[None, :] for Q, u, s, _ in parts}
        st.set_right_fused(j, {Q: v for Q, _, _, v in parts}, layR)
        st.A[j - 1] = {(qa, s): blk @ US[qa + st.qs[j - 1][s]]
                       for (qa, s), blk in st.A[j - 1].items()
                       if qa + st.qs[j - 1][s] in US}
        st.bonds[j - 1] = {Q: len(s) for Q, _, s, _ in parts}
    return lost


def _bond_order(bond):
    """[(Q, offset, dim)] of the dense form of a bond."""
    out, off = [], 0
    for Q in sorted(bond):
        out.append((Q, off, bond[Q]))
        off += bond[Q]
    return out


def _write_dense(st, phys, psi):
    """Write st into the dense MPS psi, its centre on site 1."""
    n = st.n
    order = [_bond_order(b) for b in st.bonds]
    links = [None] + [Index(sum(d for _, _, d in order[j]),
                            tags="Link,l={}".format(j))
                      for j in range(1, n)] + [None]
    for i in range(1, n + 1):
        right = {Q: (o, d) for Q, o, d in order[i]}
        arr = np.zeros((sum(d for _, _, d in order[i - 1]), phys[i - 1].dim,
                        sum(d for _, _, d in order[i])), dtype=complex)
        for Q, o, d in order[i - 1]:
            for s, q in enumerate(st.qs[i]):
                blk = st.A[i].get((Q, s))
                if blk is not None:
                    ob, db = right[Q + q]
                    arr[o:o + d, s, ob:ob + db] = blk
        inds = [x for x in (links[i - 1], phys[i - 1], links[i])
                if x is not None]
        psi.set_A(i, ITensor(tuple(inds),
                             arr.reshape(tuple(x.dim for x in inds))))
    psi.center = 1


def _read_site_one(st, psi):
    """Site 1 of st from the dense psi, whose other sites are those
    _write_dense made: a caller rescales the state on site 1 only."""
    arr, _ = _site_array(psi, 1, False)
    right = {Q: (o, d) for Q, o, d in _bond_order(st.bonds[1])}
    for (Q, s) in list(st.A[1]):
        o, d = right[Q + st.qs[1][s]]
        st.A[1][(Q, s)] = arr[:, s, o:o + d]


# -- the cost ---------------------------------------------------------------

def _matvec_costs(st, H, w):
    """(block, dense): complex multiplications of one two-site matvec at
    every bond, summed, with TERM_COST for each term of the block one. w
    are the bond dimensions of the dense MPO."""
    block = dense = 0.0
    dims = [sum(b.values()) for b in st.bonds]
    for i in range(1, st.n):
        layL = _qn._left_layout(st.bonds[i - 1], st.qs[i])
        layR = _qn._right_layout(st.bonds[i + 1], st.qs[i + 1])
        r = {Q: v[1] for Q, v in layL.items() if Q in layR}
        c = {Q: layR[Q][1] for Q in r}
        for qb, nb in H.groups[i].items():
            for Q in r:
                if Q + qb in r:
                    block += TERM_COST + nb*r[Q]*c[Q + qb]*(c[Q] + r[Q + qb])
        dd = len(st.qs[i])*len(st.qs[i + 1])
        l, m = dims[i - 1], dims[i + 1]
        dense += l*m*dd*(w[i - 1]*l + w[i + 1]*m)
        dense += l*m*dd*w[i]*(w[i - 1]*len(st.qs[i])
                              + w[i + 1]*len(st.qs[i + 1])) + 2*TERM_COST
    return block, dense


# -- the step ---------------------------------------------------------------

def _heff(left, right, space):
    """(matvec, {Q: (offset, rows, cols)}, dim) of
    (H M)[Q + qb] = sum_b left[(qb, Q)][b] M[Q] right[(qb, Q)][b]^T
    on the blocks [(Q, rows, cols)] of space, flattened one after the
    other."""
    offs, dim = {}, 0
    for Q, r, c in space:
        offs[Q] = (dim, r, c)
        dim += r*c
    terms = []
    for (qb, Q), lw in left.items():
        rw = right.get((qb, Q))
        if rw is None or Q not in offs or Q + qb not in offs:
            continue
        nb, rB, rK = lw.shape
        cB, cK = rw.shape[1:]
        o, op = offs[Q][0], offs[Q + qb][0]
        terms.append((slice(o, o + rK*cK), slice(op, op + rB*cB),
                      (rK, cK), (rK*nb, cB), (rB, cB),
                      lw.transpose(1, 2, 0).reshape(rB, rK*nb),
                      rw.transpose(2, 0, 1).reshape(cK, nb*cB)))

    def matvec(x):
        y = np.zeros(dim, dtype=complex)
        for sin, sout, shin, shmid, shout, lwf, rwf in terms:
            T = (x[sin].reshape(shin) @ rwf).reshape(shmid)
            y[sout].reshape(shout)[...] += lwf @ T
        return y

    return matvec, offs, dim


def _evolve(left, right, space, mats, coeff, niter, shift):
    """exp(coeff*(H_eff - shift)) on the blocks mats."""
    matvec, offs, dim = _heff(left, right, space)
    x = np.zeros(dim, dtype=complex)
    for Q, (o, r, c) in offs.items():
        if Q in mats:
            x[o:o + r*c] = mats[Q].reshape(-1)
    x = _lanczos_expm_multiply(_shifted(matvec, shift), x, coeff, niter=niter)
    return {Q: x[o:o + r*c].reshape(r, c) for Q, (o, r, c) in offs.items()}


def _split(mats, cutoff, maxdim):
    """SVD of every block, cut over the merged singular values by the rule
    of the dense split. Returns ([(Q, U, S, Vh)], the weight dropped)."""
    fac = [(Q,) + tuple(thin_svd(mats[Q])) for Q in sorted(mats)]
    s = np.concatenate([f[2] for f in fac])
    owner = np.concatenate([np.full(len(f[2]), k)
                            for k, f in enumerate(fac)])
    order = np.argsort(-s, kind="stable")
    keep, _ = _truncate(s[order], cutoff, maxdim if maxdim else None, 1)
    counts = np.bincount(owner[order[:keep]], minlength=len(fac))
    return [(Q, U[:, :c], S[:c], Vh[:c])
            for (Q, U, S, Vh), c in zip(fac, counts) if c], float(
                np.sum(s[order[keep:]]**2))


class Evolver:
    """The block form of one evolved state under one H, with the
    environments and the block operators one half-sweep hands the next."""

    def __init__(self, st, H):
        self.st, self.H = st, H
        self.sw = _qn._Sweeper(st, H)
        for j in range(st.n, 1, -1):
            self.sw.extend_right(j)

    @staticmethod
    def _full(near, far, bond, maxdim):
        """Whether the block on the side the sweep comes from is square
        with the bond ahead in every charge, so that the two exponentials
        of the site cancel (tdvp.SKIP_FULL_ENDS)."""
        qs = [Q for Q in near if Q in far]
        return (set(qs) == set(bond)
                and all(bond[Q] == near[Q][1] <= far[Q][1] for Q in qs)
                and (maxdim is None or sum(bond.values()) <= maxdim))

    def step(self, dt, cutoff, maxdim, niter, shift):
        n = self.st.n
        for i in range(1, n):
            self._bond(i, 1, dt/2.0, cutoff, maxdim, niter, shift)
        for i in range(n - 1, 0, -1):
            self._bond(i, -1, dt/2.0, cutoff, maxdim, niter, shift)

    def _bond(self, i, way, tau, cutoff, maxdim, niter, shift):
        """One bond of a half-sweep to the right (way=1) or to the left
        (-1)."""
        st, sw = self.st, self.sw
        layL = _qn._left_layout(st.bonds[i - 1], st.qs[i])
        layR = _qn._right_layout(st.bonds[i + 1], st.qs[i + 1])
        LW, RW = sw.operators(i, layL, layR)
        sw.keep(i, LW, RW, "right" if way == 1 else "left")
        last = i == (st.n - 1 if way == 1 else 1)
        near, far = (layL, layR) if way == 1 else (layR, layL)
        # a cut at a neighbouring bond can leave a charge of this one with
        # no partner on one side, which then carries no weight
        kept = [Q for Q in st.bonds[i] if Q in layL and Q in layR]
        left = {Q: st.left_fused(i, Q, layL) for Q in kept}
        right = {Q: st.right_fused(i + 1, Q, layR) for Q in kept}
        if (tdvp.SKIP_FULL_ENDS and not last
                and self._full(near, far, st.bonds[i], maxdim)):
            if way == 1:
                fac = {Q: np.linalg.qr(M) for Q, M in left.items()}
                U = {Q: f[0] for Q, f in fac.items()}
                st.set_left_fused(i, U, layL)
                st.set_right_fused(i + 1, {Q: fac[Q][1] @ right[Q]
                                           for Q in fac}, layR)
                sw.L[i] = sw._project_left(LW, U)
            else:
                fac = {Q: np.linalg.qr(M.conj().T) for Q, M in right.items()}
                V = {Q: f[0].conj().T for Q, f in fac.items()}
                st.set_right_fused(i + 1, V, layR)
                st.set_left_fused(i, {Q: left[Q] @ fac[Q][1].conj().T
                                      for Q in fac}, layL)
                sw.R[i] = sw._project_right(RW, V)
            return
        space = [(Q, layL[Q][1], layR[Q][1]) for Q in sorted(layL)
                 if Q in layR]
        theta = _evolve(LW, RW, space,
                        {Q: left[Q] @ right[Q] for Q in left},
                        -1j*tau, niter, shift)
        parts, _ = _split(theta, cutoff, maxdim)
        bond = st.bonds[i] = {Q: len(S) for Q, _, S, _ in parts}
        U = {Q: u for Q, u, _, _ in parts}
        V = {Q: v for Q, _, _, v in parts}
        if way == 1:
            C = {Q: s[:, None]*v for Q, _, s, v in parts}
            st.set_left_fused(i, U, layL)
            sw.L[i] = sw._project_left(LW, U)
            if not last:
                C = _evolve(sw.L[i], RW, [(Q, bond[Q], layR[Q][1])
                                          for Q in sorted(bond)], C,
                            1j*tau, niter, shift)
            st.set_right_fused(i + 1, C, layR)
        else:
            C = {Q: u*s[None, :] for Q, u, s, _ in parts}
            st.set_right_fused(i + 1, V, layR)
            sw.R[i] = sw._project_right(RW, V)
            if not last:
                C = _evolve(LW, sw.R[i], [(Q, layL[Q][1], bond[Q])
                                          for Q in sorted(bond)], C,
                            1j*tau, niter, shift)
            st.set_left_fused(i, C, layL)


# -- the route of tdvp_step -------------------------------------------------

def _operator_for(H, tables, cache):
    """[(keys, BlockMPO)] to try for a state under H: all conserved
    charges together, then each alone. Kept in cache while H's tensors are
    the same objects."""
    tensors = tuple(H.A(k) for k in range(1, H.length() + 1))
    got = cache.get("block_H")
    if got is not None and len(got[0]) == len(tensors) and all(
            a is b for a, b in zip(got[0], tensors)):
        return got[1]
    kept = []
    for t in tables.values():
        op = block_operator(H, t)
        if op is not None:
            kept.append((t, op))
    plans = [(_packed([t]), op) for t, op in kept] if len(kept) == 1 else []
    if len(kept) > 1:
        for ts in [[t for t, _ in kept]] + [[t] for t, _ in kept]:
            keys = _packed(ts)
            op = block_operator(H, keys)
            if op is not None:
                plans.append((keys, op))
    cache["block_H"] = (tensors, plans)
    return plans


def _stored(psi, plans, cache):
    """(Evolver, site indices) the last step left in cache, when psi is
    still its state up to a factor on site 1, else None."""
    got = cache.get("block")
    if (got is None or got[0] is not plans or any(
            psi.A(k) is not got[1][k - 1] for k in range(2, len(got[1]) + 1))):
        return None
    if psi.A(1) is not got[1][0]:
        _read_site_one(got[2].st, psi)
        got[1][0] = psi.A(1)
    return got[2], got[3]


def try_step(psi, H, dt, cutoff, maxdim, niter, shift, tables, cache):
    """The step of tdvp.tdvp_step on the charge blocks, writing the result
    into psi, whose centre is on site 1. Returns False, psi untouched, when
    the dense route has to make it: no charge is conserved, the state
    mixes charges, or the blocks are estimated to cost more. tables are
    the candidate_charges of the chain, cache the env_cache of the
    trajectory."""
    n = psi.length()
    if not ENABLED or not tables or n < 2:
        return False
    plans = _operator_for(H, tables, cache)
    if not plans or cache.get("mixed_under") is plans:
        return False # H conserves the charge, so a mixed state stays mixed
    dims = [_link_at(psi, k, k + 1).dim for k in range(1, n)]
    if ENABLED != "always" and (max(dims) < MIN_BOND
                                or sum(dims) < cache.get("block_from", 0)):
        return False
    ev, phys = _stored(psi, plans, cache) or (None, None)
    cache.pop("block", None)
    if ev is None:
        tol = max(LEAK_ROUND, min(LEAK_MAX, LEAK_CUTOFFS*float(cutoff)))
        for keys, op in plans:
            made = block_state(psi, keys, tol, float(cutoff))
            if made is not None:
                st, phys = made
                break
        else:
            cache["mixed_under"] = plans
            return False
        ev = st, op
    st, op = (ev.st, ev.H) if isinstance(ev, Evolver) else ev
    if ENABLED != "always":
        w = [1] + [_link_at(H, k, k + 1).dim for k in range(1, n)] + [1]
        block, dense = _matvec_costs(st, op, w)
        if block > dense:
            # asked again once the bonds have grown
            cache["block_from"] = 1.2*sum(dims)
            return False
    if not isinstance(ev, Evolver):
        ev = Evolver(st, op)
    ev.step(dt, cutoff, maxdim, niter, shift)
    _write_dense(ev.st, phys, psi)
    cache["block"] = (plans, [psi.A(k) for k in range(1, n + 1)], ev, phys)
    cache.pop("right", None)
    return True
