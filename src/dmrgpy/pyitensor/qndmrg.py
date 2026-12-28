"""Block-sparse two-site DMRG of the ground state in a conserved sector.

The dense route of a sector (sector.py) keeps every tensor dense and holds
the state in its sector with a charge penalty. This module is the
counterpart of ITensor v3's QN-blocked DMRG for the same problem: every
tensor of the sweep is stored by charge blocks, the local problem lives
only on the blocks of the target charge, and so the state cannot leave its
sector and no penalty is needed. The result is handed back as the ordinary
dense MPS of the rest of the engine, with charge labels on its links
(the graded form of grading.py), so every later method works unchanged.

The form of the tensors
-----------------------
Charges are the integer keys of grading.Grading (several conserved
quantities packed in one integer, linear, so a sum of charges is a sum of
keys, modulo grading.key_mod when a quantity is defined modulo n, as the
parity Pf: the argument mod of the functions here, 0 for none). A bond j carries a dict {Q: dim}: the dimension of the block of
left charge Q. A site tensor is stored per local basis state s,

    A[(qa, s)] = matrix (dim of qa on the left bond, dim of qa+q_s on the
                         right bond),

which is the whole block structure, since each local basis state has one
charge. Two fused views of a site carry the sweep:

  * the left-fused view at charge Q stacks the rows (qa, s) with
    qa + q_s = Q, so that it is a matrix (rows, dim of Q on the right bond);
  * the right-fused view at charge Q puts the columns (s, qb) with
    qb = Q + q_s side by side, a matrix (dim of Q on the left bond, cols).

The two-site tensor of the bond (i, i+1) is then one matrix M[Q] per charge
Q of the middle bond, rows the left-fused rows of site i and columns the
right-fused columns of site i+1, and its SVD is block by block.

Every channel of the MPO has a definite charge q_b (the charge the
operator has moved across the bond), and the channels of one bond are
grouped by charge. A left environment holds one block per channel group
qa and ket charge qy, L[(qa, qy)] of shape (channels of the group, bra dim
of qy + qa, ket dim of qy); a right environment the same with the bond on
its right side. Per bond we build, for every group qb of the middle bond,

    LW[qb][Q] = sum_a L[a] x W_i[a, b]       (bra rows at Q+qb, ket rows at Q)
    RW[qb][Q] = sum_c W_{i+1}[b, c] x R[c]   (bra cols at Q+qb, ket cols at Q)

and the effective Hamiltonian acts as

    (H_eff M)[Q + qb] = sum_{b in qb} LW[b][Q] M[Q] RW[b][Q]^T,

a batched product and one matrix product per group and charge. LW and RW
are reused for the environment of the next bond, L' = U^dag LW U and
R' = conj(V) RW V^T. The flop count is about a factor d above the best
contraction order, which is small for the local dimensions of dmrgpy's
chains, and the number of Python calls does not grow with the number of
channels.

The MPO is built from the finite-state machine of mpobuilder.py
(_automaton_mpo): every channel of the machine is a partial product of
operators with a definite charge, so its charge can be read off its
entries. It is then compressed as to_mpo compresses (unit scale, the
lowered cutoff of weak terms, an exact sweep and a truncating one), but
every factorization is grading.block_svd inside the charge blocks of the
bond. The compression of to_mpo itself cannot be used: its dense SVD
rotates channels of equal weight (S+ and S- of a Heisenberg chain) into
combinations with no definite charge. Chain.gs_energy still reports <H>
from its own dense MPO.

What it serves and what it does not
-----------------------------------
sector_gs (called by Chain.gs_energy) serves the two-site ground-state
solve of a sector on the NumPy backend, and sector_excited (called by
Chain.excited_states) the overlap-penalty solves of its excited states,
with the schedule and the stop of dmrg.dmrg_excited. They return None, and the dense
route runs as before, for anything else: the one-site CBE method, padded
bonds (backend.set_pad_bonds), a device backend (the code takes its array
namespace from backend.xp() but has not been run under JAX), fewer than two
sites, an empty Hamiltonian, a Hamiltonian whose machine has a channel of
no definite charge, and a start state that cannot be graded. The
generalized eigenproblem, the band edges and the
non-Hermitian solves of a sector stay on the dense route. Under
ENABLED = "auto" (the default) a Hamiltonian that conserves a charge the
sector does not fix (extra_charge) goes to the dense route too, ENABLED =
True skips that guard, and ENABLED = False sends every sector ground
state to the dense route.

The sweep is the dense one of dmrg.py in what matters: the same schedule,
the Davidson solve of dmrg.py (called through the module, so that a test
that wraps it sees these solves too) with the same step count and stops,
the same truncation rule (svd._truncate on the singular values of all
blocks merged), the noise of a fresh start on its first sweep only, mixed
into the Davidson start from a generator of this module reseeded per call,
and the same sweep record. Unlike the dense route, the start is brought to
a right-orthonormal gauge first, so the first right sweep solves the right
local problem. The start has bond dimension min(maxm, START_MAXM), and the
split keeps or drops a group of degenerate Schmidt weights as a whole, as
v3 does (_respect_degenerate).

A two-site update sees a term of H only through the two sites it updates,
and a bond of this route holds only the charges that its state has. When a
term skips a site (the hopping of one spin on a chain that stores up and
down modes on alternate sites) no update opens a charge that is missing on
both bonds of the pair, and the sweeps end in a state of too few charges.
So the first sweeps of a fresh start take the density matrix with a part
of H|psi> mixed in, as the noise term of ITensor's dmrg() does
(_mixed_split, MIX_WEIGHT). A chain with no such term does not take it.
"""

from math import prod

import numpy as np

from . import backend as bk
from . import dmrg as _dmrg
from .grading import _site_array
from .index import Index
from .autompo import AutoMPO, HTerm
from .mpobuilder import (MPO_CUTOFF_FLOOR, _automaton_mpo, _bond_cutoff_factor,
                         _unit_scale_up)
from .mpscontainer import MPS, _link_at
from .svd import _truncate, thin_svd
from .tensor import ITensor

# The ground state of a sector takes the block route when this is "auto"
# and extra_charge finds no charge of H beyond those the sector fixes, and
# always when it is True; False sends every sector ground state to the
# dense route with the charge penalty. The route conserves exactly every
# charge of H, also one the sector does not fix (the occupation of a Kondo
# impurity, the S^z of each half of a surrogate dimer with no coupling
# between its halves), and it settles in whichever block of such a charge
# its start and first sweep favour. No start measured on 2026-12-06 was
# right on every case: the permutations of one plan never reach a singly
# occupied impurity at 2Sz=0 (ysr.kondo_chain(4, J=0.6, Delta=0.1) at Sz=0
# gave +1.1492010594 for -2.0054710722); a random state by blocks with 40
# Davidson steps on the first sweep fixed every Kondo case and stopped in a
# wrong S^z split of the surrogate dimer of test_ysr_parity.py in 7 to 9 of
# 20 solves; the start of sector.sector_mps (half permutations, half
# uniform draws) passed the dimer and missed Kondo solves, 1 of 270 in one
# scan and 1 of 3 draws of kondo_chain(5, J=0.6, Delta=0.1) at Sz=0 in
# another (+0.86 for -2.41). So the route was off from 2026-12-06 to
# 2026-12-17, and "auto" sends those chains to the dense route: in every
# one of them the guard finds the hidden charge. Where the sector fixes
# every charge of this form, the start has weight in the one block of the
# sector, and the route is the counterpart of v3's QN-blocked dmrg().
ENABLED = "auto"

# The block operators LW and RW are kept from one half-sweep to the next up
# to this many bytes, and built again beyond it.
KEEP_BYTES = 5e8
# The late sweeps of a plain ground state, with no sector (plain_sweeps):
# False keeps them dense, "always" skips the estimate of the cost. The largest weight outside its charge that the
# state may have there, and the smallest bond dimension that is tried.
PLAIN = True
PLAIN_LEAK = 1e-6
PLAIN_MIN_BOND = 24

# The bond dimension of a fresh start of the block route is at most this
# (start_maxm). sector.sector_mps draws 4m+8 product states and cuts their
# sum to m, and a two-site sweep at maxm grows a bond by the local dimension
# at each step anyway.
START_MAXM = 64

# The split of the block route keeps or drops a group of Schmidt weights
# that agree to this, relative, as a whole (RespectDegenerate of ITensor
# v3, whose tolerance is the same on the squared singular values): a cut
# at maxm inside the group drops it, a cut by the cutoff keeps it.
DEGENERATE_TOL = 1e-3

# The weight of H|psi> in the density matrices of the first sweep of a fresh
# start, relative to that of the state, when a term of H skips a site. It
# falls by MIX_DECAY per sweep and is zero from half of the schedule on, so
# that the last sweeps are plain ones.
MIX_WEIGHT = 1e-3
MIX_DECAY = 0.1


class NotBlockable(Exception):
    """The operator or the state has no block form in this sector."""


# -- the operator -----------------------------------------------------------

class BlockMPO:
    """The MPO of a charge-conserving operator, its channels grouped by
    charge.

    groups[k]: {q: number of channels of charge q} on bond k (k = 0..n;
    bond 0 and bond n carry one channel of charge 0).
    sites[i-1]: {(qa, qb): (w, ts)} for site i, where w[a, b, t, s] is the
    operator <t|op_ab|s> (t out, s in) that takes channel a of the group qa
    of bond i-1 to channel b of the group qb of bond i, and ts the (t, s)
    pairs where it is not zero. mod is the modulus of the charges."""

    def __init__(self, groups, sites, real=False, mod=0):
        self.mod = mod
        self.groups = groups
        self.sites = sites
        self.n = len(sites)
        self.real = real
        self._terms = {}

    def maxdim(self):
        return max(sum(g.values()) for g in self.groups)

    def terms(self, side, i):
        """The operators of site i for the environment on its left ("L") or
        right ("R"): {charge of the group on that side: [(qb, nb, ts, X)]}
        with qb the group on the other side, of nb channels, and X the
        w[..., t, s] of the pairs of ts, one below the other, (len(ts) nb,
        channels of the environment). Kept, since each update asks for
        them."""
        got = self._terms.get((side, i))
        if got is None:
            xp, got = bk.xp(), {}
            for (qa, qb), (w, ts) in self.sites[i - 1].items():
                if side == "L":
                    X = xp.concatenate([w[:, :, t, s].T for t, s in ts])
                    got.setdefault(qa, []).append((qb, w.shape[1], ts, X))
                else:
                    X = xp.concatenate([w[:, :, t, s] for t, s in ts])
                    got.setdefault(qb, []).append((qa, w.shape[0], ts, X))
            self._terms[(side, i)] = got
        return got


def _machine_arrays(ampo):
    """The site arrays W[a, in, out, b] (host, an axis of length 1 at an
    open end) of the exact machine of mpobuilder.py."""
    sites = ampo.sites
    n = sites.length()
    mpo = _automaton_mpo(ampo)
    Ws = []
    for i in range(1, n + 1):
        T = mpo.A(i)
        s = next(ind for ind in T.inds if ind.hastags("Site") and ind.plev == 0)
        left = _link_at(mpo, i, i - 1) if i > 1 else None
        right = _link_at(mpo, i, i + 1) if i < n else None
        order = [x for x in (left, s, s.prime(1), right) if x is not None]
        W = np.asarray(bk.to_host(T.transpose_to(order)))
        Ws.append(W.reshape((1 if left is None else left.dim, s.dim, s.dim,
                             1 if right is None else right.dim)))
    return Ws


def _wrap(key, mod):
    """A sum of charge keys modulo mod, as it is for mod=0"""
    return key % mod if mod else key


def _read_charges(Ws, site_keys, mod=0):
    """The charge of every channel, read off the nonzero entries, with the
    channels that carry nothing removed (Ws is changed in place). Returns
    charges[k] for the bonds k = 0..n. Raises NotBlockable when a channel
    carries entries of two charges or the operator changes the total
    charge."""
    n = len(Ws)
    charges = [np.zeros(1, dtype=np.int64)]
    for i in range(n):
        W, qa, qs = Ws[i], charges[-1], site_keys[i]
        a_i, s_i, t_i, b_i = np.nonzero(W != 0) # W[a, in, out, b]
        q = _wrap(qa[a_i] + qs[t_i] - qs[s_i], mod)
        nb = W.shape[3]
        qb = np.zeros(nb, dtype=np.int64)
        alive = np.zeros(nb, dtype=bool)
        for b in np.unique(b_i):
            qv = np.unique(q[b_i == b])
            if len(qv) != 1:
                raise NotBlockable("channel %d of bond %d carries %d charges"
                                   % (b, i + 1, len(qv)))
            qb[b], alive[b] = qv[0], True
        if i == n - 1:
            if alive.any() and qb[0] != 0:
                raise NotBlockable("the operator changes the total charge")
        elif not alive.all():
            Ws[i] = W[..., alive]
            Ws[i + 1] = Ws[i + 1][alive]
            qb = qb[alive]
        charges.append(qb)
    return charges


def _compress(Ws, charges, site_keys, cutoff, maxdim, real=False, mod=0):
    """to_mpo's two sweeps, block by block: an exact left-canonicalizing
    sweep, then a return sweep that cuts each bond by svd._truncate with
    cutoff and maxdim. Every factorization is grading.block_svd inside the
    charge blocks of the bond, so every channel keeps a definite charge.
    In place; returns the new charges. real=True keeps a real machine
    real (outside real_arithmetic block_svd returns complex arrays, whose
    real part is exact)."""
    from .grading import block_svd
    xp = bk.xp()
    n = len(Ws)
    dt = np.float64 if real else complex
    cast = (lambda a: a.real) if real else (lambda a: a)
    Ws[:] = [xp.asarray(W.real if real else W, dtype=dt) for W in Ws]
    for k in range(n - 1):
        A, d, _, B = Ws[k].shape
        qs = site_keys[k]
        rq = _wrap(charges[k][:, None, None] - qs[None, :, None]
                   + qs[None, None, :], mod).reshape(-1)
        U, Vh, s, keep, _, rep = block_svd(Ws[k].reshape(A*d*d, B), rq,
                                           charges[k + 1])
        U, Vh = cast(U), cast(Vh)
        Ws[k] = U.reshape(A, d, d, keep)
        SV = xp.asarray(s[:keep], dtype=dt)[:, None]*Vh
        Ws[k + 1] = xp.tensordot(SV, Ws[k + 1], axes=(1, 0))
        charges[k + 1] = rq[rep]
    for k in range(n - 1, 0, -1):
        A, d, _, B = Ws[k].shape
        qs = site_keys[k]
        cq = _wrap(qs[:, None, None] - qs[None, :, None]
                   + charges[k + 1][None, None, :], mod).reshape(-1)
        U, Vh, s, keep, lost, rep = block_svd(Ws[k].reshape(A, d*d*B),
                                              charges[k], cq, cutoff=cutoff,
                                              maxdim=maxdim)
        if maxdim and keep >= maxdim and lost > 0.0:
            # mpomaxm cuts the operator: the block cut and the dense cut of
            # Chain.H would then be two different operators, and the sweep
            # would minimize one while gs_energy reports the other
            raise NotBlockable("mpomaxm truncates the operator")
        U, Vh = cast(U), cast(Vh)
        Ws[k] = Vh.reshape(keep, d, d, B)
        US = U*xp.asarray(s[:keep], dtype=dt)[None, :]
        Ws[k - 1] = xp.tensordot(Ws[k - 1], US, axes=(3, 0))
        charges[k] = charges[k][rep]
    Ws[:] = [np.asarray(bk.to_host(W)) for W in Ws]
    return charges


def block_mpo(ampo, grading, cutoff=0.0, maxdim=None):
    """The BlockMPO of an AutoMPO whose terms conserve the sector (as
    Chain._ampo leaves them): the exact machine of mpobuilder.py, its
    channels read off its entries, then compressed as to_mpo compresses
    (unit scale, the cutoff lowered by _bond_cutoff_factor, two sweeps)
    but block by block, which keeps the charge of every channel. cutoff=0
    and no maxdim keep the machine as built. Raises NotBlockable when a
    channel carries entries of two charges, or when the operator does not
    conserve the total charge."""
    if not ampo.terms:
        raise NotBlockable("an empty operator")
    up = _unit_scale_up(max(abs(t.coef) for t in ampo.terms))
    if up != 1.0:
        scaled = AutoMPO(ampo.sites)
        for t in ampo.terms:
            u = HTerm(t.coef*up)
            u.ops = list(t.ops)
            scaled.terms.append(u)
        ampo = scaled
    site_keys = [grading._key(q) for q in grading.site_q]
    Ws = _machine_arrays(ampo)
    mod = grading.key_mod
    charges = _read_charges(Ws, site_keys, mod)
    if len(Ws) > 1 and (cutoff > 0.0 or maxdim):
        f = _bond_cutoff_factor(ampo)
        if f < 1.0 and cutoff > 0.0:
            cutoff = min(cutoff, max(cutoff*f, MPO_CUTOFF_FLOOR))
        real = not any(np.any(W.imag != 0) for W in Ws)
        _compress(Ws, charges, site_keys, cutoff, maxdim, real, mod)
        charges = _read_charges(Ws, site_keys, mod) # the same, and a check
    if up != 1.0:
        Ws[0] = Ws[0]*(1.0/up)
    real = not any(np.any(W.imag != 0) for W in Ws)
    xp = bk.xp()
    dt = np.float64 if real else complex
    idx = [{int(q): np.nonzero(c == q)[0] for q in np.unique(c)}
           for c in charges]
    sites = []
    for i, W in enumerate(Ws):
        W = W.real if real else W
        blocks = {}
        for qa, ia in idx[i].items():
            for qb, ib in idx[i + 1].items():
                # W[a, in, out, b] -> w[a, b, out, in]
                w = W[ia][:, :, :, ib].transpose(0, 3, 2, 1)
                nz = np.any(w != 0, axis=(0, 1))
                if not nz.any():
                    continue
                ts = [(int(t), int(s)) for t, s in zip(*np.nonzero(nz))]
                blocks[(qa, qb)] = (xp.asarray(np.ascontiguousarray(w),
                                               dtype=dt), ts)
        sites.append(blocks)
    groups = [{q: len(ix) for q, ix in g.items()} for g in idx]
    return BlockMPO(groups, sites, real, mod)

# -- layouts of the fused views ---------------------------------------------

def _left_layout(bond, qs, mod=0):
    """{Q: (pos, total)} for the left-fused view of a site with left bond
    `bond` ({q: dim}) and site charges qs: pos[(qa, s)] = (offset, dim)."""
    lay = {}
    for qa in sorted(bond):
        da = bond[qa]
        for s, q in enumerate(qs):
            Q = _wrap(qa + q, mod)
            ent = lay.get(Q)
            if ent is None:
                ent = lay[Q] = [{}, 0]
            ent[0][(qa, s)] = (ent[1], da)
            ent[1] += da
    return lay


def _right_layout(bond, qs, mod=0):
    """{Q: (pos, total)} for the right-fused view of a site with right bond
    `bond`: pos[(s, qb)] = (offset, dim), Q = qb - q_s."""
    lay = {}
    for s, q in enumerate(qs):
        for qb in sorted(bond):
            db = bond[qb]
            Q = _wrap(qb - q, mod)
            ent = lay.get(Q)
            if ent is None:
                ent = lay[Q] = [{}, 0]
            ent[0][(s, qb)] = (ent[1], db)
            ent[1] += db
    return lay


# -- the sweep --------------------------------------------------------------

class _BlockState:
    """An MPS in block form: bonds[j] = {Q: dim} for j = 0..n, and
    A[i] = {(qa, s): matrix} for i = 1..n (A[0] unused). mod is the
    modulus of the charges."""

    def __init__(self, n, qs, bonds, A, dtype, mod=0):
        self.mod = mod
        self.n, self.qs, self.bonds, self.A = n, qs, bonds, A
        self.dtype = dtype

    def left_fused(self, i, Q, lay):
        """Rows (qa, s) of site i with qa + q_s = Q, stacked."""
        xp = bk.xp()
        pos, total = lay[Q]
        dr = self.bonds[i][Q]
        parts = []
        for (qa, s), (_, d) in pos.items():
            blk = self.A[i].get((qa, s))
            parts.append(blk if blk is not None
                         else xp.zeros((d, dr), dtype=self.dtype))
        return xp.concatenate(parts, axis=0)

    def right_fused(self, i, Q, lay):
        """Columns (s, qb) of site i with qb = Q + q_s, side by side."""
        xp = bk.xp()
        pos, total = lay[Q]
        dl = self.bonds[i - 1][Q]
        parts = []
        for (s, qb), (_, d) in pos.items():
            blk = self.A[i].get((Q, s))
            parts.append(blk if blk is not None
                         else xp.zeros((dl, d), dtype=self.dtype))
        return xp.concatenate(parts, axis=1)

    def set_left_fused(self, i, mats, lay):
        """Site i from its left-fused matrices {Q: (rows, dim of Q)}."""
        A = {}
        for Q, U in mats.items():
            pos, _ = lay[Q]
            for (qa, s), (off, d) in pos.items():
                A[(qa, s)] = U[off:off + d, :]
        self.A[i] = A

    def set_right_fused(self, i, mats, lay):
        """Site i from its right-fused matrices {Q: (dim of Q, cols)}."""
        A = {}
        for Q, V in mats.items():
            pos, _ = lay[Q]
            for (s, qb), (off, d) in pos.items():
                A[(Q, s)] = V[:, off:off + d]
        self.A[i] = A


def _respect_degenerate(s_sorted, keep, maxdim):
    """The number of states to keep, moved off a group of degenerate
    Schmidt weights that the cut at keep splits, as ITensor v3's truncate
    does with RespectDegenerate: the weights p = s^2 within DEGENERATE_TOL
    p_n of the last kept one p_n form the group; when maxdim cannot hold
    the whole group it is dropped, otherwise it is kept. A cut that would
    drop every state is left as it is. Returns (keep, discarded weight)."""
    n = len(s_sorted)
    p = s_sorted.astype(float)**2
    total = float(p.sum())
    if total <= 0 or keep < 1 or keep >= n:
        return keep, (float(p[keep:].sum())/total if total > 0 else 0.0)
    pn = p[keep - 1]
    tol = DEGENERATE_TOL*pn if pn > 0 else np.finfo(float).eps*p[0]
    above = 0
    while keep + above < n and abs(p[keep + above] - pn) < tol:
        above += 1
    if above:
        below = 1
        while keep - 1 - below >= 0 and abs(p[keep - 1 - below] - pn) < tol:
            below += 1
        if maxdim is not None and maxdim < keep + above:
            if keep - below >= 1:
                keep -= below
        else:
            keep += above
    return keep, float(p[keep:].sum())/total


def _block_split(mats, cutoff, maxdim, degenerate=False):
    """SVD of every block of {Q: matrix}, the singular values merged and
    cut by svd._truncate as the dense split does, and with degenerate=True
    moved off a group of degenerate weights (_respect_degenerate). Returns
    (U, s, Vh, keep, truncerr) as dicts over the charges that keep a
    vector."""
    blocks = []
    for Q in sorted(mats):
        U, S, Vh = thin_svd(mats[Q])
        sh = np.asarray(bk.to_host(S)).real.astype(float)
        if not np.isfinite(sh).all():
            raise np.linalg.LinAlgError("SVD of a %dx%d block gave NaN or inf"
                                        % tuple(mats[Q].shape))
        blocks.append((Q, U, S, Vh, sh))
    svals = np.concatenate([b[4] for b in blocks]) if blocks else np.zeros(0)
    owner = np.concatenate([np.full(len(b[4]), k)
                            for k, b in enumerate(blocks)]) if blocks else []
    order = np.argsort(-svals, kind="stable")
    s_sorted = svals[order]
    keep_n, truncerr = _truncate(s_sorted, cutoff,
                                 maxdim if maxdim else None, 1)
    keep_n = min(keep_n, len(svals))
    if degenerate:
        keep_n, truncerr = _respect_degenerate(s_sorted, keep_n,
                                               maxdim if maxdim else None)
    counts = np.bincount(np.asarray(owner)[order[:keep_n]],
                         minlength=len(blocks)) if blocks else []
    Us, Ss, Vhs, keep = {}, {}, {}, {}
    for k, (Q, U, S, Vh, _) in enumerate(blocks):
        c = int(counts[k])
        if c == 0:
            continue
        # within a block the singular values are descending, so the merged
        # order keeps a leading run of each block
        Us[Q], Ss[Q], Vhs[Q], keep[Q] = U[:, :c], S[:c], Vh[:c, :], c
    return Us, Ss, Vhs, keep, truncerr


def _mixed_split(mats, images, weight, cutoff, maxdim, allowed, direction):
    """The split of {Q: matrix} with the density matrix of the side behind
    the centre (rows for "right", columns for "left") mixed with that of
    images, a list over the channel groups of H of {Q: matrix}, the part of
    H behind the bond on the state. Every group enters with its trace set
    to weight/len(images) of that of the state. A charge outside `allowed`,
    which the sites ahead cannot complete, is left out. Returns the kept
    basis {Q: matrix}, orthonormal, the centre {Q: matrix}, the dimensions
    and the discarded weight of the state."""
    xp = bk.xp()
    right = direction == "right"

    def density(M): # of the rows, or of the columns
        return M @ M.conj().T if right else M.conj().T @ M

    def trace(ms):
        return sum(float(bk.to_host(xp.linalg.norm(m)))**2
                   for m in ms.values())
    total = trace(mats)
    rho = {Q: density(M) for Q, M in mats.items()}
    for im in images:
        im = {Q: m for Q, m in im.items() if Q in allowed}
        t = trace(im)
        if not t > 0:
            continue
        for Q, m in im.items():
            p = (weight*total/len(images)/t)*density(m)
            rho[Q] = p if Q not in rho else rho[Q] + p
    vecs, p, owner = {}, [], []
    for Q in sorted(rho):
        w, v = xp.linalg.eigh(rho[Q])
        w = np.clip(np.asarray(bk.to_host(w)).real[::-1], 0.0, None)
        vecs[Q] = v[:, ::-1]
        p.append(w)
        owner.extend([Q]*len(w))
    sv = np.sqrt(np.concatenate(p))
    order = np.argsort(-sv, kind="stable")
    n, _ = _truncate(sv[order], cutoff, maxdim if maxdim else None, 1)
    n, _ = _respect_degenerate(sv[order], min(n, len(sv)),
                               maxdim if maxdim else None)
    counts = {}
    for k in order[:n]:
        counts[owner[k]] = counts.get(owner[k], 0) + 1
    basis, centre = {}, {}
    for Q, c in counts.items():
        v = vecs[Q][:, :c]
        basis[Q] = v if right else v.conj().T
        if Q in mats:
            centre[Q] = v.conj().T @ mats[Q] if right else mats[Q] @ v
    return basis, centre, counts, max(0.0, 1.0 - trace(centre)/total)


class _Sweeper:
    """The environments of a _BlockState under a BlockMPO, and the local
    solve and update of one bond.

    L[k] (sites 1..k) and R[k] (sites k+1..n) are {(qc, qy): array (nc,
    bra dim of qy+qc, ket dim of qy)} over the channel groups qc of bond k
    and the ket charges qy. LW and RW of a bond are {(qb, Q): array (nb,
    bra rows at Q+qb, ket rows at Q)} and {(qb, Q): array (nb, bra cols at
    Q+qb, ket cols at Q)} over the channel groups qb of the middle bond.

    LW of a bond of the sweep to the right is that of the same bond in the
    sweep back, since the block to its left does not change in between, and
    RW of the sweep to the left that of the next one to the right. operators()
    takes the ones kept, and keep() stores them, up to KEEP_BYTES.

    turn, for an H whose diagonal terms are far larger than the others, turns
    each new bond inside its charges (_link_basis)."""

    def __init__(self, st, H, shift=0.0, degenerate=True, turn=False):
        xp = bk.xp()
        self.turn = turn
        self.st, self.H, self.shift = st, H, shift
        self.degenerate = degenerate
        n = st.n
        self.L = [None]*(n + 1)
        self.R = [None]*(n + 1)
        self.L[0] = {(0, 0): xp.ones((1, 1, 1), dtype=st.dtype)}
        tq = next(iter(st.bonds[n]))
        self.R[n] = {(0, tq): xp.ones((1, 1, 1), dtype=st.dtype)}
        self._kept, self._bytes = {}, 0
        # the charges of every bond that the sites on its left and on its
        # right can make, for _mixed_split
        left, right = [{0}], [{tq}]
        for i in range(1, n + 1):
            left.append({_wrap(Q + q, st.mod)
                         for Q in left[-1] for q in st.qs[i]})
        for i in range(n, 0, -1):
            right.append({_wrap(Q - q, st.mod)
                          for Q in right[-1] for q in st.qs[i]})
        self.allowed = [a & b for a, b in zip(left, right[::-1])]

    def operators(self, i, layL, layR):
        """(LW, RW) of the bond (i, i+1)."""
        out = []
        for key, build, j, lay in ((("L", i), self._lw, i, layL),
                                   (("R", i + 1), self._rw, i + 1, layR)):
            op = self._kept.pop(key, None)
            if op is None:
                op = build(j, lay)
            else:
                self._bytes -= sum(M.nbytes for M in op.values())
            out.append(op)
        return out

    def keep(self, i, LW, RW, direction):
        """Store what the half-sweep in `direction` leaves valid at the
        bond (i, i+1)."""
        key, op = ((("L", i), LW) if direction == "right"
                   else (("R", i + 1), RW))
        size = sum(M.nbytes for M in op.values())
        if self._bytes + size <= KEEP_BYTES:
            self._kept[key] = op
            self._bytes += size

    def _dtype(self):
        return (self.st.dtype if self.H.real
                else np.result_type(self.st.dtype, complex))

    def _lw(self, i, layL):
        """sum_a L[a] x W_i[a, b] on the left-fused rows of site i."""
        qs, mod = self.st.qs[i], self.st.mod
        return self._fused(self.L[i - 1], self.H.terms("L", i), layL,
                           lambda q, s: (_wrap(q + qs[s], mod), (q, s)),
                           lambda q, t: (q, t))

    def _rw(self, j, layR):
        """sum_c W_j[b, c] x R[c] on the right-fused columns of site j."""
        qs, mod = self.st.qs[j], self.st.mod
        return self._fused(self.R[j], self.H.terms("R", j), layR,
                           lambda q, s: (_wrap(q - qs[s], mod), (s, q)),
                           lambda q, t: (t, q))

    def _fused(self, env, terms, lay, ket, bra):
        """An environment times the operators of the next site, {(qb, Q):
        (nb, bra legs at Q+qb, ket legs at Q)} over the layout lay of that
        site. ket(q, s) is the charge Q and the place in it of the state s
        next to the block q, bra(q, t) the place of t."""
        xp = bk.xp()
        host = not bk.is_device()
        dt, mod = self._dtype(), self.st.mod
        out = {}
        for (qe, q), E in env.items():
            flat = None
            for qb, nb, ts, X in terms.get(qe, ()):
                C = None
                for k, (t, s) in enumerate(ts):
                    Q, key = ket(q, s)
                    entK, entB = lay.get(Q), lay.get(_wrap(Q + qb, mod))
                    if entK is None or entB is None:
                        continue
                    pk = entK[0].get(key)
                    pb = entB[0].get(bra(_wrap(q + qe, mod), t))
                    if pk is None or pb is None:
                        continue
                    if C is None:
                        if flat is None:
                            flat = E.reshape(E.shape[0], -1)
                        C = (X @ flat).reshape((len(ts), nb) + E.shape[1:])
                    M = out.get((qb, Q))
                    if M is None:
                        M = out[(qb, Q)] = xp.zeros((nb, entB[1], entK[1]),
                                                    dtype=dt)
                    sl = (slice(None), slice(pb[0], pb[0] + pb[1]),
                          slice(pk[0], pk[0] + pk[1]))
                    if host:
                        M[sl] += C[k]
                    else:
                        out[(qb, Q)] = bk.setblock(M, sl, M[sl] + C[k])
        return out

    def extend_right(self, j):
        """R[j-1] from R[j] and the right-orthonormal site j."""
        st = self.st
        layR = _right_layout(st.bonds[j], st.qs[j], st.mod)
        RW = self._rw(j, layR)
        V = {Q: st.right_fused(j, Q, layR) for Q in st.bonds[j - 1]
             if Q in layR}
        self.R[j - 1] = self._project_right(RW, V)

    def _project_right(self, RW, V):
        out = {}
        for (qb, Q), M in RW.items():
            Vk, Vb = V.get(Q), V.get(_wrap(Q + qb, self.st.mod))
            if Vk is None or Vb is None:
                continue
            out[(qb, Q)] = (Vb.conj() @ M) @ Vk.T
        return out

    def _project_left(self, LW, U):
        out = {}
        for (qb, Q), M in LW.items():
            Uk, Ub = U.get(Q), U.get(_wrap(Q + qb, self.st.mod))
            if Uk is None or Ub is None:
                continue
            out[(qb, Q)] = (Ub.conj().T @ M) @ Uk
        return out

    @staticmethod
    def _link_basis(env, other):
        """{Q: unitary} that turns the states of a bond, with the environment
        env of its side and other of the other one, to those where the large
        diagonal terms of H are diagonal, as dmrg._LargeTermBases does without
        a sector: a penalty on a part of the chain is not a function of the
        charge of the sector. They are the eigenvectors of one combination of
        the operators of env that keep the charge, each with the weight of its
        partner in other."""
        xp = bk.xp()
        blocks = {Q: M for (qb, Q), M in env.items() if qb == 0}
        G = 0
        for (qb, _), M in other.items():
            if qb == 0:
                m = M.reshape(M.shape[0], -1)
                G = G + m @ m.conj().T
        if not blocks or isinstance(G, int):
            return {}
        w, v = xp.linalg.eigh(G)
        c = v @ (xp.sqrt(xp.maximum(w, 0))
                 * xp.asarray(np.random.RandomState(5).uniform(0.5, 1.5, len(w))))
        out = {}
        for Q, M in blocks.items():
            A = xp.tensordot(c, M, 1)
            out[Q] = xp.linalg.eigh((A + A.conj().T)/2)[1]
        return out

    def _turned(self, basis, centre, env, other, direction):
        """basis, centre and env of a new bond in the states of _link_basis"""
        X = self._link_basis(env, other)
        mod = self.st.mod
        left = direction == "right" # the basis is on the left of the bond
        basis, centre = dict(basis), dict(centre)
        for Q, x in X.items():
            if Q in basis:
                basis[Q] = basis[Q] @ x if left else x.T @ basis[Q]
            if Q in centre:
                centre[Q] = x.conj().T @ centre[Q] if left else centre[Q] @ x.conj()
        new = {}
        for (qb, Q), M in env.items():
            x, y = X.get(Q), X.get(_wrap(Q + qb, mod))
            if x is not None:
                M = M @ x
            if y is not None:
                M = y.conj().T @ M
            new[(qb, Q)] = M
        return basis, centre, new

    @staticmethod
    def _heff_views(LW, RW, space, mod=0):
        """_heff without copies of the environments and without writes in
        place, so also for a device array."""
        xp = bk.xp()
        offs, dim = {}, 0
        for Q, r, c in space:
            offs[Q] = (dim, r, c)
            dim += r*c
        # (H_eff M)[Q+qb] = sum_b LW[b] M RW[b]^T, as one product over the
        # channels of the group: [LW[1] .. LW[nb]] @ vstack(M RW[b]^T)
        terms = []
        for (qb, Q), lw in LW.items():
            rw = RW.get((qb, Q))
            Qp = _wrap(Q + qb, mod)
            if rw is None or Q not in offs or Qp not in offs:
                continue
            nb, rB, rK = lw.shape
            lw2 = xp.transpose(lw, (1, 0, 2)).reshape(rB, nb*rK)
            terms.append((Q, Qp, lw2, xp.transpose(rw, (0, 2, 1)), nb*rK))

        def matvec(x):
            M = {Q: x[o:o + r*c].reshape(r, c)
                 for Q, (o, r, c) in offs.items()}
            out = {}
            for Q, Qp, lw2, rwT, nrk in terms:
                T = xp.matmul(M[Q], rwT) # (nb, rK, cB)
                y = lw2 @ T.reshape(nrk, -1)
                prev = out.get(Qp)
                out[Qp] = y if prev is None else prev + y
            parts = []
            for Q, (o, r, c) in offs.items():
                y = out.get(Q)
                parts.append(y.reshape(-1) if y is not None
                             else xp.zeros(r*c, dtype=x.dtype))
            return xp.concatenate(parts)
        return matvec, offs, dim

    def local_solve(self, i, niter, noise, rng, penalty=None):
        """The lowest state of H_eff at the bond (i, i+1). Returns (energy,
        {Q: matrix}, layL, layR, LW, RW). penalty, for an excited state, is
        (overlaps, weight, budget, lanczos): the _Overlap of each
        state found before, and the solver settings of
        dmrg._local_ground_state_penalized."""
        xp = bk.xp()
        st = self.st
        layL = _left_layout(st.bonds[i - 1], st.qs[i], st.mod)
        layR = _right_layout(st.bonds[i + 1], st.qs[i + 1], st.mod)
        space = [(Q, layL[Q][1], layR[Q][1]) for Q in sorted(layL)
                 if Q in layR]
        LW, RW = self.operators(i, layL, layR)
        # a plain solve takes two or three products, too few to pay for the
        # contiguous copies of _heff
        if penalty is None or bk.is_device():
            matvec, offs, dim = self._heff_views(LW, RW, space, st.mod)
        else:
            matvec, offs, dim = _heff(LW, RW, space, st.dtype, st.mod)

        def unflatten(x):
            return {Q: x[o:o + r*c].reshape(r, c)
                    for Q, (o, r, c) in offs.items()}

        projs = []
        if penalty is not None:
            overlaps, weight, budget, lanczos = penalty
            for ov in overlaps:
                p = ov.direction(i, layL, layR)
                projs.append(xp.concatenate(
                    [p[Q].reshape(-1) if Q in p
                     else xp.zeros(r*c, dtype=st.dtype)
                     for Q, (o, r, c) in offs.items()]))
            bare, P = matvec, xp.stack(projs)
            Pc = P.conj()

            def matvec(x):
                return bare(x) + (weight*(Pc @ x)) @ P

        # the start: the two-site tensor of the state
        parts = []
        for Q, (o, r, c) in offs.items():
            if Q in st.bonds[i]:
                parts.append((st.left_fused(i, Q, layL)
                              @ st.right_fused(i + 1, Q, layR)).reshape(-1))
            else:
                parts.append(xp.zeros(r*c, dtype=st.dtype))
        x0 = xp.concatenate(parts)
        if not float(bk.to_host(xp.linalg.norm(x0))) > 0:
            # a start of the dtype of the state, not the complex one
            # _davidson_ground_state would draw
            x0 = xp.asarray(rng.standard_normal(dim), dtype=st.dtype)
        if noise > 0:
            r = rng.standard_normal(dim)
            if np.issubdtype(np.dtype(st.dtype), np.complexfloating):
                r = r + 1j*rng.standard_normal(dim)
            r = xp.asarray(r, dtype=st.dtype)
            nx = xp.linalg.norm(x0)
            x0 = x0 + (np.sqrt(noise)*nx/xp.linalg.norm(r))*r
        if dim <= 3:
            basis = xp.eye(dim, dtype=st.dtype)
            Hm = xp.column_stack([matvec(basis[:, k]) for k in range(dim)])
            w, v = xp.linalg.eigh((Hm + Hm.conj().T)/2)
            e, vec = float(bk.to_host(w[0]).real), v[:, 0]
        elif penalty is not None and lanczos:
            e, vec = _dmrg._lanczos_ground_state(matvec, x0, lanczos)
        else:
            diag = xp.zeros(dim)
            for (qb, Q), lw in LW.items():
                if qb != 0 or Q not in offs:
                    continue
                rw = RW.get((qb, Q))
                if rw is None:
                    continue
                o, r, c = offs[Q]
                dl = xp.diagonal(lw, axis1=1, axis2=2).real # (nb, r)
                dr = xp.diagonal(rw, axis1=1, axis2=2).real # (nb, c)
                diag = bk.setblock(diag, slice(o, o + r*c),
                                   diag[o:o + r*c] + (dl.T @ dr).reshape(-1))
            if penalty is None:
                e, vec = _dmrg._davidson_ground_state(
                    matvec, x0, diag, max(niter, _dmrg.DAVIDSON_NITER),
                    _dmrg._DAVIDSON_RTOL, vtol=_dmrg._DAVIDSON_VTOL,
                    shift=self.shift)
            else:
                full = diag + weight*xp.sum(xp.abs(P)**2, axis=0)
                e, vec = _dmrg._davidson_ground_state(
                    matvec, x0, full, max(niter, budget),
                    _dmrg._DAVIDSON_RTOL_PENALIZED, hdiag=diag,
                    shift=self.shift)
        return float(e), unflatten(vec), layL, layR, LW, RW

    def _images(self, mats, LW, RW, direction):
        """The part of H on the side behind the centre applied to the
        two-site tensor, {Q: matrix} per channel group of the middle bond
        (_mixed_split)."""
        xp = bk.xp()
        out = {}
        for (qb, Q), w in (LW if direction == "right" else RW).items():
            M = mats.get(Q)
            if M is None:
                continue
            if direction == "right":
                X = xp.transpose(w @ M, (1, 0, 2)).reshape(w.shape[1], -1)
            else:
                X = (M @ xp.transpose(w, (0, 2, 1))).reshape(-1, w.shape[1])
            out.setdefault(qb, {})[_wrap(Q + qb, self.st.mod)] = X
        return list(out.values())

    def update(self, i, mats, layL, layR, LW, RW, cutoff, maxdim, direction,
               mix=0.0):
        """Split the two-site tensor back into the sites i and i+1, move
        the centre in `direction` and extend the environment behind it.
        Returns the truncation error. mix > 0 is the weight of H|psi> in the
        split (_mixed_split)."""
        st = self.st
        right = direction == "right"
        if mix > 0:
            basis, centre, keep, truncerr = _mixed_split(
                mats, self._images(mats, LW, RW, direction), mix, cutoff,
                maxdim, self.allowed[i], direction)
        else:
            U, S, Vh, keep, truncerr = _block_split(
                mats, cutoff, maxdim, degenerate=self.degenerate)
            if right:
                basis, centre = U, {Q: S[Q][:, None]*Vh[Q] for Q in Vh}
            else:
                basis, centre = Vh, {Q: U[Q]*S[Q][None, :] for Q in U}
        st.bonds[i] = keep
        env = (self._project_left(LW, basis) if right
               else self._project_right(RW, basis))
        if self.turn:
            basis, centre, env = self._turned(
                basis, centre, env, self.R[i] if right else self.L[i],
                direction)
        if right:
            st.set_left_fused(i, basis, layL)
            st.set_right_fused(i + 1, centre, layR)
            self.L[i] = env
        else:
            st.set_left_fused(i, centre, layL)
            st.set_right_fused(i + 1, basis, layR)
            self.R[i] = env
        self.keep(i, LW, RW, direction)
        return truncerr


def _heff(left, right, space, dtype=complex, mod=0):
    """(matvec, {Q: (offset, rows, cols)}, dim) of
    (H M)[Q + qb] = sum_b left[(qb, Q)][b] M[Q] right[(qb, Q)][b]^T
    on the blocks [(Q, rows, cols)] of space, flattened one after the
    other. numpy only: it writes into slices."""
    offs, dim = {}, 0
    for Q, r, c in space:
        offs[Q] = (dim, r, c)
        dim += r*c
    terms = []
    for (qb, Q), lw in left.items():
        rw = right.get((qb, Q))
        Qp = _wrap(Q + qb, mod)
        if rw is None or Q not in offs or Qp not in offs:
            continue
        nb, rB, rK = lw.shape
        cB, cK = rw.shape[1:]
        o, op = offs[Q][0], offs[Qp][0]
        terms.append((slice(o, o + rK*cK), slice(op, op + rB*cB),
                      (rK, cK), (rK*nb, cB), (rB, cB),
                      lw.transpose(1, 2, 0).reshape(rB, rK*nb),
                      rw.transpose(2, 0, 1).reshape(cK, nb*cB)))

    def matvec(x):
        y = np.zeros(dim, dtype=dtype)
        for sin, sout, shin, shmid, shout, lwf, rwf in terms:
            T = (x[sin].reshape(shin) @ rwf).reshape(shmid)
            y[sout].reshape(shout)[...] += lwf @ T
        return y

    return matvec, offs, dim


class _Overlap:
    """The environments of <phi|psi> between two _BlockState of one sector,
    {Q: (dim of Q in phi, dim of Q in psi)} per bond, phi conjugated."""

    def __init__(self, phi, psi):
        self.phi, self.psi = phi, psi
        n = psi.n
        self.L, self.R = [None]*(n + 1), [None]*(n + 1)
        one = bk.xp().ones((1, 1), dtype=psi.dtype)
        self.L[0] = {0: one}
        self.R[n] = {Q: one for Q in psi.bonds[n]}
        for j in range(n, 1, -1):
            self.extend_right(j)

    def extend_left(self, i):
        out = {}
        for (qa, s), a in self.phi.A[i].items():
            b, E = self.psi.A[i].get((qa, s)), self.L[i - 1].get(qa)
            if b is None or E is None:
                continue
            Q = _wrap(qa + self.psi.qs[i][s], self.psi.mod)
            y = a.conj().T @ (E @ b)
            out[Q] = y if Q not in out else out[Q] + y
        self.L[i] = out

    def extend_right(self, j):
        out = {}
        for (qa, s), a in self.phi.A[j].items():
            b = self.psi.A[j].get((qa, s))
            E = self.R[j].get(_wrap(qa + self.psi.qs[j][s], self.psi.mod))
            if b is None or E is None:
                continue
            y = a.conj() @ (E @ b.T)
            out[qa] = y if qa not in out else out[qa] + y
        self.R[j - 1] = out

    def direction(self, i, layL, layR):
        """{Q: matrix} p with vdot(p, M) = <phi|psi(M)> for the two-site
        tensor M of psi at the bond (i, i+1)."""
        xp = bk.xp()
        phi, dt = self.phi, self.psi.dtype
        host = not bk.is_device()
        out = {}
        for Q, d in phi.bonds[i].items():
            if Q not in layL or Q not in layR:
                continue
            (left, nr), (right, nc) = layL[Q], layR[Q]
            rows = np.zeros((nr, d), dtype=dt) if host else []
            for (qa, s), (o, r) in left.items():
                a, E = phi.A[i].get((qa, s)), self.L[i - 1].get(qa)
                if a is None or E is None:
                    if not host:
                        rows.append(xp.zeros((r, d), dtype=dt))
                elif host:
                    np.matmul(E.conj().T, a, out=rows[o:o + r])
                else:
                    rows.append(E.conj().T @ a)
            cols = np.zeros((nc, d), dtype=dt) if host else []
            for (s, qb), (o, c) in right.items():
                b, E = phi.A[i + 1].get((Q, s)), self.R[i + 1].get(qb)
                if b is None or E is None:
                    if not host:
                        cols.append(xp.zeros((c, d), dtype=dt))
                elif host:
                    np.matmul(E.conj().T, b.T, out=cols[o:o + c])
                else:
                    cols.append(E.conj().T @ b.T)
            if not host:
                rows, cols = xp.concatenate(rows), xp.concatenate(cols)
            out[Q] = rows @ cols.T
        return out


# -- conversions ------------------------------------------------------------

def _decode(grading, key):
    """The label tuple of a charge key (grading._key inverted)."""
    base, h = grading._base, grading._base//2
    key, out = int(key), [0]*len(grading.names)
    for k in grading._order:
        x = ((key + h) % base) - h
        key = (key - x)//base
        out[k] = x % grading.moduli[k] if grading.moduli[k] else x
    return tuple(out)


def from_dense(psi, grading, dtype):
    """The _BlockState of a graded dense MPS (Grading.is_graded), with its
    site indices. Raises NotBlockable for a link without labels."""
    xp = bk.xp()
    n = psi.length()
    qs = [None] + [[int(k) for k in grading._key(q)] for q in grading.site_q]
    tkey = int(grading._key(grading.target)[0])
    groups = [None]*(n + 1)
    groups[0] = {0: np.zeros(1, dtype=int)}
    groups[n] = {tkey: np.zeros(1, dtype=int)}
    arrays, phys = [None], [None]
    for i in range(1, n + 1):
        arr, left, s, right = _site_array(psi, i)
        arrays.append(arr)
        phys.append(s)
        if right is not None:
            lab = grading._labels(right)
            if lab is None:
                raise NotBlockable("a link without charge labels")
            keys = grading._key(lab)
            groups[i] = {int(k): np.nonzero(keys == k)[0]
                         for k in np.unique(keys)}
    bonds = [{q: len(ix) for q, ix in g.items()} for g in groups]
    A = [None]
    for i in range(1, n + 1):
        arr = arrays[i]
        blocks = {}
        for qa, ia in groups[i - 1].items():
            for s, q in enumerate(qs[i]):
                ib = groups[i].get(grading.wrap_key(qa + q))
                if ib is None:
                    continue
                blk = arr[ia[:, None], s, ib[None, :]]
                blocks[(qa, s)] = xp.asarray(blk, dtype=dtype)
        A.append(blocks)
    return _BlockState(n, qs, bonds, A, dtype, grading.key_mod), phys


def to_dense(st, phys, grading):
    """The dense MPS of a _BlockState, its links labelled by their charges
    (the graded form), complex128 and with its centre at site 1."""
    xp = bk.xp()
    n = st.n
    order = []  # per bond: [(Q, offset, dim)]
    links = [None]*(n + 1)
    for j in range(n + 1):
        off, lay = 0, []
        for Q in sorted(st.bonds[j]):
            lay.append((Q, off, st.bonds[j][Q]))
            off += st.bonds[j][Q]
        order.append(lay)
        if 0 < j < n:
            labels = [_decode(grading, Q) for Q, _, d in lay for _ in range(d)]
            links[j] = Index(off, tags="Link,l={}".format(j),
                             qnnames=grading.names, qn=labels)
    tensors = []
    for i in range(1, n + 1):
        dl = sum(d for _, _, d in order[i - 1])
        dr = sum(d for _, _, d in order[i])
        arr = xp.zeros((dl, phys[i].dim, dr), dtype=complex)
        offR = {Q: (o, d) for Q, o, d in order[i]}
        for Q, o, d in order[i - 1]:
            for s, q in enumerate(st.qs[i]):
                blk = st.A[i].get((Q, s))
                if blk is None:
                    continue
                ob, db = offR[_wrap(Q + q, st.mod)]
                arr = bk.setblock(arr, (slice(o, o + d), s, slice(ob, ob + db)),
                                  blk)
        inds = ([links[i - 1]] if i > 1 else []) + [phys[i]] \
            + ([links[i]] if i < n else [])
        tensors.append(ITensor(tuple(inds),
                               arr.reshape(tuple(ind.dim for ind in inds))))
    psi = MPS(tensors)
    psi.center = 1
    return psi


def _right_canonicalize(st):
    """Bring a _BlockState to right-orthonormal sites 2..n, its norm on
    site 1, dropping directions of zero weight (exact, no truncation)."""
    xp = bk.xp()
    for j in range(st.n, 1, -1):
        layR = _right_layout(st.bonds[j], st.qs[j], st.mod)
        mats = {Q: st.right_fused(j, Q, layR) for Q in st.bonds[j - 1]
                if Q in layR}
        U, S, Vh, keep, _ = _block_split(mats, 0.0, None)
        st.set_right_fused(j, Vh, layR)
        US = {Q: U[Q]*S[Q][None, :] for Q in U}
        A = {}
        for (qa, s), blk in st.A[j - 1].items():
            X = US.get(_wrap(qa + st.qs[j - 1][s], st.mod))
            if X is not None:
                A[(qa, s)] = blk @ X
        st.A[j - 1] = A
        st.bonds[j - 1] = keep
    nrm = np.sqrt(sum(float(bk.to_host(xp.vdot(b, b)).real)
                      for b in st.A[1].values()))
    if not nrm > 0:
        raise NotBlockable("a zero state")
    st.A[1] = {k: b/nrm for k, b in st.A[1].items()}


# -- the solve --------------------------------------------------------------

def dmrg_blocks(st, H, sweeps, noisy_start=True, record=None, shift=0.0,
                first=0, quiet=True, degenerate=True, mix=0.0, turn=False):
    """Two-site ground-state DMRG on a _BlockState, in place (its centre
    ends at site 1), from sweep `first` of the schedule. shift is the
    constant of H, as in dmrg.dmrg. degenerate is that of _block_split. mix
    is the weight of H|psi> in the splits of the first sweep (MIX_WEIGHT),
    MIX_DECAY times less at each later one of the first half of the
    schedule, 0 for none. turn as in _Sweeper. Returns the energy of the last
    local solve;
    record, when a list, gets one dmrg.sweep_entry per sweep."""
    _right_canonicalize(st)
    sw = _Sweeper(st, H, shift, degenerate, turn)
    n = st.n
    for j in range(n, 1, -1):
        sw.extend_right(j)
    rng = np.random.default_rng(0) # the same solve twice, bit for bit
    energy = None
    for k in range(first, sweeps.nsweep):
        maxdim, cutoff, noise, niter = sweeps.at(k)
        noise = noise if noisy_start and k == 0 else 0.0
        mixed = mix*MIX_DECAY**k if k < sweeps.nsweep//2 else 0.0
        bonds = []
        for i in range(1, n):
            energy, mats, layL, layR, LW, RW = sw.local_solve(i, niter,
                                                               noise, rng)
            terr = sw.update(i, mats, layL, layR, LW, RW, cutoff, maxdim,
                             "right", mixed)
            bonds.append((energy, terr))
        for i in range(n - 1, 0, -1):
            energy, mats, layL, layR, LW, RW = sw.local_solve(i, niter,
                                                               noise, rng)
            terr = sw.update(i, mats, layL, layR, LW, RW, cutoff, maxdim,
                             "left", mixed)
            bonds.append((energy, terr))
        if record is not None and bonds:
            record.append(_dmrg.sweep_entry(energy, bonds, maxdim))
        if not quiet:
            print("sweep {}: energy = {}".format(k, energy))
    return energy


def plain_sweeps(psi, H, charges, sweeps, first, record, shift, quiet):
    """The sweeps from `first` on of a plain ground-state solve (dmrg.dmrg,
    no sector) on charge blocks: psi, a dense MPS with its centre on site 1
    that the sweeps before have brought to full bond dimension, is solved in
    place. Returns the energy, or None, with psi as it was, when H conserves
    no charge of charges.tables, when the sweeps on blocks could miss one
    (charges.opened), when psi has more than
    PLAIN_LEAK of its weight outside its heaviest charge (a degenerate
    ground state, or one not settled yet), or when the blocks cost more. The splits cut as the dense ones do: moved off the
    degenerate groups, a half-filled Hubbard chain of 8 sites at maxm=40
    ended 2e-6 higher."""
    from . import blocks
    n = psi.length()
    dims = [_link_at(psi, k, k + 1).dim for k in range(1, n)]
    if PLAIN != "always" and (max(dims) < PLAIN_MIN_BOND
                              or max(dims) <= charges.costly):
        return None
    # first the charges that the sweeps can open, read off the terms of H: the
    # interleaved Hubbard chain has none, and is asked at every late sweep
    tables = {k: t for k, t in charges.tables.items()
              if charges.opened(blocks.packed([t]))}
    # the charges with one value in psi, read off their variance, which is
    # much cheaper than the block form: a multiplet mixes them for many sweeps
    tables = {k: t for k, t in tables.items()
              if blocks.charge_variance(psi, t) <= PLAIN_LEAK}
    if not tables:
        return None
    for keys, op in blocks.operator_plans(H, tables, {}):
        if not charges.opened(keys):
            continue
        made = blocks.block_state(psi, keys, PLAIN_LEAK, sweeps.at(first)[1])
        if made is None:
            continue
        st, phys = made
        w = [1] + [_link_at(H, k, k + 1).dim for k in range(1, n)] + [1]
        block, dense = blocks.matvec_costs(st, op, w)
        if PLAIN != "always" and block > dense:
            # not asked again at this bond dimension: the block form of the
            # state, made for the comparison, costs a tenth of a sweep or more
            charges.costly = max(dims)
            return None
        energy = dmrg_blocks(st, op, sweeps, noisy_start=False,
                             record=record, shift=shift, first=first,
                             quiet=quiet, degenerate=False,
                             turn=_dmrg._LARGE_TERMS)
        blocks.write_dense(st, phys, psi)
        return energy
    return None


def dmrg_excited_blocks(st, H, found, weight, sweeps, stop_scale=None,
                        record=None, shift=0.0, mix=0.0, turn=False):
    """dmrg.dmrg_excited on a _BlockState, in place: the two-site sweeps
    penalized against the overlap with the _BlockStates found, with its
    schedule, noise, solver settings and stop. Its centre ends at site 1.
    No charge penalty: the state cannot leave the sector. mix and turn as in
    dmrg_blocks."""
    _right_canonicalize(st)
    sw = _Sweeper(st, H, shift, turn=turn)
    n = st.n
    for j in range(n, 1, -1):
        sw.extend_right(j)
    overlaps = [_Overlap(phi, st) for phi in found]
    rng = np.random.default_rng(0)
    schedule = _dmrg._PenalizedSchedule(sweeps, stop_scale, record)
    for k, maxdim, cutoff, noise, niter, budget in schedule:
        lanczos = _dmrg.FRESH_SWEEP_LANCZOS if k == 0 else None
        penalty = (overlaps, weight, budget, lanczos)
        mixed = mix*MIX_DECAY**k if k < sweeps.nsweep//2 else 0.0
        bonds = []
        for way, sites in (("right", range(1, n)),
                           ("left", range(n - 1, 0, -1))):
            for i in sites:
                e, mats, layL, layR, LW, RW = sw.local_solve(
                    i, niter, noise, rng, penalty)
                sw.update(i, mats, layL, layR, LW, RW, cutoff, maxdim, way,
                          mixed)
                for ov in overlaps:
                    if way == "right":
                        ov.extend_left(i)
                    else:
                        ov.extend_right(i + 1)
                bonds.append(e)
        schedule.done(bonds)


def _served(chain, excited=False):
    """True when the block route serves this chain's ground state, or its
    excited states, whose sweep is two-site for every dmrg_method."""
    return (ENABLED and chain.sector
            and (excited or chain.dmrg_method == "TWO_SITE")
            and not bk.is_device() and bk.pad_bonds() is None
            and chain.sites.length() >= 2)


def start_maxm(maxm):
    """The bond dimension of the fresh start of the block route,
    min(maxm, START_MAXM); the sweeps run at maxm from the first one."""
    return max(1, min(int(maxm), START_MAXM))


def block_operator(chain):
    """The BlockMPO of the Hamiltonian the chain holds, compressed with the
    cutoff and maxdim of Chain.set_hamiltonian, cached on the identity of
    chain.H (rebuilt whenever H or the sector changes)."""
    from . import chain as _chainmod
    c = getattr(chain, "_block_mpo_cache", None)
    if c is not None and c[0] is chain.H:
        return c[1]
    try:
        bm = block_mpo(chain._ampo(chain._h_terms), chain._grading(),
                       cutoff=_chainmod._BUILD_CUTOFF, maxdim=chain.mpomaxm)
    except NotBlockable:
        bm = None
    chain._block_mpo_cache = (chain.H, bm)
    return bm


# -- the guard: a charge H conserves and the sector does not fix ------------

# A move whose terms cancel to this share of their summed squares, or less,
# is read as no move (rounding of terms that are one operator written
# twice). A move read as absent can only add a charge, which sends the solve
# to the dense route.
MOVE_CANCEL = 1e-20
# Above this many candidate moves of one term, or this many in all, the
# guard gives up and the dense route runs.
MAX_TERM_MOVES = 4096
MAX_MOVES = 1 << 20


def _term_moves(mats, first, last, coef, out):
    """Add the moves of one resolved term to out ({move: [(alpha, diag)]}).
    mats are the matrices of the term on every site (standard (out, in)
    convention, Jordan-Wigner strings in), first..last its span (1-based).
    A move is the tuple of (site, a, b) where the term takes the basis
    state b of the site to a != b; alpha is the coefficient times those
    elements, diag {site: diagonal} on the other sites of the span, whose
    state the move keeps. Returns False when the term has more candidate
    moves than MAX_TERM_MOVES."""
    from itertools import product
    opts, sites = [], []
    for k in range(first - 1, last):
        M = mats[k]
        if np.array_equal(M, np.eye(M.shape[0])):
            continue
        tol = 1e-14*np.linalg.norm(M)
        a, b = np.nonzero(np.abs(M) > tol)
        o = [(int(x), int(y), M[x, y]) for x, y in zip(a, b) if x != y]
        d = np.diag(M)
        if np.any(np.abs(d) > tol):
            o.append(None)
        opts.append(o)
        sites.append(k)
    count = 1
    for o in opts:
        count *= len(o)
    if count > MAX_TERM_MOVES:
        return False
    for choice in product(*opts):
        key, alpha, diag = [], coef, {}
        for k, c in zip(sites, choice):
            if c is None:
                diag[k] = np.diag(mats[k])
            else:
                key.append((k, c[0], c[1]))
                alpha = alpha*c[2]
        if key:
            out.setdefault(tuple(key), []).append((alpha, diag))
    return True


def _is_move(parts, dims):
    """True when the elements of a move do not cancel between the terms
    that make it: the sum over terms of alpha_t times the product of their
    diagonals is a function of the states of the sites the move keeps,
    and its norm is read from the Gram matrix of the products."""
    if len(parts) == 1:
        return True
    where = sorted(set(k for _, d in parts for k in d))
    vecs = [[d.get(k, np.ones(dims[k])) for k in where] for _, d in parts]
    alpha = np.array([a for a, _ in parts], dtype=complex)
    n = len(parts)
    G = np.ones((n, n), dtype=complex)
    for j in range(len(where)):
        V = np.array([v[j] for v in vecs], dtype=complex)
        G = G*(V @ V.conj().T)
    G = G*np.outer(alpha, alpha.conj())
    total = float(np.real(np.sum(G)))
    return total > MOVE_CANCEL*float(np.real(np.trace(G)))


def _image_preimages(gens):
    """A Z-basis of the lattice the integer vectors of gens span, as
    [(vector, preimage)] in echelon form: gens is [(vector, preimage)] with
    preimage a sparse integer vector (a dict), and the returned vectors are
    linearly independent and span what gens span. Integer
    row reduction with the moves of _Lattice.add."""
    from ..vevtk.mettsvev import _comb, _egcd
    rows = {}
    for vec, pre in gens:
        v, p = [int(c) for c in vec], dict(pre)
        while any(v):
            piv = next(i for i, c in enumerate(v) if c)
            r = rows.get(piv)
            if r is None:
                if v[piv] < 0:
                    v, p = [-c for c in v], {i: -c for i, c in p.items()}
                rows[piv] = (v, p)
                break
            rv, rp = r
            a, b = rv[piv], v[piv]
            if b % a == 0:
                q = b//a
                v = [x - q*y for x, y in zip(v, rv)]
                p = _comb(1, p, -q, rp)
                continue
            g, x, y = _egcd(a, b) # a > 0, the pivot of a row
            rows[piv] = ([x*s + y*t for s, t in zip(rv, v)],
                         _comb(x, rp, y, p))
            v = [(b//g)*s - (a//g)*t for s, t in zip(rv, v)]
            p = _comb(b//g, rp, -(a//g), p)
    return list(rows.values())


def extra_charge(sites, sector, ampo):
    """A charge that the operator of ampo conserves and the sector does not
    fix, read in the basis states of the sites. Returns None when there is
    none, (m, a) when there is one, and False when the guard cannot tell.

    The way we do this is by the lattice of the moves of H. Every site
    state c > 0 of site k gets an integer coordinate (state 0 is the
    reference), and every pair of product states that H connects, <a|H|b>
    != 0, changes the coordinates by an integer vector, the move. A
    symmetry prod_k u_k(n_k), diagonal in the basis states, is a character
    of Z^dim that vanishes on the lattice L of the moves, so the
    symmetries H has of this form are the characters of Z^dim/L. The
    charges of the sector are among them, and they are all of them exactly
    when L is the kernel of the charge map Q: Z^dim -> Z^s. That holds
    exactly when L together with a set V of preimages of a basis of the
    image of Q is all of Z^dim, which mettsvev._Lattice decides by its
    Hermite form. Then (m, a) is a character of what is left, a U(1)
    (m = 0) or a Z_m with weights a on the coordinates, up to the sector.

    The moves are read exactly: each term gives its candidate moves from
    its resolved matrices (the Jordan-Wigner strings are diagonal and move
    nothing), and a move made by several terms counts only when their
    elements do not cancel (_is_move). A symmetry that mixes basis states
    of equal sector charge on a site is not of this form and is not seen;
    such a symmetry is not diagonal in the product states the start sums,
    so each of them has weight in every one of its sectors.

    A charge Q_m of the sector that is defined modulo m has no preimage to
    add, since m times it is in the kernel. With V the preimages of the
    additive charges alone, Z^dim/(kernel + V) is the image of the kernel of
    the additive charges in Z_m, or in the product of the Z_m of several
    such charges, of some order r, and L is the kernel exactly
    when L + V has the index r in Z^dim: with pairing and Pf fixed there is
    nothing left, and an H that conserves Nf leaves its U(1)."""
    from ..vevtk.mettsvev import _Lattice
    from .mpobuilder import _resolve_terms
    # the additive charges first, and those modulo m last
    names = [k for k, _ in sector]
    names.sort(key=lambda k: sites.moduli((k,))[0] > 0)
    ms = [m for m in sites.moduli(names) if m]
    na = len(names) - len(ms)
    n = sites.length()
    dims = [sites.dim(k) for k in range(1, n + 1)]
    index, dim = [], 0
    for d in dims:
        index.append([None] + list(range(dim, dim + d - 1)))
        dim += d - 1
    if dim == 0:
        return None
    terms = [t for t in ampo.terms if t.coef != 0]
    resolved, spans = _resolve_terms(terms, sites)
    moves = {}
    for t, mats, (first, last) in zip(terms, resolved, spans):
        if not _term_moves(mats, first, last, t.coef, moves):
            return False
        if len(moves) > MAX_MOVES:
            return False
    L = _Lattice(dim)
    for key, parts in moves.items():
        if not _is_move(parts, dims):
            continue
        v = {}
        for k, a, b in key:
            if index[k][a] is not None:
                v[index[k][a]] = v.get(index[k][a], 0) + 1
            if index[k][b] is not None:
                v[index[k][b]] = v.get(index[k][b], 0) - 1
        L.add(v)
        if L.full():
            return None
    gens = []
    for k in range(n):
        q0 = sites.state_charge(k + 1, 1, names)
        for c in range(1, dims[k]):
            q = sites.state_charge(k + 1, c + 1, names)
            gens.append((tuple(x - y for x, y in zip(q, q0)),
                         {index[k][c]: 1}))
    image, last = _Lattice(len(ms)), []
    for j, m in enumerate(ms):
        image.add({j: m})
    for vec, u in _image_preimages(gens):
        if ms and not any(vec[:na]): # only the charges modulo m
            image.add({j: x for j, x in enumerate(vec[na:]) if x})
            last.append(u)
        else:
            L.add(u)
    # the order of the subgroup of the product of the Z_m they generate
    order = prod(ms)//prod(r[p] for p, r in image.rows.items())
    if order == 1:
        return L.character()
    index = prod(r[p] for p, r in L.rows.items())
    if len(L.rows) == dim and index == order:
        return None
    left = L.character()
    for u in last:
        L.add(u)
    return L.character() or left


def _no_extra_charge(chain):
    """True when the guard shows that H conserves no charge beyond the
    sector's, cached with the block operator on the identity of chain.H
    and on the sector."""
    key = (chain.H, tuple(chain.sector))
    c = getattr(chain, "_block_guard_cache", None)
    if c is not None and c[0] is key[0] and c[1] == key[1]:
        return c[2]
    ok = extra_charge(chain.sites, chain.sector,
                      chain._ampo(chain._h_terms)) is None
    chain._block_guard_cache = (key[0], key[1], ok)
    return ok


def _real_blocks(st):
    """st with float64 blocks when every imaginary part is exactly zero,
    None otherwise."""
    xp = bk.xp()
    for A in st.A[1:]:
        for b in A.values():
            if xp.iscomplexobj(b) and bool(xp.any(b.imag != 0)):
                return None
    st.A = [None] + [{k: b.real for k, b in A.items()} for A in st.A[1:]]
    st.dtype = np.float64
    return st


def sector_gs(chain, sweeps, fresh, record):
    """The block route of Chain.gs_energy in a sector: solves on the
    chain's state (a fresh in-sector start when fresh), sets chain.wf0 to
    the graded dense result and returns the energy of the last local solve,
    or returns None when the route does not serve the case (the dense
    route then runs, with chain.wf0 and the count of sector draws as they
    were).

    A real H from a real state runs in float64, as the dense route does
    (chain.REAL_ARITHMETIC, which also turns it off here):
    the fresh start then has real coefficients (sector.sector_mps), and a
    warm start is taken real when its imaginary parts are exactly zero.
    The state handed back is complex128."""
    from . import chain as _chainmod
    from . import sector as _sectortk
    from .mpsalgebra import real_copy
    from ..timedependent import terms_skip_a_site
    if not _served(chain) or sweeps.nsweep < 1:
        return None
    if ENABLED == "auto" and not _no_extra_charge(chain):
        return None
    H = block_operator(chain)
    if H is None:
        return None
    g = chain._grading()
    real = bool(H.real and _chainmod.REAL_ARITHMETIC)
    draws = chain._sector_draws
    if fresh:
        # Chain._default_mps, with the coefficients real for a real H
        chain._sector_draws += 1
        wf = _sectortk.sector_mps(chain.sites, chain.sector,
                                  start_maxm(sweeps.at(0)[0]),
                                  seed=chain._sector_seed(), real=real)
    else:
        wf = chain.wf0
    chain._check_wf_sites(wf, "gs_energy")
    wf = wf.copy()
    if real:
        with bk.real_arithmetic():
            wr = real_copy(wf)
        real = wr is not None
        wf = wr if real else wf
    with bk.real_arithmetic(real):
        try:
            if not g.grade(wf):
                raise NotBlockable("a start outside the sector")
            st, phys = from_dense(wf, g, complex)
            if real:
                st = _real_blocks(st) or st
            mix = MIX_WEIGHT if fresh and terms_skip_a_site(chain._h_terms) else 0.0
            energy = dmrg_blocks(st, H, sweeps, noisy_start=fresh,
                                 record=record, shift=chain._h_constant(),
                                 mix=mix, turn=chain._has_large_terms())
        except NotBlockable:
            chain._sector_draws = draws
            if record is not None:
                del record[:]
            return None
    chain.wf0 = to_dense(st, phys, g)
    return energy


class SectorExcited:
    """The block route of Chain.excited_states in a sector: the states
    found so far in block form, and the solve of the next one."""

    def __init__(self, chain, H, first, phys, real):
        self.chain, self.H, self.phys, self.real = chain, H, phys, real
        self.found = [first]
        self.last = None

    def solve(self, weight, sweeps, stop_scale, record, shift):
        """The next state, as a graded dense MPS, from a fresh in-sector
        start. accept() keeps it among the states found."""
        from . import sector as _sectortk
        from ..timedependent import terms_skip_a_site
        chain, g = self.chain, self.chain._grading()
        chain._sector_draws += 1
        with bk.real_arithmetic(self.real):
            wf = _sectortk.sector_mps(chain.sites, chain.sector,
                                      start_maxm(sweeps.at(0)[0]),
                                      seed=chain._sector_seed(), real=self.real)
            if not g.grade(wf):
                raise NotBlockable("a start outside the sector")
            st, _ = from_dense(wf, g, complex)
            if self.real:
                st = _real_blocks(st) or st
            dmrg_excited_blocks(
                st, self.H, self.found, weight, sweeps, stop_scale, record,
                shift, MIX_WEIGHT if terms_skip_a_site(chain._h_terms) else 0.0,
                turn=chain._has_large_terms())
        self.last = st
        return to_dense(st, self.phys, g)

    def accept(self):
        self.found.append(self.last)


def sector_excited(chain, psi0):
    """SectorExcited of a chain in a sector whose normalized ground state
    is psi0, or None when the dense route has to serve it, under the rules
    of sector_gs."""
    from . import chain as _chainmod
    if not _served(chain, excited=True) or chain._make_sweeps().nsweep < 1:
        return None
    if ENABLED == "auto" and not _no_extra_charge(chain):
        return None
    H = block_operator(chain)
    if H is None:
        return None
    g = chain._grading()
    psi0 = psi0.copy()
    try:
        if not g.grade(psi0):
            return None
        st, phys = from_dense(psi0, g, complex)
        real = False
        if H.real and _chainmod.REAL_ARITHMETIC:
            real = _real_blocks(st) is not None
        _right_canonicalize(st)
    except NotBlockable:
        return None
    return SectorExcited(chain, H, st, phys, real)
