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
keys). A bond j carries a dict {Q: dim}: the dimension of the block of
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

The MPO keeps its channels one by one, each with a definite charge q_b
(the charge the operator has moved across the bond). A left environment
holds one block per channel a and ket charge qy, L[(a, qy)] of shape
(bra dim of qy + q_a, ket dim of qy); a right environment the same with the
bond on its right side. Per bond we build

    LW[b][Q] = sum_a L[a] x W_i[a, b]       (bra rows at Q+q_b, ket rows at Q)
    RW[b][Q] = sum_c W_{i+1}[b, c] x R[c]   (bra cols at Q+q_b, ket cols at Q)

and the effective Hamiltonian acts as

    (H_eff M)[Q + q_b] = sum_b LW[b][Q] M[Q] RW[b][Q]^T,

two matrix products per channel and charge. LW and RW are reused for the
environment of the next bond, L' = U^dag LW U and R' = conj(V) RW V^T. The
flop count is about a factor d above the best contraction order, which is
small for the local dimensions of dmrgpy's chains, and the number of
Python calls per matvec is a few times (channels x charges).

The MPO is taken from the finite-state machine of mpobuilder.py
(_automaton_mpo), before its compression: every channel of the machine is
a partial product of operators with a definite charge, so its charge can be
read off its entries, while the compressing SVD of to_mpo rotates channels
of equal weight (S+ and S- of a Heisenberg chain) into combinations with no
definite charge. The machine is exact, so this operator is exactly the
Hamiltonian the session holds, and Chain.gs_energy still reports <H> from
its own dense MPO.

What it serves and what it does not
-----------------------------------
sector_gs (called by Chain.gs_energy) serves the two-site ground-state
solve of a sector on the NumPy backend. It returns None, and the dense
route runs as before, for anything else: the one-site CBE method, padded
bonds (backend.set_pad_bonds), a device backend (the code takes its array
namespace from backend.xp() but has not been run under JAX), fewer than two
sites, an empty Hamiltonian, a Hamiltonian whose machine has a channel of
no definite charge, and a start state that cannot be graded. Excited
states, the generalized eigenproblem, the band edges and the
non-Hermitian solves of a sector stay on the dense route. ENABLED = False
sends the ground state back to the dense route too.

The sweep is the dense one of dmrg.py in what matters: the same schedule,
the Davidson solve of dmrg.py (called through the module, so that a test
that wraps it sees these solves too) with the same step count and stops,
the same truncation rule (svd._truncate on the singular values of all
blocks merged), the noise of a fresh start on its first sweep only, mixed
into the Davidson start from a generator of this module reseeded per call,
and the same sweep record. Unlike the dense route, the start is brought to
a right-orthonormal gauge first, so the first right sweep solves the right
local problem.
"""

import numpy as np

from . import backend as bk
from . import dmrg as _dmrg
from .grading import _site_array
from .index import Index
from .mpobuilder import _automaton_mpo
from .mpscontainer import MPS, _link_at
from .svd import _truncate, thin_svd
from .tensor import ITensor

# The ground state of a sector takes the block route when this is True and
# the route serves the case (see the module docstring); False sends every
# sector ground state to the dense route with the charge penalty.
ENABLED = True


class NotBlockable(Exception):
    """The operator or the state has no block form in this sector."""


# -- the operator -----------------------------------------------------------

class BlockMPO:
    """The MPO of a charge-conserving operator, channel by channel.

    charges[k]: int64 array, the charge key of every channel of bond k
    (k = 0..n; bond 0 and bond n carry one channel of charge 0).
    sites[i-1]: list of (a, b, ops) for site i, where ops is a list of
    (t, s, value), the nonzero elements <t|op_ab|s> of the operator that
    takes channel a of bond i-1 to channel b of bond i (t out, s in)."""

    def __init__(self, charges, sites, real=False):
        self.charges = charges
        self.sites = sites
        self.n = len(sites)
        self.real = real

    def maxdim(self):
        return max(len(c) for c in self.charges)


def block_mpo(ampo, grading):
    """The BlockMPO of an AutoMPO whose terms conserve the sector (as
    Chain._ampo leaves them), from the exact machine of mpobuilder.py.
    Raises NotBlockable when a channel carries entries of two charges, or
    when the operator does not conserve the total charge."""
    if not ampo.terms:
        raise NotBlockable("an empty operator")
    sites = ampo.sites
    n = sites.length()
    mpo = _automaton_mpo(ampo)
    site_keys = [grading._key(q) for q in grading.site_q]
    charges = [np.zeros(1, dtype=np.int64)]
    alive = np.ones(1, dtype=bool)
    real = True
    out = []
    for i in range(1, n + 1):
        T = mpo.A(i)
        s = next(ind for ind in T.inds if ind.hastags("Site") and ind.plev == 0)
        left = _link_at(mpo, i, i - 1) if i > 1 else None
        right = _link_at(mpo, i, i + 1) if i < n else None
        order = [x for x in (left, s, s.prime(1), right) if x is not None]
        W = np.asarray(bk.to_host(T.transpose_to(order)))
        W = W.reshape((1 if left is None else left.dim, s.dim, s.dim,
                       1 if right is None else right.dim))
        qa, qs = charges[-1], site_keys[i - 1]
        real = real and not np.any(W.imag != 0)
        nz = W != 0
        nz &= alive[:, None, None, None]
        a_i, s_i, t_i, b_i = np.nonzero(nz) # W[a, in, out, b]
        q = qa[a_i] + qs[t_i] - qs[s_i]
        nb = W.shape[3]
        qb = np.zeros(nb, dtype=np.int64)
        alive_b = np.zeros(nb, dtype=bool)
        for b in np.unique(b_i):
            qv = np.unique(q[b_i == b])
            if len(qv) != 1:
                raise NotBlockable("channel %d of bond %d carries %d charges"
                                   % (b, i, len(qv)))
            qb[b] = qv[0]
            alive_b[b] = True
        if i == n and alive_b.any() and qb[0] != 0:
            raise NotBlockable("the operator changes the total charge")
        entries = {}
        for a, s_, t, b in zip(a_i, s_i, t_i, b_i):
            entries.setdefault((int(a), int(b)), []).append(
                (int(t), int(s_), complex(W[a, s_, t, b])))
        out.append([(a, b, ops) for (a, b), ops in sorted(entries.items())])
        charges.append(qb)
        alive = alive_b
    if real:
        out = [[(a, b, [(t, s_, v.real) for t, s_, v in ops])
                for a, b, ops in site] for site in out]
    return BlockMPO(charges, out, real)


# -- layouts of the fused views ---------------------------------------------

def _left_layout(bond, qs):
    """{Q: (pos, total)} for the left-fused view of a site with left bond
    `bond` ({q: dim}) and site charges qs: pos[(qa, s)] = (offset, dim)."""
    lay = {}
    for qa in sorted(bond):
        da = bond[qa]
        for s, q in enumerate(qs):
            ent = lay.get(qa + q)
            if ent is None:
                ent = lay[qa + q] = [{}, 0]
            ent[0][(qa, s)] = (ent[1], da)
            ent[1] += da
    return lay


def _right_layout(bond, qs):
    """{Q: (pos, total)} for the right-fused view of a site with right bond
    `bond`: pos[(s, qb)] = (offset, dim), Q = qb - q_s."""
    lay = {}
    for s, q in enumerate(qs):
        for qb in sorted(bond):
            db = bond[qb]
            ent = lay.get(qb - q)
            if ent is None:
                ent = lay[qb - q] = [{}, 0]
            ent[0][(s, qb)] = (ent[1], db)
            ent[1] += db
    return lay


# -- the sweep --------------------------------------------------------------

class _BlockState:
    """An MPS in block form: bonds[j] = {Q: dim} for j = 0..n, and
    A[i] = {(qa, s): matrix} for i = 1..n (A[0] unused)."""

    def __init__(self, n, qs, bonds, A, dtype):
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


def _block_split(mats, cutoff, maxdim):
    """SVD of every block of {Q: matrix}, the singular values merged and
    cut by svd._truncate as the dense split does. Returns (U, s, Vh, keep,
    truncerr) as dicts over the charges that keep a vector."""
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
    keep_n, truncerr = _truncate(svals[order], cutoff,
                                 maxdim if maxdim else None, 1)
    keep_n = min(keep_n, len(svals))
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


class _Sweeper:

    def __init__(self, st, H):
        self.st, self.H = st, H
        n = st.n
        self.L = [None]*(n + 1) # L[k]: sites 1..k, {(a, qy): (dx, dy)}
        self.R = [None]*(n + 1) # R[k]: sites k+1..n
        self.L[0] = {(0, 0): bk.xp().ones((1, 1), dtype=st.dtype)}
        tq = next(iter(st.bonds[n]))
        self.R[n] = {(0, tq): bk.xp().ones((1, 1), dtype=st.dtype)}

    # LW[b][Q] and RW[b][Q], as dicts {(b, Q): matrix}
    def _lw(self, i, layL):
        xp = bk.xp()
        st, qs = self.st, self.st.qs[i]
        qa_ch, qb_ch = self.H.charges[i - 1], self.H.charges[i]
        Lenv = self.L[i - 1]
        by_a = {}
        for (a, qy), blk in Lenv.items():
            by_a.setdefault(a, []).append((qy, blk))
        out = {}
        for a, b, ops in self.H.sites[i - 1]:
            envs = by_a.get(a)
            if not envs:
                continue
            dqa, dqb = int(qa_ch[a]), int(qb_ch[b])
            for qy, blk in envs:
                qx = qy + dqa
                for t, s, val in ops:
                    Q = qy + qs[s]
                    entK = layL.get(Q)
                    entB = layL.get(Q + dqb)
                    if entK is None or entB is None:
                        continue
                    pk = entK[0].get((qy, s))
                    pb = entB[0].get((qx, t))
                    if pk is None or pb is None:
                        continue
                    key = (b, Q)
                    M = out.get(key)
                    if M is None:
                        M = out[key] = xp.zeros((entB[1], entK[1]),
                                                dtype=st.dtype)
                    idx = (slice(pb[0], pb[0] + pb[1]),
                           slice(pk[0], pk[0] + pk[1]))
                    out[key] = bk.setblock(M, idx, M[idx] + val*blk)
        return out

    def _rw(self, j, layR):
        xp = bk.xp()
        st, qs = self.st, self.st.qs[j]
        qb_ch, qc_ch = self.H.charges[j - 1], self.H.charges[j]
        Renv = self.R[j]
        by_c = {}
        for (c, qz), blk in Renv.items():
            by_c.setdefault(c, []).append((qz, blk))
        out = {}
        for b, c, ops in self.H.sites[j - 1]:
            envs = by_c.get(c)
            if not envs:
                continue
            dqb, dqc = int(qb_ch[b]), int(qc_ch[c])
            for qz, blk in envs:
                qw = qz + dqc
                for t, s, val in ops:
                    Q = qz - qs[s]
                    entK = layR.get(Q)
                    entB = layR.get(Q + dqb)
                    if entK is None or entB is None:
                        continue
                    pk = entK[0].get((s, qz))
                    pb = entB[0].get((t, qw))
                    if pk is None or pb is None:
                        continue
                    key = (b, Q)
                    M = out.get(key)
                    if M is None:
                        M = out[key] = xp.zeros((entB[1], entK[1]),
                                                dtype=st.dtype)
                    idx = (slice(pb[0], pb[0] + pb[1]),
                           slice(pk[0], pk[0] + pk[1]))
                    out[key] = bk.setblock(M, idx, M[idx] + val*blk)
        return out

    def extend_right(self, j):
        """R[j-1] from R[j] and the right-orthonormal site j."""
        st = self.st
        layR = _right_layout(st.bonds[j], st.qs[j])
        RW = self._rw(j, layR)
        V = {Q: st.right_fused(j, Q, layR) for Q in st.bonds[j - 1]
             if Q in layR}
        self.R[j - 1] = self._project_right(RW, V, j - 1)

    def _project_right(self, RW, V, bond):
        qb_ch = self.H.charges[bond]
        out = {}
        for (b, Q), M in RW.items():
            Vk, Vb = V.get(Q), V.get(Q + int(qb_ch[b]))
            if Vk is None or Vb is None:
                continue
            out[(b, Q)] = Vb.conj() @ (M @ Vk.T)
        return out

    def _project_left(self, LW, U, bond):
        qb_ch = self.H.charges[bond]
        out = {}
        for (b, Q), M in LW.items():
            Uk, Ub = U.get(Q), U.get(Q + int(qb_ch[b]))
            if Uk is None or Ub is None:
                continue
            out[(b, Q)] = Ub.conj().T @ (M @ Uk)
        return out

    def local_solve(self, i, niter, noise, rng):
        """The lowest state of H_eff at the bond (i, i+1). Returns (energy,
        {Q: matrix}, layL, layR, LW, RW)."""
        xp = bk.xp()
        st = self.st
        layL = _left_layout(st.bonds[i - 1], st.qs[i])
        layR = _right_layout(st.bonds[i + 1], st.qs[i + 1])
        space = [(Q, layL[Q][1], layR[Q][1]) for Q in sorted(layL)
                 if Q in layR]
        LW = self._lw(i, layL)
        RW = self._rw(i + 1, layR)
        qb_ch = self.H.charges[i]
        offs, off = {}, 0
        for Q, r, c in space:
            offs[Q] = (off, r, c)
            off += r*c
        dim = off
        terms = []
        for (b, Q), lw in LW.items():
            rw = RW.get((b, Q))
            Qp = Q + int(qb_ch[b])
            if rw is None or Q not in offs or Qp not in offs:
                continue
            terms.append((Q, Qp, lw, rw.T))

        def unflatten(x):
            return {Q: x[o:o + r*c].reshape(r, c) for Q, (o, r, c) in offs.items()}

        def matvec(x):
            M = unflatten(x)
            out = {}
            for Q, Qp, lw, rwT in terms:
                y = lw @ (M[Q] @ rwT)
                prev = out.get(Qp)
                out[Qp] = y if prev is None else prev + y
            parts = []
            for Q, (o, r, c) in offs.items():
                y = out.get(Q)
                parts.append(y.reshape(-1) if y is not None
                             else xp.zeros(r*c, dtype=x.dtype))
            return xp.concatenate(parts)

        # the start: the two-site tensor of the state
        parts = []
        for Q, (o, r, c) in offs.items():
            if Q in st.bonds[i]:
                parts.append((st.left_fused(i, Q, layL)
                              @ st.right_fused(i + 1, Q, layR)).reshape(-1))
            else:
                parts.append(xp.zeros(r*c, dtype=st.dtype))
        x0 = xp.concatenate(parts)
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
        else:
            diag = xp.zeros(dim)
            for (b, Q), lw in LW.items():
                if int(qb_ch[b]) != 0 or Q not in offs:
                    continue
                rw = RW.get((b, Q))
                if rw is None:
                    continue
                o, r, c = offs[Q]
                d = xp.outer(xp.diagonal(lw).real, xp.diagonal(rw).real)
                diag = bk.setblock(diag, slice(o, o + r*c),
                                   diag[o:o + r*c] + d.reshape(-1))
            e, vec = _dmrg._davidson_ground_state(
                matvec, x0, diag, max(niter, _dmrg.DAVIDSON_NITER),
                _dmrg._DAVIDSON_RTOL, vtol=_dmrg._DAVIDSON_VTOL)
        return float(e), unflatten(vec), layL, layR, LW, RW

    def update(self, i, mats, layL, layR, LW, RW, cutoff, maxdim, direction):
        """Split the two-site tensor back into the sites i and i+1, move
        the centre in `direction` and extend the environment behind it.
        Returns the truncation error."""
        st = self.st
        U, S, Vh, keep, truncerr = _block_split(mats, cutoff, maxdim)
        st.bonds[i] = keep
        if direction == "right":
            st.set_left_fused(i, U, layL)
            st.set_right_fused(i + 1, {Q: S[Q][:, None]*Vh[Q] for Q in Vh},
                               layR)
            self.L[i] = self._project_left(LW, U, i)
        else:
            st.set_left_fused(i, {Q: U[Q]*S[Q][None, :] for Q in U}, layL)
            st.set_right_fused(i + 1, Vh, layR)
            self.R[i] = self._project_right(RW, Vh, i)
        return truncerr


# -- conversions ------------------------------------------------------------

def _decode(grading, key):
    """The label tuple of a charge key (grading._key inverted)."""
    nq = len(grading.names)
    if nq == 1:
        return (int(key),)
    base = int(grading._strides[1])
    h = base//2
    key = int(key)
    out = []
    for _ in range(nq):
        d = ((key + h) % base) - h
        out.append(d)
        key = (key - d)//base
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
                ib = groups[i].get(qa + q)
                if ib is None:
                    continue
                blk = arr[ia[:, None], s, ib[None, :]]
                blocks[(qa, s)] = xp.asarray(blk, dtype=dtype)
        A.append(blocks)
    return _BlockState(n, qs, bonds, A, dtype), phys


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
                ob, db = offR[Q + q]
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
        layR = _right_layout(st.bonds[j], st.qs[j])
        mats = {Q: st.right_fused(j, Q, layR) for Q in st.bonds[j - 1]
                if Q in layR}
        U, S, Vh, keep, _ = _block_split(mats, 0.0, None)
        st.set_right_fused(j, Vh, layR)
        US = {Q: U[Q]*S[Q][None, :] for Q in U}
        A = {}
        for (qa, s), blk in st.A[j - 1].items():
            X = US.get(qa + st.qs[j - 1][s])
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

def dmrg_blocks(st, H, sweeps, noisy_start=True, record=None):
    """Two-site ground-state DMRG on a _BlockState, in place (its centre
    ends at site 1). Returns the energy of the last local solve; record,
    when a list, gets one dmrg.sweep_entry per sweep."""
    _right_canonicalize(st)
    sw = _Sweeper(st, H)
    n = st.n
    for j in range(n, 1, -1):
        sw.extend_right(j)
    rng = np.random.default_rng(0) # the same solve twice, bit for bit
    energy = None
    for k in range(sweeps.nsweep):
        maxdim, cutoff, noise, niter = sweeps.at(k)
        noise = noise if noisy_start and k == 0 else 0.0
        bonds = []
        for i in range(1, n):
            energy, mats, layL, layR, LW, RW = sw.local_solve(i, niter,
                                                               noise, rng)
            terr = sw.update(i, mats, layL, layR, LW, RW, cutoff, maxdim,
                             "right")
            bonds.append((energy, terr))
        for i in range(n - 1, 0, -1):
            energy, mats, layL, layR, LW, RW = sw.local_solve(i, niter,
                                                               noise, rng)
            terr = sw.update(i, mats, layL, layR, LW, RW, cutoff, maxdim,
                             "left")
            bonds.append((energy, terr))
        if record is not None and bonds:
            record.append(_dmrg.sweep_entry(energy, bonds, maxdim))
    return energy


def _served(chain):
    """True when the block route serves this chain's ground state."""
    return (ENABLED and chain.sector and chain.dmrg_method == "TWO_SITE"
            and not bk.is_device() and bk.pad_bonds() is None
            and chain.sites.length() >= 2)


def block_operator(chain):
    """The BlockMPO of the Hamiltonian the chain holds, cached on the
    identity of chain.H (rebuilt whenever H or the sector changes)."""
    c = getattr(chain, "_block_mpo_cache", None)
    if c is not None and c[0] is chain.H:
        return c[1]
    try:
        bm = block_mpo(chain._ampo(chain._h_terms), chain._grading())
    except NotBlockable:
        bm = None
    chain._block_mpo_cache = (chain.H, bm)
    return bm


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
    or returns None, touching nothing, when the route does not serve the
    case (the dense route then runs).

    A real H from a real state runs in float64, as the dense route does
    outside a sector (chain.REAL_ARITHMETIC, which also turns it off here):
    the fresh start then has real coefficients (sector.sector_mps), and a
    warm start is taken real when its imaginary parts are exactly zero.
    The state handed back is complex128."""
    from . import chain as _chainmod
    from . import sector as _sectortk
    from .mpsalgebra import real_copy
    if not _served(chain):
        return None
    H = block_operator(chain)
    if H is None:
        return None
    g = chain._grading()
    real = bool(H.real and _chainmod.REAL_ARITHMETIC)
    if fresh:
        # Chain._default_mps, with the coefficients real for a real H
        chain._sector_draws += 1
        wf = _sectortk.sector_mps(chain.sites, chain.sector,
                                  max(1, int(sweeps.at(0)[0])),
                                  seed=chain._sector_draws, real=real)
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
        if not g.grade(wf):
            return None
        try:
            st, phys = from_dense(wf, g, complex)
        except NotBlockable:
            return None
        if real:
            st = _real_blocks(st) or st
        energy = dmrg_blocks(st, H, sweeps, noisy_start=fresh, record=record)
    chain.wf0 = to_dense(st, phys, g)
    return energy
