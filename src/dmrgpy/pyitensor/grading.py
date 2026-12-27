"""Charge-graded bond bases for the states of a conserved sector.

sector.py holds a sector by dense storage and a charge penalty, which
keeps the STATE in its sector (<(Q-q)^2> of about 1e-11) but says nothing
about the BOND BASES of its MPS. They were not charge eigenstates, and
their span was not closed under the charges either. Measured on the head
of an NRG hand-over (one spin on 7 Wilson sites at Lambda = 4, Nf = 8,
Sz = 0, maxm 64, tests/test_sector_graded_bonds.py): the dense SVD of a
two-site tensor returns, for every group of equal singular values, an
arbitrary rotation of the group, and the Schmidt values of a state with a
symmetry come in multiplets that span several charge blocks (a spin
multiplet holds every S^z). The rotated vectors had a variance of 2S^z of
order one. That alone is a change of basis. The truncation makes it a
defect: maxm or the cutoff cuts through a group, a mixed vector is kept
and its partner is dropped, and the kept span is no longer closed under
the charge (a variance of 5.7e-2 across the cut for the last kept vector,
at a singular value of 7.8e-5). Singular values with no partner within
1e-3 had a variance below 1e-13, so the rounding of the SVD on its own is
not the cause.

The cure is the form a block-sparse library has by construction. The link
indices of a graded state carry a charge label per basis state (Index.qn,
as the site indices already do), the label being the charge of the block
LEFT of the bond, and every tensor is exactly zero outside its charge
blocks: with labels q_l on the left link, q_s on the site and q_r on the
right link, T[l, s, r] is nonzero only where q_l + q_s = q_r (q_r is the
target at the right end). Every bond basis is then made of charge
eigenstates, and the state is in its sector exactly.

Grading.grade brings a solved state to this form: one sweep that
diagonalizes the reduced density matrix of every left block inside its
charge blocks (block_svd: each block of equal label is factorized on its
own, the singular values of all blocks are merged, and every kept vector
lives in one block), the projection of the last tensor on the target
charge, and a block-wise sweep back to the orthogonality centre. For a
state in its sector this changes the gauge and removes the weight the
state had outside the sector, 1e-11 for a converged solve; it refuses
(returns False, the state untouched) above LOSS_TOL. Chain calls it at
the end of every variational solve of a sector (chain.py's _grade), so
the sweeps themselves are unchanged: they keep the dense split and the
penalty.

Grading.project is the same pass without the rescale of the norm and
without the refusal: the projector on the sector, for a vector that is
not a normalized state. The KPM recursion of a sector applies it to every
Chebyshev vector (chain.py's _kpm_project), and a Grading may be built
for any sector of the same quantities on the site set, not only for the
chain's own (a charged operator maps the ground state to sector q+dq).

The storage stays dense, so there is no speedup from the blocks here; the
block-sparse ground state of a sector is qndmrg.py.

Backends: the array namespace is backend.xp(), so the factorizations run
on the device. The labels, the grouping and the truncation rule are host
bookkeeping of O(chi d) integers, and the singular values of every block
come to the host (one synchronization per block, which a device pays
for).
"""

import numpy as np

from . import backend as bk
from .index import Index
from .mpscontainer import _link_at
from .svd import _truncate, thin_svd
from .tensor import ITensor

# Weight (relative to the norm) grade() may remove from a state: what a
# state has outside its sector. Chain._check_in_sector accepts a state
# below 1e-6 in <(Q-q)^2>, which bounds this weight; the end of a ground
# state solve (Chain._settle_in_sector) passes its own, larger tol.
LOSS_TOL = 1e-6
# A singular value below this, relative to the largest, is a zero of the
# factorization: grade() drops it instead of keeping its vector.
_ZERO = 4*np.finfo(float).eps


def block_svd(mat, rkey, ckey, cutoff=0.0, maxdim=None, mindim=1, floor=0.0):
    """Truncated SVD of the part of `mat` inside its charge blocks.

    rkey and ckey give one integer per row and per column, and the block
    of key k is the rows and columns with that key; every entry outside
    the blocks is ignored, as if it were zero. ckey=None means the columns
    carry no label: each group of rows is then factorized against all
    columns (grade()'s first sweep, where V is not an isometry over the
    groups together). Each block gets its own thin SVD, the singular
    values are merged in descending order (stable, so ties keep the block
    order) and cut by svd._truncate's Cutoff/MaxDim/mindim rule, then by
    floor (relative to the largest, never below one vector).

    Returns (U, Vh, s, keep, discarded, rep): U (rows x keep) and Vh
    (keep x columns) with every column of U and, with ckey, every row of
    Vh supported on one block; s all merged singular values on the host,
    descending; discarded the weight dropped, relative to the weight
    inside the blocks; rep, per kept vector, one row of its block, from
    which the caller reads the label."""
    xp = bk.xp()
    m, n = mat.shape
    rkey = np.asarray(rkey)
    blocks = []
    for key in np.unique(rkey):
        rows = np.nonzero(rkey == key)[0]
        if ckey is None:
            cols, sub = None, mat[rows, :]
        else:
            cols = np.nonzero(np.asarray(ckey) == key)[0]
            if len(cols) == 0:
                continue
            sub = mat[rows[:, None], cols[None, :]]
        U, S, Vh = thin_svd(sub)
        s_host = np.asarray(bk.to_host(S)).real.astype(float)
        if not np.isfinite(s_host).all():
            raise np.linalg.LinAlgError("SVD of a %dx%d block gave NaN or inf "
                                        "singular values" % tuple(sub.shape))
        blocks.append((rows, cols, U, Vh, s_host))
    if not blocks:
        # nothing inside the blocks: a zero state of bond dimension 1
        return (bk.zeros((m, 1)), bk.zeros((1, n)), np.zeros(1), 1, 0.0,
                np.zeros(1, dtype=int))
    svals = np.concatenate([b[4] for b in blocks])
    owner = np.concatenate([np.full(len(b[4]), k) for k, b in enumerate(blocks)])
    local = np.concatenate([np.arange(len(b[4])) for b in blocks])
    order = np.argsort(-svals, kind="stable")
    s = svals[order]
    keep, discarded = _truncate(s, cutoff, maxdim if maxdim else None,
                                max(1, mindim))
    keep = min(keep, len(s))
    if floor > 0.0:
        dropped = 0.0
        while keep > 1 and s[keep - 1] <= floor*s[0]:
            keep -= 1
            dropped += s[keep]**2
        total = float(np.sum(s**2))
        if total > 0.0:
            discarded += dropped/total
    owner, local = owner[order[:keep]], local[order[:keep]]
    U = bk.zeros_for((m, keep), [b[2] for b in blocks])
    Vh = bk.zeros_for((keep, n), [b[3] for b in blocks])
    rep = np.zeros(keep, dtype=int)
    for k, (rows, cols, Ub, Vhb, _) in enumerate(blocks):
        pos = np.nonzero(owner == k)[0]
        if len(pos) == 0:
            continue
        loc = local[pos]
        rep[pos] = rows[0]
        U = bk.setblock(U, (rows[:, None], pos[None, :]), Ub[:, loc])
        if cols is None:
            Vh = bk.setblock(Vh, (pos,), Vhb[loc, :])
        else:
            Vh = bk.setblock(Vh, (pos[:, None], cols[None, :]), Vhb[loc, :])
    return U, Vh, s, keep, discarded, rep


def _site_array(psi, i):
    """(array, left link, site index, right link) of the tensor of the
    1-based site i, the array in the order (left, site, right) with an
    axis of length 1 at an open end."""
    T = psi.A(i)
    n = psi.length()
    phys = next(ind for ind in T.inds if ind.hastags("Site"))
    left = _link_at(psi, i, i - 1)
    right = _link_at(psi, i, i + 1)
    arr = T.transpose_to([ind for ind in (left, phys, right)
                          if ind is not None])
    shape = ((1 if left is None else left.dim), phys.dim,
             (1 if right is None else right.dim))
    return arr.reshape(shape), left, phys, right


class Grading:
    """The charge labels of a conserved sector on one site set: what the
    grading of a state (grade, is_graded) needs. sector is the sorted list
    of (name, target) pairs of Chain.sector, sites the graded site set.

    A label is one integer per conserved quantity, the charge of the
    block left of a bond. Internally a label is one integer key (its
    quantities in mixed radix, wide enough that sums and differences of
    labels stay distinct), so that grouping is a comparison of
    integers. A quantity defined modulo n (the parity Pf) is reduced to
    0..n-1 in every label and key; it is the last digit of the key, so
    that keys add up modulo key_mod (qndmrg.py), 0 with no such
    quantity."""

    def __init__(self, sites, sector):
        self.names = tuple(k for k, _ in sector)
        nq = len(self.names)
        self.n = sites.length()
        self.moduli = sites.moduli(self.names)
        self.target = self.reduced(np.array(
            [v for _, v in sector], dtype=np.int64).reshape(1, nq))
        self.site_q = [np.array([sites.state_charge(i, st, self.names)
                                 for st in range(1, sites.dim(i) + 1)],
                                dtype=np.int64).reshape(sites.dim(i), nq)
                       for i in range(1, self.n + 1)]
        qmax = int(sum(np.max(np.abs(q), initial=0) for q in self.site_q)
                   + np.max(np.abs(self.target), initial=0))
        cyclic = [k for k in range(nq) if self.moduli[k]]
        if len(cyclic) > 1:
            raise NotImplementedError("a sector of two charges modulo n: %s"
                                      % ", ".join(self.names))
        order = [k for k in range(nq) if not self.moduli[k]] + cyclic
        self._strides = np.zeros(nq, dtype=np.int64)
        self._order, self._base = order, 4*qmax + 3
        self._strides[order] = self._base**np.arange(nq, dtype=np.int64)
        self.key_mod = (int(self._strides[cyclic[0]])*self.moduli[cyclic[0]]
                        if cyclic else 0)
        # the weight the last grade() removed, or would have (it refused)
        self.last_loss = 0.0

    def reduced(self, labels):
        """Labels with the charges modulo n in 0..n-1"""
        if not any(self.moduli):
            return labels
        labels = np.array(labels, dtype=np.int64)
        for k, m in enumerate(self.moduli):
            if m:
                labels[..., k] %= m
        return labels

    def _key(self, labels):
        return self.wrap_key(self.reduced(np.asarray(labels, dtype=np.int64))
                             @ self._strides)

    def wrap_key(self, key):
        """A sum of keys, or an array of them, as the key of the sum of the
        charges"""
        return key % self.key_mod if self.key_mod else key

    def _labels(self, link):
        """The labels of a link index as an integer array (dim, nq), or
        None when it carries none of this sector."""
        if not link.hasqns() or link.qnnames != self.names:
            return None
        return np.array(link.qn, dtype=np.int64).reshape(link.dim,
                                                         len(self.names))

    def _link(self, labels, tags):
        return Index(len(labels), tags=tags, qnnames=self.names,
                     qn=self.reduced(np.asarray(labels)).tolist())

    def _edges(self, left, right):
        """Labels of the left and right link of a block of sites; an open
        left end is the empty block (charge 0) and an open right end the
        whole chain (the target). None for a link without labels."""
        ql = np.zeros_like(self.target) if left is None else self._labels(left)
        qr = self.target if right is None else self._labels(right)
        return ql, qr

    def _allowed(self, ql, i, qr):
        """Boolean (a, d, b): the entries of the tensor of the 1-based
        site i that conserve the charge, q_l + q_s = q_r."""
        kls = self._key(ql[:, None, :] + self.site_q[i - 1][None, :, :])
        return kls[:, :, None] == self._key(qr)[None, None, :]

    def is_graded(self, psi):
        """True when every link of psi carries labels of this sector and
        every tensor is exactly zero outside its charge blocks, so that
        every bond basis is made of charge eigenstates and the state is
        in the sector exactly. Reads the data: labels left on a tensor
        that was changed afterwards do not pass."""
        if psi.length() != self.n:
            return False
        xp = bk.xp()
        for i in range(1, self.n + 1):
            arr, left, _, right = _site_array(psi, i)
            ql, qr = self._edges(left, right)
            if ql is None or qr is None:
                return False
            ok = xp.asarray(self._allowed(ql, i, qr))
            if bool(bk.to_host(xp.any(xp.where(ok, 0.0, arr) != 0))):
                return False
        return True

    def sector_of(self, psi):
        """The sector [(name, charge), ...] of a graded state, read off the
        labels of its last link and the nonzero entries of its last tensor;
        None for a state without labels, or with several charges there."""
        arr, left, _, _ = _site_array(psi, self.n)
        ql = np.zeros_like(self.target) if left is None else self._labels(left)
        if ql is None:
            return None
        a, s, _ = np.nonzero(bk.to_host(arr))
        q = np.unique(self.reduced(ql[a] + self.site_q[self.n - 1][s]),
                      axis=0)
        if len(q) != 1:
            return None
        return [(k, int(v)) for k, v in zip(self.names, q[0])]

    def grade(self, psi, tol=LOSS_TOL):
        """Bring psi, in place, to the graded form is_graded() tests,
        keeping its orthogonality centre, its norm and its bond dimensions
        (a bond shrinks only by directions of zero weight).

        Three steps. The state is brought to its site 1. A sweep to the
        right then splits each centre tensor by the charge of its rows
        (the left link, already labelled, and the site), which is the
        diagonalization of the reduced density matrix of the left block
        inside its charge blocks, and keeps the leading vectors up to the
        bond dimension the state had. On the last site the entries off
        the target charge are set to zero. A block-wise sweep back, both
        links labelled now, restores the orthogonality centre.

        For a state in its sector this changes the gauge and nothing
        else. The weight removed is what the state had outside the
        sector; above tol (relative to the norm) psi is left as it was
        and the result is False. Returns True once psi is graded,
        without touching a state that already is. last_loss keeps the
        weight removed, or the weight that made it refuse."""
        return self._reshape(psi, tol, renormalize=True)

    def project(self, psi):
        """Project psi, in place, on the sector, and bring it to the
        graded form of grade(): the same three steps, keeping the
        orthogonality centre and the bond dimensions, but the norm is the
        norm of the part of psi inside the sector (no rescale), and no
        weight is too large to remove. This is the projector P_q, for a
        vector that is not a normalized state: a Chebyshev vector of the
        KPM recursion, whose norm is a moment, or an operator applied to a
        state. A state with nothing in the sector comes back as a zero
        state; a zero state stays as it is. last_loss keeps the weight
        removed, relative to the norm of psi. Returns psi."""
        if not self._reshape(psi, np.inf, renormalize=False):
            self.last_loss = 0.0  # a zero state: nothing to remove
        return psi

    def cut(self, psi, maxdim, tol=LOSS_TOL):
        """Grade psi (grade(), refused above tol) and cut it, in place, to
        at most maxdim states per bond, keeping its norm and its
        orthogonality centre. The cut is the sweep of grade() with
        maxdim: from site 1, with the sites to the right
        right-orthonormal, every centre tensor is split by block_svd, so
        each bond keeps the largest maxdim of its Schmidt values, merged
        over the charge blocks, and every kept vector lies in one block.
        The state stays graded. Returns False, psi untouched, when the
        grading refuses; last_loss is then the weight outside the sector,
        and after a cut the weight the cut removed. The SVD truncation of
        the warm start of a half head (chain.py's rebase_sector_mps)."""
        if not self.grade(psi, tol=tol):
            return False
        return self._reshape(psi, np.inf, renormalize=True, maxdim=maxdim)

    def _reshape(self, psi, tol, renormalize, maxdim=None, uncapped=False,
                 cutoff=0.0):
        """grade() (renormalize=True) and project() (False), and with
        maxdim the cut of cut(): see there. uncapped=True keeps every
        nonzero Schmidt value of the right sweep instead of the bond
        dimension the state had: the right split of a state of mixed
        charge has up to (number of charges) times more vectors than its
        bonds, and the cap dropped weight inside the sector with them (a
        Heisenberg ground state plus Sx_0 of it lost 0.22 of its part in
        Sz=0 on 8 sites). The import of a state into a sector takes it
        (mpsinterop.py); for a state of definite charge it changes
        nothing, since its Schmidt vectors can be taken of definite
        charge. cutoff, the discarded weight per bond relative to the
        weight at that bond (svd._truncate), and maxdim go with uncapped: a
        state a little outside its sector has Schmidt vectors of the leak,
        weight of order the leak, on every charge of the bond, and keeping
        all of them took the bonds of a dense ground state of 100 sites at
        maxm 64 and a weight 2.7e-8 outside from 64 to 699 and 4 GB, and a
        40-site one at maxm 32 and cutoff 0 from 32 to 240 (mpsinterop.py
        passes the chain's cutoff, capped, and max(input bond, maxm)). The
        weight they drop in the forward sweep is added to last_outside."""
        if psi.length() != self.n:
            raise ValueError("grade: a state of %d sites on a sector of %d"
                             % (psi.length(), self.n))
        self.last_loss = 0.0
        self.last_outside = 0.0
        if maxdim is None and self.is_graded(psi):
            return True
        xp = bk.xp()
        n = self.n
        centre = psi.center if psi.center is not None else n
        work = psi.copy()
        if work.center is None:
            work.center = n # an unknown gauge: a full sweep orthogonalizes it
        work.position(1)
        Ms, phys = [], []
        for i in range(1, n + 1):
            arr, _, s, _ = _site_array(work, i)
            Ms.append(arr)
            phys.append(s)
        total = float(bk.to_host(xp.linalg.norm(Ms[0])))**2
        if not total > 0.0:
            self.last_loss = 1.0
            return False
        nq = len(self.names)
        tensors = [None]*n
        labels = [None]*(n - 1) # labels[j]: the bond right of the site j+1
        X, ql = Ms[0], np.zeros_like(self.target)
        dropped = 0.0
        for j in range(n - 1):
            a, d, r = X.shape
            rlab = self.reduced(ql[:, None, :] + self.site_q[j][None, :, :]
                                ).reshape(-1, nq)
            if uncapped:
                cap = None if maxdim is None else max(1, int(maxdim))
            else:
                cap = r if maxdim is None else max(1, min(r, int(maxdim)))
            U, Vh, s, keep, disc, rep = block_svd(
                X.reshape(a*d, r), self._key(rlab), None, cutoff=cutoff,
                maxdim=cap, floor=_ZERO)
            if uncapped: # the weight this bond dropped, of either charge
                dropped += float(disc)*float(np.sum(np.asarray(s)**2))
            tensors[j] = U.reshape(a, d, keep)
            ql = labels[j] = rlab[rep]
            G = xp.asarray(s[:keep])[:, None]*Vh
            X = xp.tensordot(G, Ms[j + 1], axes=(1, 0))
        ok = xp.asarray(self._allowed(ql, n, self.target))
        off = float(bk.to_host(xp.linalg.norm(xp.where(ok, 0.0, X))))**2
        X = xp.where(ok, X, 0.0)
        left = float(bk.to_host(xp.linalg.norm(X)))**2
        # the weight outside the sector read directly, the entries off the
        # charge blocks of the last tensor over all of it: 1 - left/total
        # is a difference of two norms, limited by their rounding and by
        # the gauge of the input (1e-11 where this is 1e-21 on a dense
        # ground state, mpsinterop.py)
        # with uncapped, the weight a cut or a cap of the forward sweep
        # dropped counts as outside: it may have been, and a leak cut away
        # there never reaches the last tensor (at cutoff=1e-2 a state with
        # 7.6e-5 outside read 4e-8), so the read is an upper bound
        off = off + dropped
        self.last_outside = off/(off + left) if off + left > 0.0 else 0.0
        self.last_loss = max(0.0, 1.0 - left/total)
        if not left >= (1.0 - tol)*total:
            return False
        if renormalize:
            X = X*np.sqrt(total/left)
        for j in range(n - 1, centre - 1, -1): # the centre from j+1 to j
            a, d, b = X.shape
            qr = labels[j] if j < n - 1 else self.target
            clab = (qr[None, :, :] - self.site_q[j][:, None, :]).reshape(-1, nq)
            U, Vh, s, keep, _, rep = block_svd(X.reshape(a, d*b),
                                               self._key(labels[j - 1]),
                                               self._key(clab), cutoff=cutoff,
                                               floor=_ZERO)
            tensors[j] = Vh.reshape(keep, d, b)
            US = U*xp.asarray(s[:keep])[None, :]
            X = xp.tensordot(tensors[j - 1], US, axes=(2, 0))
            labels[j - 1] = labels[j - 1][rep]
        tensors[centre - 1] = X
        links = [self._link(labels[j], "Link,l={}".format(j + 1))
                 for j in range(n - 1)]
        for j in range(n):
            inds = ([links[j - 1]] if j > 0 else []) + [phys[j]] \
                + ([links[j]] if j < n - 1 else [])
            psi.set_A(j + 1, ITensor(tuple(inds), tensors[j].reshape(
                tuple(ind.dim for ind in inds))))
        psi.center = centre
        return True
