"""The block form of dense tensors whose Hamiltonian conserves a charge.

A dense MPO and a dense MPS carry no charge labels, but the charges can be
read off them. This module does it, for the block-sparse TDVP step
(qntdvp.py) and for the late sweeps of a plain ground state
(qndmrg.plain_sweeps), neither of which needs a conserved sector:

  * H. An MPO is an MPS whose site states are the pairs (out, in), with
    the charge q_out - q_in. A sweep that splits each site inside its
    charge blocks (grading.block_svd) gives channels of definite charge,
    and what is left on the last site outside the charge zero is the part
    of H that changes the charge. A charge is used only where that part is
    rounding (MPO_TOL).
  * The state. The same sweep, without a cut, gives the weight of the
    state in every total charge. The state is taken in the block form of
    the heaviest one only when the weight outside is below a tolerance of
    the caller. The small admixtures also open directions of their own on
    every bond, so the block form is cut by the truncation rule of a sweep.

The candidate charges are those of the site types (candidate_charges), and
on a chain of spinless fermion sites also the difference between even and
odd modes, which is the S^z of the interleaved spinful chain.
"""

import numpy as np

from . import qndmrg as _qn
from .grading import block_svd
from .index import Index
from .mpscontainer import _link_at
from .svd import _truncate, thin_svd
from .tensor import ITensor

# The part of H that changes a charge, relative to H in the Frobenius
# norm, below which H conserves it. The MPO of a conserving H has 1e-16.
MPO_TOL = 1e-13
# Zeros of an exact split, relative to the largest singular value.
_ZERO = 1e-15
# The share of the cutoff that the sweep reading the charges of a state may
# drop per bond.
FORWARD_CUT = 0.1
# The strength of a first-neighbor term, relative to a longer one that moves
# the same charge, from which the block sweeps rely on it (sweeps_open_charges).
# On chains of 20 and 30 sites the block sweeps ended up to 8e-5 above the
# dense ones at 1e-10 to 0.01, 2e-6 at 0.1 and 2e-8 at 0.2.
NEAR_SHARE = 0.3
# The cost of one term of the block matvec beyond its products, in complex
# multiplications (5 to 8 microseconds at 5e9 per second), and in real ones.
TERM_COST = 3.0e4
TERM_COST_REAL = 1.2e5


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


def packed(tables):
    """One integer key per site state for several charges: mixed radix,
    wide enough that sums over the chain stay distinct."""
    keys = [np.zeros_like(q) for q in tables[0]]
    stride = 1
    for t in tables:
        for k, q in zip(keys, t):
            k += stride*q
        stride *= 4*int(sum(np.max(np.abs(q)) for q in t)) + 3
    return keys


def sweeps_open_charges(sites, terms, keys, strict=False):
    """Whether two-site updates can open every charge that H needs on a
    bond. The block form holds on a bond only the charges its state has,
    and an update sees a term through its two sites. A term that moves
    charge between sites further apart (the hopping of one spin on a chain
    that stores up and down modes on alternate sites) opens nothing on the
    bonds it crosses, unless a first-neighbor term moves the same charge
    across each of them (J1-J2), with at least NEAR_SHARE of its strength.
    keys are the charges of the site states that H conserves. Read off the
    site operators, so a Jordan-Wigner string, which is diagonal, does not
    count. False when a term moves charge on more than two sites, and with
    strict=True also when one moves it further than to the next site."""
    seen = {}

    def moves(i, names): # the charges the product of the names moves
        if (i, names) not in seen:
            t = sites.site_type(i)
            m = np.eye(sites.dim(i))
            for name in names:
                m = np.asarray(t.matrix(name)) @ m # indexed [ket, bra]
            r, c = np.nonzero(np.abs(m) > 0)
            seen[(i, names)] = frozenset(
                abs(int(x)) for x in keys[i - 1][r] - keys[i - 1][c]) - {0}
        return seen[(i, names)]
    near, far = {}, {}
    for c, factors in terms:
        by_site = {}
        for name, i in factors:
            by_site.setdefault(int(i), []).append(name)
        found = [(i, m) for i, m in ((i, moves(i, tuple(v)))
                                     for i, v in sorted(by_site.items())) if m]
        if len(found) > 2:
            return False
        if len(found) == 2:
            (i, m), (j, _) = found
            if j == i + 1:
                to, bonds = near, (i,)
            else:
                to, bonds = far, range(i, j)
            for k in bonds:
                for x in m:
                    to[(k, x)] = max(to.get((k, x), 0.0), abs(c))
    if strict:
        return not far
    return all(near.get(k, 0.0) >= NEAR_SHARE*c for k, c in far.items())


def blind(keys, target, tol, cutoff, bras=None, observable=None):
    """Whether what is measured on a state cannot see, to first order, a
    part of it outside the charge target. The weight of that part, at most
    tol, is quadratic in its amplitude, but <psi|O|psi> with an O that
    changes the charge, or <bra|psi> with a bra of another charge, is
    linear in it: 100 percent off for a weak kick (1 - 2i eps S^x)|GS> with
    eps = 8e-6. bras are the MPS the state is overlapped with, each to have
    the same charge up to tol, and observable an MPO or a list of them, to
    conserve it. With neither the answer is no."""
    if bras is None and observable is None:
        return False
    if observable is not None:
        if not isinstance(observable, list): observable = [observable]
        if any(block_operator(x, keys) is None for x in observable):
            return False
    from .tdvp import _gauge_center
    for bra in bras or ():
        bra = bra.copy()
        _gauge_center(bra, 1)
        made = block_state(bra, keys, tol, cutoff)
        if made is None or target not in made[0].bonds[made[0].n]:
            return False
    return True


def charge_variance(psi, table):
    """The variance of the total charge of table in psi, an MPS with its
    centre on site 1. For an integer charge it bounds the weight outside
    the mean one, when that is an integer to rounding."""
    n = psi.length()
    one = q1 = q2 = None  # sum over the sites to the right of 1, Q, Q^2
    for i in range(n, 0, -1):
        A = site_array(psi, i, False)[0]
        a, d, b = A.shape
        q = table[i - 1].astype(float)[None, :, None]
        c = np.conj(A).reshape(a, d*b).T
        if one is None:
            q1 = q2 = np.zeros((b, b))
        # the sites to the right are right-orthonormal
        A1 = np.tensordot(A, q1, axes=(2, 0))
        A2 = np.tensordot(A, q2, axes=(2, 0))
        q2 = (A2 + 2*q*A1 + q*q*A).reshape(a, d*b) @ c
        q1 = (A1 + q*A).reshape(a, d*b) @ c
        one = A.reshape(a, d*b) @ c
    norm, m1, m2 = (float(np.real(np.trace(x))) for x in (one, q1, q2))
    return m2/norm - (m1/norm)**2


class PlainCharges:
    """The charges that a Hamiltonian given by its terms may conserve, for
    the late sweeps of a plain ground state (qndmrg.plain_sweeps). opened()
    is sweeps_open_charges for one choice of them: the block sweeps of an
    interleaved Hubbard chain ended 2e-5 above the dense ones."""

    def __init__(self, sites, terms, tables):
        self.costly = 0  # the bond dimension at which blocks did not pay
        self.sites, self.terms, self.tables = sites, terms, tables
        self._opened = {}

    def opened(self, keys, strict=False):
        name = (strict,) + tuple(np.asarray(k).tobytes() for k in keys)
        if name not in self._opened:
            self._opened[name] = sweeps_open_charges(self.sites, self.terms,
                                                     keys, strict)
        return self._opened[name]

    def skips(self):
        """Whether a term of H acts on sites that are not neighbors. The
        factors of a site whose product is a number do not count, such as
        the two Jordan-Wigner strings F_1 F_1 of a hopping between the
        spinful sites 2 and 3."""
        seen = {}

        def acts(i, names):
            t = self.sites.site_type(i)
            if (t, names) not in seen:
                m = np.eye(self.sites.dim(i))
                for name in names:
                    m = m @ np.asarray(t.matrix(name))
                seen[(t, names)] = bool(np.any(m != m[0, 0]*np.eye(len(m))))
            return seen[(t, names)]
        for _, factors in self.terms:
            by_site = {}
            for name, i in factors:
                by_site.setdefault(int(i), []).append(name)
            on = [i for i, v in by_site.items() if acts(i, tuple(v))]
            if on and max(on) - min(on) > 1:
                return True
        return False


# -- H ----------------------------------------------------------------------

def site_array(chain, i, mpo):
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


def _forward(X, rest, keys, cutoff=0.0, mod=0):
    """The left-to-right split of a chain with its centre on the first
    site: each centre tensor, its rows labelled by the charge of the block
    to their left, is split inside its charge blocks, with nothing cut
    beyond cutoff, the weight per bond relative to that of the chain.
    rest are the arrays of the other sites, keys the charges of the
    physical legs flattened, summed modulo mod when it is not 0. Returns (sites, labels, last tensor, labels
    of its rows and physical leg)."""
    ql = np.zeros(1, dtype=np.int64)
    sites, labels = [], [ql]

    def add(k):
        q = ql[:, None] + k[None, :]
        return q % mod if mod else q
    for k, B in enumerate(rest):
        a, r = X.shape[0], X.shape[-1]
        rq = add(keys[k]).reshape(-1)
        U, Vh, s, keep, _, rep = block_svd(X.reshape(-1, r), rq, None,
                                           cutoff=cutoff, floor=_ZERO)
        sites.append(U.reshape((a,) + X.shape[1:-1] + (keep,)))
        ql = rq[rep]
        labels.append(ql)
        X = np.tensordot(np.asarray(s[:keep])[:, None]*Vh, B, axes=(1, 0))
    return sites, labels, X, add(keys[-1])


def block_operator(H, keys):
    """The qndmrg.BlockMPO of a dense MPO H for the site charges keys, or
    None when H does not conserve them."""
    n = H.length()
    Ws = [site_array(H, i, True)[0] for i in range(1, n + 1)]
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
    return _qn.BlockMPO(groups, blocks, not any(
        np.iscomplexobj(w) for b in blocks for w, _ in b.values()))


# -- the state --------------------------------------------------------------

def block_state(psi, keys, tol, cutoff, dtype=None):
    """(the qndmrg._BlockState of psi, its site indices) with the centre
    on site 1, or None when more than tol of its weight lies outside its
    heaviest charge, or when the cut of the bonds drops more than that
    beyond the cutoff of each bond. psi has its centre on site 1. dtype is
    that of the blocks, by default the one of psi."""
    n = psi.length()
    arrs, phys = zip(*[site_array(psi, i, False) for i in range(1, n + 1)])
    dtype = np.dtype(dtype or np.result_type(*arrs))
    # small admixtures open directions in every charge, and with nothing cut
    # a bond of 100 grew to thousands in this sweep; the singular values are
    # Schmidt values here, so the rule of the step applies
    total = float(np.sum(np.abs(arrs[0])**2))
    sites, labels, X, q = _forward(arrs[0], arrs[1:], keys,
                                   FORWARD_CUT*cutoff)
    w = np.sum(np.abs(X)**2, axis=-1).reshape(-1)
    q = q.reshape(-1)
    if not total > 0:
        return None
    values = np.unique(q)
    weights = np.array([w[q == v].sum() for v in values])
    target = int(values[np.argmax(weights)])
    if (total - float(weights.max())
            > (tol + (n - 1)*FORWARD_CUT*cutoff)*total):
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
                        dtype=dtype)
        A.append(blocks)
    st = _qn._BlockState(n, qs, [{v: len(ix) for v, ix in g.items()}
                                 for g in where], A, dtype)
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
        parts, dropped = split({Q: st.right_fused(j, Q, layR)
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


def bond_order(bond):
    """[(Q, offset, dim)] of the dense form of a bond."""
    out, off = [], 0
    for Q in sorted(bond):
        out.append((Q, off, bond[Q]))
        off += bond[Q]
    return out


def write_dense(st, phys, psi):
    """Write st into the dense MPS psi, its centre on site 1."""
    n = st.n
    order = [bond_order(b) for b in st.bonds]
    links = [None] + [Index(sum(d for _, _, d in order[j]),
                            tags="Link,l={}".format(j))
                      for j in range(1, n)] + [None]
    for i in range(1, n + 1):
        right = {Q: (o, d) for Q, o, d in order[i]}
        arr = np.zeros((sum(d for _, _, d in order[i - 1]), phys[i - 1].dim,
                        sum(d for _, _, d in order[i])), dtype=st.dtype)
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


def read_site_one(st, psi):
    """Site 1 of st from the dense psi, whose other sites are those
    write_dense made: a caller rescales the state on site 1 only."""
    arr, _ = site_array(psi, 1, False)
    right = {Q: (o, d) for Q, o, d in bond_order(st.bonds[1])}
    for (Q, s) in list(st.A[1]):
        o, d = right[Q + st.qs[1][s]]
        st.A[1][(Q, s)] = arr[:, s, o:o + d]


# -- the cost ---------------------------------------------------------------

def matvec_costs(st, H, w):
    """(block, dense): multiplications of one two-site matvec at
    every bond, summed, with TERM_COST for each term of the block one. w
    are the bond dimensions of the dense MPO."""
    term = TERM_COST_REAL if st.dtype.kind == "f" else TERM_COST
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
                    block += term + nb*r[Q]*c[Q + qb]*(c[Q] + r[Q + qb])
        dd = len(st.qs[i])*len(st.qs[i + 1])
        l, m = dims[i - 1], dims[i + 1]
        dense += l*m*dd*(w[i - 1]*l + w[i + 1]*m)
        dense += l*m*dd*w[i]*(w[i - 1]*len(st.qs[i])
                              + w[i + 1]*len(st.qs[i + 1])) + 2*term
    return block, dense




def split(mats, cutoff, maxdim):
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


def operator_plans(H, tables, cache):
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
    plans = [(packed([t]), op) for t, op in kept] if len(kept) == 1 else []
    if len(kept) > 1:
        for ts in [[t for t, _ in kept]] + [[t] for t, _ in kept]:
            keys = packed(ts)
            op = block_operator(H, keys)
            if op is not None:
                plans.append((keys, op))
    cache["block_H"] = (tensors, plans)
    return plans
