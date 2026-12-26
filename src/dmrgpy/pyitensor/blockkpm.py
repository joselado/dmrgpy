"""The Chebyshev recursion of KPM on charge blocks.

When H conserves a charge and the vectors B|GS> and A^dagger|GS> have one
value of it, so has every Chebyshev vector T_k(H)B|GS>. The recursion then
runs on the nonzero blocks of every tensor (blocks.py reads them off, no
conserved sector is needed), and in real arithmetic when H and the vectors
are real up to a phase. It is a route of Chain._kpm_moments, which falls
back to the dense recursion when moments() returns None.

One step, 2 H|a> - |b> at bond dimension at most maxdim, is the sketched sum
of sketch.py (C. Camano, E. N. Epperly and J. A. Tropp, arXiv:2504.06475),
with its three sweeps inside the blocks. A random product state has no
definite charge, but contracted with the sites on the left of a bond it
gives, on every right index, only its part in the charge of that index. So
the same product states sample every charge of the bond at once, and each
charge needs 1.5 times its own dimension instead of that of the bond.

The site tensors of the exact sum are formed as one small matrix per charge
and site state (_site), which both sweeps multiply by. Keeping H and |a>
apart takes fewer multiplications and ten times more calls.
"""

import functools

import numpy as np
from scipy.linalg import lapack as _lapack

from . import blocks as _blocks
from . import qndmrg as _qn
from .sketch import _qr, random_states, sketch_dim
from .svd import _truncate

# False takes the dense recursion, "always" skips the test of the size.
ENABLED = True
# The recursion stays dense when no bond of it can reach this dimension: the
# two routes take the same time at 40 to 60, and the blocks half of it at 100.
MIN_BOND = 48
# The same for the non-Hermitian recursion: the blocks took 1.5 times the dense
# time at 40, as much at 64 and between a half and a third of it at 110.
MIN_BOND_NH = 64
# The largest weight outside its charge that a vector may lose here.
LEAK_MAX = 1e-9
LEAK_CUTOFFS = 100
LEAK_ROUND = 1e-18
# The imaginary part of a vector read as rounding, relative to its norm.
REAL_TOL = 1e-14
# Room for a block that grows from one step to the next, before the sketch
# of a step is found too small and drawn again.
GROWTH = 1.2
GROWTH_MIN = 2


def _rows(hx, ix, H, j):
    """{Q: ({key: (offset, dim)}, total)}: the right indices of the exact sum
    on bond j, by the charge Q of the output. key is (p, q) for the channels
    p of H on the block q of |a>, and k for the k-th state of ix."""
    out = {}
    if hx:
        for p, nw in H.groups[j].items():
            for q, d in hx[1].bonds[j].items():
                pos, total = out.get(p + q, ({}, 0))
                pos[(p, q)] = (total, nw*d)
                out[p + q] = (pos, total + nw*d)
    for k, (_, x) in enumerate(ix):
        for q, d in x.bonds[j].items():
            pos, total = out.get(q, ({}, 0))
            pos[k] = (total, d)
            out[q] = (pos, total + d)
    return out


def _site(hx, ix, H, j, left, right, dtype):
    """The exact sum on site j, {(Q, t): matrix} from the left indices of
    charge Q to the right ones of charge Q + q_t."""
    out, qs = {}, H_qs(hx, ix, j)

    def block(Q, t):
        Z = out.get((Q, t))
        if Z is None:
            Z = out[(Q, t)] = np.zeros((left[Q][1], right[Q + qs[t]][1]),
                                       dtype=dtype)
        return Z
    if hx:
        A = hx[1].A[j]
        for (p, p2), (W, ts) in H.sites[j - 1].items():
            nw, nv = W.shape[:2]
            for t, s in ts:
                w = W[:, :, t, s][:, None, :, None]
                for q in hx[1].bonds[j - 1]:
                    B = A.get((q, s))
                    if B is None or p2 + q + qs[s] not in right:
                        continue
                    a, b = B.shape
                    r = left[p + q][0][(p, q)][0]
                    c = right[p2 + q + qs[s]][0][(p2, q + qs[s])][0]
                    block(p + q, t)[r:r + nw*a, c:c + nv*b] += (
                        w*B[None, :, None, :]).reshape(nw*a, nv*b)
    for k, (_, x) in enumerate(ix):
        for (q, s), B in x.A[j].items():
            if q + qs[s] not in right:
                continue
            r, c = left[q][0][k][0], right[q + qs[s]][0][k][0]
            block(q, s)[r:r + B.shape[0], c:c + B.shape[1]] += B
    return out


def H_qs(hx, ix, j):
    return (hx or ix[0])[1].qs[j]


def _eigh(g):
    """Eigenvalues, ascending, and eigenvectors of a Hermitian matrix. The
    blocks are small, and LAPACK called directly takes a fifth to a half of
    the time of scipy.linalg.eigh below 20 rows."""
    f = _lapack.zheevd if np.iscomplexobj(g) else _lapack.dsyevd
    v, u, info = f(g)
    return (v, u) if info == 0 else np.linalg.eigh(g)


class ZeroSum(Exception):
    """No block of a sum is left, since H is zero on the charges of the
    state: the dense route serves it."""


def combine(terms, H, maxdim, cutoff, rng, dtype, guess):
    """sum of c H|x> or c|x> over terms (c, True or False, x), at most one of
    them with H, as a _BlockState with its centre on site n and
    the other sites left-orthonormal. guess[j] is {Q: dim} expected on bond
    j."""
    n, qs = H.n, terms[0][2].qs
    hx = next(((c, x) for c, h, x in terms if h), None)
    ix = [(c, x) for c, h, x in terms if not h]
    while True:
        out, guess = _pass(hx, ix, H, n, qs, maxdim, cutoff, rng, dtype, guess)
        if out is not None:
            return out


def _pass(hx, ix, H, n, qs, maxdim, cutoff, rng, dtype, guess):
    size = [{Q: sketch_dim(int(np.ceil(GROWTH*d)) + GROWTH_MIN)
             for Q, d in g.items()} for g in guess]
    L = max([s for g in size[1:n] for s in g.values()] + [sketch_dim(1)])
    omegas = [random_states(rng, L, len(q)) for q in qs[1:n]]
    rows = [_rows(hx, ix, H, j) for j in range(n + 1)]
    # the coefficients of the terms go into the first site
    Z = [None] + [_site(hx, ix, H, j, rows[j - 1], rows[j], dtype)
                  for j in range(1, n + 1)]
    pos0 = rows[0][0][0]
    top = np.zeros((1, rows[0][0][1]), dtype=dtype)
    if hx:
        top[0, pos0[(0, 0)][0]] = hx[0]
    for k, (c, _) in enumerate(ix):
        top[0, pos0[k][0]] = c
    sk = [{0: np.repeat(top, L, axis=0)}]
    for j in range(1, n):
        new, om = {}, omegas[j - 1]
        for (Q, t), M in Z[j].items():
            S = sk[-1].get(Q)
            if S is not None:
                X = om[:, t, None]*(S @ M)
                key = Q + qs[j][t]
                new[key] = X if key not in new else new[key] + X
        total = sum(float(np.vdot(x, x).real) for x in new.values())
        if total > 0:
            f = 1.0/np.sqrt(total)
            for x in new.values():
                x *= f
        sk.append(new)
    # right to left: the range of the sum on every site and kept bond
    target = next(iter((hx or ix[0])[1].bonds[n]))
    kept, sites, number = [None]*(n + 1), [None]*(n + 1), [None]*(n + 1)
    kept[n] = {target: 1}
    carry = {target: np.ones((rows[n][target][1], 1), dtype=dtype)}
    for j in range(n, 0, -1):
        lay = _qn._right_layout(kept[j], qs[j])
        mats = {}
        for (Q, t), M in Z[j].items():
            P = carry.get(Q + qs[j][t])
            if P is None:
                continue
            full = mats.get(Q)
            if full is None:
                full = mats[Q] = np.zeros((M.shape[0], lay[Q][1]), dtype=dtype)
            o, d = lay[Q][0][(t, Q + qs[j][t])]
            full[:, o:o + d] = M @ P
        if not mats:
            raise ZeroSum
        if j == 1:
            sites[1], kept[0] = {0: top @ mats[0]}, {0: 1}
            break
        sites[j], kept[j - 1], number[j - 1], carry = {}, {}, {}, {}
        for Q in sorted(mats):
            M, S = mats[Q], sk[j - 1].get(Q)
            if S is None:
                continue
            rank = min(M.shape)
            k = min(size[j - 1].get(Q, sketch_dim(1)), L, rank)
            u = _qr((S[:k] @ M).T)
            sites[j][Q] = u.T
            carry[Q] = M @ u.conj()
            kept[j - 1][Q] = u.shape[1]
            number[j - 1][Q] = (k, rank)
    # left to right: the cut, on the Schmidt values
    st = _qn._BlockState(n, qs, [kept[0]] + [None]*(n - 1) + [kept[n]],
                         [None]*(n + 1), np.dtype(dtype))
    carry, short = {0: np.ones((1, 1), dtype=dtype)}, None
    for j in range(1, n + 1):
        lay = _qn._right_layout(kept[j], qs[j])
        moved = {q: c @ sites[j][q] for q, c in carry.items()}
        if j == n:
            st.set_right_fused(n, moved, lay)
            break
        rows, parts = {}, {}
        for q, M in moved.items():
            for (s, Q), (o, d) in lay[q][0].items():
                r = rows.get(Q, 0)
                parts.setdefault(Q, []).append(((q, s), r, M[:, o:o + d]))
                rows[Q] = r + M.shape[0]
        fac = []
        for Q in sorted(parts):
            m = np.concatenate([x for _, _, x in parts[Q]], axis=0)
            v, u = _eigh(m.conj().T @ m)
            fac.append((Q, m, np.sqrt(np.maximum(v[::-1], 0.0)), u[:, ::-1]))
        s = np.concatenate([f[2] for f in fac])
        owner = np.repeat(np.arange(len(fac)), [len(f[2]) for f in fac])
        order = np.argsort(-s, kind="stable")
        keep, _ = _truncate(s[order], cutoff, maxdim, 1)
        if s[order[0]] > 0: # a direction of rounding has no left vector
            floor = 1e-14*s[order[0]]
            keep = max(1, min(keep, int(np.count_nonzero(s > floor))))
        counts = np.bincount(owner[order[:keep]], minlength=len(fac)).tolist()
        carry, A = {}, {}
        for (Q, m, sv, u), c in zip(fac, counts):
            if not c:
                continue
            k, rank = number[j][Q]
            if k < rank and sketch_dim(c) > k:
                short = short or [dict(g) for g in guess]
                short[j][Q] = max(2*short[j].get(Q, 1), c)
            sc, uc = sv[:c], u[:, :c]
            left = m @ (uc/np.where(sc > 0, sc, 1.0))
            carry[Q] = sc[:, None]*uc.conj().T
            for key, r, x in parts[Q]:
                A[key] = left[r:r + x.shape[0]]
        st.A[j] = A
        st.bonds[j] = {Q: c.shape[0] for Q, c in carry.items()}
    return (None, short) if short else (st, guess)


def overlap(x, y, conj=True):
    """<x|y> of two states of one charge, or x^T y with conj=False."""
    E = {0: np.ones((1, 1))}
    for j in range(1, x.n + 1):
        out = {}
        for (q, s), B in y.A[j].items():
            if q in E and (q, s) in x.A[j]:
                A = x.A[j][(q, s)]
                X = (A.conj() if conj else A).T @ (E[q] @ B)
                key = q + y.qs[j][s]
                out[key] = X if key not in out else out[key] + X
        E = out
    return complex(sum(X[0, 0] for X in E.values()))


def _norm2(st):
    """<st|st> of a state with its centre on the last site."""
    return float(sum(np.vdot(B, B).real for B in st.A[st.n].values()))


def _phase(st):
    """st divided by the phase of its largest entry, and that phase, when
    this leaves it real; (st, None) otherwise."""
    big = max((B.ravel()[np.argmax(np.abs(B))] for D in st.A[1:2]
               for B in D.values()), key=abs)
    f = big/abs(big)
    A = [None] + [dict(D) for D in st.A[1:]]
    A[1] = {k: B/f for k, B in A[1].items()}
    for D in A[1:]:
        top = max(np.abs(B).max() for B in D.values() if B.size)
        if any(np.abs(B.imag).max() > REAL_TOL*top for B in D.values()
               if B.size):
            return st, None
    A = [None] + [{k: np.ascontiguousarray(B.real) for k, B in D.items()}
                  for D in A[1:]]
    return _qn._BlockState(st.n, st.qs, st.bonds, A, np.dtype(float)), f


def _guess(*states):
    n = states[0].n
    return [{Q: max(s.bonds[j].get(Q, 0) for s in states)
             for Q in set().union(*[s.bonds[j] for s in states])}
            for j in range(n + 1)]


def _prepare(m, vectors, tables, maxdim, cutoff):
    """(BlockMPO of m, block states, phases, dtype), or None."""
    from .tdvp import _gauge_center
    tol = max(LEAK_ROUND, min(LEAK_MAX, LEAK_CUTOFFS*float(cutoff)))
    gauged = []
    for v in vectors:
        v = v.copy()
        _gauge_center(v, 1)
        gauged.append(v)
    for keys, op in _blocks.operator_plans(m, tables, {}):
        made, op.keys = [], keys
        for v in gauged:
            got = _blocks.block_state(v, keys, tol, float(cutoff),
                                      dtype=complex)
            if got is None:
                break
            made.append(got[0])
        if len(made) < len(gauged):
            continue
        if len({next(iter(s.bonds[s.n])) for s in made}) > 1:
            return None # a pair in two sectors: the dense route says zero
        phases, dtype = [None]*len(made), complex
        if op.real:
            real = [_phase(s) for s in made]
            if all(f is not None for _, f in real):
                made, phases = [s for s, _ in real], [f for _, f in real]
                dtype = float
        return op, made, phases, dtype
    return None


def _small(m, maxdim, tables, least):
    """Whether no bond of the recursion can reach the dimension least"""
    dims = [len(q) for q in next(iter(tables.values()))]
    half = min(np.prod(dims[:len(dims)//2], dtype=float),
               np.prod(dims[len(dims)//2:], dtype=float))
    return min(half, maxdim) < least


def _or_dense(route):
    """None, for the dense route, when a vector of the recursion is zero"""
    @functools.wraps(route)
    def call(*args):
        try:
            return route(*args)
        except ZeroSum:
            return None
    return call


@_or_dense
def nh_moments(w, wd, a, b, n, maxdim, cutoff, tables, symmetric):
    """The moments of nhkpm.py on charge blocks, or None"""
    from . import nhkpm
    if not ENABLED or not tables or w.length() < 3 or (
            ENABLED != "always" and _small(w, maxdim, tables, MIN_BOND_NH)):
        return None
    got = _prepare(w, [a, b], tables, maxdim, cutoff)
    if got is None:
        return None
    op, (a, b), _, _ = got
    opd = _blocks.block_operator(wd, op.keys)
    if opd is None:
        return None
    rng = np.random.default_rng(0)

    def add(*terms):
        H = next((h for _, h, _ in terms if h is not None), op)
        return combine([(c, h is not None, x) for c, h, x in terms], H,
                       maxdim, cutoff, rng, complex,
                       _guess(*[x for _, _, x in terms]))
    if symmetric:
        return nhkpm.doubled(add, overlap, lambda x, y: overlap(x, y, False),
                             op, opd, a, b, n)
    return nhkpm.moments(add, overlap, op, opd, a, b, n)


@_or_dense
def moments(m, vi, vj, n, maxdim, cutoff, check, tables):
    """The moments of Chain._kpm_moments_accelerated (vj is None) or of
    Chain._kpm_moments_full on charge blocks, and the direct moments of the
    doubling check (a chain.PairGap for a pair); None when the dense route has to
    serve them. check(moment, bound) raises on a moment out of bounds."""
    if not ENABLED or not tables or m.length() < 3:
        return None
    if ENABLED != "always" and _small(m, maxdim, tables, MIN_BOND):
        return None
    got = _prepare(m, [vi] if vj is None else [vi, vj], tables, maxdim, cutoff)
    if got is None:
        return None
    op, states, phases, dtype = got
    rng = np.random.default_rng(0)
    vi, bra = states[0], states[-1]
    am = vi
    a = combine([(1.0, True, vi)], op, maxdim, cutoff, rng, dtype, _guess(vi))

    def step(a, am):
        return combine([(2.0, True, a), (-1.0, False, am)], op, maxdim,
                       cutoff, rng, dtype, _guess(a, am))
    if vj is not None:
        f = 1.0 if phases[0] is None else np.conj(phases[1])*phases[0]
        bound = np.sqrt(abs(overlap(vi, vi)*overlap(bra, bra)))
        out = [f*overlap(bra, vi), f*overlap(bra, a)]
        from .chain import PairGap
        pair = PairGap(overlap(vi, vi), n)
        pair.add(a, lambda x: overlap(vi, x), _norm2)
        for _ in range(n):
            ap = step(a, am)
            out.append(f*overlap(bra, ap))
            check(out[-1], bound)
            pair.add(ap, lambda x: overlap(vi, x), _norm2)
            a, am = ap, a
        return out, pair
    mu0, mu1 = overlap(vi, vi), overlap(vi, a)
    out, direct = [mu0, mu1], [mu0, mu1]
    for _ in range(n//2):
        ap = step(a, am)
        out.append(2.0*_norm2(a) - mu0)
        out.append(2.0*overlap(a, ap) - mu1)
        direct.append(overlap(vi, ap))
        check(out[-2], abs(mu0))
        check(out[-1], abs(mu0))
        a, am = ap, a
    return out, direct
