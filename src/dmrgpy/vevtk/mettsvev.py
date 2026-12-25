"""METTS-based finite-temperature vev -- a Many_Body_Chain-facing wrapper
around Chain.metts_vev() (pyitensor.chain.Chain for itensor_version=
"python", mpscpp3's Chain::metts_vev in-process pybind11 method for
itensor_version=3, mpsjulialive.metts.metts_vev -> metts.jl's metts_vev
for itensor_version="julia_live"). See pyitensor/metts.py for the
algorithm itself (White & Stoudenmire, "Minimally entangled typical
thermal state algorithms", New J. Phys. 12, 055026 (2010),
arXiv:1002.1305) -- mpscpp3/chain_session.h's and mpsjulialive/metts.jl's
own metts_vev are each a direct port of that same algorithm (imaginary-
time TDVP + a sequential-sampling MPS collapse using per-site
eigendecomposition for the basis rotation), not independent
implementations.

Only itensor_version in ("python", 3, "julia_live") are wired up --
itensor_version=2 (mpscpp2, no TDVP module at all) doesn't have a route
to imaginary-time evolution, so isn't supported. This is a genuinely
different finite-temperature method from the two already in this
codebase: thermal.py's Thermal_Spin_Chain (ancilla purification +
imaginary-time annealing of a single, growing-entanglement wavefunction)
and vevtk/thermalvev.py's thermal_vev_ex (exact Boltzmann sum over ED
excited states) -- METTS instead samples many *unentangled* typical
states and averages, trading exactness for a bond dimension that stays
small even at low temperature (no ancilla doubling).
"""

import random

import numpy as np

from ..multioperatortk.staticoperator import symbolic


_MATRIX_TOL = 1e-12 # relative, for the one-site matrix tests of _check_basis

GSE_ORDER = 3 # Krylov order of the expansion of each METTS product state


def expansion_order(MB):
    """The Krylov order of the global subspace expansion each METTS sample
    takes before its imaginary-time evolution: GSE_ORDER when a term of H
    acts on sites further apart than two neighbours, 0 otherwise.

    The evolution starts from a product state, and its two-site update
    (TDVP, or the sweeps of the implicit route) sees a term only through
    the two sites it updates, so a term reaching further (S_0.S_2, the
    closing bond of a ring, Sx_0 Sx_1 Sx_2) acts on the product state as
    a mean field and never opens the bonds it crosses: 18.7% on a spin-1
    star, 1.4 to 2.2% on Heisenberg rings of 4 to 8 sites, before the
    expansion (2026-12-10 audit). A term on two neighbours, or on one
    site, is seen whole by the update of its bond, so a chain with only
    such terms needs no expansion, and its numbers are those of the
    plain evolution. Read off the supports of the terms, with the
    Jordan-Wigner strings in, so a string only makes the test stricter;
    an H with no terms to read takes the expansion."""
    h = symbolic(getattr(MB, "hamiltonian", None))
    try: terms = h.to_terms()
    except AttributeError: return GSE_ORDER
    for _, factors in terms:
        sites = [i for name, i in factors if name != "Id"]
        if sites and max(sites) - min(sites) > 1: return GSE_ORDER
    return 0


def _site_types(MB):
    """The pyitensor site type of every site of MB, from its site-type
    codes, or None when a code has no table there. _check_basis reads its
    one-site matrices from these tables on every backend: a name is the
    same operator on v3 and julia_live, and every test made on the
    matrices (Hermiticity, commutation, squares) is unchanged by a common
    change of basis and by a transpose."""
    from ..pyitensor.sites.siteset import _site_class
    try: return [_site_class(code) for code in MB.sites]
    except (ValueError, TypeError): return None


def _matrix(t, name):
    """The matrix of a one-site name on site type t, or None if t does
    not know the name."""
    try: return np.asarray(t.matrix(name), dtype=complex)
    except (ValueError, KeyError, TypeError): return None


def _commutes(A, B, sign=-1.):
    """A B + sign B A vanishes, relative to ||A|| ||B|| (sign=+1 tests
    anticommutation)"""
    return np.linalg.norm(A @ B + sign*(B @ A)) <= \
            _MATRIX_TOL*np.linalg.norm(A)*np.linalg.norm(B)


def _is_scalar(q):
    """True if every one-site matrix of q is a multiple of the identity,
    so that its sum labels no sector"""
    return all(np.linalg.norm(m - np.trace(m)/len(m)*np.eye(len(m)))
               <= _MATRIX_TOL*np.linalg.norm(m) for m in q)


def _one_site_parts(types, Q):
    """[q_k] with Q = sum_k q_k, read off the one-factor terms of Q, or
    None when a term acts on more than one site or names an operator the
    site tables do not know"""
    q = [np.zeros((t.dim, t.dim), dtype=complex) for t in types]
    for term in Q.op:
        factors = [f for f in term[1:] if f[0] != "Id"]
        if term[0] == 0 or not factors: continue # a constant
        if len(factors) != 1: return None
        name, k = factors[0]
        if not 0 <= k < len(types): return None
        m = _matrix(types[k], name)
        if m is None: return None
        q[k] = q[k] + term[0]*m
    return q


def _parity_conserved(H, types, p):
    """True if every term of H commutes with P = prod_k p_k, decided
    factor by factor: a factor that anticommutes with p_k on its own site
    flips the sign of its term under P, one that commutes keeps it. A term
    with an odd number of flips, or with a factor that does neither, and
    the parity is not proven conserved. For the fermion parity the names
    are the raw C, Cdag, ..., whose Jordan-Wigner strings commute with P,
    so the local matrix of each factor is all that matters."""
    for term in H.op:
        if term[0] == 0: continue
        flips = 0
        for (name, k) in term[1:]:
            if name == "Id": continue
            if not 0 <= k < len(types): return False
            m = _matrix(types[k], name)
            if m is None: return False
            if _commutes(m, p[k]): continue
            if not _commutes(m, p[k], sign=1.): return False
            flips += 1
        if flips % 2: return False
    return True


_DENSE_SUPPORT = 256 # largest support dimension a group is summed on


def _local_groups(H, types):
    """The terms of H by support: {sites: [(c, [A_k for k in sites])]},
    with the factors of a term on one site multiplied in the order of the
    term, as operators (the site tables store the transpose, see
    sites/base.py), and a factor that is a multiple of the identity folded
    into c. None when a factor names an operator the tables do not know.
    Factors on different sites commute, which holds on spin, boson and
    clock sites and not on fermion sites, so this is not called there."""
    cache = {}
    def op(t, name):
        if (t, name) not in cache:
            m = _matrix(t, name)
            cache[(t, name)] = None if m is None else m.T
        return cache[(t, name)]
    groups = {}
    for term in H.op:
        c = term[0]
        if c == 0: continue
        local = {}
        for (name, k) in term[1:]:
            if name == "Id": continue
            if not 0 <= k < len(types): return None
            m = op(types[k], name)
            if m is None: return None
            local[k] = m if k not in local else local[k] @ m
        sites, mats = [], []
        for k in sorted(local):
            A = local[k]
            s = np.trace(A)/len(A)
            if np.linalg.norm(A - s*np.eye(len(A))) <= \
                    _MATRIX_TOL*np.linalg.norm(A):
                c = c*s
                continue
            sites.append(k)
            mats.append(A)
        if not sites or c == 0: continue
        groups.setdefault(tuple(sites), []).append((c, mats))
    return groups


def _integer_labels(q):
    """[(V_k, n_k)]: the eigenbasis of each one-site part q_k of a charge
    (table convention, Hermitian) and integer labels n_k >= 0 of its
    eigenvalues, n = (lambda - lambda_min)/u with one step u for every
    site. None when the steps of the spectra have no common unit."""
    from fractions import Fraction
    from math import lcm
    eig = [np.linalg.eigh(qk.T) for qk in q]
    scale = max(np.abs(l).max() for l, V in eig)
    steps = [d for l, V in eig for d in l - l[0]
             if d > 1e-9*max(scale, 1e-300)]
    if not steps: return None
    u0 = min(steps)
    den = 1
    for d in steps:
        f = Fraction(d/u0).limit_denominator(12)
        if abs(d/u0 - float(f)) > 1e-8*(d/u0): return None
        den = lcm(den, f.denominator)
    u = u0/den
    return [(V, np.rint((l - l[0])/u).astype(int)) for l, V in eig]


def _traceless_pieces(G, dims):
    """{T: G_T}: the unique split G = sum_T G_T (x) Id on the rest of the
    support, with G_T on the positions T and traceless on each of them.
    A piece that is the identity on a site of a term's support belongs to
    the smaller support, where it can cancel against other terms."""
    from itertools import product
    k = len(dims)
    G = G.reshape(dims + dims)
    out = {}
    for keep in product((True, False), repeat=k):
        X, d_now = G, list(dims)
        for j in reversed(range(k)): # trace out the dropped positions
            if keep[j]: continue
            X = np.trace(X, axis1=j, axis2=j+len(d_now))/d_now[j]
            del d_now[j]
        kk = len(d_now)
        for a in range(kk): # make the kept positions traceless
            tr = np.trace(X, axis1=a, axis2=a+kk)/d_now[a]
            X = X - np.expand_dims(np.expand_dims(tr, a), a+kk) * \
                np.eye(d_now[a]).reshape([d_now[a] if i in (a, a+kk) else 1
                                          for i in range(2*kk)])
        T = tuple(j for j in range(k) if keep[j])
        if T: out[T] = X.reshape(int(np.prod(d_now)), int(np.prod(d_now)))
    return out


_MAX_MIXED = 12 # largest number of factors with a trace and a traceless part
_SPARSE_NNZ = 1 << 23 # largest number of entries a sparse piece may reach


class _SparsePiece:
    """A traceless piece of H on a support above _DENSE_SUPPORT, kept as
    the products sum_j c_j (x)_k B_jk it is the sum of and summed only
    sparsely, so that the guard reads it exactly where a dense sum would
    not fit: the hopping of bosons with 17 states per site is two
    products on 289 states. Its entries in a rotated basis come from the
    rotated factors, sum_j c_j (x)_k V_k^dag B_jk V_k, which is again a
    sparse Kronecker sum. Built only when that sum has at most
    _SPARSE_NNZ entries in any basis (prod_k d_k^2 per product)."""
    def __init__(self, prods):
        self.prods = list(prods)
    def rotated(self, Vs):
        from scipy import sparse
        out = None
        for c, Bs in self.prods:
            X = sparse.csr_matrix(np.ones((1, 1), dtype=complex))
            for V, B in zip(Vs, Bs):
                R = V.conj().T @ B @ V
                R[np.abs(R) <= 1e-14*np.linalg.norm(B)] = 0.
                X = sparse.kron(X, sparse.csr_matrix(R), format="csr")
            out = c*X if out is None else out + c*X
        return out.tocsr()
    def norm(self):
        if not hasattr(self, "_norm"):
            X = self.rotated([np.eye(len(B)) for B in self.prods[0][1]])
            self._norm = float(np.sqrt(np.sum(np.abs(X.data)**2)))
        return self._norm
    def dense(self):
        return self.rotated([np.eye(len(B))
                             for B in self.prods[0][1]]).toarray()


def _norm(X):
    return X.norm() if isinstance(X, _SparsePiece) else np.linalg.norm(X)


def _entries(X, Vs, tol):
    """(a, b): the flat indices of the entries of V^dag X V above tol, V
    the Kronecker product of the one-site rotations Vs, for a dense piece
    or a _SparsePiece."""
    if isinstance(X, _SparsePiece):
        Y = X.rotated(Vs).tocoo()
        keep = np.abs(Y.data) > tol
        return Y.row[keep], Y.col[keep]
    V = np.ones((1, 1))
    for W in Vs: V = np.kron(V, W)
    return np.nonzero(np.abs(V.conj().T @ X @ V) > tol)


def _product_pieces(c, mats):
    """[(T, c_T, [B_k])]: the traceless split of one product term c prod_k
    A_k, with A_k = a_k Id + B_k and B_k traceless, so the piece on the
    positions T is c prod_{k not in T} a_k prod_{k in T} B_k. Sparse: a
    factor that is traceless or a multiple of Id gives one choice, so
    only the factors with both parts branch. None above _MAX_MIXED such
    factors."""
    from itertools import product
    opts = []
    for A in mats:
        a = np.trace(A)/len(A)
        B = A - a*np.eye(len(A))
        o = []
        if abs(a) > _MATRIX_TOL*np.linalg.norm(A): o.append((False, a))
        if np.linalg.norm(B) > _MATRIX_TOL*np.linalg.norm(A):
            o.append((True, B))
        opts.append(o)
    if sum(len(o) == 2 for o in opts) > _MAX_MIXED: return None
    out = []
    for choice in product(*opts):
        T = tuple(j for j, (keep, x) in enumerate(choice) if keep)
        if not T: continue # a constant
        cT = c
        for keep, x in choice:
            if not keep: cT = cT*x
        out.append((T, cT, [x for keep, x in choice if keep]))
    return out


def _split_by_support(groups):
    """(pieces, large, exact): H as {sites: X}, its pieces traceless on
    each site of their support summed over every term (_traceless_pieces),
    and the pieces on a support larger than _DENSE_SUPPORT that are too
    dense to read, kept as products {sites: [(c, [B_k])]}. A group on a
    large support is split term by term (_product_pieces), which needs no
    dense support: its pieces on a small support are summed with the
    others, and those on a large support are summed sparsely
    (_SparsePiece), which is exact, so the moves of a boson hopping with
    17 states per site are read like any other. Only the products whose
    sparse sum could pass _SPARSE_NNZ entries stay in `large`, and a
    large support that gets one product only is still exact, since the
    elements of a product are the products of the elements of its
    factors and pieces on different supports are independent. exact is
    False when a large support of `large` gets two products or more,
    which can cancel, or a term has too many factors with both parts
    (then it is kept whole)."""
    pieces, large, exact = {}, {}, True
    raw = {} # traceless products on a large support, summed at the end
    def add(key, X):
        pieces[key] = pieces[key] + X if key in pieces else X
    for sites, terms in groups.items():
        dims = [len(A) for A in terms[0][1]]
        if np.prod(dims) > _DENSE_SUPPORT:
            for c, mats in terms:
                split = _product_pieces(c, mats)
                if split is None:
                    large.setdefault(sites, []).append((c, mats))
                    exact = False
                    continue
                for T, cT, Bs in split:
                    key = tuple(sites[j] for j in T)
                    if np.prod([len(B) for B in Bs]) > _DENSE_SUPPORT:
                        raw.setdefault(key, []).append((cT, Bs))
                        continue
                    X = np.ones((1, 1), dtype=complex)
                    for B in Bs: X = np.kron(X, B)
                    add(key, cT*X)
            continue
        G = 0.
        for c, mats in terms:
            T = np.ones((1, 1), dtype=complex)
            for A in mats: T = np.kron(T, A)
            G = G + c*T
        for T, X in _traceless_pieces(G, dims).items():
            add(tuple(sites[j] for j in T), X)
    for key, prods in raw.items():
        if sum(np.prod([len(B)**2 for B in Bs]) for c, Bs in prods) \
                <= _SPARSE_NNZ:
            pieces[key] = _SparsePiece(prods)
        else:
            large.setdefault(key, []).extend(prods)
    if any(len(t) > 1 for t in large.values()): exact = False
    return pieces, large, exact


def _shift_gcd(pieces, large, exact, labels):
    """(m, exact): m is the gcd of every change of the label sum
    sum_k n_k that H makes. m = 0 means H conserves the label sum, m >= 2
    that it conserves exp(2 pi i sum_k n_k/m), and m = 1 that it
    conserves no such symmetry. The changes are read on the pieces of
    _split_by_support, summed over every term, so that changes which
    cancel between terms (S+^3 written with Sx and Sy, or a term that is
    the identity on one of its sites) are not counted; that split is
    unique, so the answer is exact. A piece on a support larger than
    _DENSE_SUPPORT is read as its products, one by one: exactly when the
    support has one product (exact from _split_by_support), and else
    adding changes only, so m may then come out a divisor of the true
    one, never a wrong multiple, and exact is False. Either way a Z_m
    refusal is backed by a symmetry H has."""
    from math import gcd
    m = 0
    for sites, terms in large.items():
        rot = [labels[k][0] for k in sites]
        lab = [labels[k][1] for k in sites]
        for c, mats in terms:
            shifts = []
            for V, n, A in zip(rot, lab, mats):
                a, b = np.nonzero(np.abs(V.conj().T @ A @ V)
                                  > 1e-10*np.linalg.norm(A))
                shifts.append(np.unique(n[a] - n[b]))
            if any(len(s) == 0 for s in shifts): continue
            m = gcd(m, abs(int(sum(s[0] for s in shifts))))
            for s in shifts:
                for d in s: m = gcd(m, abs(int(d - s[0])))
    # at least 1, the largest coefficient of H, so that pieces that cancel
    # to rounding are not read as moves
    scale = max([_norm(X) for X in pieces.values()] + [1.])
    for sites, X in pieces.items():
        if m == 1: break
        L = np.zeros(1, dtype=int)
        for k in sites: L = np.add.outer(L, labels[k][1]).ravel()
        a, b = _entries(X, [labels[k][0] for k in sites], 1e-10*scale)
        for d in np.unique(np.abs(L[a] - L[b])): m = gcd(m, int(d))
    return m, exact


def _primes_up_to(n):
    return [p for p in range(2, n+1) if all(p % d for d in range(2, p))]


def _prime_factors(m):
    return [p for p in _primes_up_to(m) if m % p == 0]


def _egcd(a, b):
    """(g, x, y) with x a + y b = g = gcd(a, b) > 0, for a > 0"""
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        q, a, b = a//b, b, a % b
        x0, x1 = x1, x0 - q*x1
        y0, y1 = y1, y0 - q*y1
    if a < 0: a, x0, y0 = -a, -x0, -y0
    return a, x0, y0


def _comb(x, u, y, v):
    """the sparse integer vector x u + y v"""
    out = {i: x*c for i, c in u.items()}
    for i, c in v.items(): out[i] = out.get(i, 0) + y*c
    return {i: c for i, c in out.items() if c}


class _Lattice:
    """The subgroup of Z^dim generated by the vectors added, kept as rows
    in Hermite echelon form (one row per pivot, the pivot positive and
    the row zero below it). The quotient Z^dim/L is trivial exactly when
    every position is a pivot equal to 1."""
    def __init__(self, dim):
        self.dim, self.rows, self.units = dim, {}, 0

    def full(self):
        return self.units == self.dim

    def add(self, v):
        v = {i: int(c) for i, c in v.items() if c}
        while v and not self.full():
            p = min(v)
            r = self.rows.get(p)
            if r is None:
                if v[p] < 0: v = {i: -c for i, c in v.items()}
                self.rows[p] = v
                self.units += v[p] == 1
                return
            a, b = r[p], v[p]
            if b % a == 0:
                v = _comb(1, v, -(b//a), r)
                continue
            g, x, y = _egcd(a, b) # a > 1 here, since b % a != 0
            self.rows[p] = _comb(x, r, y, v)
            self.units += g == 1
            v = _comb(b//g, r, -(a//g), v) # zero at p

    def character(self):
        """None if Z^dim/L is trivial. Otherwise (m, a): an integer
        vector a (a dict) with a.l = 0 mod m for every l in L, and a not
        zero mod m. m = 0 means a.l = 0 (a U(1) charge), m a prime a Z_m
        symmetry exp(2 pi i a.n/m)."""
        from fractions import Fraction
        from math import gcd, lcm
        if self.full(): return None
        free = [i for i in range(self.dim) if i not in self.rows]
        if free: # a direction L does not reach: solve w.r = 0
            w, target, m = {free[0]: Fraction(1)}, None, 0
        else: # full rank, a pivot above 1: solve r_q.w = delta_qp
            target = min(p for p, r in self.rows.items() if r[p] != 1)
            w, m = {}, None
        for q in sorted(self.rows, reverse=True):
            r = self.rows[q]
            s = sum(c*w.get(j, 0) for j, c in r.items() if j != q)
            w[q] = (Fraction(int(q == target)) - s)/r[q]
        den = 1
        for c in w.values(): den = lcm(den, c.denominator)
        a = {i: int(c*den) for i, c in w.items() if c}
        if m == 0: # a primitive integer charge
            g = 0
            for c in a.values(): g = gcd(g, abs(c))
            return 0, {i: c//g for i, c in a.items()}
        p = _prime_factors(den)[0] # exp(2 pi i (den/p) a.n/den) has order p
        return p, {i: c % p for i, c in a.items() if c % p}


def _classes(q):
    """[(V_k, c_k)]: the eigenbasis of each one-site operator q_k (table
    convention, Hermitian) and the class of each eigenvector, the index
    of its distinct eigenvalue counted from the lowest"""
    eig = [np.linalg.eigh(qk.T) for qk in q]
    scale = max([np.abs(l).max() for l, V in eig] + [1e-300])
    out = []
    for l, V in eig:
        c = np.concatenate([[0], np.cumsum(np.diff(l) > 1e-9*scale)])
        out.append((V, c.astype(int)))
    return out


def _mixing_hint(boson, what):
    """The advice of a refusal: a basis operator that mixes the states
    the collapse keeps apart, the boson quadrature X when every site
    concerned is a boson site, or mode="ED". what names the symmetry or
    the basis that the operator must not commute with."""
    if boson:
        return ("Add the boson quadrature X = A + Adag, which changes the "
                "boson number, as basis_ops=(\"N\",\"X\"), or use "
                "mode=\"ED\".")
    return ("Add a basis operator that does not commute with %s (e.g. "
            "basis_ops=(\"Sz\",\"Sx\") on spins), or use mode=\"ED\"."
            % what)


def _check_weighted(caller, label, mats, classes, split, bosons,
                    states=False):
    """Refuse a collapse frozen in a symmetry prod_k u_k with u_k a
    function of the class of q_k on site k, with a weight of its own on
    each site. Such a U is a character of the label lattice: with one
    integer coordinate per site and class (class 0 dropped, as a phase
    per site does not count), every move of the sampling changes the
    labels by an integer vector, and U is kept by every move exactly when
    its phases vanish on the lattice L the moves generate. The moves are
    the nonzero blocks of the pieces of H between classes, and the blocks
    of every basis name between two classes of one site, which the
    collapse can mix. So a symmetry of this form freezes the sampling
    exactly when Z^dim/L is not trivial, which _Lattice decides; a
    fragmentation with no such symmetry is _check_connected's. label
    names q in
    the message, classes = _classes(q) or _collapse_classes (then states
    is True, for the message), split is a callable that gives
    _split_by_support of H (or None), and bosons says per site whether
    it is a boson site, for the hint."""
    index, dim = [], 0
    for V, c in classes:
        index.append([None] + list(range(dim, dim + int(c.max()))))
        dim += int(c.max())
    if dim == 0: return
    L = _Lattice(dim)

    def move(k, s, t): # the class of site k goes from t to s
        v = {}
        if s: v[index[k][s]] = 1
        if t: v[index[k][t]] = v.get(index[k][t], 0) - 1
        return v

    def block_pairs(k, A, tol): # class pairs (s, t) with P_s A P_t != 0
        V, c = classes[k]
        a, b = np.nonzero(np.abs(V.conj().T @ A @ V) > tol)
        return sorted(set(zip(c[a].tolist(), c[b].tolist())))

    for m in mats.values(): # the collapse in each basis name
        for k, M in enumerate(m):
            for s, t in block_pairs(k, M.T, 1e-10*np.linalg.norm(M)):
                if s != t: L.add(move(k, s, t))
    if L.full(): return # the default basis stops here, H is not read
    if split() is None: return # a name the tables do not know
    pieces, large = split()[:2]
    for sites, terms in large.items(): # term by term: adds moves only
        for c0, mats_t in terms:
            pairs = [block_pairs(k, A, 1e-10*np.linalg.norm(A))
                     for k, A in zip(sites, mats_t)]
            if any(len(p) == 0 for p in pairs): continue
            base = {}
            for k, p in zip(sites, pairs):
                base = _comb(1, base, 1, move(k, *p[0]))
            L.add(base)
            for k, p in zip(sites, pairs):
                for st in p[1:]:
                    L.add(_comb(1, move(k, *st), -1, move(k, *p[0])))
    # at least 1, the largest coefficient of H, so that pieces that cancel
    # to rounding are not read as moves
    scale = max([_norm(X) for X in pieces.values()] + [1.])
    for sites, X in pieces.items():
        if L.full(): return
        a, b = _entries(X, [classes[k][0] for k in sites], 1e-10*scale)
        if len(a) == 0: continue
        dims = [len(classes[k][1]) for k in sites]
        ca, cb = np.unravel_index(a, dims), np.unravel_index(b, dims)
        cols = []
        for j, k in enumerate(sites):
            ck = classes[k][1]
            cols += [ck[ca[j]], ck[cb[j]]]
        for row in np.unique(np.stack(cols, axis=1), axis=0):
            v = {}
            for j, k in enumerate(sites):
                v = _comb(1, v, 1, move(k, int(row[2*j]), int(row[2*j+1])))
            if v: L.add(v)
    found = L.character()
    if found is None: return
    m, a = found
    where = {} # site -> weight of each class, class 0 at 0
    for k, idx in enumerate(index):
        w = [a.get(i, 0) if i is not None else 0 for i in idx]
        if any(w): where[k] = w
    two = all(len(w) == 2 for w in where.values())
    if two:
        a2 = {k: w[1] for k, w in where.items()}
        n = ("n_k = 0, 1 the collapse state of site k, the eigenvectors "
             "of %s in order of eigenvalue" if states else
             "n_k = 0, 1 the lower and upper eigenvalue of %s on site k") % \
            label
        if m == 0:
            sym = "the charge sum_k a_k n_k with %s and a = %s" % (n, a2)
        elif m == 2:
            sym = "the parity prod_k exp(i pi n_k) on the sites %s, with " \
                  "%s," % (sorted(a2), n)
        else:
            sym = "the Z%d symmetry exp(2 pi i sum_k a_k n_k/%d) with %s " \
                  "and a = %s," % (m, m, n, a2)
    else:
        n = ("n_k = 0, 1, ... the collapse state of site k, the "
             "eigenvectors of %s in order of eigenvalue" if states else
             "n_k = 0, 1, ... the distinct eigenvalues of %s on site k "
             "from the lowest") % label
        if m == 0:
            sym = "the charge sum_k a_k(n_k) with %s and a = %s" % (n, where)
        else:
            sym = "the Z%d symmetry prod_k exp(2 pi i a_k(n_k)/%d) with %s " \
                  "and a = %s," % (m, m, n, where)
    hint = _mixing_hint(all(bosons[k] for k in where), "it")
    raise ValueError("%s: H conserves %s and every basis operator commutes "
            "with it on each site, so the samples never leave the sector of "
            "the first one and the average is not thermal. %s"
            % (caller, sym, hint))


def _collapse_classes(mats):
    """[(V_k, c_k)]: the states the collapse samples on each site and
    their class. The collapse in a name projects onto the eigenvectors
    np.linalg.eigh gives for it, one by one also inside a degenerate
    eigenvalue, as the "python" sampler does. Two such vectors of
    different names with a nonzero overlap can follow each other, so the
    classes are the connected sets of the overlap graph of all names,
    which span orthogonal subspaces that every name keeps. V_k are the
    vectors of the first name, which span every class. The default basis
    has one class per site; a single name or names that commute on a site
    have one class per vector there."""
    names = list(mats)
    out = []
    for k in range(len(mats[names[0]])):
        Vs = [np.linalg.eigh(mats[nm][k].T)[1] for nm in names]
        d = len(Vs[0])
        parent = list(range(d*len(Vs)))
        def find(x):
            while parent[x] != x: x = parent[x]
            return x
        for i in range(len(Vs)):
            for j in range(i+1, len(Vs)):
                a, b = np.nonzero(np.abs(Vs[i].conj().T @ Vs[j]) > 1e-8)
                for x, y in zip(a, b): parent[find(i*d + x)] = find(j*d + y)
        roots, c = {}, []
        for x in range(d): c.append(roots.setdefault(find(x), len(roots)))
        out.append((Vs[0], np.array(c, dtype=int)))
    return out


_MAX_CONTEXT = 1024 # largest support and number of neighbour states read


def _embed(X, U, Ubar, dims):
    """X on the sites U as an operator on the sites Ubar (both sorted)"""
    rest = [k for k in Ubar if k not in U]
    order = list(U) + rest
    Y = np.kron(X, np.eye(int(np.prod([dims[k] for k in rest]))))
    d = [dims[k] for k in order]
    perm = [order.index(k) for k in Ubar]
    Y = Y.reshape(d + d).transpose(perm + [len(d) + p for p in perm])
    n = int(np.prod(d))
    return Y.reshape(n, n)


def _check_connected(caller, label, classes, split, bosons):
    """Refuse a collapse basis whose classes (_collapse_classes) H moves
    only under a condition the guard cannot lift. With more than one
    class on a site, only H moves the samples between classes, and a
    kinetic constraint (P_dn Sx P_dn of the PXP chain) splits the product
    states into fragments that the Markov chain never leaves, with no
    symmetry of the form prod_k u_k for _check_weighted to find: on 6
    spins ("Sz",) gave <H> = -0.305, -1.956, -1.903 by seed for an exact
    -1.6748 (2026-12-06, third hunt). The test is a sufficient condition
    for connected product states, by a closure over free sites: a site is
    free when, for every class of its neighbours that are not free, the
    moves of H that change it, together with free sites only, connect all
    its classes; when no single site can be freed, two sites that one
    move changes are tried together, as one site with the pairs of
    classes. A move with the changed sites D is the sum of every piece
    of H that changes exactly D, read on the union of their supports, so a
    cancellation between pieces (P_dn Sx P_dn = Sx/4 - ...) is seen. A
    site with one class is free, a free site can be set to any class with
    the rest kept, and when every site is free every product state reaches
    every other one. A move that a product too dense to sum (the `large`
    of _split_by_support) also makes, or that needs more than
    _MAX_CONTEXT states, is not used, and a refusal after such a move
    says that the guard cannot show the basis connected, naming the cap,
    rather than a kinetic constraint: with the hopping of bosons with 17
    states per site read product by product, ("N",) on a Bose-Hubbard
    chain was refused as a kinetic constraint (2026-12-10 audit). So a
    refusal here is not backed by a symmetry: the chain may be
    connected through moves the closure does not use, and the default
    basis, which has one class per site, never comes here. A basis that
    is connected only through moves that depend on the class of a site
    they do not change (the closure with every context read for all its
    classes fails) is refused too, with its own message, since such a
    chain mixes slowly: an East chain, P_up(i-1) Sx_i with Sx_0 free,
    kept <Sz_4> = -0.5 at stderr 0 over 60 samples of ("Sz",) for -0.131
    (the author's pick, 2026-12-06; it warned before)."""
    ncls = [int(c.max()) + 1 for V, c in classes]
    if all(n == 1 for n in ncls): return
    got = split()
    if got is None: return # a name the tables do not know
    pieces, large = got[:2]
    dims = {k: len(c) for k, (V, c) in enumerate(classes)}
    def rotation(U):
        V = np.ones((1, 1))
        for k in U: V = np.kron(V, classes[k][0])
        return V
    def class_of(U, idx): # class of each site of U at the flat indices idx
        sub = np.unravel_index(idx, [dims[k] for k in U])
        return np.stack([classes[k][1][s] for k, s in zip(U, sub)], axis=1)
    # at least 1, the largest coefficient of H, so that pieces that cancel
    # to rounding are not read as moves
    scale = max([_norm(X) for X in pieces.values()] + [1.])
    tol = 1e-10*scale
    supports = {} # D -> the supports of the pieces that change exactly D
    for U, X in pieces.items():
        a, b = _entries(X, [classes[k][0] for k in U], tol)
        if len(a) == 0: continue
        diff = class_of(U, a) != class_of(U, b)
        for row in np.unique(diff, axis=0):
            D = tuple(k for k, x in zip(U, row) if x)
            if D: supports.setdefault(D, set()).add(U)
    def touched_by_large(D): # a large product also changes exactly D
        for T, prods in large.items():
            if not set(D) <= set(T): continue
            for c0, Bs in prods:
                ok = True
                for k, B in zip(T, Bs):
                    V, c = classes[k]
                    a, b = np.nonzero(np.abs(V.conj().T @ B @ V) >
                                      1e-10*np.linalg.norm(B))
                    if k in D: ok = ok and bool(np.any(c[a] != c[b]))
                    else: ok = ok and bool(np.any(c[a] == c[b]))
                if ok: return True
        return False
    table = {} # D -> (context sites, their classes, before, after)
    unread = [] # the caps that kept a move of H out of the closure
    for T in large: # their moves are never read, only blocked below
        unread.append("products too dense to sum on a support above %d "
                      "states (above %d entries)"
                      % (_DENSE_SUPPORT, _SPARSE_NNZ))
    for D, Us in supports.items():
        Ubar = sorted(set().union(*Us))
        if np.prod([dims[k] for k in Ubar]) > _MAX_CONTEXT:
            unread.append("a move on %d states, above the %d read" % (
                    int(np.prod([dims[k] for k in Ubar])), _MAX_CONTEXT))
            continue
        if touched_by_large(D):
            unread.append("products too dense to sum on a support above %d "
                          "states (above %d entries)"
                          % (_DENSE_SUPPORT, _SPARSE_NNZ))
            continue
        Y = sum(_embed(pieces[U].dense() if isinstance(pieces[U],
                       _SparsePiece) else pieces[U], U, Ubar, dims)
                for U in Us)
        V = rotation(Ubar)
        a, b = np.nonzero(np.abs(V.conj().T @ Y @ V) > tol)
        ca, cb = class_of(Ubar, a), class_of(Ubar, b)
        inD = np.array([k in D for k in Ubar])
        keep = np.all((ca != cb) == inD, axis=1)
        ctx = [k for k in Ubar if k not in D]
        table[D] = (ctx, ca[keep][:, ~inD], ca[keep][:, inD], cb[keep][:, inD],
                    [k for k in Ubar if k in D])
    free = [n == 1 for n in ncls]
    bysite = {} # the moves that change site k
    for D in table:
        for k in D: bysite.setdefault(k, []).append(D)
    def connected(n, E):
        parent = list(range(n))
        def find(x):
            while parent[x] != x: x = parent[x]
            return x
        for s, t in E: parent[find(s)] = find(t)
        return len(set(find(x) for x in range(n))) == 1
    from itertools import product
    def group_free(G, strict): # the classes of the sites G, all connected
        G = sorted(G)
        inG = set(G)
        shape = [ncls[k] for k in G]
        if np.prod(shape) > _MAX_CONTEXT: return False
        E = set()
        for D in set(D for k in G for D in bysite.get(k, [])):
            if not all(j in inG or free[j] for j in D): continue
            ctx, cc, pre, post, Dl = table[D]
            outer = [i for i, s in enumerate(ctx)
                     if (strict or not free[s]) and s not in inG]
            if np.prod([ncls[ctx[i]] for i in outer]) > _MAX_CONTEXT:
                continue
            inner = [(i, s) for i, s in enumerate(ctx) if s in inG]
            moved = [(Dl.index(s), s) for s in G if s in D]
            rest = [s for s in G if s not in D and s not in ctx]
            groups = {}
            for r, p, q in zip(cc, pre, post):
                x = {s: int(r[i]) for i, s in inner}
                y = dict(x)
                for j, s in moved: x[s], y[s] = int(p[j]), int(q[j])
                e = groups.setdefault(tuple(r[outer]), set())
                for combo in product(*[range(ncls[s]) for s in rest]):
                    for s, v in zip(rest, combo): x[s] = y[s] = v
                    e.add((int(np.ravel_multi_index([x[s] for s in G], shape)),
                           int(np.ravel_multi_index([y[s] for s in G], shape))))
            if len(groups) < int(np.prod([ncls[ctx[i]] for i in outer])):
                continue
            E |= set.intersection(*groups.values())
            if connected(int(np.prod(shape)), E): return True
        return connected(int(np.prod(shape)), E)
    def closure(strict):
        free[:] = [n == 1 for n in ncls]
        changed = True
        while changed and not all(free):
            changed = False
            for k in range(len(ncls)):
                if not free[k] and group_free([k], strict):
                    free[k] = changed = True
            if changed: continue
            for D in table: # two sites that only move together
                G = [j for j in D if not free[j]]
                if len(G) == 2 and group_free(G, strict):
                    for j in G: free[j] = True
                    changed = True
                    break
        return all(free)
    # strict: no move may depend on the class of a site it does not change
    if closure(True): return # implies the plain closure
    slow = [k for k in range(len(ncls)) if not free[k]]
    if unread: # a move the closure did not read may connect them
        closure(False)
        stuck = [k for k in range(len(ncls)) if not free[k]] or slow
        raise ValueError("%s: the guard cannot show the basis connected: H "
                "moves the collapse states of the sites %s, and the basis "
                "operators do not move them, but the guard did not read "
                "every move of H (%s). This is a limit of the test, not a "
                "kinetic constraint it found. %s"
                % (caller, stuck, "; ".join(sorted(set(unread))),
                   _mixing_hint(all(bosons[k] for k in stuck), label)))
    if closure(False): # connected, but through conditional moves only
        raise ValueError("%s: H moves the collapse states of the sites %s "
                "only under a condition on the state of other sites "
                "(conditional moves, a kinetic constraint), and the basis "
                "operators do not move them. The product states are "
                "connected, but the samples can mix slowly between them, "
                "with an error bar that does not show it. %s"
                % (caller, slow,
                   _mixing_hint(all(bosons[k] for k in slow), label)))
    stuck = [k for k in range(len(ncls)) if not free[k]]
    hint = _mixing_hint(all(bosons[k] for k in stuck), label)
    raise ValueError("%s: H moves the collapse states of the sites %s only "
            "when other sites are in particular states (a kinetic "
            "constraint, as P Sx P), and the basis operators do not move "
            "them, so the guard cannot show that the samples reach every "
            "product state of the basis. A fragmented H keeps them in the "
            "fragment of the first sample, with an error bar that does not "
            "show it. %s" % (caller, stuck, hint))


def _check_basis(MB, basis_ops, caller="metts_vev"):
    """Refuse a Hamiltonian or a collapse basis METTS cannot sample the
    thermal state with, on every backend and for both metts_vev and
    metts_dynamical_correlator (caller names the call in the message).

    H must be Hermitian. The sample |phi> = e^{-H/2T}|i> gives the average
    of e^{-H^dagger/2T} A e^{-H/2T}, which is e^{-H/2T} A e^{-H/2T} for a
    Hermitian H only: with a loss term the samples converge to a number
    that is not Tr[A e^{-H/T}]/Tr[e^{-H/T}], at a small error bar.

    Each name must be Hermitian, since the collapse diagonalizes it, and
    each backend reads a different triangle of the matrix. Then the
    Markov chain freezes when every basis name commutes, on each site,
    with the one-site part q_k of a charge that H conserves: the collapse
    then gives eigenstates of the charge and e^{-beta H/2} keeps them in
    their sector. On a 4-site hopping chain basis_ops=("N",) returned
    <Ntot> = 3, 1, 1, 4 by seed, with stderr 0, for an exact thermal
    1.7811 (2026-10-23 hole hunt, finding 1), and ("Sx",) on a Heisenberg
    chain froze the same way although Sx is not diagonal (2026-11-21 hole
    hunt, finding 7). The charges tested are:

    - the chain's conserved quantities (get_sector_charge_operators) and
      each basis name's own sum, Q = sum_k q_k: ("Nupdn",) and ("F",) on
      a Hubbard chain and ("N2",) on a Bose-Hubbard chain gave <Ntot> 6,
      4, 2 by seed (2026-10-23, leads, finding 10). On a chain with no
      fermion sites [H,Q] = 0 is decided exactly by _shift_gcd below (m =
      0), with no MPO to apply: the witness took 11 s on 30 spins 1 and
      32 s on 16 spins 1/2 with all-pairs couplings on "python". On a
      chain with fermion sites it is proven by the canonical form or
      tested on a random witness state, as mpsalgebra.is_hermitian does,
      since the canonical form cannot prove it when it rests on a
      same-site identity such as N C = 0;
    - on a chain with no fermion sites, every Z_p left over from the same
      charges when H breaks them: with n_k the eigenvalues of q_k counted
      in integer steps from the lowest, m is the gcd of the changes of
      sum_k n_k that H makes (_shift_gcd), H conserves exp(2 pi i
      sum_k n_k/p) for each prime p dividing m, and it freezes the chain
      when every basis name commutes with it. ("Sx",) on the
      transverse-field Ising chain with its field along x gave <Px> = -1
      at stderr 0 for 0.038 (2026-11-21, finding 7); ("Sz",) on spin 1
      with a rhombic anisotropy E(Sx^2-Sy^2) gave <P> = +-1 for 0.2255,
      ("N",) on bosons with a pair term AA gave <(-1)^N> = +-1 for 0.0129,
      and ("Sz",) on spin 3/2 with S+^3 + S-^3 froze in a Z3, with <H>
      off by up to 14% (2026-12-06, finding metts-1). The test is exact
      up to a cancellation between terms on different supports, so a
      refusal is always backed by a symmetry H has;
    - on a chain with no fermion sites, every symmetry U = prod_k u_k
      with u_k a function of the eigenvalue of q_k on site k, with a
      weight of its own on each site (_check_weighted), for q the parts
      of each basis name and of each sector charge. With one integer
      label per site and eigenvalue, U is a character of the lattice
      generated by the label changes of the pieces of H and of the
      collapse in each basis name, and such a U exists exactly when the
      Hermite form of that lattice is not the identity (_Lattice). This
      takes the U(1) and Z_m charges with weights per site, and their
      products: ("Sz",) gave <2Sz_0> = +-1 at stderr 0 for an exact 0 on
      a spin coupled to a transverse-field Ising chain by Sz_0 Sz_1 only,
      and <4Sz_1Sz_2> = +-1 for -0.4621 on an Ising chain with
      Sx Sx Sx triples, which keeps 4Sz_1Sz_2 and 8Sz_0Sz_2Sz_3
      (2026-12-06, second hunt). The default basis fills the lattice
      with the collapse alone, so it never reads H here;
    - on a chain with no fermion sites, the same on the states the
      collapse samples (_collapse_classes), one class per eigenvector
      inside a degenerate eigenvalue of a name: ("Proj0",) on a Z3 clock
      chain collapses on the number states, so it keeps sum_k N_k mod 3,
      and gave <Prod Tau + h.c.> = 2 or -1 at stderr 0 for 0.2910
      (2026-12-06, third hunt);
    - on a chain with no fermion sites, a basis that does not move the
      samples between its classes is accepted only when the moves of H
      connect every product state (_check_connected). A kinetic
      constraint fragments them with no symmetry of the form above:
      ("Sz",) on the PXP chain gave <H> = -0.305, -1.956, -1.903 by seed
      for -1.6748 (third hunt). This test is sufficient and not
      necessary, so this refusal alone is not backed by a symmetry. A
      basis connected only through moves that depend on the state of
      other sites mixes slowly, and is refused as well;
    - on a chain with fermion sites, the fermion parity (-1)^N. Every
      Hermitian one-site operator of a fermion site keeps it, so on a
      chain whose H does not conserve N every basis is frozen in one
      parity: ("N",) on a Kitaev chain gave <(-1)^N> = -1 at stderr 0 for
      0.043. This one is refused, by the author's pick.

    A parity is proven conserved term by term (_parity_conserved). The
    one-site matrices come from the pyitensor site tables, so a name they
    do not know is left to the backend, which raises on it."""
    from ..multioperator import obj2MO
    from ..groundstate import require_hamiltonian
    require_hamiltonian(MB) # refused by name, as metts_plan would
    if not MB.is_hermitian(MB.hamiltonian):
        raise ValueError("%s: the Hamiltonian is not Hermitian, and METTS "
                "samples the thermal state of a Hermitian Hamiltonian only: "
                "its samples e^{-H/2T}|i> would give the average of "
                "e^{-H^dagger/2T} A e^{-H/2T}, not that of A e^{-H/T}"
                % caller)
    types = _site_types(MB)
    mats = {}
    for name in basis_ops:
        m = None if types is None else [_matrix(t, name) for t in types]
        if m is not None and any(M is None for M in m) and \
                any(M is not None for M in m):
            # a name some sites carry and others do not: the collapse
            # draws an eigenstate of the name on every site, so a site
            # without it cannot be collapsed and the sample is not a
            # product state. Every backend refuses it in its sampler
            # (ValueError on "python", RuntimeError on v3); this refuses
            # it here, by one type and before any evolution.
            missing = sorted(set(type(t).__name__ if not isinstance(t, type)
                                 else t.__name__
                                 for t, M in zip(types, m) if M is None))
            sites = [k for k, M in enumerate(m) if M is None]
            raise ValueError("%s: basis operator %r is not defined on "
                    "sites %s (site types %s), and the collapse needs an "
                    "eigenbasis of a basis operator on every site. Every "
                    "basis operator must exist on every site of the chain."
                    % (caller, name, sites, ", ".join(missing)))
        if m is None or any(M is None for M in m):
            # not in the tables: the backend's own probe, which raises on
            # a name the backend does not know either
            if not MB.is_hermitian(obj2MO([[name, 0]])):
                raise ValueError("%s: basis operator %r is not Hermitian, "
                        "the collapse needs a Hermitian one" % (caller, name))
            mats = None
            continue
        if any(np.linalg.norm(M - M.conj().T) > _MATRIX_TOL*np.linalg.norm(M)
               for M in m):
            raise ValueError("%s: basis operator %r is not Hermitian, the "
                    "collapse needs a Hermitian one" % (caller, name))
        if mats is not None: mats[name] = m
    if mats is None: return
    H = symbolic(MB.hamiltonian)
    cmax = max([abs(t[0]) for t in H.op]+[0.])
    if cmax == 0.: return
    H = H*(1./cmax)
    def frozen_by(q): # every basis name commutes with q on every site
        return all(_commutes(m[k], q[k]) for m in mats.values()
                   for k in range(len(q)))
    charges = []
    try: sector = sorted(MB.get_sector_charge_operators().items())
    except (NotImplementedError, AttributeError): sector = []
    for label, Q in sector:
        charges.append(("the charge %s" % label, Q, _one_site_parts(types, Q),
                        None))
    for name in basis_ops:
        charges.append(("sum_i %s_i" % name,
                        sum(obj2MO([[name, i]]) for i in range(MB.ns)),
                        mats[name], name))
    fermions = any("Nf" in t.qn_names() for t in types)
    def zp(labels, p): # exp(2 pi i n_k/p) on each site, table convention
        return [(V @ np.diag(np.exp(2j*np.pi*n/p)) @ V.conj().T).T
                for V, n in labels]
    # the charges whose U(1) or Z_p could freeze this basis; a Z_p with p
    # above the label span has distinct phases, so it freezes the basis
    # exactly when q does. The default basis stops here.
    exact = {}
    for label, Q, q, name in charges:
        if q is None or _is_scalar(q) or fermions: continue
        labels = _integer_labels(q)
        if labels is None: continue
        span = max(int(n.max()) for V, n in labels)
        if frozen_by(q) or any(frozen_by(zp(labels, p))
                               for p in _primes_up_to(span)):
            exact[label] = (labels, span)
    cache = []
    def get_split(): # the pieces of H, built once and only when needed
        if not cache:
            groups = _local_groups(H, types)
            cache.append(None if groups is None else
                         _split_by_support(groups))
        return cache[0]
    split = get_split() if exact else None
    zm = [] # (label, q, name, labels, m, span) with m >= 2 or m = 0
    wf = None # the random witness, drawn only when a charge needs it
    for label, Q, q, name in charges:
        if q is None or _is_scalar(q): continue
        if label in exact and split is not None:
            labels, span = exact[label]
            m, proven = _shift_gcd(*split, labels)
            if m == 0 and frozen_by(q): _refuse_charge(caller, label)
            if m != 1: zm.append((label, q, name, labels, m, span))
            if proven: continue # else the witness below may still find
                                # a U(1) the term-by-term count missed
        if not frozen_by(q): continue
        C = H*Q - Q*H
        if not C.is_zero(): # not proven by the canonical form
            if wf is None: wf = MB.random_state()
            c = C*wf
            hq = (H*Q)*wf
            if c is None or hq is None: continue
            # written so that a norm that is not a number does not refuse
            if not abs(c.dot(c)) <= 1e-20*abs(hq.dot(hq)): continue
        _refuse_charge(caller, label)
    if fermions:
        _check_fermion_parity(H, types, frozen_by, caller)
        return
    bosons = any("Nb" in t.qn_names() for t in types)
    for label, q, name, labels, m, span in zm:
        primes = _primes_up_to(span) if m == 0 else _prime_factors(m)
        for p in primes:
            if not frozen_by(zp(labels, p)): continue
            if p == 2 and name is not None and all(
                    np.linalg.norm(4.*M @ M - np.eye(len(M)))
                    <= _MATRIX_TOL*len(M) for M in q):
                sym = "the parity prod_i 2%s_i" % name
            else:
                sym = ("the parity exp(i pi Q)" if p == 2 else
                       "the Z%d symmetry exp(2 pi i Q/%d)" % (p, p)) + \
                      ", with Q %s counted in integer steps from the lowest " \
                      "eigenvalue on each site," % label
            hint = _mixing_hint(bosons, "it")
            raise ValueError("%s: H conserves %s and every basis operator "
                    "commutes with it on each site, so the samples never "
                    "leave the sector of the first one and the average is "
                    "not thermal. %s" % (caller, sym, hint))
    # the same with a weight of its own on each site: a single site (Sz_0
    # of a spin coupled by Sz_0 Sz_1 only) or a product (4 Sz_1 Sz_2)
    nb = ["Nb" in t.qn_names() for t in types]
    for label, Q, q, name in sorted(charges, key=lambda c: c[3] is None):
        if q is None or _is_scalar(q): continue
        _check_weighted(caller, name or label[len("the charge "):], mats,
                        _classes(q), get_split, nb)
    # the same on the states the collapse samples, one class per vector
    # inside a degenerate eigenvalue (Proj0 of a clock site collapses on
    # the number states, which keeps sum_k N_k mod Z), and then the moves
    # of H that depend on other sites (a kinetic constraint)
    label = ", ".join(basis_ops)
    classes = _collapse_classes(mats)
    _check_weighted(caller, label, mats, classes, get_split, nb, states=True)
    _check_connected(caller, label, classes, get_split, nb)


def _refuse_charge(caller, label):
    raise ValueError("%s: H conserves %s and every basis operator "
            "commutes with it on each site, so the samples never leave "
            "the charge sector of the first one and the average is not "
            "thermal. Add a basis operator that changes the charge "
            "(e.g. basis_ops=(\"Sz\",\"Sx\") on spins), or use "
            "mode=\"ED\"." % (caller, label))


def _check_fermion_parity(H, types, frozen_by, caller):
    """On a chain with fermion sites, the fermion parity (-1)^N"""
    p = [np.diag([(-1.)**c for c in t.charges("Nf")]).astype(complex)
         if "Nf" in t.qn_names() else np.eye(t.dim, dtype=complex)
         for t in types]
    if frozen_by(p) and _parity_conserved(H, types, p):
        raise ValueError("%s: H conserves the fermion parity (-1)^N and "
                "every basis operator keeps it on each site, so the samples "
                "never leave the parity sector of the first one and the "
                "average is not thermal. METTS needs a collapse basis that "
                "mixes the parity, which the fermion sites do not offer: "
                "write the model as a spin chain through the Jordan-Wigner "
                "transformation and take basis_ops=(\"Sz\",\"Sx\"), or use "
                "mode=\"ED\"." % (caller,))


def metts_vev(MB, Op, T, nsamples=200, nwarmup=20, dbeta_half_step=None,
              basis_ops=("Sz", "Sx"), seed=None, niter=30, njobs=1,
              itime=None, itime_options=None):
    """Thermal <Op> at temperature T via METTS sampling.

    MB: a Many_Body_Chain with itensor_version in ("python", 3, "julia_live")
        and a Hamiltonian already set via MB.set_hamiltonian(...).
    Op: a MultiOperator (the observable to measure), or a list/tuple of
        MultiOperators to measure together on one shared METTS sample
        chain. The (nwarmup+nsamples) imaginary-time evolutions are the
        expensive part of this method, and every backend's metts_vev
        already samples every requested operator off the same chain of
        METTS states, so measuring several operators this way is far
        cheaper than calling metts_vev once per operator. On "python" and
        v3 a list of one- and two-site operators (a profile, all pairs) is
        read off one sweep over each sample.
    njobs: run njobs independent METTS Markov chains in parallel worker
        processes and pool their statistics -- itensor_version="python"
        only (see pyitensor.metts.metts_thermal_average's own docstring
        for why, and for the exact pooling this uses). Measured directly
        (6-site Heisenberg+field chain, nsamples=200, nwarmup=20): wall
        time went 34s/21s/17s/14s for njobs=1/2/4/8 -- real but sublinear
        speedup (diminishing returns, not a bug), since each additional
        chain repeats the *full* nwarmup rather than sharing it, and each
        spawned worker pays its own fresh-interpreter startup cost (see
        below on why 'spawn' rather than fork). Worth it whenever
        nsamples/njobs stays comfortably above nwarmup. Unlike
        itensor_version=3 or "julia_live", each a single, live in-process
        session with no multiprocessing story (no per-worker copy to hand
        out), and unlike naively raising nsamples in a single chain,
        which buys no parallelism at all. There is no equivalent knob for
        itensor_version=3/"julia_live" here; see CLAUDE.md/kernels.py's own findings
        on why the numba/JAX contraction-kernel route (the other lever
        available for this pure-Python engine) makes METTS *slower*, not
        faster: every sample restarts from a fresh bond-dimension-1
        product state, so a run exercises many distinct contraction
        shapes rather than the same one repeatedly, and the fixed
        per-shape compile tax never gets amortized within a realistic
        sample count -- confirmed directly, ~4x-24x slower with
        kernels.USE_NUMBA=True depending on chain length, not faster.
    itime: how each sample is evolved to beta/2. "tdvp" takes steps of
        dbeta_half_step (default 0.05 over the largest coefficient of H)
        by two-site TDVP; "implicit" takes the implicit
        steps of a logarithmic grid (imaginarytime.py, arXiv:2606.02930),
        whose number grows as log(beta), with itime_options the keywords
        of evolve_imaginary_time (nsteps, default 8 here, tau0, order,
        shift, nsweeps, tol, krylov, maxiter). None (the default) takes
        whichever needs fewer steps at the accuracy of the TDVP default,
        see imaginarytime.metts_plan: TDVP at high T, the implicit steps
        below T of about 0.12 in units of the largest coupling.
    Returns (mean, stderr) for a single Op, or a list of (mean, stderr)
    pairs -- one per operator, same order as given -- for a list/tuple of
    Ops. See pyitensor.metts.metts_thermal_average's own docstring for
    the stderr's (Markov-correlated, so optimistic) meaning.
    """
    if getattr(MB, "conserved_sector", None):
        # the collapse draws product states from every sector at once, as
        # pyitensor's Chain._reject_sector says; refused here, ahead of the
        # basis check, which on v3 did not return in 3 minutes in a sector
        # (2026-10-23 guide check)
        raise ValueError(
            "conserved-sector mode (%s): metts_vev is not available inside a "
            "sector, since the METTS collapse changes the charge; clear it "
            "with set_conserved_sector()" % (MB.conserved_sector,))
    if MB.itensor_version not in ("python", 3, "julia_live"):
        raise NotImplementedError(
            "metts_vev is only implemented for itensor_version='python', "
            "3, or 'julia_live' so far (got itensor_version=%r)" % (MB.itensor_version,))
    if MB.itensor_version == 3 and MB.ns < 3:
        # Same underlying vendored-ITensor limitation CLAUDE.md documents
        # for v3's two-site dmrg() (mode.py's get_mode() falls back to ED
        # for it there): two-site TDVP hits the identical "LocalOp is
        # default constructed" SIGABRT for chains this short, confirmed
        # directly. metts_vev() doesn't go through get_mode() (it isn't a
        # DMRG-vs-ED choice), so it needs its own guard here rather than
        # silently inheriting that fallback -- and unlike gs_energy/vev,
        # there's no ED-based METTS to fall back to, so this raises
        # instead of substituting a different method.
        raise NotImplementedError(
            "metts_vev with itensor_version=3 can't handle a chain this "
            "short (n=%d < 3 sites): ITensor v3's two-site TDVP aborts the "
            "whole process for chains below 3 sites (the same vendored-"
            "ITensor limitation as its two-site dmrg(), see CLAUDE.md). "
            "Use itensor_version='python' instead for small chains." % (MB.ns,))
    # Validate here rather than relying on either backend's own checks:
    # mpscpp3/chain_session.h's Chain::metts_vev does validate T/basis_ops/
    # nsamples too, but via ITensor's Error(), which -- unlike a normal C++
    # exception -- calls abort() directly (see itensor/util/error.h) and so
    # can never be caught from Python; it's only a last-resort safety net
    # against direct _session.metts_vev() misuse, not a substitute for a
    # real, catchable check here (confirmed directly: a T<=0 call used to
    # SIGABRT the whole interpreter instead of raising before this check
    # was added).
    if T <= 0:
        raise ValueError("metts_vev: T must be > 0, got %r" % (T,))
    if not basis_ops:
        raise ValueError("metts_vev: basis_ops must be non-empty")
    if nsamples < 1:
        raise ValueError("metts_vev: nsamples must be >= 1, got %r" % (nsamples,))
    if njobs < 1:
        raise ValueError("metts_vev: njobs must be >= 1, got %r" % (njobs,))
    if njobs > 1 and MB.itensor_version != "python":
        # mpscpp3's Chain and mpsjulialive's live Julia session are each a
        # single live in-process session (see CLAUDE.md's cpp_handle
        # section for the C++ side; the Julia side has no per-worker copy
        # either, same reasoning) -- there's no per-worker copy a
        # multiprocessing pool could hand out the way pyitensor's Chain.H/
        # sites (plain Python/numpy objects, confirmed picklable) allow.
        # Rebuilding a whole separate v3/Julia session per worker process
        # is a bigger undertaking than this parameter is meant to cover,
        # so this raises rather than silently ignoring njobs or silently
        # falling back to a single sequential chain.
        raise NotImplementedError(
            "metts_vev: njobs>1 (parallel independent Markov chains) is "
            "only implemented for itensor_version='python' so far (got "
            "itensor_version=%r)" % (MB.itensor_version,))
    _check_basis(MB, basis_ops)
    single = not isinstance(Op, (list, tuple))
    ops = [Op] if single else list(Op)
    if not ops:
        raise ValueError("metts_vev: Op list/tuple must be non-empty")
    # Every backend's metts_vev wants a concrete integer seed (no
    # equivalent of Python's seed=None "fresh entropy" convention), so
    # draw one here when the caller didn't pin one -- keeps the
    # non-reproducible-by-default behavior every other seed= kwarg in
    # this codebase has, rather than silently becoming deterministic.
    seed_arg = seed if seed is not None else random.getrandbits(63)
    from ..imaginarytime import (metts_plan, metts_step,
                                 session_plan_kwargs)
    dbeta_half_step = metts_step(MB, dbeta_half_step)
    plan = metts_plan(MB, T, itime, itime_options, dbeta_half_step)
    if MB.itensor_version == "julia_live":
        # This backend has no MB._session at all (its state lives in the
        # live Julia session instead, via MB.hamiltonian/MB.jlsites) --
        # mirrors groundstate.py's gs_energy_generalized julia_live branch.
        from ..mpsjulialive.metts import metts_vev as metts_vev_jl
        means, stderrs = metts_vev_jl(MB, ops, T, nsamples, nwarmup,
                dbeta_half_step, basis_ops, seed_arg, niter, plan=plan)
        if single:
            return means[0], stderrs[0]
        return list(zip(means, stderrs))
    MB._session.set_sweep_params(MB.maxm, MB.nsweeps, MB.cutoff, MB.noise)
    MB._session.set_verbose(MB.verbose)
    MB._session.set_mpomaxm(max(MB.maxm, MB.mpomaxm))
    MB._session.set_hamiltonian(symbolic(MB.hamiltonian).to_terms())
    terms_ops = [symbolic(op).to_terms() for op in ops]
    gse_order = expansion_order(MB)
    if MB.itensor_version == "python":
        means, stderrs = MB._session.metts_vev(
            terms_ops, T, nsamples, nwarmup,
            dbeta_half_step, list(basis_ops), seed_arg, niter, njobs=njobs,
            gse_order=gse_order, **session_plan_kwargs(MB, plan))
    else:
        means, stderrs = MB._session.metts_vev(
            terms_ops, T, nsamples, nwarmup,
            dbeta_half_step, list(basis_ops), seed_arg, niter,
            gse_order=gse_order, **session_plan_kwargs(MB, plan))
        # v3 counts the expansions its certificate refused
        from ..pyitensor.gse import warn_session_rejections
        warn_session_rejections(MB._session, "METTS")
    if single:
        return means[0], stderrs[0]
    return list(zip(means, stderrs))
