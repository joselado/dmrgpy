"""Time evolution of a uniform infinite chain by iTEBD, in real time (a
global quench) and in imaginary time (a thermal state).

The chain is cut into blocks of w sites, w the reach of the couplings, so
that H is a sum of terms on two neighboring blocks. The state is a period of an
even number N of blocks, the smallest one that holds whole unit cells,

    ... s_0 B_0 s_1 B_1 ... s_(N-1) B_(N-1) s_0 B_0 ...,

all the B right-canonical, with the tensor layout (left, physical, ancilla,
right), and s_k the Schmidt values of the bond on the left of B_k. The
ancilla has dimension 1 for a pure state. A thermal state is purified with a
copy of the block as its ancilla, which no gate touches.

- exp(-i dt H) is the symmetric fourth-order splitting S6 of Blanes and
  Moan, J. Comput. Appl. Math. 142, 313 (2002), between the gates on the
  pairs that start at an even block and those that start at an odd one. The gates themselves are exact, so the
  errors are the splitting and the truncation.
- The update of a bond is that of Hastings, J. Math. Phys. 50, 095207
  (2009), with no division by a Schmidt value.
- A gate that is not unitary (imaginary time, a non-Hermitian H) spoils the
  canonical form, which is restored after every step (`State.canonicalize`).

Site matrices follow the package's layout M[in, out], the transpose of the
matrix of the operator. So a Hamiltonian matrix here is H^T, and
exp(-i dt H)^T = exp(-i dt H^T) is the gate in the same layout.
"""

import math

import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla

from . import idmrg


# The gates of one step as (parity of the first block, share of the step).
_BM_A = (0.0792036964311957, 0.353172906049774, -0.0420650803577195)
_BM_B = (0.209515106613362, -0.143851773179818)


def _splitting():
    a = list(_BM_A) + [1.0 - 2.0 * sum(_BM_A)]
    b = list(_BM_B) + [0.5 - sum(_BM_B)]
    half = [x for k in range(3) for x in ((0, a[k]), (1, b[k]))]
    return half + [(0, a[3])] + half[::-1]


SPLITTING = _splitting()
# The largest substep, as substep * (spread of the levels of a two-block
# term of H). The error of the splitting is then below 1e-7 per unit of time
# times that spread; see tests/test_holes_2026_12_25_infnh.py.
MAX_ANGLE = 0.8
# The largest block: a gate acts on its square.
MAX_BLOCK_DIM = 64


def term_on_window(term, sites_uc, n_uc, n_sites):
    """(coefficient, one matrix per site) of the MultiOperator term on the
    sites 0..n_sites-1 of the tiled chain, with its Jordan-Wigner string on
    the sites in between. The factors "Id" are left out first: they are the
    same on every site, and a number in a sum of operators is one on site 1
    whatever the cell."""
    dims = [sites_uc.dim(p % n_uc + 1) for p in range(n_sites)]
    mats = [np.eye(d, dtype=complex) for d in dims]
    term = [term[0]] + [f for f in term[1:] if f[0] != "Id"]
    if len(term) == 1:
        return complex(term[0]), mats
    rel_sites, coef, touched, ferm = idmrg._term_site_matrices(
        term, sites_uc, n_uc)
    carry = False
    for k, site in enumerate(rel_sites):
        mats[site] = touched[k]
        carry = carry != ferm[k]
        if carry and k + 1 < len(rel_sites):
            for q in range(site + 1, rel_sites[k + 1]):
                mats[q] = sites_uc.site_type(q % n_uc + 1).matrix("F")
    return coef, mats


def _kron(mats):
    M = mats[0]
    for m in mats[1:]:
        M = np.kron(M, m)
    return M


def anchored_terms(terms, n_uc):
    """[(term, sites)]: every term moved by whole cells so that its leftmost
    site is in cell 0, and the number of sites from the start of the cell to
    its last one."""
    out = []
    for term in terms:
        factors = [f for f in term[1:] if f[0] != "Id"]
        if not factors:
            out.append(([term[0]], 1))
            continue
        sites = [f[1] for f in factors]
        shift = (min(sites) // n_uc) * n_uc
        out.append(([term[0]] + [[f[0], f[1] - shift] for f in factors],
                    max(sites) - shift + 1))
    return out


class Blocks:
    """The period cut into blocks of w sites: `n` blocks, an even number, on
    `n_sites` sites, the smallest number that is whole cells too."""

    def __init__(self, sites_uc, n_uc, w=1):
        self.sites_uc, self.n_uc, self.w = sites_uc, n_uc, w
        self.n_sites = math.lcm(n_uc, 2 * w)
        self.n = self.n_sites // w
        self.site_dims = [sites_uc.dim(p % n_uc + 1)
                          for p in range(self.n_sites)]
        self.dims = [int(np.prod(self.site_dims[k * w:(k + 1) * w]))
                     for k in range(self.n)]

    def place(self, term, cell):
        """(coefficient, first block, one matrix per block) of an anchored
        term in one cell of the period."""
        w, shift = self.w, cell * self.n_uc
        moved = [term[0]] + [[f[0], f[1] + shift] for f in term[1:]]
        sites = [f[1] for f in moved[1:]] or [shift]
        first, last = min(sites) // w, max(sites) // w
        coef, mats = term_on_window(moved, self.sites_uc, self.n_uc,
                                    (last + 1) * w)
        return coef, first % self.n, [_kron(mats[k * w:(k + 1) * w])
                                      for k in range(first, last + 1)]

    def diagonals(self, name):
        """The diagonal of the product of the operator `name` of the sites,
        for every block."""
        d = [np.real(np.diag(self.sites_uc.site_type(p % self.n_uc + 1)
                             .matrix(name))) for p in range(self.n_sites)]
        return [_kron(d[k * self.w:(k + 1) * self.w]) for k in range(self.n)]


def _reaches(terms, n_uc):
    """(first, last) site of every term, the first one in the cell 0."""
    out = []
    for term, _ in anchored_terms(terms, n_uc):
        sites = [f[1] for f in term[1:]] or [0]
        out.append((min(sites), max(sites)))
    return sorted(set(out))


def blocks_fit(terms, n_uc, w):
    """Whether every term, moved to any cell, lies on at most two
    neighboring blocks of w sites."""
    cells = range(math.lcm(n_uc, w) // n_uc)
    return all(b - a <= w or all((b + c * n_uc) // w - (a + c * n_uc) // w <= 1
                                 for c in cells)
               for a, b in _reaches(terms, n_uc))


class Couplings:
    """H = sum over the cells of its terms, as one matrix `gate_h[k]` on the
    blocks k and k+1 of the period: the terms that cross between the two and
    half of those inside each of them. A term can touch any number of sites.
    The blocks have `w` sites, by default the smallest number that fits the
    terms and those of `also`: the reach of the longest coupling at most, and
    less when the terms start at few sites of the cell (a coupling 0-7 in a
    cell of 4 sites fits on two cells)."""

    def __init__(self, terms, sites_uc, n_uc, w=None, also=()):
        d = max(sites_uc.dim(p + 1) for p in range(n_uc))
        if w is None:
            both, w = list(terms) + list(also), 1
            while w * math.log(d) < 50 and not blocks_fit(both, n_uc, w):
                w += 1
        elif not blocks_fit(terms, n_uc, w):
            raise ValueError("a coupling does not fit on two blocks of {} "
                             "sites".format(w))
        terms = [t for t, _ in anchored_terms(terms, n_uc)]
        self.blocks = blocks = None
        if w * math.log(d) < 50:       # far above MAX_BLOCK_DIM beyond it
            self.blocks = blocks = Blocks(sites_uc, n_uc, w)
        if blocks is None or max(blocks.dims) > MAX_BLOCK_DIM:
            raise NotImplementedError(
                "the evolution of an infinite chain groups the sites that a "
                "coupling spans into one block of at most {} states, and "
                "this H needs blocks of {} sites or more: take a shorter range"
                .format(MAX_BLOCK_DIM, w))
        dims, n = blocks.dims, blocks.n
        self.gate_h = h = [np.zeros((dims[k] * dims[(k + 1) % n],) * 2,
                                    dtype=complex) for k in range(n)]
        for term in terms:
            for cell in range(blocks.n_sites // n_uc):
                coef, k, mats = blocks.place(term, cell)
                if len(mats) == 2:
                    h[k] += coef * np.kron(*mats)
                else:
                    left, right = (k - 1) % n, (k + 1) % n
                    h[k] += np.kron(0.5 * coef * mats[0], np.eye(dims[right]))
                    h[left] += np.kron(np.eye(dims[left]),
                                       0.5 * coef * mats[0])
        if not any(np.any(x.imag) for x in h):
            # real gates in imaginary time, and a thermal state in float64
            self.gate_h = h = [x.real for x in h]
        self.hermitian = all(
            np.linalg.norm(x - x.conj().T, 2)
            <= 1e-12 * max(np.linalg.norm(x, 2), 1e-300) for x in h)
        # the spread of the levels: a constant in H is only a phase
        self.spread = max(2.0 * float(np.linalg.norm(
            x - np.trace(x) / len(x) * np.eye(len(x)), 2)) for x in h)

    def substeps(self, dt, angle=MAX_ANGLE):
        return max(1, int(np.ceil(abs(dt) * self.spread / angle)))

    def gates(self, z):
        """exp(z x share x gate_h) for every share of the splitting, one dict
        per pair of blocks, each gate with its product gate gate^dagger."""
        shares = {share for _, share in SPLITTING}
        shares.add(2 * SPLITTING[0][1])  # two steps in a row, merged
        out = []
        for k, h in enumerate(self.gate_h):
            same = [j for j in range(k) if h.shape == self.gate_h[j].shape
                    and np.array_equal(h, self.gate_h[j])]
            if same:
                out.append(out[same[0]])
            elif self.hermitian:
                e, V = np.linalg.eigh(h)
                out.append({x: ((V * np.exp(z * x * e)) @ V.conj().T,
                                (V * np.exp(2 * np.real(z) * x * e))
                                @ V.conj().T) for x in shares})
            else:
                gates = {x: sla.expm(z * x * h) for x in shares}
                out.append({x: (g, g @ g.conj().T) for x, g in gates.items()})
        return out


def _svd(M):
    try:
        return np.linalg.svd(M, full_matrices=False)
    except np.linalg.LinAlgError:
        return sla.svd(M, full_matrices=False, lapack_driver="gesvd")


class _TwoBlocks:
    """The tensor M[a o q, u p c] = sum L[a,i,q,m] R[m,j,p,c] gate[i j, o u]
    of two blocks after a gate, held as its three factors. M has the fourth
    power of the block dimension d in entries, its factors only the
    second one, so that a product with n vectors costs D^2 d^3 n."""

    def __init__(self, L, R, gate):
        self.a, self.d, self.q, self.m = L.shape
        _m, self.e, self.p, self.c = R.shape
        self.L = L.transpose(0, 2, 3, 1).reshape(self.a * self.q, -1)
        self.R = R.reshape(self.m * self.e, -1)
        self.G = gate.reshape(self.d, self.e, self.d, self.e).transpose(
            0, 2, 1, 3).reshape(self.d**2, self.e**2)          # i o, j u
        self.gate = gate
        self.shape = (self.a * self.d * self.q, self.e * self.p * self.c)
        self.dtype = np.result_type(L, R, gate)

    def dense(self):
        x = self.L.reshape(-1, self.d) @ self.G.reshape(self.d, -1)
        x = x.reshape(self.a * self.q, self.m, self.d, self.e, self.e)
        x = x.transpose(0, 2, 4, 1, 3).reshape(-1, self.m * self.e)
        x = (x @ self.R).reshape(self.a, self.q, self.d, self.e, -1)
        return x.transpose(0, 2, 1, 3, 4).reshape(self.shape)

    def mul(self, X):
        """M X"""
        n = X.shape[1]
        X = X.reshape(self.e, -1, n).transpose(1, 0, 2)
        x = self.R @ X.reshape(len(X), -1)                     # m j, u n
        x = x.reshape(self.m, self.e, self.e, n).transpose(1, 2, 0, 3)
        x = self.G @ x.reshape(self.e**2, -1)                  # i o, m n
        x = x.reshape(self.d, self.d, self.m, n).transpose(2, 0, 1, 3)
        x = self.L @ x.reshape(self.m * self.d, -1)            # a q, o n
        x = x.reshape(self.a, self.q, self.d, n).transpose(0, 2, 1, 3)
        return x.reshape(-1, n)

    def dagger_mul(self, Y):
        """M^dagger Y"""
        n = Y.shape[1]
        Y = Y.conj().reshape(self.a, self.d, self.q, n).transpose(0, 2, 1, 3)
        x = self.L.T @ Y.reshape(self.a * self.q, -1)          # m i, o n
        x = x.reshape(self.m, self.d, self.d, n).transpose(1, 2, 0, 3)
        x = self.G.T @ x.reshape(self.d**2, -1)                # j u, m n
        x = x.reshape(self.e, self.e, self.m, n).transpose(2, 0, 1, 3)
        x = self.R.T @ x.reshape(self.m * self.e, -1)          # p c, u n
        x = x.reshape(-1, self.e, n).transpose(1, 0, 2)
        return x.reshape(-1, n).conj()

    def norm2(self, gram):
        """The squared norm of M, with gram = gate gate^dagger."""
        x = (self.L.T @ self.L.conj()).reshape((self.m, self.d) * 2)
        y = (self.R @ self.R.conj().T).reshape((self.m, self.e) * 2)
        x = x.transpose(1, 3, 0, 2).reshape(self.d**2, -1)     # i i', m m'
        y = y.transpose(0, 2, 1, 3).reshape(self.m**2, -1)     # m m', j j'
        x = (x @ y).reshape(self.d, self.d, self.e, self.e)
        return float(np.real(np.vdot(
            x.transpose(0, 2, 1, 3).conj(),
            gram.reshape((self.d, self.e) * 2))))


def _leading_svd(M, k, gram):
    """(s, Vh, rest) of the matrix M, a _TwoBlocks: the singular values and
    right vectors, at least the k largest ones, and the weight sum s^2 of
    those that are left out.

    Blocks of several sites give a matrix far larger than the k that the
    truncation keeps. Then the range of M is sampled by random vectors,
    refined by products with M M^dagger. This is exact when M has no more than
    k + 10 values above rounding, and otherwise `rest` is still the weight
    that the kept vectors miss, since Vh is an isometry."""
    if min(M.shape) <= 5 * (k + 10):
        _, s, Vh = _svd(M.dense())
        return s, Vh, 0.0
    rng = np.random.default_rng(0)
    X = rng.normal(size=(M.shape[1], k + 10))
    if M.dtype.kind == "c":
        X = X + 1j * rng.normal(size=X.shape)
    Q = np.linalg.qr(M.mul(X))[0]
    for _ in range(3):
        Q = np.linalg.qr(M.dagger_mul(Q))[0]
        Q = np.linalg.qr(M.mul(Q))[0]
    _, s, Vh = _svd(M.dagger_mul(Q).conj().T)
    return s, Vh, max(0.0, M.norm2(gram) - np.sum(s**2))


def _fixed_point(action, x0):
    """(eigenvalue, eigenvector) of largest modulus of a completely positive
    map on D x D matrices, from the guess x0, made Hermitian with trace D,
    and the relative distance of the second eigenvalue where the eigensolver
    ran (1 where the products settled). An eigenvector is known to about the
    rounding over this distance."""
    D = len(x0)
    # Products from the guess first, at every D. A chain that orders at T = 0
    # has two leading eigenvalues equal to rounding at low T. The products
    # keep the symmetry of the thermal state, an eigensolver returns any
    # mixture of the two eigenvectors.
    gap = 1.0
    x = x0 / np.linalg.norm(x0)
    for _ in range(100):
        y = action(x)
        w = np.vdot(x, y)
        if np.linalg.norm(y - w * x) <= 1e-13 * abs(w):
            break
        x = y / np.linalg.norm(y)
    else:
        if D <= 6:
            M = np.stack([action(e.reshape(D, D)).ravel()
                          for e in np.eye(D * D, dtype=complex)], axis=1)
            w, V = np.linalg.eig(M)
        else:
            op = spla.LinearOperator(
                (D * D, D * D), dtype=complex,
                matvec=lambda v: action(v.reshape(D, D)).ravel())
            w, V = spla.eigs(op, k=2, which="LM", v0=x.ravel(), tol=1e-13)
        k, second = np.argsort(-np.abs(w))[:2]
        gap = float(1 - np.abs(w[second] / w[k]))
        w, x = w[k], V[:, k].reshape(D, D)
    x = x * np.exp(-1j * np.angle(np.trace(x)))
    if np.isrealobj(x0):          # a real map has a real leading vector
        x = x.real
    x = (x + x.conj().T) / 2
    return float(np.real(w)), x * (D / np.trace(x).real), gap


def _push_right(l, B, bra=None, M=None):
    """The left environment l[ket, bra] through one block, with the operator
    M[in, out] on the physical index of the ket."""
    ket = B if M is None else np.einsum("io,aiqc->aoqc", M, B, optimize=True)
    x = np.tensordot(l, ket, axes=([0], [0]))         # bra, i, q, c
    return np.tensordot(x, np.conj(B if bra is None else bra),
                        axes=([0, 1, 2], [0, 1, 2]))  # ket, bra


def _push_left(r, B):
    """sum B r B^dagger, r[ket, bra] on the right bond."""
    x = np.tensordot(B, r, axes=([3], [0]))           # a, i, q, bra
    return np.tensordot(x, B.conj(), axes=([1, 2, 3], [1, 2, 3]))


def _largest_modulus(action, D, start):
    """The largest modulus of the eigenvalues of a linear map on D x D
    matrices, on the invariant subspace that holds `start`."""
    x = start / max(np.linalg.norm(start), 1e-300)
    for _ in range(3):
        x = action(x)
        norm = np.linalg.norm(x)
        if norm == 0.0:
            return 0.0
        x = x / norm
    if D <= 16:
        M = np.stack([action(e.reshape(D, D)).ravel()
                      for e in np.eye(D * D, dtype=complex)], axis=1)
        return float(np.abs(np.linalg.eigvals(M)).max())
    # in units of the last norm: ARPACK stops at an absolute error of 1e-11
    op = spla.LinearOperator(
        (D * D, D * D), dtype=complex,
        matvec=lambda v: action(v.reshape(D, D)).ravel() / norm)
    w = spla.eigs(op, k=3, which="LM", v0=x.ravel(), ncv=40, tol=1e-10,
                  return_eigenvectors=False)
    return float(np.abs(w).max()) * norm


def correlation_radius(state, parity=None):
    """The factor by which the slowest connected correlator of the physical
    sites decays over the period of `state`: the largest eigenvalue below
    the leading one of the transfer matrix.

    `parity` is the diagonal of the fermion parity F of every block. The even
    operators then see the matrices X that commute with the parity P of the
    bond states, and the odd ones the matrices that anticommute with it, with
    F on every site between them. P is the fixed point of the transfer with F
    on the block and on its copy, reached from the identity, which is even."""
    D, n = len(state.s[0]), len(state.B)
    rng = np.random.default_rng(0)
    X0 = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
    squares = [s**2 for s in state.s]

    def transfer(X, kets, project):
        """X through the period, with project(X, k) at every bond k. A period
        of many sites at high T has eigenvalues far below rounding, and
        their digits are lost if the leading part comes in on the way."""
        X = project(X, 0)
        for k in range(n - 1, -1, -1):
            before = np.linalg.norm(X)
            X = np.tensordot(np.tensordot(kets[k], X, axes=([3], [0])),
                             state.B[k].conj(), axes=([1, 2, 3], [1, 2, 3]))
            X = project(X, k)
            if np.linalg.norm(X) < 1e-13 * before:   # rounding only
                X = np.zeros_like(X)
        return X

    def connected(X, k):
        return X - np.sum(squares[k] * np.diag(X)) * np.eye(len(X))
    if parity is None:
        return _largest_modulus(lambda X: transfer(X, state.B, connected),
                                D, X0)
    physical = [f[None, :, None, None] * B for f, B in zip(parity, state.B)]
    both = [f[None, None, :, None] * K for f, K in zip(parity, physical)]
    P = np.eye(D, dtype=complex)
    for _ in range(10000):
        Q = transfer(P, both, lambda X, k: X)
        Q = Q * np.sqrt(D) / np.linalg.norm(Q)
        done = np.linalg.norm(Q - P) < 1e-12 * np.sqrt(D)
        P = Q
        if done:
            break
    signs = {}                       # P at every bond

    def store(X, k):
        w, V = np.linalg.eigh((X + X.conj().T) / 2)
        signs[k] = (V * np.where(w < 0, -1.0, 1.0)) @ V.conj().T
        return signs[k]
    transfer(P, both, store)

    def even(X, k):
        X = connected(X, k)
        return (X + signs[k] @ X @ signs[k]) / 2

    def odd(X, k):
        return (X - signs[k] @ X @ signs[k]) / 2
    return max(
        _largest_modulus(lambda X: transfer(X, state.B, even), D, X0),
        _largest_modulus(lambda X: transfer(X, physical, odd), D, X0))


class State:
    """The periodic uniform state on the blocks `blocks` (`Blocks`): B[k] and
    the Schmidt values s[k] of the bond on its left. `log_norm` is the
    logarithm of <psi|psi> per period that the gates produced, and `discarded`
    the summed weight that the truncation dropped, per two blocks."""

    def __init__(self, B, s, blocks):
        self.B, self.s, self.blocks = list(B), list(s), blocks
        self.log_norm = 0.0
        self.discarded = 0.0
        self.gap = 1.0

    @classmethod
    def from_sites(cls, tensors, blocks, s=None):
        """From the tensors (left, physical, right) of the sites of one or
        more cells. `s` are the Schmidt values on the left of the first one
        when the tensors are right-canonical."""
        B = []
        for k in range(blocks.n):
            A = tensors[k * blocks.w % len(tensors)]
            for i in range(k * blocks.w + 1, (k + 1) * blocks.w):
                A = np.tensordot(A, tensors[i % len(tensors)], axes=([2], [0]))
                A = A.reshape(A.shape[0], -1, A.shape[-1])
            B.append(A[:, :, None, :].astype(complex))
        out = cls(B, [np.ones(len(A)) / np.sqrt(len(A)) for A in B], blocks)
        if s is not None:
            out.s[0] = s / np.linalg.norm(s)
        for _ in range(1 if s is not None else 2):
            out.canonicalize()
        out.log_norm = 0.0
        return out

    @classmethod
    def from_mixed_gauge(cls, AR, C, blocks):
        """From the right-canonical tensor (left, physical, right) of one
        cell and its bond matrix."""
        U, s, Vh = np.linalg.svd(C)
        A = np.einsum("ab,bpc,cd->apd", Vh, AR, Vh.conj().T, optimize=True)
        tensors, D = [], len(s)
        for d in blocks.site_dims[blocks.n_uc - 1:0:-1]:
            M = A.reshape(-1, d * A.shape[-1])
            U, x, Vh = _svd(M)
            k = max(1, int(np.count_nonzero(x > 1e-12 * x[0])))
            tensors.insert(0, Vh[:k].reshape(k, d, -1))
            A = (U[:, :k] * x[:k]).reshape(D, -1, k)
        return cls.from_sites([A] + tensors, blocks, s)

    @classmethod
    def infinite_temperature(cls, blocks):
        """The purification of the identity: each block and its ancilla
        maximally entangled."""
        return cls([(np.eye(d) / np.sqrt(d))
                    .reshape(1, d, d, 1) for d in blocks.dims],
                   [np.ones(1) for _ in blocks.dims], blocks)

    def copy(self):
        """The same state with counters of its own. The tensors are never
        changed in place."""
        return State(self.B, self.s, self.blocks)

    @property
    def maxdim(self):
        return max(len(x) for x in self.s)

    def apply(self, k, gate, cutoff, maxdim):
        """The gate, a pair of Couplings.gates, on the blocks k and k+1, with
        its truncation."""
        j = (k + 1) % len(self.B)
        BL, BR = self.B[k], self.B[j]
        a, d, q, _m = BL.shape
        _m, e, p, c = BR.shape
        gate, gram = gate
        theta = _TwoBlocks(BL * self.s[k][:, None, None, None], BR, gate)
        s, Vh, rest = _leading_svd(theta, maxdim, gram)
        x = s**2
        total = x.sum() + rest
        tail = (np.cumsum(x[::-1])[::-1] + rest) / total  # weight from i on
        keep = max(1, int(np.count_nonzero(tail > cutoff)))
        keep = min(keep, maxdim)
        dropped = float(tail[keep] if keep < len(s) else rest / total)
        s, Vh = s[:keep], Vh[:keep]
        norm = np.linalg.norm(s)
        self.B[j] = Vh.reshape(keep, e, p, c)
        self.B[k] = (_TwoBlocks(BL, BR, gate).mul(Vh.conj().T)
                     / norm).reshape(a, d, q, keep)
        self.s[j] = s / norm
        self.log_norm += np.log(total)
        self.discarded += 2 * dropped / len(self.B)

    def canonicalize(self):
        """Back to the canonical form after gates that are not unitary. The
        tensors are nearly right-canonical, so the right fixed point is
        close to the identity and its square root is well conditioned."""
        B, n = self.B, len(self.B)
        D = B[0].shape[0]

        def push_left(r):
            for x in reversed(B):
                r = _push_left(r, x)
            return r

        def push_right(l):
            for x in B:
                l = _push_right(l, x)
            return l
        lam, r, gap_r = _fixed_point(push_left, np.eye(D, dtype=np.result_type(*B)))
        roots = [_root(r)]               # of the bonds 0, n-1, ..., 1
        for x in B[:0:-1]:
            r = _push_left(r, x)
            r *= len(r) / np.trace(r).real
            roots.append(_root(r))
        roots = [roots[-k % n] for k in range(n)]
        B = [_gauge(roots[k][1], x, roots[(k + 1) % n][0])
             for k, x in enumerate(B)]
        B = [x * (np.sqrt(x.shape[0]) / np.linalg.norm(x)) for x in B]
        # l[ket, bra] = sum_k conj(..): the squared Schmidt values
        X = roots[0][0]
        l = X.T @ np.diag(self.s[0]**2) @ X.conj()
        _, l, gap_l = _fixed_point(push_right, l * (D / np.trace(l).real))
        bonds = []
        for x in B:
            bonds.append(_schmidt(l))
            l = _push_right(l, x)
        self.B = [_gauge(bonds[k][0].conj().T, x, bonds[(k + 1) % n][0])
                  for k, x in enumerate(B)]
        self.s = [s for _V, s in bonds]
        self.log_norm += np.log(lam)
        self.gap = min(self.gap, gap_r, gap_l)

    def step(self, gates, n, cutoff, maxdim, unitary):
        """n steps of the splitting."""
        last = len(SPLITTING) - 1
        for r in range(n):
            for k, (first, share) in enumerate(SPLITTING):
                if unitary and n > 1:      # merge the ends of two steps
                    if k == 0 and r > 0:
                        continue
                    if k == last and r < n - 1:
                        share = 2 * SPLITTING[0][1]
                for bond in range(first, len(self.B), 2):
                    self.apply(bond, gates[bond][share], cutoff, maxdim)
            if not unitary:
                self.canonicalize()

    def energy(self, couplings):
        """The energy of `couplings` per site."""
        value, n = 0.0, len(self.B)
        for k, h in enumerate(couplings.gate_h):
            C = np.tensordot(self.B[k], self.B[(k + 1) % n], axes=([3], [0]))
            C = np.moveaxis(C, 3, 2)                  # a i j q p c
            C = C * self.s[k].reshape(-1, 1, 1, 1, 1, 1)
            C = np.moveaxis(C, 0, 2).reshape(len(h), -1)
            value += np.sum((h.T @ C) * C.conj()) / np.sum(np.abs(C)**2)
        return complex(value / self.blocks.n_sites)

    def expectation(self, first, mats):
        """<M_0 M_1 ...> of block matrices on consecutive blocks from the
        block `first` on."""
        x = np.diag(self.s[first]**2).astype(complex)
        for i, M in enumerate(mats):
            x = _push_right(x, self.B[(first + i) % len(self.B)], M=M)
        return complex(np.trace(x))

    def entropy(self):
        """The mean entanglement entropy of the bonds between two cells."""
        p = [x[x > 0]**2 for k, x in enumerate(self.s)
             if k * self.blocks.w % self.blocks.n_uc == 0]
        return float(-sum(np.sum(x * np.log(x)) for x in p) / len(p))


def _root(r):
    """X and its inverse with r = X X^dagger."""
    w, V = np.linalg.eigh(r)
    w = np.maximum(w, 1e-14 * w[-1])
    return V * np.sqrt(w), (V / np.sqrt(w)).conj().T


def _schmidt(l):
    """(V, s) with l^T = V s^2 V^dagger, s decreasing and normalized."""
    w, V = np.linalg.eigh(l.T)
    s = np.sqrt(np.maximum(w[::-1], 0.0))
    return V[:, ::-1], s / np.linalg.norm(s)


def _gauge(L, B, R):
    x = np.tensordot(L, B, axes=([1], [0]))
    return np.tensordot(x, R, axes=([3], [0]))


class Observable:
    """The mean over the cells of a sum of operator terms, each on any
    number of sites."""

    def __init__(self, terms, blocks):
        self.cells = blocks.n_sites // blocks.n_uc
        self.terms = [blocks.place(term, cell)
                      for term, _ in anchored_terms(terms, blocks.n_uc)
                      for cell in range(self.cells)]

    def __call__(self, state):
        return sum((coef * state.expectation(first, mats)
                    for coef, first, mats in self.terms), 0j) / self.cells


def overlap_per_period(state, start, parity=None):
    """The largest |eigenvalue| of the mixed transfer matrix of two states
    over the period: |<start|state>| per period. With `parity`, the diagonal
    of the fermion parity of every block, the larger of the overlaps
    with and without it: the state of a topological superconductor is one
    of two that the parity exchanges, both of them halves of the state of
    fixed parity."""
    def radius(P):
        D, D0 = state.B[0].shape[0], start.B[0].shape[0]

        def action(x):
            for k, B in enumerate(state.B):
                x = _push_right(x, B, bra=start.B[k],
                                M=None if P is None else np.diag(P[k]))
            return x
        if D * D0 <= 36:
            M = np.stack([action(e.reshape(D, D0)).ravel()
                          for e in np.eye(D * D0, dtype=complex)], axis=1)
            return float(np.max(np.abs(np.linalg.eigvals(M))))
        rng = np.random.default_rng(0)
        v0 = rng.normal(size=D * D0) + 1j * rng.normal(size=D * D0)
        op = spla.LinearOperator(
            (D * D0, D * D0), dtype=complex,
            matvec=lambda v: action(v.reshape(D, D0)).ravel())
        w = spla.eigs(op, k=2, which="LM", v0=v0, tol=1e-10,
                      ncv=min(D * D0, 24), return_eigenvectors=False)
        return float(np.max(np.abs(w)))
    value = radius(None)
    if parity is not None:
        value = max(value, radius(parity))
    return value
