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
- A coupling that would need large blocks acts on smaller ones instead. One
  of its two blocks is moved next to the other by swaps (Stoudenmire and
  White, New J. Phys. 12, 055026 (2010)), with the sign of the exchange of
  two fermions, which takes the place of the Jordan-Wigner string. The
  splitting is then the composition of one product over all the couplings and
  the same product in the opposite order, with the coefficients that follow
  from those of S6 (`COMPOSITION`).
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
from .sites.base import is_fermionic


# The gates of one step as (parity of the first block, share of the step).
_BM_A = (0.0792036964311957, 0.353172906049774, -0.0420650803577195)
_BM_B = (0.209515106613362, -0.143851773179818)


def _splitting():
    a = list(_BM_A) + [1.0 - 2.0 * sum(_BM_A)]
    b = list(_BM_B) + [0.5 - sum(_BM_B)]
    half = [x for k in range(3) for x in ((0, a[k]), (1, b[k]))]
    return half + [(0, a[3])] + half[::-1]


def _composition():
    """The shares x_1, ..., x_12 of the composition
    G(x_12) G*(x_11) ... G(x_2) G*(x_1) of a product G of any number of
    exponentials and G*, the same one in the opposite order. With two
    exponentials it is SPLITTING, whose shares are x_1, x_1 + x_2, ..., and the
    conditions of the order do not depend on their number (R. I. McLachlan,
    SIAM J. Sci. Comput. 16, 151 (1995))."""
    out, x = [], 0.0
    for _, share in _splitting()[:-1]:
        x = share - x
        out.append(x)
    return out


SPLITTING = _splitting()
COMPOSITION = _composition()
# The largest substep, as substep * (spread of the levels of a two-block
# term of H). The error of the splitting is then below 1e-7 per unit of time
# times that spread; see tests/test_holes_2026_12_25_infnh.py.
MAX_ANGLE = 0.8
# The largest block: a gate acts on its square.
MAX_BLOCK_DIM = 64
# Above this block dimension the couplings take swaps of smaller blocks where
# they can.
NEAR_BLOCK_DIM = 16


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


def is_hermitian(terms, sites_uc, n_uc, tol=1e-10):
    """Whether the sum of the terms over all the cells is Hermitian, read off
    matrix elements between random product states on the sites that the terms
    reach."""
    rng = np.random.default_rng(0)
    terms = anchored_terms(terms, n_uc)
    n_sites = max([1] + [last for _, last in terms])
    parts = [term_on_window(term, sites_uc, n_uc, last)
             for term, last in terms]
    for _ in range(3):
        pairs = []
        for p in range(n_sites):
            d = sites_uc.dim(p % n_uc + 1)
            u, v = rng.normal(size=(2, d)) + 1j * rng.normal(size=(2, d))
            pairs.append((u.conj() / np.vdot(u, v), v))
        diff = scale = 0.0
        for coef, mats in parts:
            x, y = coef, np.conj(coef)
            for (u, v), M in zip(pairs, mats):
                x, y = x * (u @ M @ v), y * (u @ M.conj().T @ v)
            diff, scale = diff + x - y, max(scale, abs(x), abs(y))
        if abs(diff) > tol * scale:
            return False
    return True


class Blocks:
    """The period cut into blocks of w sites: `n` blocks, an even number, on
    `n_sites` sites, the smallest number that is whole periods of the state
    too and that has at least `least` blocks. `period` is the number of sites
    after which the state repeats, a multiple of the cell, and the cell itself
    by default. A state that breaks the translation by one cell has a longer
    one."""

    def __init__(self, sites_uc, n_uc, w=1, least=2, period=None):
        self.sites_uc, self.n_uc, self.w = sites_uc, n_uc, w
        self.period = n_uc if period is None else period
        self.n_sites = math.lcm(self.period, 2 * w)
        self.n_sites *= -(-least * w // self.n_sites)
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


def _touched(terms, n_uc, w):
    """(most blocks of w sites that one term acts on, the largest distance of
    two of them), over the terms moved to any cell."""
    most = far = 1
    for term, _ in anchored_terms(terms, n_uc):
        for c in range(math.lcm(n_uc, w) // n_uc):
            k = {(f[1] + c * n_uc) // w for f in term[1:]} or {0}
            most, far = max(most, len(k)), max(far, max(k) - min(k))
    return most, far


def blocks_for(terms, sites_uc, n_uc, period=None):
    """The Blocks on which the evolution under `terms` runs, for a state with
    the given `period` in sites (one cell by default): the smallest ones
    that hold every coupling on two neighbors, or, where these have more
    than NEAR_BLOCK_DIM states, the smallest ones where every term acts on at
    most two blocks, at any distance."""
    d = max(sites_uc.dim(p + 1) for p in range(n_uc))

    def smallest(fits, bound):
        w = 1
        while w == 1 or w * math.log(d) <= math.log(bound) + 1e-9:
            if fits(w):
                return w
            w += 1
        return None

    def near(w):
        return blocks_fit(terms, n_uc, w)
    w = smallest(near, NEAR_BLOCK_DIM)
    if w is None:
        w = smallest(lambda w: _touched(terms, n_uc, w)[0] <= 2,
                     MAX_BLOCK_DIM)
        if w is not None:
            return Blocks(sites_uc, n_uc, w, _touched(terms, n_uc, w)[1] + 1,
                          period)
        w = smallest(near, MAX_BLOCK_DIM)
    if w is None:
        raise NotImplementedError(
            "the evolution of an infinite chain puts every term of H on two "
            "blocks of at most {} states each, and one of the terms acts on "
            "sites that are too far apart for this".format(MAX_BLOCK_DIM))
    return Blocks(sites_uc, n_uc, w, period=period)


def runs_on(terms, blocks):
    """Whether the evolution under `terms` can run on `blocks`."""
    most, far = _touched(terms, blocks.n_uc, blocks.w)
    return (blocks_fit(terms, blocks.n_uc, blocks.w)
            or (most <= 2 and far < blocks.n))


class Couplings:
    """H = sum over the cells of its terms, as one matrix `pairs[k, r]` on the
    blocks k and k+r of the period, r >= 1: the terms that act on the two, and
    for r = 1 half of those inside each of them. A term can touch any number
    of sites of its two blocks. The blocks are `blocks`, by default those of
    `blocks_for` with the terms of `also` too, for a state of the given
    `period`."""

    def __init__(self, terms, sites_uc, n_uc, blocks=None, also=(),
                 period=None):
        if blocks is None:
            blocks = blocks_for(list(terms) + list(also), sites_uc, n_uc,
                                period)
        elif not runs_on(terms, blocks):
            raise ValueError("a coupling does not fit on the blocks")
        self.terms, self.blocks = terms, blocks
        dims, n = blocks.dims, blocks.n
        self.pairs = {}
        self.sign = None         # of the exchange of two blocks
        if not blocks_fit(terms, n_uc, blocks.w):
            try:
                self.sign = blocks.diagonals("F")
            except (KeyError, ValueError):     # no fermionic site
                self.sign = [np.ones(d) for d in dims]

        def add(k, r, M):
            k = k % n
            shape = (dims[k] * dims[(k + r) % n],) * 2
            if (k, r) not in self.pairs:
                self.pairs[k, r] = np.zeros(shape, dtype=complex)
            self.pairs[k, r] += M
        for term, _ in anchored_terms(terms, n_uc):
            for cell in range(blocks.n_sites // n_uc):
                coef, k, mats = blocks.place(term, cell)
                # the string between the two blocks is in the swaps
                on = {(f[1] + cell * n_uc) // blocks.w for f in term[1:]}
                r = max(on) - min(on) if on else 0
                if r:
                    add(k, r, coef * np.kron(mats[0], mats[-1]))
                else:
                    left, right = (k - 1) % n, (k + 1) % n
                    add(k, 1, np.kron(0.5 * coef * mats[0],
                                      np.eye(dims[right])))
                    add(left, 1, np.kron(np.eye(dims[left]),
                                         0.5 * coef * mats[0]))
        if not any(np.any(x.imag) for x in self.pairs.values()):
            # real gates in imaginary time, and a thermal state in float64
            self.pairs = {k: x.real for k, x in self.pairs.items()}
        self.hermitian = all(
            np.linalg.norm(x - x.conj().T, 2)
            <= 1e-12 * max(np.linalg.norm(x, 2), 1e-300)
            for x in self.pairs.values())
        # the spread of the levels: a constant in H is only a phase
        spread = np.zeros(n)
        for (k, _r), x in self.pairs.items():
            spread[k] += 2.0 * float(np.linalg.norm(
                x - np.trace(x) / len(x) * np.eye(len(x)), 2))
        self.spread = float(spread.max())

    def substeps(self, dt):
        return max(1, int(np.ceil(abs(dt) * self.spread / MAX_ANGLE)))

    def gates(self, z):
        """What `State.step` applies for exp(z H): one dict per pair of
        neighboring blocks, exp(z x share x h) for every share of the
        splitting, or the list of `_swap_steps`."""
        if self.sign is not None:
            return self._swap_steps(z)
        shares = {share for _, share in SPLITTING}
        shares.add(2 * SPLITTING[0][1])  # two steps in a row, merged
        n = self.blocks.n
        out, done = [], []
        for k in range(n):
            h = self.pairs.get((k, 1))
            if h is None:
                h = np.zeros((self.blocks.dims[k]
                              * self.blocks.dims[(k + 1) % n],) * 2)
            same = [j for j in range(k) if h.shape == done[j].shape
                    and np.array_equal(h, done[j])]
            done.append(h)
            out.append(out[same[0]] if same else self._exponentials(
                h, z, shares))
        return out

    def _exponentials(self, h, z, shares):
        """{x: (gate, gate gate^dagger)} with gate = exp(z x h)"""
        if self.hermitian:
            e, V = np.linalg.eigh(h)
            return {x: ((V * np.exp(z * x * e)) @ V.conj().T,
                        (V * np.exp(2 * np.real(z) * x * e)) @ V.conj().T)
                    for x in shares}
        gates = {x: sla.expm(z * x * h) for x in shares}
        return {x: (g, g @ g.conj().T) for x, g in gates.items()}

    def _swap_steps(self, z):
        """[(bond, gate, whether the two blocks change places after it)] of
        one step. Block k visits k+1, k+2, ... in turn, with the gate of the
        pair where they meet, and goes back."""
        n, dims = self.blocks.n, self.blocks.dims
        product = []        # ("gate", bond, pair) and ("swap", bond, pair)
        for k in range(n):
            far = max((r for j, r in self.pairs if j == k), default=0)
            for r in range(1, far + 1):
                if (k, r) in self.pairs:
                    product.append(("gate", (k + r - 1) % n, (k, r)))
                if r < far:
                    product.append(("swap", (k + r - 1) % n, (k, r)))
            for r in range(far - 1, 0, -1):
                product.append(("swap", (k + r - 1) % n, (k, r)))
        todo = []           # (kind, bond, pair, share)
        for i, x in enumerate(COMPOSITION):
            for kind, bond, pair in (product if i % 2 else product[::-1]):
                last = todo[-1] if todo else None
                if last and last[0] == kind and last[2] == pair:
                    todo.pop()
                    if kind == "gate":
                        todo.append((kind, bond, pair, last[3] + x))
                else:
                    todo.append((kind, bond, pair, x))
        shares = {}
        for kind, _bond, pair, x in todo:
            if kind == "gate":
                shares.setdefault(pair, set()).add(x)
        table = {pair: self._exponentials(self.pairs[pair], z, xs)
                 for pair, xs in shares.items()}

        def turned(M, d, e):
            """M on the blocks (d, e) for the order (e, d)"""
            return M.reshape(d, e, d, e).transpose(1, 0, 3, 2).reshape(
                (d * e,) * 2)
        steps, crossed = [], {}         # block k on the right of k + r
        for kind, bond, (k, r), x in todo:
            d, e = dims[k], dims[(k + r) % n]
            before = crossed.get((k, r), False)
            if kind == "swap":
                crossed[k, r] = not before
                M = np.diag(1.0 - 0.5 * np.outer(
                    1 - self.sign[k], 1 - self.sign[(k + r) % n]).ravel())
            else:
                M = table[k, r][x][0]
            if steps and steps[-1][0] == bond and steps[-1][1] == (k, r):
                # one update for a gate and the swap next to it
                first = steps.pop()
                before, M = first[3], first[2] @ (
                    turned(M, d, e) if first[3] else M)
            elif before:
                M = turned(M, d, e)
            steps.append((bond, (k, r), M, before, crossed.get((k, r), False)))
        return [(bond, (M, M @ M.conj().T), before != after)
                for bond, _pair, M, before, after in steps]

    def energy(self, state):
        """The energy per site"""
        return Observable(self.terms, self.blocks)(state) / self.blocks.n_uc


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

    def swapped(self):
        """The matrix M'[a u p, o q c] of the two blocks, each with its
        ancilla, in the other order."""
        x = self.dense().reshape(self.a, self.d, self.q, self.e, self.p,
                                 self.c).transpose(0, 3, 4, 1, 2, 5)
        return _Dense(x.reshape(self.a * self.e * self.p, -1))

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


class _Dense:
    """A matrix with the methods of _TwoBlocks"""

    def __init__(self, M):
        self.M, self.shape, self.dtype = M, M.shape, M.dtype

    def dense(self):
        return self.M

    def mul(self, X):
        return self.M @ X

    def dagger_mul(self, Y):
        return self.M.conj().T @ Y

    def norm2(self, _gram):
        return float(np.linalg.norm(self.M)**2)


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


# Two eigenvalues of a transfer matrix that differ by less than this,
# relative to their size, differ by rounding only.
ROUNDING_GAP = 1e-12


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
            ws, V = np.linalg.eig(M)
        else:
            op = spla.LinearOperator(
                (D * D, D * D), dtype=complex,
                matvec=lambda v: action(v.reshape(D, D)).ravel())
            ws, V = spla.eigs(op, k=2, which="LM", v0=x.ravel(), tol=1e-13)
        # The spectral radius of a positive map is itself an eigenvalue. A
        # uniform state of half-integer spins has its negative too, since its
        # bonds alternate between integer and half-integer spin.
        k, second = np.argsort(-np.abs(ws))[:2]
        if ws[second].real > ws[k].real:
            k, second = second, k
        gap = float(abs(1 - ws[second] / ws[k]))
        # Below the rounding of the eigenvalues any combination of the two
        # vectors is a solution, and the products have the one of the state.
        if gap > ROUNDING_GAP:
            w, x = ws[k], V[:, k].reshape(D, D)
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


# The leading eigenvalue of the transfer with the string is one within this
# in a state of definite fermion parity.
BROKEN = 1e-6


def correlation_radius(state, parity=None):
    """The factor by which the slowest connected correlator of the physical
    sites decays over the period of `state`: the largest eigenvalue below
    the leading one of the transfer matrix.

    `parity` is the diagonal of the fermion parity F of every block. In a
    pure state of definite parity F is a gauge transformation, F B = P B P with
    P the parity of the bond states, so the transfer with the string has the
    eigenvalues of the one without it. In one that breaks the parity (a
    topological superconductor) the leading one with the string is below one,
    and the odd correlators decay with it.

    In a purified state, which has a copy of the block, the string acts on the
    block only. The even operators then see the matrices X that commute with P,
    and the odd ones the matrices that anticommute with it, with F on every
    site between them. P is the fixed point of the transfer with F on the block
    and on its copy, reached from the identity, which is even."""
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
    pure = all(B.shape[2] == 1 for B in state.B)
    if parity is None or pure:
        radius = _largest_modulus(
            lambda X: transfer(X, state.B, connected), D, X0)
    if parity is None:
        return radius
    physical = [f[None, :, None, None] * B for f, B in zip(parity, state.B)]
    if pure:
        string = _largest_modulus(
            lambda X: transfer(X, physical, lambda X, k: X), D, X0)
        return max(radius, string) if string < 1.0 - BROKEN else radius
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
    def from_sites(cls, tensors, blocks, s=None, rho=None):
        """From the tensors (left, physical, right) of the sites of one or
        more cells. `s` are the Schmidt values on the left of the first one
        when the tensors are right-canonical, and `rho` [ket, bra] is the
        density matrix of that bond when they are left-canonical."""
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
        if s is None:
            out.canonicalize(rho)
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

    @classmethod
    def superposition(cls, parts):
        """The block-diagonal state of `parts`, a list of (weight, State) on
        the same blocks: its averages are the weighted means."""
        if len(parts) == 1:
            return parts[0][1]
        states, B = [x for _p, x in parts], []
        for k in range(len(states[0].B)):
            each = [x.B[k] for x in states]
            _l, d, q, _r = each[0].shape
            out = np.zeros((sum(b.shape[0] for b in each), d, q,
                            sum(b.shape[3] for b in each)), dtype=complex)
            i = j = 0
            for b in each:
                out[i:i + b.shape[0], :, :, j:j + b.shape[3]] = b
                i, j = i + b.shape[0], j + b.shape[3]
            B.append(out)
        return cls(B, [np.concatenate([np.sqrt(p) * x.s[k] for p, x in parts])
                       for k in range(len(B))], states[0].blocks)

    @classmethod
    def random(cls, blocks, D):
        """A random state of bond dimension D, with no symmetry"""
        rng = np.random.default_rng()
        B = [rng.normal(size=(D, d, 1, D)) + 1j * rng.normal(size=(D, d, 1, D))
             for d in blocks.dims]
        out = cls(B, [np.ones(D) / np.sqrt(D) for _ in B], blocks)
        out.canonicalize()
        out.canonicalize()
        out.log_norm = 0.0
        return out

    def regrouped(self, blocks):
        """The same pure state on other blocks."""
        if blocks.w == self.blocks.w and blocks.n == self.blocks.n:
            return self.copy()
        sites = self.on_sites()
        return State.from_sites([B[:, :, 0, :] for B in sites.B], blocks,
                                sites.s[0])

    def copy(self):
        """The same state with counters of its own. The tensors are never
        changed in place."""
        return State(self.B, self.s, self.blocks)

    def on_sites(self):
        """The same state on blocks of one site."""
        b = self.blocks
        if b.w == 1:
            return self
        out = State([], [], Blocks(b.sites_uc, b.n_uc, 1, b.n_sites,
                                   b.period))
        for k, (B, s) in enumerate(zip(self.B, self.s)):
            dims, rest = b.site_dims[k * b.w:(k + 1) * b.w], B
            tensors, values = [], []
            for i in range(b.w - 1, 0, -1):
                D, _d, q, c = rest.shape
                d = dims[i]
                e = 1 if q == 1 else d       # a pure state has no copy
                M = rest.reshape(D, -1, d, q // e, e, c).transpose(
                    0, 1, 3, 2, 4, 5)        # left, i.., q.., i, q, right
                left = M.shape[:3]
                M = M.reshape(-1, d * e * c)
                scale = np.repeat(s, left[1] * left[2])[:, None]
                _, x, Vh = _svd(scale * M)
                m = max(1, int(np.count_nonzero(x > 1e-14 * x[0])))
                tensors.insert(0, Vh[:m].reshape(m, d, e, c))
                values.insert(0, x[:m] / np.linalg.norm(x[:m]))
                rest = (M @ Vh[:m].conj().T).reshape(left + (m,))
            out.B += [rest] + tensors
            out.s += [s] + values
        return out

    @property
    def maxdim(self):
        return max(len(x) for x in self.s)

    def apply(self, k, gate, cutoff, maxdim, swap=False):
        """The gate, a pair of Couplings.gates, on the blocks k and k+1, with
        its truncation. With `swap` the two blocks change places after it."""
        j = (k + 1) % len(self.B)
        BL, BR = self.B[k], self.B[j]
        a, d, q, _m = BL.shape
        _m, e, p, c = BR.shape
        gate, gram = gate
        bare = _TwoBlocks(BL, BR, gate)
        if swap:
            bare = bare.swapped()
            (d, q), (e, p) = (e, p), (d, q)
            theta = _Dense(np.repeat(self.s[k], d * q)[:, None] * bare.M)
        else:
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
        self.B[k] = (bare.mul(Vh.conj().T) / norm).reshape(a, d, q, keep)
        self.s[j] = s / norm
        self.log_norm += np.log(total)
        self.discarded += 2 * dropped / len(self.B)

    def canonicalize(self, r0=None):
        """Back to the canonical form after gates that are not unitary. The
        tensors are nearly right-canonical, so the right fixed point is
        close to the identity and its square root is well conditioned.
        `r0` is a guess of it for other tensors."""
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
        if r0 is None:
            r0 = np.eye(D, dtype=np.result_type(*B))
        lam, r, gap_r = _fixed_point(push_left, r0)
        roots = [_root(r)]               # of the bonds 0, n-1, ..., 1
        # the factors that make each tensor right-canonical. Its norm does
        # not tell them where r has directions of no weight.
        scales = []
        for x in B[:0:-1]:
            r = _push_left(r, x)
            scales.append(len(r) / np.trace(r).real)
            r *= scales[-1]
            roots.append(_root(r))
        scales = [1 / (lam * np.prod(scales))] + scales[::-1]
        roots = [roots[-k % n] for k in range(n)]
        B = [_gauge(roots[k][1], x, roots[(k + 1) % n][0])
             for k, x in enumerate(B)]
        B = [np.sqrt(c) * x for c, x in zip(scales, B)]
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
        """n steps of the splitting, with the gates of Couplings.gates."""
        last = len(SPLITTING) - 1
        for r in range(n):
            if not isinstance(gates[0], dict):
                for bond, gate, swap in gates:
                    self.apply(bond, gate, cutoff, maxdim, swap)
                if not unitary:
                    self.canonicalize()
                continue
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


def split_cell(A, dims):
    """The left-canonical tensors of the sites, with the dimensions `dims`,
    of the left-canonical tensor (left, physical, right) of a grouped cell."""
    out = []
    for d in dims[:-1]:
        U, s, Vh = _svd(A.reshape(A.shape[0] * d, -1))
        k = max(1, int(np.count_nonzero(s > 1e-12 * s[0])))
        out.append(U[:, :k].reshape(A.shape[0], d, k))
        A = (s[:k, None] * Vh[:k]).reshape(k, -1, A.shape[2])
    return out + [A]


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
    number of sites. `by_cell` gives its value on each cell of the period of
    the state."""

    def __init__(self, terms, blocks):
        self.cells = blocks.n_sites // blocks.n_uc
        self.terms = [blocks.place(term, cell)
                      for term, _ in anchored_terms(terms, blocks.n_uc)
                      for cell in range(self.cells)]

    def by_cell(self, state):
        b, out = state.blocks, np.zeros(self.cells, dtype=complex)
        for i, (coef, first, mats) in enumerate(self.terms):
            out[i % self.cells] += coef * state.expectation(first, mats)
        return out[:b.period // b.n_uc]

    def __call__(self, state):
        return sum((coef * state.expectation(first, mats)
                    for coef, first, mats in self.terms), 0j) / self.cells


# The sum of a structure factor ends where the connected correlator is this
# small against its value on one site, or at this distance.
SUM_TOL = 1e-12
# It also ends where, below this, the correlator has not decayed for 20
# periods: this is the error of the solved state and no correlation.
SUM_FLOOR = 1e-8
SUM_SITES = 100000


def structure_factor(state, name, qs, sites=None):
    """(S(q), converged) of the operator `name` of the sites, for the q of
    `qs` in radians per site, on a state with blocks of one site:

        S(q) = 1/L sum_{ij} e^{i q (j-i)} (<A_i^dagger A_j> - <A_i>^* <A_j>)

    over the L sites that have the operator, with the Jordan-Wigner string between
    two fermionic operators. The site i runs over the whole period of the state,
    which can be longer than the cell. The sum over the distance runs until the
    correlator has decayed. `sites` are the sites of the cell from which the
    operator is read, those of the state by default."""
    blocks, n = state.blocks, state.blocks.n
    kinds = [(sites or blocks.sites_uc).site_type(p % blocks.n_uc + 1) for p in range(n)]
    A, held = [], []
    for t in kinds:                          # zero on a site without it
        try:
            A.append(np.asarray(t.matrix(name), dtype=complex))
        except (KeyError, ValueError):
            A.append(np.zeros((len(t.matrix("Id")),) * 2, dtype=complex))
        held.append(bool(np.any(A[-1])))
    ferm = is_fermionic(name)
    F = [np.asarray(t.matrix("F")) if ferm else None for t in kinds]
    means = [0.0 if ferm else state.expectation(k, [A[k]]) for k in range(n)]
    qs = np.asarray(qs, dtype=float)
    S, converged = np.zeros(len(qs)), True
    rho = [np.diag(x**2).astype(complex) for x in state.s]
    for p in range(blocks.period):
        if not held[p]:
            continue
        adj = A[p].conj().T                  # M[in, out] of the adjoint
        on_site = np.real(state.expectation(p, [A[p] @ adj])
                          - abs(means[p])**2)
        S += on_site
        x = _push_right(rho[p], state.B[p], M=F[p] @ adj if ferm else adj)
        small, r, past = 0, 0, []
        scale = max(abs(on_site), np.linalg.norm(A[p])**2 * 1e-3, 1e-300)
        while small < n:                     # a whole period below the bound
            r += 1
            k = (p + r) % n
            if not ferm:
                x = x - np.trace(x) * rho[k]
            c = np.trace(_push_right(x, state.B[k], M=A[k]))
            S += 2.0 * np.real(np.exp(1j * qs * r) * c)
            size = np.linalg.norm(x) / scale
            small = small + 1 if size < SUM_TOL else 0
            if k == p:
                past.append(size)
                if len(past) > 20 and SUM_FLOOR > size > 0.9 * past[-21]:
                    break
            if r >= SUM_SITES:
                converged = False
                break
            x = _push_right(x, state.B[k], M=F[k])
    return S / sum(held[p] for p in range(blocks.period)), converged


def counting(state, projectors, first, n):
    """{value: probability} of the sum of one operator per site over the n
    sites from `first` on, on a state with blocks of one site, with
    `projectors[p]` the list of (eigenvalue, projector) of site p of the
    cell."""
    parts = {0.0: np.diag(state.s[first]**2).astype(complex)}
    for j in range(first, first + n):
        out = {}
        for m, x in parts.items():
            for value, P in projectors[j % state.blocks.n_uc]:
                y = _push_right(x, state.B[j % len(state.B)], M=P)
                key = round(m + value, 8) + 0.0
                out[key] = out[key] + y if key in out else y
        parts = out
    return {m: float(np.trace(x).real) for m, x in parts.items()}


def density_matrix(state, first, n):
    """<a|rho|b> of the n blocks from the block `first` on, the state of the
    first one the slowest index."""
    x = np.diag(state.s[first]).astype(complex)[:, None, None, :]
    for i in range(n):                       # left, a, ancillas, right
        x = np.tensordot(x, state.B[(first + i) % len(state.B)],
                         axes=([3], [0]))    # left, a, y, i, q, right
        l, a, y, d, q, D = x.shape
        x = x.transpose(0, 2, 4, 1, 3, 5).reshape(l * y * q, a * d, D)
        # the left bond and the ancillas of the sites so far as one index,
        # cut to its rank
        m = x.reshape(len(x), -1)
        if m.shape[0] > m.shape[1]:
            m = np.linalg.qr(m, mode="r")
        x = m.reshape(1, m.shape[0], a * d, D).transpose(0, 2, 1, 3)
    x = x[0].reshape(x.shape[1], -1)
    rho = x @ x.conj().T
    return rho / np.trace(rho).real


def pair_density_matrix(state, first, distance):
    """<a b|rho|a' b'> of the site `first` and of the one `distance` > 0 sites
    to its right, as (d, d', d, d'), on a state with blocks of one site. The
    sites between them are traced out. An element that changes the fermion
    parity of the first site has F on each of them, the Jordan-Wigner string of
    the operator that it is the average of."""
    n, last = len(state.B), first + distance
    F = state.blocks.diagonals("F")
    d, d2 = len(F[first % n]), len(F[last % n])
    start = np.diag(state.s[first % n]**2).astype(complex)
    rho = np.zeros((d, d2, d, d2), dtype=complex)

    def unit(size, a, b):                    # |psi_b><psi_a| of rho[a, b]
        M = np.zeros((size, size))
        M[a, b] = 1.0
        return M
    for a in range(d):
        for b in range(d):
            x = _push_right(start, state.B[first % n], M=unit(d, a, b))
            odd = F[first % n][a] * F[first % n][b] < 0
            for k in range(first + 1, last):
                x = _push_right(x, state.B[k % n],
                                M=np.diag(F[k % n]) if odd else None)
            B = state.B[last % n]
            y = np.tensordot(x, B, axes=([0], [0]))          # bra, a', q, c
            rho[a, :, b, :] = np.tensordot(y, B.conj(),
                                           axes=([0, 2, 3], [0, 2, 3]))
    return rho / np.einsum("abab", rho).real


def even_part(rho, parity):
    """A density matrix without the elements between states of different
    fermion parity, `parity` the +1 or -1 of each state. They are zero in every
    state of fermions, and the MPS of a topological superconductor, which is one
    of the two states that the parity exchanges, has them."""
    return np.where(np.multiply.outer(parity, parity) > 0, rho, 0.0)


def string_correlator(state, first, A, strings, B, distance):
    """<A_i prod_k U_k B_j> of the site i = `first` and of the site j that is
    `distance` > 0 sites to its right, with `strings[p]` the matrix U on the
    sites p between them (p in the cell), on a state with blocks of one site."""
    n, n_uc = len(state.B), state.blocks.n_uc
    mats = [A] + [strings[k % n_uc] for k in range(first + 1, first + distance)]
    x = np.diag(state.s[first % n]**2).astype(complex)
    for k, M in enumerate(mats + [B]):
        x = _push_right(x, state.B[(first + k) % n], M=M)
    return complex(np.trace(x))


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


# The random starts of lowest_state(), their bond dimension, their largest number
# of steps, and how much the density matrix of a block may still move at its end
STARTS = 12
START_DIM = 8
START_STEPS = 60
MOVED_TOL = 1e-2


def lowest_state(couplings, maxdim, cutoff, tol, max_steps):
    """(state, energy per site, change, converged): the state that
    exp(-tau H) leaves at large tau from a random one. For any H, Hermitian
    or not, it is the right eigenstate with the lowest real part of the
    energy. The energy is <psi|H|psi> per site, and `change` is how much it
    moved in the last third of the evolution, which ends when this is below
    `tol` in units of the largest term of H and the state itself is still.

    A uniform state does not leave a false vacuum, since the overlap of two
    uniform states vanishes: an Ising chain in a small longitudinal field ended
    in the wrong one of its two ordered states in half of the calls. Each start
    chooses one within some 20 steps, like a coin, so STARTS random states
    evolve at a small bond dimension first, and the one with the lowest real
    part goes on."""
    unit = max(couplings.spread, 1e-300)
    gates = couplings.gates(-MAX_ANGLE / unit)

    def evolve(state, maxdim, tol, max_steps):
        done, chunk, energy, rho = 0, 10, None, None
        while True:
            state.discarded = 0.0
            state.step(gates, chunk, cutoff, maxdim, False)
            done += chunk
            last, energy = energy, couplings.energy(state)
            before, rho = rho, density_matrix(state, 0, 1)
            change = np.inf if last is None else abs(energy - last)
            # the energy of two states with one real part is conserved while
            # they turn into each other, so the state has to be still too
            still = (before is not None
                     and np.max(np.abs(rho - before)) < MOVED_TOL)
            settled = bool(change <= tol * unit and still)
            if settled or done >= max_steps:
                break
            chunk = max(10, min(done // 2, max_steps - done))
        state.discarded /= chunk
        return state, energy, change, settled

    first = [evolve(State.random(couplings.blocks, min(4, maxdim)),
                    min(START_DIM, maxdim), max(tol, 1e-4),
                    min(START_STEPS, max_steps)) for _ in range(STARTS)]
    best = min(first, key=lambda x: np.real(x[1]))[0]
    return evolve(best, maxdim, tol, max_steps)
