"""Time evolution of a uniform infinite chain by iTEBD, in real time (a
global quench) and in imaginary time (a thermal state).

The chain is cut into blocks of b unit cells, b the reach of the couplings
in cells, so that H is a sum of terms on two neighboring blocks. The state
is a period of two blocks A and B,

    ... s_A B_A s_B B_B s_A B_A ...,

B_A and B_B right-canonical, with the tensor layout (left, physical,
ancilla, right), and s_X the Schmidt values of the bond on the left of X.
The ancilla has dimension 1 for a pure state. A thermal state is purified
with a copy of the block as its ancilla, which no gate touches.

- exp(-i dt H) is the symmetric fourth-order splitting S6 of Blanes and
  Moan, J. Comput. Appl. Math. 142, 313 (2002), between the gates on the
  AB bonds and those on the BA bonds. The gates themselves are exact, so the
  errors are the splitting and the truncation.
- The update of a bond is that of Hastings, J. Math. Phys. 50, 095207
  (2009), with no division by a Schmidt value.
- A gate that is not unitary (imaginary time, a non-Hermitian H) spoils the
  canonical form, which is restored after every step (`_State.canonicalize`).

Site matrices follow the package's layout M[in, out], the transpose of the
matrix of the operator. So a Hamiltonian matrix here is H^T, and
exp(-i dt H)^T = exp(-i dt H^T) is the gate in the same layout.
"""

import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla

from . import idmrg


# The gates of one step as (bond, share of the step): bond 0 is AB, 1 is BA.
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
    """[(term, cells)]: every term moved by whole cells so that its leftmost
    site is in cell 0, and the number of cells it reaches over."""
    out = []
    for term in terms:
        sites = [f[1] for f in term[1:] if f[0] != "Id"]
        if not sites:
            out.append(([term[0]], 1))
            continue
        shift = (min(sites) // n_uc) * n_uc
        out.append(([term[0]] + [[f[0], f[1] - shift] for f in term[1:]
                                 if f[0] != "Id"],
                    (max(sites) - shift) // n_uc + 1))
    return out


class Couplings:
    """H = sum over the cells of its terms, as one matrix `gate_h` on two
    neighboring blocks of `b` cells: the terms that cross between the blocks
    and half of those inside each of them. The sum of gate_h over all the
    pairs of neighboring blocks is H. A term can touch any number of sites.
    `b` is the smallest number of cells of a block to take."""

    def __init__(self, terms, sites_uc, n_uc, b=1):
        terms = anchored_terms(terms, n_uc)
        self.sites_uc, self.n_uc = sites_uc, n_uc
        self.b = b = max([b] + [cells - 1 for _, cells in terms])
        d_cell = int(np.prod([sites_uc.dim(p + 1) for p in range(n_uc)]))
        self.d = d = d_cell**b
        if d > MAX_BLOCK_DIM:
            raise NotImplementedError(
                "the evolution of an infinite chain groups the sites that a "
                "coupling spans into one block of at most {} states, and "
                "this H needs {}: take a smaller unit cell or a shorter "
                "range".format(MAX_BLOCK_DIM, d))
        n_block = n_uc * b
        h = np.zeros((d * d, d * d), dtype=complex)
        for term, cells in terms:
            for c in range(b):          # the copies that start in block 0
                moved = [term[0]] + [[f[0], f[1] + c * n_uc]
                                     for f in term[1:]]
                coef, mats = term_on_window(moved, sites_uc, n_uc,
                                            2 * n_block)
                if c + cells > b:
                    h += coef * _kron(mats)
                else:
                    inner = 0.5 * coef * _kron(mats[:n_block])
                    h += np.kron(inner, np.eye(d))
                    h += np.kron(np.eye(d), inner)
        self.gate_h = h
        scale = np.linalg.norm(h, 2)
        self.hermitian = bool(
            np.linalg.norm(h - h.conj().T, 2) <= 1e-12 * max(scale, 1e-300))
        # the spread of the levels: a constant in H is only a phase
        shifted = h - np.trace(h) / len(h) * np.eye(len(h))
        self.spread = 2.0 * float(np.linalg.norm(shifted, 2))

    def substeps(self, dt, angle=MAX_ANGLE):
        return max(1, int(np.ceil(abs(dt) * self.spread / angle)))

    def gates(self, z):
        """exp(z x share x gate_h) for every share of the splitting."""
        shares = {share for _, share in SPLITTING}
        shares.add(2 * SPLITTING[0][1])  # two steps in a row, merged
        if self.hermitian:
            e, V = np.linalg.eigh(self.gate_h)
            return {x: (V * np.exp(z * x * e)) @ V.conj().T for x in shares}
        return {x: sla.expm(z * x * self.gate_h) for x in shares}


def _svd(M):
    try:
        return np.linalg.svd(M, full_matrices=False)
    except np.linalg.LinAlgError:
        return sla.svd(M, full_matrices=False, lapack_driver="gesvd")


def _fixed_point(action, x0):
    """(eigenvalue, eigenvector) of largest modulus of a completely positive
    map on D x D matrices, from the guess x0, made Hermitian with trace D."""
    D = len(x0)
    # Products from the guess first, at every D. A chain that orders at T = 0
    # has two leading eigenvalues equal to rounding at low T. The products
    # keep the symmetry of the thermal state, an eigensolver returns any
    # mixture of the two eigenvectors.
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
            k = int(np.argmax(np.abs(w)))
            w, x = w[k], V[:, k].reshape(D, D)
        else:
            op = spla.LinearOperator(
                (D * D, D * D), dtype=complex,
                matvec=lambda v: action(v.reshape(D, D)).ravel())
            w, V = spla.eigs(op, k=1, which="LM", v0=x.ravel(), tol=1e-13)
            w, x = w[0], V[:, 0].reshape(D, D)
    x = x * np.exp(-1j * np.angle(np.trace(x)))
    x = (x + x.conj().T) / 2
    return float(np.real(w)), x * (D / np.trace(x).real)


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


class State:
    """The period-two uniform state: B[k] and the Schmidt values s[k] of the
    bond on its left. `log_norm` is the logarithm of <psi|psi> per two
    blocks that the gates produced, and `discarded` the summed weight that
    the truncation dropped. `b` is the number of cells of a block."""

    def __init__(self, B, s, b):
        self.B, self.s, self.b = list(B), list(s), b
        self.log_norm = 0.0
        self.discarded = 0.0

    @classmethod
    def from_mixed_gauge(cls, AR, C, b):
        """From the right-canonical tensor (left, physical, right) of one
        cell and its bond matrix, for blocks of b cells."""
        U, s, Vh = np.linalg.svd(C)
        A = np.einsum("ab,bpc,cd->apd", Vh, AR, Vh.conj().T, optimize=True)
        block = A
        for _ in range(b - 1):
            block = np.tensordot(block, A, axes=([2], [0]))
            block = block.reshape(len(s), -1, len(s))
        B = block[:, :, None, :].astype(complex)
        s = s / np.linalg.norm(s)
        out = cls([B, B.copy()], [s, s.copy()], b)
        out.canonicalize()       # AR is right-canonical to the solver's tol
        out.log_norm = 0.0
        return out

    @classmethod
    def infinite_temperature(cls, d, b):
        """The purification of the identity on blocks of b cells and d
        states: each block and its ancilla maximally entangled."""
        B = (np.eye(d, dtype=complex) / np.sqrt(d)).reshape(1, d, d, 1)
        return cls([B, B.copy()], [np.ones(1), np.ones(1)], b)

    def copy(self):
        """The same state with counters of its own. The tensors are never
        changed in place."""
        return State(self.B, self.s, self.b)

    @property
    def maxdim(self):
        return max(len(x) for x in self.s)

    def apply(self, k, gate, cutoff, maxdim):
        """The gate on the blocks k and k+1, with its truncation."""
        j = 1 - k
        BL, BR = self.B[k], self.B[j]
        a, d, q, m = BL.shape
        c = BR.shape[3]
        C = np.tensordot(BL, BR, axes=([3], [0]))     # a i q j q' c
        C = np.moveaxis(C, 3, 2).reshape(a, d * d, q * q, c)
        C = np.tensordot(gate, C, axes=([0], [1]))    # o a qq' c
        C = np.moveaxis(C, 0, 1).reshape(a, d, d, q, q, c)
        C = np.moveaxis(C, 3, 2).reshape(a * d * q, d * q * c)
        theta = (C.reshape(a, -1) * self.s[k][:, None]).reshape(C.shape)
        _, s, Vh = _svd(theta)
        p = s**2
        total = p.sum()
        tail = np.cumsum(p[::-1])[::-1] / total       # weight from i on
        keep = max(1, int(np.count_nonzero(tail > cutoff)))
        keep = min(keep, maxdim)
        dropped = float(tail[keep]) if keep < len(s) else 0.0
        s, Vh = s[:keep], Vh[:keep]
        norm = np.linalg.norm(s)
        self.B[j] = Vh.reshape(keep, d, q, c)
        self.B[k] = (C @ Vh.conj().T / norm).reshape(a, d, q, keep)
        self.s[j] = s / norm
        self.log_norm += np.log(total)
        self.discarded += dropped

    def canonicalize(self):
        """Back to the canonical form after gates that are not unitary. The
        tensors are nearly right-canonical, so the right fixed point is
        close to the identity and its square root is well conditioned."""
        B0, B1 = self.B
        D = B0.shape[0]
        lam, r0 = _fixed_point(
            lambda r: _push_left(_push_left(r, B1), B0), np.eye(D) + 0j)
        r1 = _push_left(r0, B1)
        X, Xi = _root(r0)
        Y, Yi = _root(r1)
        B0 = _gauge(Xi, B0, Y)
        B1 = _gauge(Yi, B1, X)
        B0 /= np.linalg.norm(B0) / np.sqrt(B0.shape[0])
        B1 /= np.linalg.norm(B1) / np.sqrt(B1.shape[0])
        # l[ket, bra] = sum_k conj(..): the squared Schmidt values
        l0 = np.diag(self.s[0]**2).astype(complex)
        l0 = X.T @ l0 @ X.conj()
        _, l0 = _fixed_point(lambda l: _push_right(_push_right(l, B0), B1),
                             l0 * (D / np.trace(l0).real))
        l1 = _push_right(l0, B0)
        V0, s0 = _schmidt(l0)
        V1, s1 = _schmidt(l1)
        self.B = [_gauge(V0.conj().T, B0, V1), _gauge(V1.conj().T, B1, V0)]
        self.s = [s0, s1]
        self.log_norm += np.log(lam)

    def step(self, gates, n, cutoff, maxdim, unitary):
        """n steps of the splitting."""
        last = len(SPLITTING) - 1
        for r in range(n):
            for k, (bond, share) in enumerate(SPLITTING):
                if unitary and n > 1:      # merge the ends of two steps
                    if k == 0 and r > 0:
                        continue
                    if k == last and r < n - 1:
                        share = 2 * SPLITTING[0][1]
                self.apply(bond, gates[share], cutoff, maxdim)
            if not unitary:
                self.canonicalize()

    def pair_expectation(self, M):
        """<M> for a matrix M[in, out] on two neighboring blocks, averaged
        over the two kinds of pairs."""
        value = 0.0
        d = self.B[0].shape[1]
        for k in (0, 1):
            C = np.tensordot(self.B[k], self.B[1 - k], axes=([3], [0]))
            C = np.moveaxis(C, 3, 2)                  # a i j q q' c
            C = C * self.s[k].reshape(-1, 1, 1, 1, 1, 1)
            C = np.moveaxis(C, 0, 2).reshape(d * d, -1)
            value += np.sum((M.T @ C) * C.conj()) / np.sum(np.abs(C)**2)
        return complex(value / 2)

    def expectation(self, mats):
        """<M_0 M_1 ...> of block matrices on consecutive blocks, averaged
        over the two blocks that it can start at."""
        value = 0.0
        for k in (0, 1):
            x = np.diag(self.s[k]**2).astype(complex)
            for i, M in enumerate(mats):
                x = _push_right(x, self.B[(k + i) % 2], M=M)
            value += np.trace(x)
        return complex(value / 2)

    def entropy(self):
        """The mean entanglement entropy of the two bonds."""
        p = [x[x > 0]**2 for x in self.s]
        return float(-sum(np.sum(x * np.log(x)) for x in p) / 2)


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

    def __init__(self, terms, sites_uc, n_uc, b):
        n_block = n_uc * b
        self.terms = []
        for term, cells in anchored_terms(terms, n_uc):
            blocks = -(-cells // b)
            coef, mats = term_on_window(term, sites_uc, n_uc,
                                        blocks * n_block)
            self.terms.append((coef, [
                _kron(mats[i * n_block:(i + 1) * n_block])
                for i in range(blocks)]))

    def __call__(self, state):
        return sum((coef * state.expectation(mats)
                    for coef, mats in self.terms), 0j)


def overlap_per_pair(state, start, parity=None):
    """The largest |eigenvalue| of the mixed transfer matrix of two states
    over two blocks: |<start|state>| per two blocks. With `parity`, the
    diagonal of the fermion parity of a block, the larger of the overlaps
    with and without it: the state of a topological superconductor is one
    of two that the parity exchanges, both of them halves of the state of
    fixed parity."""
    def radius(P):
        D, D0 = state.B[0].shape[0], start.B[0].shape[0]

        def action(x):
            for k in (0, 1):
                x = _push_right(x, state.B[k], bra=start.B[k], M=P)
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
        value = max(value, radius(np.diag(parity)))
    return value
