"""The branches of an infinite MPS that is a superposition of ordered states.

In the thermodynamic limit no local operator joins two states that differ on
every site. The average of a local operator in a|A> + b|B> is then
|a|^2 <O>_A + |b|^2 <O>_B, and the density matrix of any finite block is the
weighted mean of the two. Such a state is held by a cell that is block
diagonal in the bond space, one block per branch: the left fixed point of its
transfer matrix is the identity, and the right one has the density matrix of
each branch times its weight. `join` builds this cell and `split` finds the
branches of a given one.

A branch can have a period of its own that is longer than the cell: a one-site
cell holds an antiferromagnet as the superposition of its two Neel states,
which the translation by one site exchanges. The bond space is then a cycle of
p blocks, and the transfer matrix has the p eigenvalues exp(2 pi i k/p) of
modulus one. `ordered` repeats the cell until each of the ordered states has a
block of its own.

A state is a `Cell`: left-canonical tensors (l, d, r) of one period, and the
density matrix `rho` [ket, bra] of its outer bond, the right fixed point that
the state has."""

import math

import numpy as np

from . import idmrg

# Two eigenvalues of the transfer of one period closer than this are taken as
# one. A state with a finite correlation length has a distance n/xi, and xi
# is at most some thousands of sites at the bond dimensions in use. The
# superpositions that iDMRG gives in an ordered phase are at 1e-9 or below.
TIE = 1e-6

# The same for the states that an operator leaves out of one. Their norms are
# equal up to the error of the solve, which is up to 1e-6 per cell with iDMRG.
TIE_OF_NORMS = 1e-5

# Two states whose overlap per cell is this close to 1 are the same state, for
# the branches that are found in a given cell.
SAME = 1e-7

# The same for two states that a caller adds. The averages of two states with
# an overlap 1 - x per cell differ by about sqrt(x), so SAME would lose 1e-4 of
# an average. Two solves of one state are below this.
SAME_IN_A_SUM = 1e-12

# Branches of smaller weight are directions that the state does not use.
SMALLEST_WEIGHT = 1e-9


class Cell:
    def __init__(self, tensors, rho):
        self.tensors = [np.asarray(A) for A in tensors]
        rho = np.asarray(rho)
        self.rho = rho / np.trace(rho)

    @property
    def dim(self):
        return self.rho.shape[0]


def _act_left(tensors, X, bra=None):
    """sum_s B_s^dagger X A_s through the period, X[bra, ket]"""
    for k, A in enumerate(tensors):
        B = A if bra is None else bra[k]
        XA = np.tensordot(X, A, axes=([1], [0]))
        X = np.tensordot(B.conj(), XA, axes=([0, 1], [0, 1]))
    return X


def leading_eigenvectors(tensors, k, bra=None):
    """(eigenvalues, eigenvectors [bra, ket]) of the transfer of one period
    acting to the right on the left bond, the `k` of largest modulus."""
    dk = tensors[0].shape[0]
    db = dk if bra is None else bra[0].shape[0]
    n = dk * db

    def act(x):
        return _act_left(tensors, np.asarray(x).reshape(db, dk),
                         bra).reshape(-1)
    k = min(k, n)
    if n > idmrg._DENSE_EIG_MAX and k < n - 1:
        from scipy.sparse.linalg import ArpackError, LinearOperator, eigs
        rng = np.random.default_rng(0)
        v0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        try:
            w, v = eigs(LinearOperator((n, n), dtype=complex, matvec=act),
                        k=k, which="LM", tol=1e-12, maxiter=10000, v0=v0,
                        ncv=min(n - 1, max(idmrg._ARPACK_NCV, 3 * k)))
            order = np.argsort(-np.abs(w))
            return w[order], [v[:, i].reshape(db, dk) for i in order]
        except (ArpackError, ValueError):
            pass
    T = np.stack([act(e) for e in np.eye(n, dtype=complex)], axis=1)
    w, v = np.linalg.eig(T)
    order = np.argsort(-np.abs(w))[:k]
    return w[order], [v[:, i].reshape(db, dk) for i in order]


def peripheral(tensors, tie=TIE):
    """(eigenvalues, eigenvectors [bra, ket], radius): the eigenvalues of the
    transfer of one period whose modulus is the spectral radius within `tie`.
    The radius itself is always one of them."""
    k, n = 4, tensors[0].shape[0]**2
    while True:
        w, v = leading_eigenvectors(tensors, k)
        radius = np.abs(w).max()
        near = np.abs(w) >= (1 - tie) * radius
        if not near.all() or len(w) == n:
            break
        k *= 2
    keep = np.flatnonzero(near)
    return w[keep], [v[i] for i in keep], float(radius)


def period(cell):
    """The number p of cells after which a cell with one fixed point, as
    `split` gives it, repeats. Its eigenvalues of modulus one are then the p
    roots of one. A cell that keeps directions of no weight can have others,
    and counts as p = 1."""
    w, _v, radius = peripheral(cell.tensors)
    p = len(w)
    roots = np.exp(2j * np.pi * np.arange(p) / p)
    far = np.abs(w[:, None] / radius - roots[None, :])
    return p if max(far.min(axis=0).max(), far.min(axis=1).max()) < 1e-3 else 1


def repeated(cell, m):
    """The cell written m times. Its density matrix is the mean over the m
    positions of the start of the cell, since a state of a cell is the
    same on every cell and holds its translates with equal weights."""
    mean = rho = cell.rho
    for _ in range(m - 1):
        rho = _act_right(cell.tensors, rho)
        mean = mean + rho
    return Cell(cell.tensors * m, mean)


def _act_right(tensors, rho):
    """sum_s A_s rho A_s^dagger through the period, with trace one"""
    for A in reversed(tensors):
        rho = np.tensordot(np.tensordot(A, rho, axes=([2], [0])),
                           A.conj(), axes=([1, 2], [1, 2]))
    return rho / np.trace(rho)


# The largest number of states of a cycle that `closed_cycle` looks for, and
# how well the density matrix has to come back.
LONGEST_CYCLE = 12
CLOSED = 1e-3


def closed_cycle(tensors, C):
    """The Cell of left-canonical tensors whose bond matrix C does not give
    their fixed point, C C^dagger, but comes back after 2 or more cells: C
    holds the states of the cycle with unequal weights. The density matrix is
    the mean over the cycle, and the bond is cut to it. None when C gives the
    fixed point, or when nothing comes back."""
    tensors = [np.asarray(A) for A in tensors]
    C = np.asarray(C)
    first = C @ C.conj().T
    first = first / np.trace(first)
    rho, mean = first, 0.0
    for m in range(1, LONGEST_CYCLE + 1):
        mean = mean + rho
        rho = _act_right(tensors, rho)
        if np.linalg.norm(rho - first) < CLOSED * np.linalg.norm(first):
            break
    else:
        return None
    if m == 1:
        return None
    p, V = np.linalg.eigh(mean / m)
    return cut(Cell(tensors, mean), V[:, p > 1e-14 * p[-1]])[1]


def canonical_sum(tensors, rho):
    """(eta, Cell) of tensors (l, d, r) of one period in any gauge that hold
    several states of the same norm eta, with `rho` a positive matrix on their
    outer bond, whose weight in each state is kept (`split` finds the states
    then). None when the leading eigenvalue of the transfer matrix is single
    within `TIE_OF_NORMS`, where the ordinary gauge fixing answers."""
    tensors = [np.asarray(A, dtype=complex) for A in tensors]
    n = tensors[0].shape[0]

    def tied(cell):
        w, v, radius = peripheral(cell, TIE_OF_NORMS)
        if not radius > 0.0:
            return None, 0.0
        keep = np.abs(w / radius - 1.0) < 1e-3
        return np.array([x.reshape(-1) for x, k in zip(v, keep) if k]).T, radius
    L, eta = tied(tensors)
    if L is None or L.shape[1] < 2:
        return None
    R, _eta = tied([A.conj().transpose(2, 1, 0) for A in reversed(tensors)])
    if R is None or R.shape != L.shape:
        return None
    G = L.conj().T @ R                       # the projector is R G^-1 L^dagger
    if np.linalg.cond(G) > 1e8:
        return None
    r = (R @ np.linalg.solve(G, L.conj().T @ np.asarray(
        rho, dtype=complex).reshape(-1))).reshape(n, n)
    l = (L @ np.linalg.solve(G.conj().T, R.conj().T @ np.eye(
        n, dtype=complex).reshape(-1))).reshape(n, n)
    p, V = np.linalg.eigh((r + r.conj().T) / 2)
    keep = p > 1e-15 * p[-1]
    R = V[:, keep] * np.sqrt(p[keep])
    M = R.conj().T @ (l + l.conj().T) @ R / 2
    p, V = np.linalg.eigh((M + M.conj().T) / 2)
    keep = p > 1e-15 * p[-1]
    x, V = np.sqrt(p[keep][::-1]), V[:, keep][:, ::-1]
    A = list(tensors)
    A[0] = np.tensordot((V / x).conj().T @ R.conj().T @ l, A[0],
                        axes=([1], [0]))
    A[-1] = np.tensordot(A[-1], R @ (V / x), axes=([2], [0]))
    for k in range(len(A) - 1):
        a, d, b = A[k].shape
        Q, T = np.linalg.qr(A[k].reshape(a * d, b))
        A[k] = Q.reshape(a, d, -1)
        A[k + 1] = np.tensordot(T, A[k + 1], axes=([1], [0]))
    A[-1] = A[-1] / np.sqrt(eta)
    return eta, Cell(A, np.diag(x**2).astype(complex))


def cut(cell, Q):
    """(weight, Cell) of the block of the bond space spanned by the columns
    of Q, in the basis where its density matrix is diagonal."""
    rho = Q.conj().T @ cell.rho @ Q
    p, U = np.linalg.eigh((rho + rho.conj().T) / 2)
    order = np.argsort(-p)
    Q, p = Q @ U[:, order], np.maximum(p[order], 0.0)
    weight = float(p.sum())
    if weight <= 0.0:
        return 0.0, None, Q
    A = list(cell.tensors)
    A[0] = np.tensordot(Q.conj().T, A[0], axes=([1], [0]))
    A[-1] = np.tensordot(A[-1], Q, axes=([2], [0]))
    # The block reaches a part of every bond inside the period. The singular
    # values there are 1, and 0 for the directions of the other blocks.
    for k in range(len(A) - 1):
        l, d, r = A[k].shape
        U, x, Vh = np.linalg.svd(A[k].reshape(l * d, r), full_matrices=False)
        keep = x > 1e-6
        A[k] = U[:, keep].reshape(l, d, -1)
        A[k + 1] = np.tensordot(x[keep, None] * Vh[keep], A[k + 1],
                                axes=([1], [0]))
    return weight, Cell(A, np.diag(p / weight).astype(complex)), Q


def _bisect(cell, seed, tie=TIE):
    """Two orthogonal invariant subspaces of a cell with several fixed
    points. The fixed points of the left action are the matrices that commute
    with every tensor, so the eigenspaces of a random Hermitian one are
    invariant."""
    w, v, radius = peripheral(cell.tensors, tie)
    near = np.abs(w - radius) <= tie * radius
    if near.sum() < 2:
        return None
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(8):
        X = sum((rng.normal() + 1j * rng.normal()) * v[i]
                for i in np.flatnonzero(near))
        x, Q = np.linalg.eigh((X + X.conj().T) / 2)
        gaps = np.diff(x) / max(x[-1] - x[0], 1e-300)
        i = int(np.argmax(gaps))
        if best is None or gaps[i] > best[0]:
            best = (gaps[i], Q[:, :i + 1], Q[:, i + 1:])
    return best[1:]


def split(cell, tie=TIE):
    """[(weight, Cell, Q)] of the branches of `cell`, the weights with sum 1
    and Q the isometry from the bond space of the branch into that of `cell`.
    Branches that are the same state are one. A state with a single fixed
    point comes back as itself."""
    out, todo = [], [(1.0, cell, np.eye(cell.dim, dtype=complex))]
    while todo:
        weight, c, Q = todo.pop()
        parts = _bisect(c, len(out), tie) if c.dim > 1 else None
        if parts is None:
            out.append((weight, c, Q))
            continue
        for q in parts:
            p, sub, q = cut(c, q)
            if p * weight > SMALLEST_WEIGHT:
                todo.append((p * weight, sub, Q @ q))
    if len(out) == 1:
        return [(1.0, cell, np.eye(cell.dim, dtype=complex))]
    return merge(out)


def ordered(cell, parts=None, same=SAME):
    """`split(cell)`, or its result `parts`, with every branch cut further
    into the ordered states that a translation by one cell exchanges. All the
    cells then hold the same number of periods of `cell`, the smallest one
    after which every ordered state repeats."""
    parts = split(cell) if parts is None else parts
    periods = [period(c) for _p, c, _Q in parts]
    m = math.lcm(*periods)
    if m == 1:
        return parts
    out = []
    for (p, c, Q), own in zip(parts, periods):
        if own == 1:
            out.append((p, Cell(c.tensors * m, c.rho), Q))
        else:
            out += [(p * x, sub, None if Q is None else Q @ q)
                    for x, sub, q in split(repeated(c, m))]
    return merge(out, same=same)


def same_state(a, b, parity=None, same=SAME):
    """Whether two cells of one period hold the same state. `parity`, the
    fermion parity of the states of each site of the period, also takes as
    one the two states that it exchanges, which have the same averages."""
    def lead(x, y):
        return abs(leading_eigenvectors(x, 1, bra=y)[0][0])
    norm = np.sqrt(lead(a.tensors, a.tensors) * lead(b.tensors, b.tensors))
    images = [b.tensors]
    if parity is not None:
        images.append([B * f[None, :, None]
                       for B, f in zip(b.tensors, parity)])
    return any(lead(a.tensors, B) > (1.0 - same) * norm for B in images)


def merge(parts, parity=None, same=SAME):
    """`parts`, a list of (weight, Cell, ...), with those of the same state
    (`same_state`) taken as one, in the order of decreasing weight and with
    sum 1."""
    out = []
    for part in sorted(parts, key=lambda p: -p[0]):
        for i, kept in enumerate(out):
            if same_state(kept[1], part[1], parity, same):
                out[i] = (kept[0] + part[0],) + kept[1:]
                break
        else:
            out.append(part)
    total = sum(p[0] for p in out)
    return sorted(((p[0] / total,) + tuple(p[1:]) for p in out),
                  key=lambda p: -p[0])


def block_diagonal(arrays):
    """Tensors (l, d, r), or matrices, as the blocks of one"""
    if arrays[0].ndim == 2:
        return block_diagonal([a[:, None, :] for a in arrays])[:, 0, :]
    out = np.zeros((sum(a.shape[0] for a in arrays), arrays[0].shape[1],
                    sum(a.shape[2] for a in arrays)), dtype=complex)
    i = j = 0
    for a in arrays:
        out[i:i + a.shape[0], :, j:j + a.shape[2]] = a
        i, j = i + a.shape[0], j + a.shape[2]
    return out


def normalized(cell):
    """The cell with the norm 1 per period"""
    norm = abs(leading_eigenvectors(cell.tensors, 1)[0][0])
    n = len(cell.tensors)
    return Cell([A / norm**(0.5 / n) for A in cell.tensors], cell.rho)


def join(parts):
    """The Cell of the superposition of `parts`, a list of (weight, Cell).
    Every branch has to have the norm 1 per period (`normalized`): norms that
    differ by the error of a solve would favor one branch over many periods."""
    return Cell([block_diagonal([c.tensors[k] for _p, c in parts])
                 for k in range(len(parts[0][1].tensors))],
                block_diagonal([p * c.rho for p, c in parts]))


def translates(cells, C):
    """(AL, AR, C) in mixed gauge of the superposition, with equal weights, of
    the m translates of a state whose period is the m left-canonical tensors
    `cells`, with C the bond matrix on its outer bond: one cell with a bond
    space that is a cycle of m blocks. The leading eigenvalue 1 of its transfer
    matrix is single, and the other m-1 roots of one are eigenvalues too."""
    m, dims = len(cells), [A.shape[0] for A in cells]
    at = np.concatenate([[0], np.cumsum(dims)])
    D, d = at[-1], cells[0].shape[1]
    AL, AR = (np.zeros((D, d, D), dtype=complex) for _ in range(2))
    out = np.zeros((D, D), dtype=complex)
    rho = np.asarray(C) @ np.asarray(C).conj().T
    roots = [None] * m                     # (C, its inverse) left of each cell
    for k in range(m - 1, -1, -1):
        rho = _act_right([cells[k]], rho)
        p, V = np.linalg.eigh((rho + rho.conj().T) / 2)
        p = np.sqrt(np.maximum(p, 0.0))
        inverse = np.where(p > 1e-9 * p[-1], 1.0 / np.maximum(p, 1e-300), 0.0)
        roots[k] = (V * p) @ V.conj().T, (V * inverse) @ V.conj().T
    for k in range(m):
        j = (k + 1) % m
        here, there = slice(at[k], at[k + 1]), slice(at[j], at[j + 1])
        AL[here, :, there] = cells[k]
        AR[here, :, there] = np.einsum("ab,bsc,cd->asd", roots[k][1], cells[k],
                                       roots[j][0], optimize=True)
        out[here, here] = roots[k][0] / math.sqrt(m)
    return AL, AR, out
