"""Implicit (A-stable) imaginary-time steps of an MPS by two-site linear
solves.

Reference: J. P. Zima, E. M. Stoudenmire, S. R. White, O. Parcollet and
J. Kaye, "Fast Tensor Network Imaginary Time Evolution by Implicit
Stepping on Logarithmic Grids", arXiv:2606.02930.

One factor of a step maps psi to

    x = (1 + beta (H - s))^-1 (1 - beta (H - s)) psi,

with s a shift of the spectrum and beta a complex number. beta = dtau/2 is
the implicit trapezoid rule; the s-stage Gauss-Legendre rule is a product
of s such factors, beta = -dtau/q_j with q_j the roots of the Pade
denominator of exp(-z) (imaginarytime.py computes them). For Re(beta) > 0
and H - s >= 0 every factor has modulus at most one on every eigenstate,
whatever dtau is: this is the A-stability that lets the steps grow
exponentially on a logarithmic grid.

The linear system is solved the way ground-state DMRG solves its
eigenproblem: x is an MPS, swept two sites at a time, and at bond (i,i+1)
the two-site tensor theta of x solves the projected problem

    theta + beta (H_eff theta - s theta) = P[(1 + beta s) psi - beta H psi],

with H_eff the two-site effective Hamiltonian of x and P the projection
onto the tangent space of x at that bond (Galerkin, as in the paper's
Appendix B). Two choices differ from the paper, both to avoid a
compression the paper makes:

- No MPO for 1 + beta (H - s) is built: with x in mixed canonical gauge the
  projected identity is the identity, so the local operator is
  theta -> (1 - beta s) theta + beta H_eff theta, from the environments of
  H alone.
- The right-hand side is not formed as an MPS. P[psi] and P[H psi] come
  from the overlap environments <x|psi> and the mixed environments
  <x|H|psi>, so the apply-and-sum compression of b = (1 - beta(H - s)) psi
  is never made. The start of x is psi itself (fresh links), which is
  close to the solution once the state is near the ground state, where
  the steps are long.

The local system is not Hermitian for a complex beta, so it is solved by
restarted GMRES on the flat two-site vector; nothing truncates between
iterations, so the recurrence is exact. Every array goes through the
backend namespace, and only the small Hessenberg least-squares problem is
solved on the host.
"""

import numpy as np

from . import backend as bk
from .tensor import ITensor, contract_many, dag
from .index import Index
from .mpsalgebra import inner, applyMPO
from .mpsalgebra import sum as mps_sum
from .mpscontainer import _link_at
from .grading import LOSS_TOL, _site_array, block_svd
from .svd import thin_svd
from .nhdmrg import _sector_bond
from .dmrg import (two_site_heff, _apply_local_update, _extend_left,
                   _extend_right, _all_right_environments)


def _fresh_copy(chain):
    """The same MPS with every Link index freshly minted, so that overlap
    environments between it and the original do not contract the links
    (ddmrg.py's _fresh_copy). A link that carries the charge labels of a
    sector keeps them."""
    cls = type(chain)
    new = {}

    def fresh(ind):
        if not ind.hastags("Link"):
            return ind
        if ind not in new:
            new[ind] = (Index(ind.dim, tags=ind.tags, qnnames=ind.qnnames,
                              qn=ind.qn) if ind.hasqns() else ind.sim())
        return new[ind]
    out = cls([ITensor(tuple(fresh(ind) for ind in chain.A(i).inds),
                       chain.A(i).array) for i in range(1, chain.length() + 1)])
    out.center = chain.center
    return out


def _overlap_left(L, x, b, i):
    # Environment first, then b, then the bra (makeL! of ITensorMPS.jl):
    # d*chi^3, where dag(x.A(i)) * b.A(i) alone has four link legs
    # (d*chi^4). Free indices stay (x's link, b's link).
    if L is None:
        return dag(x.A(i)) * b.A(i)
    return dag(x.A(i)) * (L * b.A(i))


def _overlap_right(R, x, b, i):
    if R is None:
        return dag(x.A(i)) * b.A(i)
    return dag(x.A(i)) * (b.A(i) * R)


def _local_overlap(Lov, Rov, b, i, order_in):
    """P[b] at bond (i,i+1), flattened in x's own (left link, s_i, s_j,
    right link) order."""
    pieces = [p for p in (Lov, b.A(i), b.A(i + 1), Rov) if p is not None]
    return contract_many(pieces).transpose_to(order_in).reshape(-1)


def _local_hpsi(L, Lbra, R, Rbra, H, b, i, order_out):
    """P[H b] at bond (i,i+1): the mixed environments <x|H|b> closed on b's
    two site tensors and H's two MPO tensors, in the bra order of the
    environments (x's links, primed site legs), which matches x's own
    order position by position."""
    pieces = [p for p in (L, H.A(i), H.A(i + 1), b.A(i), b.A(i + 1), R)
              if p is not None]
    return contract_many(pieces).transpose_to(order_out).reshape(-1)


class _LeastSquares:
    """min_y |beta e1 - H y| for the Hessenberg matrix H of an Arnoldi run,
    by one Givens rotation per column, on the host."""

    def __init__(self, beta):
        self.g, self.cols, self.rot = complex(beta), [], []
        self.rhs = []

    def add(self, column, below):
        """One more column of H, below its last entry; returns the residual"""
        col = [complex(x) for x in column]
        for k, (c, s) in enumerate(self.rot):
            a, b = col[k], col[k + 1]
            col[k], col[k + 1] = c.conjugate()*a + s*b, c*b - s*a
        a = col[-1]
        r = float(np.hypot(abs(a), below))
        c, s = (a/r, below/r) if r > 0.0 else (1.0 + 0.0j, 0.0)
        col[-1] = complex(r)
        self.cols.append(col)
        self.rot.append((c, s))
        self.rhs.append(c.conjugate()*self.g)
        self.g = -s*self.g
        return abs(self.g)

    def solve(self):
        """y; a column that adds nothing (a singular H) gets zero"""
        y = list(self.rhs)
        for k in range(len(y) - 1, -1, -1):
            d = self.cols[k][k]
            y[k] = y[k]/d if d != 0.0 else 0.0j
            for i in range(k):
                y[i] -= self.cols[k][i]*y[k]
        return np.array(y)

    def residual(self):
        """beta e1 - H y, the residual in the Krylov basis"""
        x = [0.0j]*len(self.rot) + [self.g]
        for k in range(len(self.rot) - 1, -1, -1):
            c, s = self.rot[k]
            a, b = x[k], x[k + 1]
            x[k], x[k + 1] = c*a - s*b, s*a + c.conjugate()*b
        return np.array(x)


def _norm(v):
    return float(np.sqrt(abs(bk.scalar(bk.xp().vdot(v, v)))))


def gmres_cycle(matvec, r, beta, stop, m):
    """One Arnoldi run of at most m steps on the residual r of norm beta,
    with classical Gram-Schmidt applied twice. Returns (V, problem, k,
    residual, whether V[k] is there): the update is y V[:k]."""
    xp = bk.xp()
    V = xp.zeros((m + 1, r.shape[0]), dtype=r.dtype)
    V = bk.setrow(V, 0, r/beta)
    ls = _LeastSquares(beta)
    for k in range(m):
        w = matvec(V[k])
        c, w = bk.project_rows(V, w, k + 1)
        c2, w = bk.project_rows(V, w, k + 1)
        hn = _norm(w)
        res = ls.add(bk.to_host(c + c2)[:k + 1].tolist(), hn)
        if hn == 0.0:
            return V, ls, k + 1, res, False
        V = bk.setrow(V, k + 1, w/hn)
        if res <= stop:
            break
    return V, ls, k + 1, res, True


# The drop of the residual over one cycle below which the next is longer.
GMRES_GAIN = 0.1


def gmres(matvec, rhs, x0, tol=1e-10, krylov=10, maxiter=100):
    """Restarted GMRES for matvec(x) = rhs on flat vectors of the backend
    namespace. Stops when ||rhs - A x|| <= tol ||rhs|| or after maxiter
    matrix-vector products. A restart loses the Krylov space, and for a
    shift inside the spectrum the short cycles then stand still at a finite
    residual. A cycle that gains less than GMRES_GAIN therefore doubles the
    length of the next one, as long as its vectors fit in FOM_BASIS_BYTES,
    which also caps a first cycle above 30.
    Returns (x, relative residual)."""
    xp = bk.xp()
    bnorm = _norm(rhs)
    if bnorm == 0.0:
        return xp.zeros_like(rhs), 0.0
    x = x0
    r = rhs - matvec(x)
    beta = _norm(r)
    nmv = 1
    longest = FOM_BASIS_BYTES // (int(r.size) * np.dtype(r.dtype).itemsize)
    krylov = min(krylov, max(30, longest))
    while beta > tol * bnorm and nmv < maxiter:
        V, ls, k, _, _ = gmres_cycle(matvec, r, beta, tol*bnorm,
                                     min(krylov, maxiter - nmv))
        y = ls.solve()
        x = x + xp.asarray(y if xp.iscomplexobj(r) else y.real) @ V[:k]
        r = rhs - matvec(x)
        nmv += k + 1
        before, beta = beta, _norm(r)
        if beta > GMRES_GAIN * before:
            krylov = max(krylov, min(2*krylov, longest))
    return x, beta / bnorm


def _tridiagonal_resolvent(alphas, betas, z):
    """c solving (z - T) c = e1 for the Lanczos tridiagonal T with diagonal
    `alphas` and off-diagonal `betas` (one shorter), on the host."""
    import scipy.linalg as sla
    k = len(alphas)
    ab = np.zeros((3, k), dtype=complex)
    ab[1] = z - np.asarray(alphas, dtype=float)
    if k > 1:
        off = -np.asarray(betas[:k - 1], dtype=float)
        ab[0, 1:] = off
        ab[2, :-1] = off
    e1 = np.zeros(k, dtype=complex)
    e1[0] = 1.0
    return sla.solve_banded((1, 1), ab, e1)


# The bytes the Krylov basis of one lanczos_fom call may hold. Below the
# cap the basis is kept and the update is summed from it; above it the
# basis is dropped and a second pass of the recurrence sums the update,
# with three vectors in memory. Both give the same vector to the bit.
FOM_BASIS_BYTES = 1 << 28


def lanczos_fom(matvec_h, z, rhs, x0, tol=1e-10, maxiter=2000, check=10):
    """x solving (z - H) x = rhs for a Hermitian H given by its matvec, on
    flat vectors of the backend namespace. Lanczos on the residual r0 of x0
    builds the Krylov space of H, and the Galerkin solution in it solves
    (z - T_k) c = |r0| e1 with T_k the tridiagonal of the recurrence (the
    full orthogonalization method). Its residual is |beta_k c_k| exactly,
    checked every `check` steps, and the iteration stops once it is at most
    tol |rhs| or after maxiter steps. The Krylov vectors are kept while
    they fit in FOM_BASIS_BYTES, and the update is summed from them; past
    the cap they are dropped and a second pass repeats the recurrence to
    sum the update, which costs twice the products with H and three
    vectors of memory. The two routes give the same vector to the bit,
    since they do the same operations in the same order. A complex z off
    the real axis keeps every projected system regular.
    Returns (x, relative residual, products with H)."""
    xp = bk.xp()

    def norm(v):
        return float(np.sqrt(abs(bk.scalar(xp.vdot(v, v)))))
    bn = norm(rhs)
    if bn == 0.0:
        return xp.zeros_like(rhs), 0.0, 0
    r0 = rhs - (z * x0 - matvec_h(x0))
    nmv = 1
    n0 = norm(r0)
    if n0 <= tol * bn:
        return x0, n0 / bn, nmv
    q, qm = r0 / n0, None
    # a list and not rows of one array: a device array is immutable, and
    # writing a row would copy the whole block
    per = int(q.size) * np.dtype(q.dtype).itemsize
    basis = [] if per <= FOM_BASIS_BYTES else None
    alphas, betas = [], []
    beta, est, c, amax = 0.0, np.inf, None, 0.0
    for k in range(int(maxiter)):
        if basis is not None:
            if (len(basis) + 1) * per <= FOM_BASIS_BYTES:
                basis.append(q)
            else:
                basis = None
        w = matvec_h(q)
        nmv += 1
        if qm is not None:
            w = w - beta * qm
        a = float(np.real(bk.scalar(xp.vdot(q, w))))
        w = w - a * q
        alphas.append(a)
        amax = max(amax, abs(a))
        beta = norm(w)
        betas.append(beta)
        scale = max(abs(z), amax)
        breakdown = beta <= 1e-14 * scale  # an invariant subspace: exact
        if (k + 1) % check == 0 or breakdown or k == int(maxiter) - 1:
            c = _tridiagonal_resolvent(alphas, betas, z)
            est = abs(beta * c[-1]) * n0
            if est <= tol * bn or breakdown:
                break
        qm, q = q, w / beta
    kk = len(alphas)
    c = c * n0
    if basis is not None:
        upd = basis[0] * complex(c[0])
        for k in range(1, kk):
            upd = upd + basis[k] * complex(c[k])
        return x0 + upd, est / bn, nmv
    q, qm = r0 / n0, None
    upd = q * complex(c[0])
    for k in range(kk - 1):
        w = matvec_h(q)
        nmv += 1
        if qm is not None:
            w = w - betas[k - 1] * qm
        w = w - alphas[k] * q
        qm, q = q, w / betas[k]
        upd = upd + q * complex(c[k + 1])
    return x0 + upd, est / bn, nmv


def _galerkin_sweep(x, psi, H, a0, c0, b0, d0, cutoff, maxdim, tol, krylov,
                    maxiter, stats=None, hermitian=False, grading=None):
    """One two-site sweep (a right and a left half sweep) of x, in place,
    towards the solution of

        (a0 + c0 H) x = b0 psi + d0 H psi

    projected on the tangent space of x at each bond: the local operator
    theta -> a0 theta + c0 H_eff theta and the right-hand side
    b0 P[psi] + d0 P[H psi]. The mixed environments <x|H|psi> are only
    built when d0 is not zero. x must have its orthogonality centre on
    site 1, and has it there again on exit.

    hermitian=True says that H is Hermitian, and then a local problem with
    c0 != 0 is solved by lanczos_fom on H_eff instead of GMRES (maxiter is
    then its cap of Lanczos steps). stats, a dict, is incremented in place
    with "solves", "matvecs", "at_cap" (local solves that stopped above
    tol) and "discarded" (the sum of the discarded weights of the two-site
    splits).

    grading: the conserved sector. x and psi are then graded (grading.py),
    every local problem is kept to the entries of the sector and every
    split is taken inside the charge blocks, so that x stays graded. A
    dense split that truncates leaves weight in the other sectors, and a
    factor amplifies the part of it that lies below the shift, without
    bound at its pole."""
    n = x.length()
    mixed = d0 != 0
    lanczos = hermitian and c0 != 0
    bond = {}  # the charge labels of the bond that is solved, in a sector

    def local(i, L, Lbra, R, Rbra, Lm, Lmb, Rm, Rmb, Lov, Rov):
        # the plan that never transposes the vector, for the Lanczos
        # solves only: it moves results by rounding, and the non-Hermitian
        # callers keep theirs to the bit
        matvec_h, order_in, shape, xflat = two_site_heff(
            L, Lbra, H, x, i, R, Rbra, in_place=lanczos)
        if grading is not None:
            bond["order"] = order_in
            bond["ok"], bond["rows"], bond["cols"] = _sector_bond(
                grading, order_in, i)
            allowed = bk.xp().asarray(bond["ok"])
            xflat = bk.xp().where(allowed, xflat, 0.0)
        rhs = b0 * _local_overlap(Lov, Rov, psi, i, order_in)
        if mixed:
            s_i, s_j = [ind for ind in order_in if ind.hastags("Site")]
            order_out = (([Lmb] if Lmb is not None else []) +
                         [s_i.prime(1), s_j.prime(1)] +
                         ([Rmb] if Rmb is not None else []))
            rhs = rhs + d0 * _local_hpsi(Lm, Lmb, Rm, Rmb, H, psi, i,
                                         order_out)
        if grading is not None:
            rhs = bk.xp().where(allowed, rhs, 0.0)

        if lanczos:
            # a0 + c0 H = -c0 (z - H) with z = -a0/c0
            theta, res, nmv = lanczos_fom(matvec_h, -a0 / c0, rhs / (-c0),
                                          xflat, tol=tol, maxiter=maxiter)
        else:
            count = [0]

            def matvec(v):
                count[0] += 1
                return a0 * v + c0 * matvec_h(v)
            theta, res = gmres(matvec, rhs, xflat, tol=tol, krylov=krylov,
                               maxiter=maxiter)
            nmv = count[0]
        if grading is not None:
            theta = bk.xp().where(allowed, theta, 0.0)
        if stats is not None:
            stats["solves"] = stats.get("solves", 0) + 1
            stats["matvecs"] = stats.get("matvecs", 0) + nmv
            stats["at_cap"] = stats.get("at_cap", 0) + int(res > tol)
        return ITensor(tuple(order_in), theta.reshape(shape))

    def update(i, theta, direction):
        if grading is not None:
            d = _graded_update(x, i, theta, cutoff, maxdim, direction,
                               grading, bond["rows"], bond["cols"])
        else:
            d = _apply_local_update(x, i, theta, cutoff, maxdim,
                                    direction).truncerr
        if stats is not None:
            stats["discarded"] = stats.get("discarded", 0.0) + float(d)

    none2 = (None, None)
    right_env = _all_right_environments(H, x)
    right_mix = (_all_right_environments(H, psi, bra=x) if mixed else
                 {i: none2 for i in range(2, n + 2)})
    right_ov = {n + 1: None}
    for i in range(n, 1, -1):
        right_ov[i] = _overlap_right(right_ov[i + 1], x, psi, i)
    left_env = {0: none2}
    left_mix = {0: none2}
    left_ov = {0: None}
    for i in range(1, n):
        theta = local(i, *left_env[i - 1], *right_env[i + 2],
                      *left_mix[i - 1], *right_mix[i + 2],
                      left_ov[i - 1], right_ov[i + 2])
        update(i, theta, "right")
        left_env[i] = _extend_left(*left_env[i - 1], H, x, i)
        left_mix[i] = (_extend_left(*left_mix[i - 1], H, psi, i, bra=x)
                       if mixed else none2)
        left_ov[i] = _overlap_left(left_ov[i - 1], x, psi, i)
    right_env = {n + 1: none2}
    right_mix = {n + 1: none2}
    right_ov = {n + 1: None}
    for i in range(n - 1, 0, -1):
        theta = local(i, *left_env[i - 1], *right_env[i + 2],
                      *left_mix[i - 1], *right_mix[i + 2],
                      left_ov[i - 1], right_ov[i + 2])
        update(i, theta, "left")
        right_env[i + 1] = _extend_right(*right_env[i + 2], H, x, i + 1)
        right_mix[i + 1] = (_extend_right(*right_mix[i + 2], H, psi,
                                          i + 1, bra=x)
                            if mixed else none2)
        right_ov[i + 1] = _overlap_right(right_ov[i + 2], x, psi, i + 1)


# A direction of a bond basis with less than this in one charge is rounding
_BASIS_ZERO = 1e-7


def _graded_copy(chain, grading):
    """chain in the graded form of its sector, with its orthogonality
    centre on site 1 and its bond bases kept: from the last site to the
    left, the right-orthonormal rows of every tensor are replaced by an
    orthonormal basis of each of their charge blocks. Grading.project
    sorts the basis by the weight of the state, and so drops the
    directions of zero weight that a global subspace expansion put there
    for the next step to use. The entries of the first tensor outside the
    sector are set to zero, with a warning when they hold more than
    grading.LOSS_TOL of the weight."""
    if grading.is_graded(chain):
        out = chain.copy()
        if out.center == 1:
            return out
    else:
        out = chain.copy()
    xp = bk.xp()
    n = grading.n
    out.position(1)
    arrs = [_site_array(out, i) for i in range(1, n + 1)]
    phys = [a[2] for a in arrs]
    M = [a[0] for a in arrs]
    labels, links = grading.target, [None]*(n + 1)
    nq = labels.shape[1]
    for j in range(n - 1, 0, -1):
        r, d, b = M[j].shape
        cols = (labels[None, :, :] - grading.site_q[j][:, None, :]).reshape(-1, nq)
        keys = grading._key(cols)
        mat = M[j].reshape(r, d*b)
        rows, new = [], []
        for key in np.unique(keys):
            c = np.nonzero(keys == key)[0]
            _, S, Vh = thin_svd(mat[:, c])
            keep = int(np.sum(np.asarray(bk.to_host(S)).real > _BASIS_ZERO))
            if keep == 0:
                continue
            V = bk.setblock(bk.zeros_for((keep, d*b), [Vh]),
                            (slice(None), c), Vh[:keep])
            rows.append(V)
            new += [cols[c[0]]]*keep
        V = xp.concatenate(rows, axis=0)
        G = mat @ V.conj().T
        M[j] = V.reshape(len(new), d, b)
        M[j - 1] = xp.tensordot(M[j - 1], G, axes=(2, 0))
        labels = np.asarray(new, dtype=np.int64).reshape(-1, nq)
        links[j] = grading._link(labels, "Link,l={}".format(j))
    ok = xp.asarray(grading._allowed(np.zeros_like(grading.target), 1, labels))
    total = float(bk.to_host(xp.linalg.norm(M[0])))**2
    off = float(bk.to_host(xp.linalg.norm(xp.where(ok, 0.0, M[0]))))**2
    if off > LOSS_TOL*total:
        import warnings
        warnings.warn("implicit step in the sector %s: %.1e of the weight of "
                      "the state was outside the sector, and was removed"
                      % (dict(zip(grading.names, grading.target[0].tolist())),
                         off/total), RuntimeWarning, stacklevel=2)
    M[0] = xp.where(ok, M[0], 0.0)
    for j in range(n):
        inds = ([links[j]] if j > 0 else []) + [phys[j]] \
            + ([links[j + 1]] if j < n - 1 else [])
        out.set_A(j + 1, ITensor(tuple(inds), M[j].reshape(
            tuple(ind.dim for ind in inds))))
    out.center = 1
    return out


def _graded_update(x, i, theta, cutoff, maxdim, direction, grading, rows,
                   cols):
    """_apply_local_update inside the charge blocks: theta, in the order
    (left link, s_i, s_{i+1}, right link), split by block_svd, whose bond
    carries the charge left of it. rows and cols are the labels of the two
    sides (nhdmrg._sector_bond). Returns the discarded weight."""
    xp = bk.xp()
    inds = list(theta.inds)
    k = 1 + int(not inds[0].hastags("Site"))
    left, right = inds[:k], inds[k:]
    U, Vh, s, keep, lost, rep = block_svd(
        theta.array.reshape(len(rows), len(cols)), grading._key(rows),
        grading._key(cols), cutoff=cutoff, maxdim=maxdim)
    link = grading._link(rows[rep], "Link,l={}".format(i))
    S = xp.asarray(s[:keep])
    if direction == "right":
        Vh = S[:, None] * Vh
    else:
        U = U * S[None, :]
    x.set_A(i, ITensor(tuple(left) + (link,), U.reshape(
        tuple(ind.dim for ind in left) + (keep,))))
    x.set_A(i + 1, ITensor((link,) + tuple(right), Vh.reshape(
        (keep,) + tuple(ind.dim for ind in right))))
    x.center = i + 1 if direction == "right" else i
    return lost


def implicit_factor(psi, H, beta, shift, cutoff, maxdim, nsweeps=1,
                    tol=1e-10, krylov=10, maxiter=100, x0=None,
                    grading=None):
    """x = (1 + beta(H - shift))^-1 (1 - beta(H - shift)) psi by two-site
    sweeps (see the module docstring). One sweep is a right and a left
    half sweep. The result has its orthogonality centre on site 1 and is
    not normalized. x0 optionally replaces psi as the start. grading keeps
    the state in a conserved sector (_galerkin_sweep)."""
    if grading is not None:
        psi = _graded_copy(psi, grading)
        if x0 is not None:
            x0 = _graded_copy(x0, grading)
    beta = complex(beta)
    a0 = 1.0 - beta * shift      # theta coefficient of the local operator
    b0 = 1.0 + beta * shift      # psi coefficient of the right-hand side
    x = _fresh_copy(x0 if x0 is not None else psi)
    x.position(1)
    for _ in range(nsweeps):
        _galerkin_sweep(x, psi, H, a0, beta, b0, -beta, cutoff, maxdim,
                        tol, krylov, maxiter, grading=grading)
    return x


# The weight that a sketched residual may drop, over all the bonds
RESIDUAL_WEIGHT = 1e-3


def _residual(A, x, psi, sketch=False):
    """||A x - psi||, with A x and the difference formed exactly (no
    truncation). The norm is read off the orthogonality centre of the
    difference: <r|r> from the full contraction, like
    <Ax|Ax> - 2Re<psi|Ax> + <psi|psi>, is a cancellation between terms of
    order ||psi||^2 and floors near 1e-8 ||psi|| (8.5e-9 against 3.9e-14
    from the centre, on a converged 6-site solve).

    sketch=True compresses the difference to the weight RESIDUAL_WEIGHT by
    the random sketch of sketch.py, at a cost linear in the bond dimension
    of A. The norm comes out low by less than 1%, and it has no floor
    either. The weight is shared by the bonds: at 1e-3 per bond the norm
    was 4% low on 100 sites. The exact form was 70 to 90% of a solve with long-range
    couplings (20 sites, maxm 60, 2026-12-17)."""
    if sketch:
        from .mpsalgebra import sketchable, sketched_sum
        parts = [(1.0, A, x), (-1.0, None, psi)]
        if sketchable(parts):
            r = sketched_sum(parts, cutoff=RESIDUAL_WEIGHT/(x.length() - 1))
            return float(bk.to_host(bk.xp().linalg.norm(
                r.A(r.length()).array)))
    Ax = applyMPO(A, x, cutoff=0.0, maxdim=None, method="exact")
    Ax.noPrime("Site")
    r = mps_sum(Ax, psi * (-1.0), cutoff=0.0, maxdim=None, method="exact")
    r.position(1)
    xp = bk.xp()
    c = r.A(1).array
    return float(np.sqrt(abs(bk.scalar(xp.vdot(c, c)))))


def linear_solve(psi, A, cutoff, maxdim, tol, nsweeps=10, local_tol=1e-10,
                 krylov=30, maxiter=300, x0=None, sketch=False, expand=None,
                 widen=None):
    """x solving A x = psi for an MPO A, by two-site sweeps: at each bond
    the two-site tensor of x solves the projected problem
    A_eff theta = P[psi] by restarted GMRES, A_eff the two-site effective
    operator of A (the construction of ITensorMPS.jl's linsolve). The
    sweeps stop once ||A x - psi|| <= tol, after nsweeps sweeps, or once a
    sweep no longer lowers the smallest residual of the sweeps before it
    by a tenth; the swept iterate with the smallest residual is returned.
    The start is returned only when it already meets tol: the start is psi
    itself (or x0), so a first sweep that raised the residual used to hand
    back the right-hand side as the solution, and a correlator on top of
    it read exactly 0 (12 sites at maxm 8 and 16, 2026-12-02). A need not
    be Hermitian or definite, but nothing guarantees convergence for an
    indefinite A, as for a shift inside the spectrum: the local problems
    are then indefinite too. Returns (x, residual history), the history
    starting with the residual of the start, x not normalized, with its
    orthogonality centre on site 1. x0 optionally replaces psi as the
    start. expand, when given, is a function applied to a start that does
    not meet tol, before the sweeps (the start rule of a site-skipping A,
    Chain.apply_inverse_sweep); it returns the same state with its
    centre on site 1. widen is one that adds bond directions to x: once a
    sweep no longer improves and the bonds are below maxdim, it is applied
    before each further sweep, and only then the same test ends the solve.
    Without it the sweeps of an x of small rank stall for an indefinite A
    (resolvent.py's WIDEN_AFTER): 0.26 on 6 sites with one particle."""
    x = _fresh_copy(x0 if x0 is not None else psi)
    x.position(1)
    history = [_residual(A, x, psi, sketch)]
    if history[0] <= tol:
        return x, history
    if expand is not None:
        x = expand(x)
    best, best_res = None, np.inf
    n, wide = x.length(), False
    for _ in range(int(nsweeps)):
        if wide:
            x = widen(x)
        _galerkin_sweep(x, psi, A, 0.0, 1.0, 1.0, 0.0, cutoff, maxdim,
                        local_tol, krylov, maxiter)
        res = _residual(A, x, psi, sketch)
        history.append(res)
        improved = res < 0.9 * best_res
        if res < best_res:
            best, best_res = x.copy(), res
        if res <= tol:
            break
        if not improved:
            if wide or widen is None or max(
                    _link_at(x, i, i + 1).dim for i in range(1, n)) >= maxdim:
                break
            wide = True
    if best is None:  # nsweeps = 0: nothing was swept
        best = x
    return best, history


def implicit_step(psi, H, betas, shift, cutoff, maxdim, nsweeps=1,
                  tol=1e-10, krylov=10, maxiter=100, shift_energy=False,
                  grading=None):
    """One imaginary-time step: the factors of `betas` applied in turn
    (implicit_factor), then the state normalized. shift_energy=True
    replaces `shift` by the energy <psi|H|psi>/<psi|psi> of the input
    state, the choice the paper makes for the Anderson model; a fixed
    shift at or below the ground-state energy keeps every factor
    A-stable. grading: the conserved sector (grading.Grading), see
    implicit_factor."""
    if shift_energy:
        shift = (inner(psi, H, psi) / inner(psi, psi)).real
    x = psi
    for beta in betas:
        x = implicit_factor(x, H, beta, shift, cutoff, maxdim,
                            nsweeps=nsweeps, tol=tol, krylov=krylov,
                            maxiter=maxiter, grading=grading)
    x.normalize()
    return x
