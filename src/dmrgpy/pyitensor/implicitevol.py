"""Implicit imaginary-time steps of one MPS under one H, one half-sweep per
step, with the environments carried from step to step.

The step is that of implicit.py,

    x = (1 + beta (H - s))^-1 (1 - beta (H - s)) psi,

or the resolvent x = (1 + beta (H - s))^-1 psi alone, solved by two-site
Galerkin solves with the local problems and the truncation rule given
there. implicit.implicit_factor sweeps right and left for every step and
takes any start x, so it builds every environment again and solves every
bond twice. An evolution of a hundred steps (nhlevels.py) that wants the
eigenvectors at its end, and not the curve in tau, needs neither. Here:

- A step is one half-sweep, and the direction alternates. An eigenvector
  of H is a fixed point of every local problem in both directions, so the
  end of the evolution is the same: the same levels at the same residuals
  as with two half-sweeps (tests/test_implicit_evolver.py), at half the
  solves.
- The start of x is psi, so ahead of the sweep the sites of x are those of
  psi. There <x|H|psi> is the environment <psi|H|psi> that the step before
  left behind it, and <x|psi> is the identity. Only the environments
  behind the sweep are built, and the right-hand side and the residual of
  the start share the products with the environment ahead.
- At the first bond one product with H gives the energy <psi|H|psi> for
  the shift, the right-hand side and the residual of the start.

A sweep to the left is a sweep to the right on the mirrored chain (_flip),
so the code has one direction only.

A split keeps the leading eigenvectors U of theta theta^dagger and puts
U^dagger theta on the next site. U is orthonormal to rounding and nothing
is divided by a singular value, so the small ones do no harm.

In a conserved sector the bond bases carry charge labels (grading.py). The
start and the right-hand side of every local problem are kept to the entries
of the sector, and every split is taken inside the charge blocks, so a step
leaves the state in the sector exactly. The products are the dense ones.

The local GMRES stops on the residual of its small least-squares problem
and does not form the true one again: the tolerance of these solves (1e-6)
is far above the loss of orthogonality of ten Krylov vectors.

A real H and a real start give real steps with real coefficients, and the
arrays are then float64. The first complex coefficient makes them complex.

Every array is one of the backend namespace, the spectra and the small
least-squares problems are on the host. A conserved sector is not served:
implicit.py keeps its charges.
"""

import numpy as np

from . import backend as bk
from .grading import _site_array
from .implicit import _graded_copy, _norm, gmres_cycle
from .index import Index
from .mpsalgebra import _mpo_layout, _mps_arrays_lpr_device
from .mpscontainer import MPS
from .nhdmrg import _block_eigh_truncate
from .svd import eigh_truncate
from .tensor import ITensor


def available(psi, H):
    """Whether Evolver takes this state and this MPO: two sites or more, a
    link on every bond, one site leg per tensor, and no padded bonds."""
    n = psi.length()
    if n < 2 or bk.pad_bonds():
        return False
    for i in range(1, n + 1):
        T = psi.A(i)
        if (sum(x.hastags("Site") for x in T.inds) != 1
                or len(T.inds) != 1 + (i > 1) + (i < n)):
            return False
    return _mpo_layout(H) is not None


def _real(arrays):
    """The arrays as float64 when every imaginary part is exactly zero,
    otherwise as complex128"""
    xp = bk.xp()
    if any(xp.iscomplexobj(a) and bool(xp.any(a.imag != 0)) for a in arrays):
        return [a.astype(complex) for a in arrays]
    return [(a.real if xp.iscomplexobj(a) else a).astype(float)
            for a in arrays]


def _gmres(matvec, x, r, bnorm, tol, krylov, maxiter):
    """(x, relative residual, products) of matvec(x) = b from the start x
    with the residual r = b - matvec(x), relative to bnorm: restarted GMRES
    (implicit.gmres_cycle). The residual is read off the least-squares
    problem, and that of a restart off the Krylov vectors."""
    xp = bk.xp()
    beta, nmv = _norm(r), 0
    while beta > tol*bnorm and nmv < maxiter:
        V, ls, k, beta, more = gmres_cycle(matvec, r, beta, tol*bnorm,
                                           min(krylov, maxiter - nmv))
        nmv += k
        y = ls.solve()
        real = not xp.iscomplexobj(r)
        x = x + xp.asarray(y.real if real else y) @ V[:k]
        if not more:
            break
        if beta > tol*bnorm and nmv < maxiter:
            y = ls.residual()
            r = xp.asarray(y.real if real else y) @ V[:k + 1]
    return x, beta/bnorm, nmv


class Evolver:
    """One state under one MPO H, normalized after every step.

    Between two steps the centre is on site 1 of the chain, or of the
    mirrored chain when `flipped`. A[i] are the site arrays (left, site,
    right) and R[i] = <x|H|x> over the sites i..n in the order (MPO, ket,
    bra). In a step L[i] is the same over the sites 1..i in the order (bra,
    MPO, ket).

    grading: the conserved sector (grading.Grading), None without one. q[i]
    are then the labels of the bond (i, i+1), the charge of the sites 1..i of
    the chain as it lies, and sq[i] the charges of the site i."""

    def __init__(self, psi, H, grading=None):
        w, self.sites = _mpo_layout(H)
        self.grading = grading
        if grading is None:
            psi = psi.copy()
            psi.position(1)
        else:
            psi = _graded_copy(psi, grading)
        self.n = n = psi.length()
        if grading is not None:
            self.sq = [None] + list(grading.site_q)
            self.q = [np.zeros_like(grading.target)] + [
                grading._labels(_site_array(psi, i)[3])
                for i in range(1, n)] + [grading.target]
        w, A = _real(w), _real(_mps_arrays_lpr_device(psi))
        if w[0].dtype != A[0].dtype:
            w, A = [x.astype(complex) for x in w], [a.astype(complex)
                                                    for a in A]
        self.A = [None] + A
        # w[k,o,s,r], k and r the bonds, o and s the bra and ket legs, as
        # the matrix (o r, k s), for the chain and for its mirror image
        self._w = [[None] + [x.transpose(1, 3, 0, 2).reshape(
            x.shape[1]*x.shape[3], -1) for x in ws]
            for ws in (w, [x.transpose(3, 1, 2, 0) for x in w[::-1]])]
        self.flipped = False
        self.one = bk.xp().ones((1, 1, 1), dtype=A[0].dtype)
        self.R = [None]*(n + 1) + [self.one]
        self.stats = {"solves": 0, "matvecs": 0, "at_cap": 0}
        # the environments of the sites to the right are the left ones of
        # the mirrored chain, whose first n-1 sites are left-orthonormal
        self._flip([None])
        L = self.one
        Ls = [L]
        for i in range(1, n):
            L = self._left(i, L, self.A[i], self.A[i].conj())
            Ls.append(L)
        self._flip(Ls)

    def _flip(self, L):
        """The mirrored chain; L[i], i = 1..n-1, are the environments that
        lie to the right of its bonds"""
        n = self.n
        self.A = [None] + [a.transpose(2, 1, 0) for a in self.A[:0:-1]]
        self.R = [None]*(n + 1) + [self.one]
        for i in range(1, len(L)):
            self.R[n + 1 - i] = L[i].transpose(1, 2, 0)
        self.flipped = not self.flipped
        if self.grading is not None:
            self.sq = [None] + self.sq[:0:-1]
            self.q = [self.grading.target - q for q in self.q[::-1]]

    def _coefs(self, c):
        """The coefficients of a step as real numbers for a real state, or
        as they are for a complex one, which a complex coefficient makes of
        a real state"""
        if self.one.dtype.kind == "c":
            return c
        if all(complex(z).imag == 0 for z in c):
            return tuple(complex(z).real for z in c)

        def up(xs):
            return [x if x is None else x.astype(complex) for x in xs]
        self.A, self.R = up(self.A), up(self.R)
        self._w = [up(ws) for ws in self._w]
        self.one = self.one.astype(complex)
        return c

    # -- contractions --------------------------------------------------------

    def _left(self, i, L, ket, bra):
        """L over one more site; bra is conjugated already"""
        c, k, a = L.shape
        d, b = ket.shape[1:]
        X = L.reshape(c*k, a) @ ket.reshape(a, d*b)
        X = self._w[self.flipped][i] @ X.reshape(c, k*d, b)  # (c, o m, b)
        return (bra.reshape(-1, bra.shape[2]).T
                @ X.reshape(bra.shape[0]*bra.shape[1], -1)
                ).reshape(bra.shape[2], -1, b)

    @staticmethod
    def _open(L, theta):
        """L on the left leg of theta: (bra MPO, rest)"""
        c, k, a = L.shape
        return L.reshape(c*k, a) @ theta.reshape(a, -1)

    def _close(self, i, X, R):
        """H_i H_{i+1} and R on X = _open(L, theta) at the bond (i, i+1)"""
        w = self._w[self.flipped]
        m, b, e = R.shape
        d1, d2 = self.A[i].shape[1], self.A[i + 1].shape[1]
        k = w[i].shape[1]//d1
        c = X.shape[0]//k
        X = w[i] @ X.reshape(c, k*d1, d2*b)
        X = w[i + 1] @ X.reshape(c*d1, -1, b)
        return (X.reshape(c*d1*d2, m*b) @ R.reshape(m*b, e)).reshape(-1)

    @staticmethod
    def _theta(X, i):
        a, b = X[i], X[i + 1]
        return a.reshape(-1, a.shape[2]) @ b.reshape(b.shape[0], -1)

    def _bond_labels(self, i):
        """The labels of the rows (left bond, site i) and the columns (site
        i+1, right bond) of the two-site tensor, each the charge left of the
        bond between them, and the allowed entries, flattened"""
        g, nq = self.grading, len(self.grading.names)
        rows = (self.q[i - 1][:, None, :] + self.sq[i][None, :, :])
        cols = (self.q[i + 1][None, :, :] - self.sq[i + 1][:, None, :])
        rows, cols = rows.reshape(-1, nq), cols.reshape(-1, nq)
        ok = g._key(rows)[:, None] == g._key(cols)[None, :]
        return rows, bk.xp().asarray(ok.reshape(-1))

    # -- one step ------------------------------------------------------------

    def step(self, beta, shift, cutoff, maxdim, tol=1e-6, krylov=10,
             maxiter=100):
        """One step. shift=None is the step (1 + beta(H-s))^-1
        (1 - beta(H-s)) with s = <psi|H|psi>/<psi|psi>, a complex number for
        a non-Hermitian H, and otherwise the resolvent
        (1 + beta(H-shift))^-1."""
        n, hth = self.n, None
        if shift is None:
            th = self._theta(self.A, 1)
            hth = self._close(1, self._open(self.one, th), self.R[3])
            shift = self._energy(th.reshape(-1), hth)
            c = (1.0 - beta*shift, beta, 1.0 + beta*shift, -beta)
        else:
            c = (1.0 - beta*shift, beta, 1.0, 0.0)
        a0, c0, b0, d0 = self._coefs(c)
        A = self.A
        P = list(A)
        L, LM = [self.one], self.one
        LO = self.one[0]
        for i in range(1, n):
            R, L0 = self.R[i + 2], L[i - 1]
            rows = None
            if self.grading is not None:
                rows, ok = self._bond_labels(i)
            th = self._theta(A, i)
            if i == 1:
                if hth is None:
                    hth = self._close(1, self._open(L0, th), R)
                th = th.reshape(-1)
                r = b0*th + d0*hth
                bnorm = _norm(r)
                ax = a0*th + c0*hth
                if d0 == 0:
                    # the solution has not the norm of psi: the multiple of
                    # psi that solves best is the start
                    xp = bk.xp()
                    f = xp.vdot(ax, r)/xp.vdot(ax, ax)
                    th, ax = f*th, f*ax
                r = r - ax
            else:
                old = self._theta(P, i)
                X = (-c0)*self._open(L0, th)
                if d0 != 0:
                    X = X + d0*self._open(LM, old)
                r = (b0*(LO @ old.reshape(LO.shape[1], -1)).reshape(-1)
                     - a0*th.reshape(-1) + self._close(i, X, R))
                th = th.reshape(-1)

            if rows is not None:  # rounding only
                th, r = th*ok, r*ok

            def matvec(v):
                return a0*v + c0*self._close(i, self._open(L0, v), R)
            x, res, nmv = _gmres(matvec, th, r, bnorm, tol, krylov, maxiter)
            self.stats["solves"] += 1
            self.stats["matvecs"] += nmv + 1
            self.stats["at_cap"] += int(res > tol)
            self._split(i, x if rows is None else x*ok, cutoff, maxdim, rows)
            bra = A[i].conj()
            L.append(self._left(i, L0, A[i], bra))
            if d0 != 0:
                LM = self._left(i, LM, P[i], bra)
            t = LO @ P[i].reshape(LO.shape[1], -1)
            LO = (bra.reshape(-1, bra.shape[2]).T
                  @ t.reshape(-1, P[i].shape[2]))
        nrm = _norm(A[n].reshape(-1))
        if not nrm > 0.0:
            raise RuntimeError("implicit step: the state vanished")
        A[n] = A[n]*(1.0/nrm)
        self._flip(L)

    @staticmethod
    def _energy(th, hth):
        xp = bk.xp()
        return bk.scalar(xp.vdot(th, hth))/bk.scalar(xp.vdot(th, th))

    def _split(self, i, x, cutoff, maxdim, rows=None):
        a, d = self.A[i].shape[:2]
        e, b = self.A[i + 1].shape[1:]
        M = x.reshape(a*d, e*b)
        rho = M @ M.conj().T
        if rows is None:
            U, keep = eigh_truncate(rho, cutoff, maxdim)
        else:
            U, keep, rep = _block_eigh_truncate(rho, self.grading._key(rows),
                                                cutoff, maxdim)
            self.q[i] = rows[rep]
        self.A[i] = U.reshape(a, d, keep)
        self.A[i + 1] = (U.conj().T @ M).reshape(keep, e, b)

    # -- the state -----------------------------------------------------------

    def mps(self):
        """The state as an MPS with fresh links"""
        n, A = self.n, self.A
        if self.flipped:
            A = [None] + [a.transpose(2, 1, 0) for a in A[:0:-1]]
        if self.grading is None:
            links = [Index(A[i].shape[2], tags="Link,l=%d" % i)
                     for i in range(1, n)]
        else:
            q = self.q
            if self.flipped:
                q = [self.grading.target - x for x in q[::-1]]
            links = [self.grading._link(q[i], "Link,l=%d" % i)
                     for i in range(1, n)]
        links = [None] + links + [None]
        out = []
        for i in range(1, n + 1):
            inds = [x for x in (links[i - 1], self.sites[i - 1], links[i])
                    if x is not None]
            out.append(ITensor(tuple(inds), A[i].reshape(
                tuple(x.dim for x in inds))))
        psi = MPS(out)
        psi.center = n if self.flipped else 1
        return psi
