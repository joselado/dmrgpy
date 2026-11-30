"""Block Davidson eigensolver for the levels of smallest real part of a
non-Hermitian operator, with the small matrices measured rather than read
off a recursion (Phase 2 of docs/nh_eigensolver_plan.md).

The state of the solver is a basis Z of at most `mmax` vectors, the stored
products HZ (one product per basis vector), and three matrices measured
from them, S = Z^dag Z, A = Z^dag H Z and K = (HZ)^dag (HZ). An iteration
diagonalizes H in the span of Z with S (the Rayleigh-Ritz step), orders the
Ritz values by real part, and adds the residual vectors of the wanted pairs
that have not converged. No Arnoldi relation is used, so nothing assumes
that the basis is orthonormal or that the products are exact; this is what
the MPS version of Phase 3 rests on. A converged pair stays in the basis
and is not expanded (soft locking), so the copies of a degenerate level are
found by construction and not through rounding.

The code uses only the generic vector operations (`M*x`, `.dot`, `+`, a
scalar times a vector), as algebra/arpacktk.py does. It runs on ED vectors
(edtk State); on MPS it refuses until the gate of Phase 3 has passed.

Item 7 of Phase 2, Ritz values below the spectrum: the numerical range
of a non-normal H is wider than its spectrum, and on the interacting
Hatano-Nelson chain with open ends at t_r/t_l = 0.05 (10 sites) Ritz
values down to 1.2 below the spectrum persisted for 196 to 268 of 297 to
382 iterations, and then went, at 2.1 to 2.5 times the products of
scipy eigs
(docs/nh_eigensolver_plan/phase2_below_spectrum.out). No case was found
where one blocks the stop, so there is no rule for it; the guard is the
budget and its warning.

The tolerance is a backward error: a pair below it is an eigenpair of
H+E with ||E|| = r. The error of the value is up to kappa*r, kappa the
condition number of the level, 1e5 to 1e7 on that chain, where pairs at
r = 2e-8 to 4e-8 were up to 3e-5 from the level. kappa needs the left states of
Phase 4.
"""
import warnings
import numpy as np

from . import arnolditk

GRAM_FLOOR = 1e-10 # Gram eigenvalues kept, relative to the largest
REJECT = 1e-10 # a new direction is dropped below this of its norm


def _scale(H):
    """(c, e_id) of nhdmrg()'s certificate: a residual is compared with
    c + |theta - e_id|."""
    from ..nhdmrg import _residual_scale
    return _residual_scale(H.to_terms())


def _order(theta):
    """eigen_order with NH-DMRG's Ritz tie window (arpacktk._ritz_order)."""
    from .arpacktk import _ritz_order
    return _ritz_order("SR", theta)


def _tie_window(theta):
    from .algebra import _level_tolerance
    from ..nhlevels import _tie_window as tw
    theta = np.asarray(theta)
    return max(_level_tolerance(theta), tw(theta))


class _Basis:
    """Z, HZ and the measured S, A, K, grown one vector at a time."""

    def __init__(self, Op):
        self.Op = Op
        self.Z, self.HZ = [], []
        self.S = np.zeros((0, 0), dtype=complex)
        self.A = np.zeros((0, 0), dtype=complex)
        self.K = np.zeros((0, 0), dtype=complex)
        self.nmv = 0

    def __len__(self): return len(self.Z)

    def orthogonalize(self, v):
        """v with two passes of Gram-Schmidt against Z, and the ratio of
        its norm after to before."""
        n0 = np.sqrt(abs(v.dot(v)))
        if not n0 > 0.: return v, 0.
        for _ in range(2):
            for z in self.Z:
                v = v - z.dot(v) * z
        n1 = np.sqrt(abs(v.dot(v)))
        return v, n1 / n0

    def add(self, v, hv=None):
        """Append v (normalized) and its product, computed unless given.
        The new rows and columns of S, A and K are measured."""
        f = 1. / np.sqrt(abs(v.dot(v)))
        v = v * f
        if hv is None:
            hv = self.Op(v)
            self.nmv += 1
        else: hv = hv * f # the product of the normalized v
        m = len(self.Z)
        S = np.zeros((m + 1, m + 1), dtype=complex)
        A = np.zeros((m + 1, m + 1), dtype=complex)
        K = np.zeros((m + 1, m + 1), dtype=complex)
        S[:m, :m], A[:m, :m], K[:m, :m] = self.S, self.A, self.K
        for i in range(m):
            S[i, m] = self.Z[i].dot(v)
            S[m, i] = np.conjugate(S[i, m])
            A[i, m] = self.Z[i].dot(hv)
            A[m, i] = v.dot(self.HZ[i])
            K[i, m] = self.HZ[i].dot(hv)
            K[m, i] = np.conjugate(K[i, m])
        S[m, m] = v.dot(v)
        A[m, m] = v.dot(hv)
        K[m, m] = hv.dot(hv)
        self.S, self.A, self.K = S, A, K
        self.Z.append(v)
        self.HZ.append(hv)

    def ritz(self):
        """(theta, C): the Ritz pairs of H in span(Z), C^dag S C = 1 per
        column, directions of S below GRAM_FLOOR of its largest dropped."""
        w, U = np.linalg.eigh((self.S + self.S.conj().T) / 2)
        keep = w > GRAM_FLOOR * w.max()
        P = U[:, keep] / np.sqrt(w[keep])
        theta, Y = np.linalg.eig(P.conj().T @ self.A @ P)
        C = P @ Y
        nrm = np.sqrt(np.abs(np.einsum("ik,ij,jk->k", C.conj(), self.S, C)))
        return theta, C / nrm

    def matrix_residual(self, theta, c):
        """||H x - theta x|| for x = Z c from the matrices alone,
        c^dag K c - 2 Re(theta^* c^dag A c) + |theta|^2 c^dag S c. Its
        floor is about 1e-8 of the scale of H, as in CLIK."""
        r2 = (np.vdot(c, self.K @ c) - 2 * (np.conjugate(theta)
              * np.vdot(c, self.A @ c)).real
              + abs(theta)**2 * np.vdot(c, self.S @ c)).real
        return np.sqrt(max(r2, 0.))


def _combine(self, vs, c):
    from .arpacktk import _weighted_sum
    return _weighted_sum(self, vs, c)


def _random_vector(self, rng, mode):
    """A random vector from the seeded generator rng, never from the
    global stream."""
    if mode == "ED":
        from ..edtk.edchain import State
        ed = self.get_ED_obj()
        n = ed.sector_dimension()
        v = (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2 * n)
        return State(v, ed)
    raise NotImplementedError("block Davidson on MPS is Phase 3 of "
            "docs/nh_eigensolver_plan.md, not implemented")


def block_davidson(self, H, nwant, mmax=60, tol=1e-8, maxmv=None, seed=0,
        mode=None, verbose=0):
    """The nwant eigenpairs of smallest real part of H (ties by the
    imaginary part, inside NH-DMRG's Ritz tie window), by a block Davidson
    method with measured matrices (module docstring).

    - mmax: the largest basis; the basis is restarted on the best Ritz
      vectors when a block would not fit.
    - tol: the residual ||H x - theta x|| below which a pair is converged,
      relative to c + |theta - e_id|, the scale of nhdmrg()'s certificate.
    - maxmv: the budget of products H*x (default 100*mmax; the
      Hatano-Nelson case of the module docstring took 1483 to 1886 at
      mmax=60). When it is spent the pairs are returned with a warning.
    - seed: the seed of the random start vectors.
    - mode: "ED" for ED vectors, default arnolditk.arnoldimode.

    The block is nwant+2. When the last wanted value is tied with the
    next one, inside the larger of the Ritz tie window and the sum of their
    two residuals, the wanted set grows to the end of the tied set, up to
    3*nwant (or mmax//3-2 when smaller); beyond that it is cut with a
    warning. The window is a sum of residuals, an eigenvalue error only up
    to the condition number of the levels: on the Hatano-Nelson chain of
    the module docstring nwant=3 cuts between the two copies of a level
    and returns three pairs, the cut ED makes for n=3
    (docs/nh_eigensolver_plan/phase2_checks.out). So the solver can
    return more than nwant pairs, and it does return all the copies of a
    level it found.

    Returns (theta, vectors, residuals, info): the Ritz values, the
    normalized vectors, the relative residuals and a dict with the number
    of products `nmv`, of iterations `iterations` and `converged`."""
    if mode is None: mode = arnolditk.arnoldimode
    if mode != "ED":
        raise NotImplementedError("block Davidson on MPS is Phase 3 of "
                "docs/nh_eigensolver_plan.md, not implemented")
    if nwant < 1: raise ValueError("block_davidson: nwant must be >= 1")
    if mmax < 3 * (nwant + 2):
        raise ValueError("block_davidson: mmax=%d is below 3*(nwant+2)=%d, "
                "the restart and one block do not fit" % (mmax, 3 * (nwant + 2)))
    if maxmv is None: maxmv = 100 * mmax
    rng = np.random.default_rng(seed)
    M = self.toMPO(H, mode=mode)
    basis = _Basis(lambda x: M * x)
    rscale, e_id = _scale(H)
    # the wanted set grows over a tie up to cap, and a block of cap+2 has
    # to fit beside the kept vectors of a restart
    cap = max(nwant, min(3 * nwant, mmax // 3 - 2))

    def rel(theta, r): return r / (rscale + abs(theta - e_id))

    b = nwant + 2
    tries = 0
    while len(basis) < b:
        v, ratio = basis.orthogonalize(_random_vector(self, rng, mode))
        if ratio > REJECT: basis.add(v)
        else:
            tries += 1
            if tries > 20:
                raise ValueError("block_davidson: the space has fewer than "
                        "nwant+2=%d states" % b)
    it = 0
    stalled = False # nothing could be added: the basis spans the space
    while True:
        it += 1
        theta, C = basis.ritz()
        o = _order(theta)
        # the residuals of the leading Ritz pairs, formed explicitly
        nlook = min(len(o), cap + 2)
        X, HX, R, res = {}, {}, {}, np.full(len(theta), np.inf)
        for k in o[:nlook]:
            X[k] = _combine(self, basis.Z, C[:, k])
            HX[k] = _combine(self, basis.HZ, C[:, k])
            R[k] = HX[k] - theta[k] * X[k]
            res[k] = rel(theta[k], np.sqrt(abs(R[k].dot(R[k]))))
        # the wanted set, grown over a tie at its edge
        nw = min(nwant, len(o))
        win = _tie_window(theta)
        while nw < min(cap, nlook - 1):
            a, c = o[nw - 1], o[nw]
            gap = abs(theta[a].real - theta[c].real)
            if gap <= max(win, res[a] * (rscale + abs(theta[a] - e_id))
                    + res[c] * (rscale + abs(theta[c] - e_id))):
                nw += 1
            else: break
        cut = (nw == cap and nlook > cap and
               abs(theta[o[cap - 1]].real - theta[o[cap]].real) <= win)
        b = nw + 2
        want = list(o[:nw])
        if verbose > 0:
            print("block_davidson it", it, "basis", len(basis), "nmv",
                    basis.nmv, "theta", np.round(theta[want], 8),
                    "res", ["%.1e" % res[k] for k in want])
        done = all(res[k] <= tol for k in want)
        if done or basis.nmv >= maxmv or stalled:
            if cut:
                warnings.warn("block_davidson: the tied set at the edge of "
                        "the wanted levels is cut at %d" % cap,
                        RuntimeWarning, stacklevel=2)
            if not done:
                why = ("the basis spans the space" if stalled else
                       "the budget of %d products is spent" % maxmv)
                warnings.warn("block_davidson: %s and %d of %d pairs are "
                        "above the tolerance %.1e (largest relative "
                        "residual %.1e)"
                        % (why, sum(res[k] > tol for k in want), nw, tol,
                           max(res[k] for k in want)),
                        RuntimeWarning, stacklevel=2)
            vecs = [X[k] for k in want]
            return (theta[want], vecs, res[want],
                    {"nmv": basis.nmv, "iterations": it, "converged": done})
        if len(basis) + b > mmax:
            # thick restart on the first 2b Ritz vectors, converged first,
            # made S-orthonormal in coefficient space (Gram-Schmidt in the
            # metric S): the new basis is Z C' with products HZ C', exact
            # combinations and no new product. Kept as they are, two
            # converged Ritz vectors of a non-normal H can be nearly
            # parallel, and the Gram floor then cut the directions a
            # residual needed (a double level of a 4-site Lindbladian
            # stalled at 1e-7).
            # at most mmax-b kept, so that one block fits after the restart
            keep = o[:max(1, min(2 * b, nlook, mmax - b))]
            keep = [k for k in keep if res[k] <= tol] + \
                   [k for k in keep if res[k] > tol]
            Cn = []
            for k in keep:
                c = C[:, k].copy()
                for _ in range(2):
                    for q in Cn:
                        c = c - np.vdot(q, basis.S @ c) * q
                nc = np.sqrt(abs(np.vdot(c, basis.S @ c)))
                if nc > REJECT: Cn.append(c / nc)
            new = _Basis(basis.Op)
            new.nmv = basis.nmv
            for c in Cn:
                new.add(_combine(self, basis.Z, c), _combine(self, basis.HZ, c))
            basis = new
            continue
        added = 0
        for k in o[:b]:
            if k not in R or res[k] <= tol: continue
            v, ratio = basis.orthogonalize(R[k])
            if ratio > REJECT:
                basis.add(v)
                added += 1
        if added == 0:
            v, ratio = basis.orthogonalize(_random_vector(self, rng, mode))
            if ratio > REJECT: basis.add(v)
            else: stalled = True
