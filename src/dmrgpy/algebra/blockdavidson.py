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

block_davidson uses only the generic vector operations (`M*x`, `.dot`,
`+`, a scalar times a vector), as algebra/arpacktk.py does, and runs on ED
vectors (edtk State). block_davidson_mps, at the end of this module, is
the version for MPS of Phase 3, which measures what it reports.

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
r = 2e-8 to 4e-8 were up to 3e-5 from the level. block_davidson_pairs,
at the end of this module, gives the left states of Phase 4 and kappa*r
with each pair.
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
    raise NotImplementedError("block_davidson: ED vectors only; MPS go "
            "to block_davidson_mps")


# A residual widens the window of a tie only once its relative value is at
# most this times the tolerance of the run: a residual is an error estimate
# of a Ritz value only near an eigenpair. Counted at any size, the relative
# residuals of about 0.5 of the first iterations on the driven XXZ
# Lindbladian of 4 sites joined every gap, and the wanted set sat at its cap
# of 11 for 300 iterations (on ED 2467 to 3233 products against 1632 to
# 2250; on MPS the whole budget, phase5_tie_growth.out). A Fable read of
# 2026-12-01, standing in for the author, picked the multiple of the
# tolerance over a fixed 1e-4, which the residuals at maxm=20 reach.
TIE_RESIDUAL_FACTOR = 10.


def _counted(res, tol):
    """The residuals that may widen the window of a tie (TIE_RESIDUAL_FACTOR),
    the others as 0; all of them for tol None."""
    res = np.asarray(res, dtype=float)
    if tol is None: return res
    return np.where(res <= TIE_RESIDUAL_FACTOR * tol, res, 0.)


def _tie_grow(theta, o, res, nwant, cap, nlook, rscale, e_id, tol=None):
    """(nw, cut): the size of the wanted set, grown over a tie at its edge
    inside the larger of the Ritz tie window and the sum of the two
    absolute residuals, each counted only once it is at most
    TIE_RESIDUAL_FACTOR*tol, up to cap; cut is True when the tied set goes
    on past cap."""
    res = _counted(res, tol)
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
    return nw, cut


def block_davidson(self, H, nwant, mmax=60, tol=1e-8, maxmv=None, seed=0,
        mode=None, verbose=0, targets=None, target_residuals=None):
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
    two residuals, each counted only once it is at most
    TIE_RESIDUAL_FACTOR*tol, the wanted set grows to the end of the tied set, up to
    3*nwant (or mmax//3-2 when smaller); beyond that it is cut with a
    warning. The window is a sum of residuals, an eigenvalue error only up
    to the condition number of the levels: on the Hatano-Nelson chain of
    the module docstring nwant=3 cuts between the two copies of a level
    and returns three pairs, the cut ED makes for n=3
    (docs/nh_eigensolver_plan/phase2_checks.out). So the solver can
    return more than nwant pairs, and it does return all the copies of a
    level it found.

    - targets, target_residuals: the left run of Phase 4. The wanted
      pairs are then the Ritz values nearest the targets, one per target
      and each used once, grown over further values as close to a target
      as the sum of the two absolute residuals (_target_order); nwant is
      len(targets). target_residuals are absolute, default 0.

    Returns (theta, vectors, residuals, info): the Ritz values, the
    normalized vectors, the relative residuals and a dict with the number
    of products `nmv`, of iterations `iterations` and `converged`."""
    if mode is None: mode = arnolditk.arnoldimode
    if targets is not None:
        targets = np.asarray(targets, dtype=complex)
        nwant = len(targets)
        target_residuals = (np.zeros(nwant) if target_residuals is None
                else np.asarray(target_residuals, dtype=float))
    if mode != "ED":
        raise NotImplementedError("block_davidson: ED vectors only; MPS "
                "go to block_davidson_mps")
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
        if targets is None: o = _order(theta)
        else: o = _target_order(theta, targets, None, None, cap, rscale, e_id)[0]
        # the residuals of the leading Ritz pairs, formed explicitly
        nlook = min(len(o), cap + 2)
        X, HX, R, res = {}, {}, {}, np.full(len(theta), np.inf)
        for k in o[:nlook]:
            X[k] = _combine(self, basis.Z, C[:, k])
            HX[k] = _combine(self, basis.HZ, C[:, k])
            R[k] = HX[k] - theta[k] * X[k]
            res[k] = rel(theta[k], np.sqrt(abs(R[k].dot(R[k]))))
        # the wanted set, grown over a tie at its edge
        if targets is None:
            nw, cut = _tie_grow(theta, o, res, nwant, cap, nlook, rscale,
                    e_id, tol)
        else:
            nw, cut = _target_order(theta, targets, res, target_residuals,
                    cap, rscale, e_id, tol)[1:]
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


# ---------------------------------------------------------------------------
# Phase 4 of docs/nh_eigensolver_plan.md: the left states.

KAPPA_MAX = 1e12 # a group whose rotated left states have a larger norm raises
# block_davidson_pairs warns when a pair whose states were recombined (a
# group of several right or several left states) has a certificate above
# this times the tolerance; a Fable read of 2026-11-30, standing in for the
# author, picked this over a warning on every certificate above it, which
# fired on correct pairs (an untouched pair at kappa 1.2e3 reached 30 to 50
# times tol with the better energy, phase4_variants_ed.out)
PAIR_WARN = 10.


def _target_order(theta, targets, res, tres, cap, rscale, e_id, tol=None):
    """(o, nw, cut) of a run that looks for the Ritz values nearest given
    targets (the left run of Phase 4, targets the conjugates of the right
    levels). o[:len(targets)] takes one Ritz value per target, each value
    used once (an assignment of least summed distance), in the order of the
    targets; the rest follows by the distance to the nearest target. The
    wanted set grows over the next values that are as close to a target as
    the sum of the two absolute residuals, or the Ritz tie window, up to
    cap, as _tie_grow grows over a tie. res is relative (as rel()), tres
    the absolute residuals of the targets; the residual of a Ritz value
    counts only once it is at most TIE_RESIDUAL_FACTOR*tol, as in
    _tie_grow; a value with no residual yet (inf) stops the growth, so cut is True only when a value whose
    residual was formed would have grown the set past cap."""
    from scipy.optimize import linear_sum_assignment
    theta = np.asarray(theta)
    targets = np.asarray(targets)
    nt = len(targets)
    D = np.abs(targets[:, None] - theta[None, :])
    ti, ki = linear_sum_assignment(D)
    first = [int(k) for _, k in sorted(zip(ti, ki))]
    rest = [k for k in np.argsort(D.min(axis=0), kind="stable")
            if k not in first]
    o = np.array(first + rest, dtype=int)
    if res is None: return o, min(nt, len(o)), False
    win = _tie_window(theta)
    nw = min(nt, len(o))
    rc = _counted(np.where(np.isfinite(res), res, 0.), tol)
    def near(k):
        if not np.isfinite(res[k]): return False
        t = int(np.argmin(D[:, k]))
        ra = rc[k] * (rscale + abs(theta[k] - e_id))
        return D[t, k] <= max(win, tres[t] + ra)
    while nw < min(cap, len(o)) and near(o[nw]): nw += 1
    cut = nw == cap and len(o) > cap and near(o[cap])
    return o, nw, cut


def _biorthogonal_coefficients(M, G):
    """X such that L' = L X has L'^dag R = 1 with the least norm, L' in
    the span of L: X = G^+ M (M^dag G^+ M)^-1, with M = L^dag R and
    G = L^dag L. For one left state per right state and an invertible M
    this is M^-dag; for one right state it is the projection of r on the
    span of L, as algebra._left_in_eigenspace takes it. Raises when the
    group has fewer left than right states, or when the span of L does
    not reach every right state: the singular values of G^(+1/2) M, the
    overlaps of the right states with an orthonormal basis of span(L),
    have their smallest below 1/KAPPA_MAX of the largest (and of 1).

    The test used to read the smallest singular value of the formed
    product M^dag G^+ M against KAPPA_MAX^-2 = 1e-24. That product carries
    a rounding of about 1e-16 of its largest value, so a rank-deficient
    group (one left state of a level against four right ones) passed with
    1e-18 to 1e-16, and the rotated left states had |L'^dag R - 1| of 2.6
    to 230 (2026-12-06 hole hunt, finding nh-5)."""
    m, n = M.shape
    if m < n:
        raise ValueError("pair_left_right: a group has %d left and %d right "
                "states, so its left states cannot be biorthogonal" % (m, n))
    w, U = np.linalg.eigh((G + G.conj().T) / 2)
    keep = w > GRAM_FLOOR * w.max()
    Gp = (U[:, keep] / w[keep]) @ U[:, keep].conj().T
    Y = (U[:, keep] / np.sqrt(w[keep])).conj().T @ M # G^(+1/2) M, rotated
    s = np.linalg.svd(Y, compute_uv=False)
    if len(s) < n or not s[-1] > 0. or s[-1] < max(1., s[0]) / KAPPA_MAX:
        raise ValueError("pair_left_right: the left states of a group are "
                "(near) orthogonal to its right states, smallest singular "
                "value of G^(+1/2) M %.1e" % (s[-1] if len(s) == n else 0.))
    W = M.conj().T @ Gp @ M
    return Gp @ M @ np.linalg.inv(W)


def pair_left_right(er, ra, el, rl, M, G, win=None):
    """The pairing of right and left states of Phase 4 of
    docs/nh_eigensolver_plan.md, the author's choice 6 of 2026-11-30, as a
    pure function of numbers.

    - er, ra: the n right values and their absolute residuals.
    - el, rl: the m >= n left values (eigenvalues of H^dagger, near the
      conjugates of er) and their absolute residuals.
    - M = L^dag R (m x n) and G = L^dag L (m x m), measured on unit
      vectors.
    - win: the Ritz tie window, default that of the values er.

    Each right state takes the nearest conjugate left value, each left
    state used once (linear_sum_assignment on |er_i - conj(el_j)|). The
    groups start as the levels closer than the larger of the tie window
    and the sum of their two right residuals, and every left state that
    was not assigned joins the group of its nearest right level when it is
    as close as the larger of the tie window, the sum of the two residuals
    and kappa*r of that level. Such an extra left state is meant to be a
    copy of the level; one of another level enters the rotation with its
    overlap, which raises the left residual and lowers kappa, and the
    final measurement shows it. Inside a
    group the left states are rotated by _biorthogonal_coefficients. kappa
    of a pair is the norm of its rotated left state, 1/|<l|r>| of the unit
    pair for a group of one, and groups whose levels are closer than
    kappa*r of either are joined, r the larger of the two residuals of the
    pair; this repeats until the groups stop changing.

    Returns (groups, X, kappa, assigned): groups a list of (rights, lefts)
    index lists, X[g] the coefficients of the rotated left states of group
    g on its lefts (len(lefts) x len(rights)), kappa per right state, and
    the left index assigned to each right state."""
    from scipy.optimize import linear_sum_assignment
    er, el = np.asarray(er, dtype=complex), np.asarray(el, dtype=complex)
    ra, rl = np.asarray(ra, dtype=float), np.asarray(rl, dtype=float)
    n, m = len(er), len(el)
    if m < n:
        raise ValueError("pair_left_right: %d left values for %d right "
                "values" % (m, n))
    if win is None: win = _tie_window(er)
    D = np.abs(er[:, None] - np.conjugate(el)[None, :])
    ri, lj = linear_sum_assignment(D)
    assigned = np.empty(n, dtype=int)
    assigned[ri] = lj
    extras = [j for j in range(m) if j not in set(lj.tolist())]
    # union-find over the right states
    parent = list(range(n))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    def union(i, k):
        a, b = find(i), find(k)
        if a != b: parent[max(a, b)] = min(a, b)
    rad = np.full(n, 0.) # kappa*r, absolute, 0 before the first rotation
    for _ in range(n + 1):
        for i in range(n):
            for k in range(i + 1, n):
                if abs(er[i] - er[k]) <= max(win, ra[i] + ra[k], rad[i],
                        rad[k]):
                    union(i, k)
        roots = sorted(set(find(i) for i in range(n)))
        groups = []
        for g in roots:
            rights = [i for i in range(n) if find(i) == g]
            groups.append((rights, [int(assigned[i]) for i in rights]))
        for j in extras: # joined to the group of the nearest right level
            i = int(np.argmin(D[:, j]))
            if D[i, j] <= max(win, ra[i] + rl[j], rad[i]):
                for rights, lefts in groups:
                    if i in rights: lefts.append(j)
        X, kappa = [], np.empty(n)
        for rights, lefts in groups:
            Mg = M[np.ix_(lefts, rights)]
            Gg = G[np.ix_(lefts, lefts)]
            Xg = _biorthogonal_coefficients(Mg, Gg)
            X.append(Xg)
            for a, i in enumerate(rights):
                kappa[i] = np.sqrt(abs(np.vdot(Xg[:, a], Gg @ Xg[:, a])))
        if np.any(kappa > KAPPA_MAX):
            raise ValueError("pair_left_right: kappa %.1e above %.0e"
                    % (kappa.max(), KAPPA_MAX))
        newrad = kappa * np.maximum(ra, rl[assigned])
        before = [find(i) for i in range(n)]
        for i in range(n):
            for k in range(i + 1, n):
                if abs(er[i] - er[k]) <= max(win, ra[i] + ra[k], newrad[i],
                        newrad[k]):
                    union(i, k)
        rad = newrad
        if [find(i) for i in range(n)] == before: break
    return groups, X, kappa, assigned


# ---------------------------------------------------------------------------
# Phase 3 of docs/nh_eigensolver_plan.md: the same solver on MPS.
#
# The rule is that an approximation is allowed where it costs only speed,
# and not where a number is reported. The basis Z is compressed to the
# chain's maxm (a search space, S is measured so it need not be
# orthonormal). The products HZ are formed with the maxm cap lifted and the
# cutoff at 0, so that S, A and K are those of H in span(Z) up to the floor
# of the density-matrix apply, about 1e-8 of the norms; a combination of
# the stored products is not used as the product of a combination after a
# restart, since under truncation it is not (the defect of the Arnoldi
# relation). The reported numbers are measured on the compressed Ritz
# vector itself: its energy is its own Rayleigh quotient and its residual
# the session's untruncated residual_norm.

MPS_REJECT = 1e-4 # a new direction is dropped below this of its norm
MPS_MEASURES = 3 # failed measurements before a pair is locked
MPS_TOL_MIN = 1e-6 # default tolerance, relative to the scale
MPS_CUTOFF_FACTOR = 30. # and at least this times sqrt(cutoff)
MPS_TRIGGER_MIN = 1e-7 # floor of the matrix residual that triggers a measure
# The matrix residuals stall above the tolerance when the bond dimension
# limits the basis: at maxm=20 on the 10-site PT chain they stopped at 1e-5
# to 8e-5 from about iteration 60, against a trigger of 3e-5, and the run
# spent its budget of 4000 products (807 s) for measured residuals of
# 6.7e-5 or less. A stall triggers the measurement too: the largest
# matrix residual of the nwant first pairs, at its lowest over the last
# MPS_STALL_WINDOW iterations, above MPS_STALL_FACTOR times its lowest
# over the iterations before.
MPS_STALL_WINDOW = 15
MPS_STALL_FACTOR = 0.5


class _Lifted:
    """The session at maxm=cap (uncapped for None) and cutoff 0 inside the
    block, at the chain's values after it."""

    def __init__(self, chain, cap=None):
        from .. import vev
        self.chain = chain
        self.cap = vev._UNCAPPED if cap is None else int(cap)

    def __enter__(self):
        # through the override, since StaticOperator*MPS sends the
        # chain's truncation to the session at the point of use
        from ..mpsalgebra import truncation_override
        self._ov = truncation_override(self.chain, self.cap, 0.)
        self._ov.__enter__()

    def __exit__(self, *args):
        self._ov.__exit__(*args)


def _seeded_mps(self, rng, m):
    """A random normalized MPS of bond dimension m from the seeded
    generator rng: pyitensor's randomMPS with rng= on "python", the
    std::mt19937_64 starts of clik_random_starts on v3. In a conserved
    sector it is the random state of the chain there, without the seed."""
    from ..mps import MPS
    if getattr(self, "conserved_sector", None):
        v = self.random_mps()
        return v * (1. / np.sqrt(abs(v.dot(v))))
    if self.itensor_version == "python":
        from ..pyitensor.mpsalgebra import randomMPS
        h = randomMPS(self._session.sites, int(m), rng=rng)
    else:
        h = self._session.clik_random_starts(int(m), int(rng.integers(2**31)))[0]
    v = MPS(self, cpp_handle=h).copy()
    return v * (1. / np.sqrt(abs(v.dot(v))))


class _MPSBasis(_Basis):
    """Z compressed to the chain's maxm, HZ with the cap lifted."""

    def __init__(self, chain, M, hz_maxm=None):
        _Basis.__init__(self, None)
        self.chain, self.M, self.hz_maxm = chain, M, hz_maxm

    def product(self, v):
        with _Lifted(self.chain, self.hz_maxm):
            hv = self.M * v
        self.nmv += 1
        return hv

    def add(self, v, hv=None):
        if hv is None: hv = self.product(v * (1. / np.sqrt(abs(v.dot(v)))))
        else: raise ValueError("_MPSBasis.add: the product is always formed")
        _Basis.add(self, v, hv * np.sqrt(abs(v.dot(v))))

    def orthogonalize(self, v):
        """v minus its projection on span(Z), with the measured S, by one
        weighted sum per pass (two passes), and the ratio of its norm after
        to before."""
        n0 = np.sqrt(abs(v.dot(v)))
        if not n0 > 0. or len(self.Z) == 0: return v, (1. if n0 > 0. else 0.)
        for _ in range(2):
            b = np.array([z.dot(v) for z in self.Z])
            w, U = np.linalg.eigh((self.S + self.S.conj().T) / 2)
            keep = w > GRAM_FLOOR * w.max()
            a = U[:, keep] @ ((U[:, keep].conj().T @ b) / w[keep])
            v = _combine(self.chain, [v] + self.Z, [1.] + list(-a))
        n1 = np.sqrt(abs(v.dot(v)))
        return v, n1 / n0


def _at_maxm(self, x):
    """Whether maxm can be what limits the MPS x: maxm is below the largest
    bond dimension of the Hilbert space, and on "python" the largest link
    of x has reached maxm (v3 has no such query). At maxm=8 on 6 spins
    1/2 nothing truncates although a state can have links of 8."""
    dims = [self._session.site_dim(i) for i in range(1, self.ns + 1)]
    if len(dims) < 2: return False
    left = np.cumprod(dims)[:-1]
    right = np.cumprod(dims[::-1])[:-1][::-1]
    if self.maxm >= max(min(l, r) for l, r in zip(left, right)): return False
    if self.itensor_version == "python":
        from ..pyitensor.chain import _max_link_dim
        return _max_link_dim(x.cpp_handle) >= self.maxm
    return True


def _match_record(records, e, ra, win, used):
    """The index of the record of a failed level that the measured pair
    (e, absolute residual ra) is, or None: the nearest one not matched yet
    in this measurement, within the larger of the Ritz tie window and 50
    times the two residuals (the factor of the gate of Phase 3, the
    largest eigenvalue condition number met on its chains)."""
    best, bestd = None, None
    for i, (e0, r0, n) in enumerate(records):
        if i in used: continue
        d = abs(e - e0)
        if d <= max(win, 50 * (ra + r0)) and (best is None or d < bestd):
            best, bestd = i, d
    if best is not None: used.add(best)
    return best


def block_davidson_mps(self, H, nwant, mmax=40, tol=None, maxmv=None,
        seed=0, direction="product", hz_maxm=None, verbose=0, targets=None,
        target_residuals=None):
    """block_davidson on MPS ("python" and v3, in the conserved sector when
    the chain has one), as Phase 3 of docs/nh_eigensolver_plan.md describes it. Not wired into
    get_excited_states: that is the first of the author's choices of the
    plan, after Phase 5.

    - tol: relative to the scale of nhdmrg()'s certificate, default the
      larger of MPS_TOL_MIN and MPS_CUTOFF_FACTOR*sqrt(cutoff); below it
      the compression of the returned state alone sets the residual.
    - direction: how a residual vector that expands the basis is formed,
      "product" (H applied to the compressed Ritz vector, one product) or
      "sum" (sum_i c_i (HZ_i - theta Z_i), no product, 2*len(Z) terms).
    - hz_maxm: the bond dimension of the stored products, None for no cap.
    - maxmv: the budget of products H*x, default 200*mmax. An added
      vector costs two products with direction="product" (its residual
      and its own product), and a restart forms the products of the kept
      vectors anew: on the 4-site Lindbladian a run that the ED solver
      converges in 1632 to 2250 products spent 100*mmax = 4000 here.
    - targets, target_residuals: the left run of Phase 4, as in
      block_davidson.

    The stop has two steps. When the residual of every wanted pair read
    from the matrices is below max(tol, MPS_TRIGGER_MIN), or when these
    residuals stall (MPS_STALL_WINDOW), every wanted
    Ritz vector is formed, compressed to maxm, and measured: its energy is
    its own Rayleigh quotient and its residual is residual_norm with
    nothing truncated. The pairs that pass are converged; one that fails is
    expanded with the residual vector of its compressed state. A level
    whose measured state reached maxm and failed MPS_MEASURES measurements
    is locked and returned with its measured residual and a warning that
    names maxm; the failures are counted per level (_match_record), not per
    position in the order. Any other pair above the tolerance comes back
    only when the budget maxmv is spent, or when no direction can be
    added, with a warning that says which.

    info holds the products `nmv`, the `iterations`, `converged` (every
    returned pair below tol), the `measures`, the `stalls` that triggered
    one, the positions of the `locked` pairs and the `matrix_residuals`.

    Returns (energies, vectors, residuals, info) as block_davidson, the
    energies one-sided and the residuals measured."""
    from ..excited import send_session_parameters
    from ..mpsalgebra import residual_norm_untruncated
    if self.itensor_version not in ("python", 3):
        raise NotImplementedError("block_davidson_mps: itensor_version="
                "\"python\" or 3 only")
    sector = getattr(self, "conserved_sector", None)
    if sector:
        from ..multioperatortk.charge import multioperator_charge
        q = multioperator_charge(self, H, tuple(sorted(sector)))
        if q is None or any(q):
            raise ValueError("block_davidson_mps: H does not conserve %s, so "
                    "it has no levels in the sector" % ", ".join(sector))
    if direction not in ("product", "sum"):
        raise ValueError("block_davidson_mps: direction must be \"product\" "
                "or \"sum\", not %r" % (direction,))
    if targets is not None:
        targets = np.asarray(targets, dtype=complex)
        nwant = len(targets)
        target_residuals = (np.zeros(nwant) if target_residuals is None
                else np.asarray(target_residuals, dtype=float))
    if nwant < 1: raise ValueError("block_davidson_mps: nwant must be >= 1")
    if mmax < 3 * (nwant + 2):
        raise ValueError("block_davidson_mps: mmax=%d is below "
                "3*(nwant+2)=%d" % (mmax, 3 * (nwant + 2)))
    send_session_parameters(self)
    rscale, e_id = _scale(H)
    if tol is None:
        tol = max(MPS_TOL_MIN, MPS_CUTOFF_FACTOR * np.sqrt(self.cutoff))
    trigger = max(tol, MPS_TRIGGER_MIN)
    if maxmv is None: maxmv = 200 * mmax
    rng = np.random.default_rng(seed)
    M = self.toMPO(H, mode="DMRG")
    basis = _MPSBasis(self, M, hz_maxm)
    cap = max(nwant, min(3 * nwant, mmax // 3 - 2))
    m0 = max(1, min(self.maxm, 10))

    def rel(e, r): return r / (rscale + abs(e - e_id))

    def measure(x):
        """(E, r): the Rayleigh quotient of x and its relative residual."""
        x = x * (1. / np.sqrt(abs(x.dot(x))))
        e = complex(x.aMb(H, x))
        return e, x, rel(e, residual_norm_untruncated(self, H, x, x * e))

    def compressed_residual(x, e):
        hx = basis.product(x)
        return _combine(self, [hx, x], [1., -e])

    b = nwant + 2
    tries = 0
    while len(basis) < b:
        v, ratio = basis.orthogonalize(_seeded_mps(self, rng, m0))
        if ratio > MPS_REJECT: basis.add(v)
        else:
            tries += 1
            if tries > 20:
                raise ValueError("block_davidson_mps: the space has fewer "
                        "than nwant+2=%d states" % b)
    # The failed measurements are counted per level, not per position in
    # the order: the order of tied levels is noise at these residuals (the
    # four PT levels of one real part came back in another order in every
    # seed). A failure counts toward the lock only when the measured state
    # is at maxm (_at_maxm), since only then can the bond dimension be what
    # limits it; any other stall measures and expands, and the budget ends
    # it with its own message.
    records = [] # [energy, absolute residual, failures counted toward the lock]
    lockedslots = set() # positions of the locked levels in the last measurement
    hist = [] # largest matrix residual of the unlocked wanted pairs, per iteration
    nmeasure, nstall = 0, 0
    stalled = False # nothing could be added: the basis spans the space
    it = 0
    while True:
        it += 1
        theta, C = basis.ritz()
        if targets is None: o = _order(theta)
        else: o = _target_order(theta, targets, None, None, cap, rscale, e_id)[0]
        nlook = min(len(o), cap + 2)
        rho = np.full(len(theta), np.inf)
        for k in o[:nlook]:
            rho[k] = rel(theta[k], basis.matrix_residual(theta[k], C[:, k]))
        if targets is None:
            nw, cut = _tie_grow(theta, o, rho, nwant, cap, nlook, rscale,
                    e_id, tol)
        else:
            nw, cut = _target_order(theta, targets, rho, target_residuals,
                    cap, rscale, e_id, tol)[1:]
        b = nw + 2
        want = list(o[:nw])
        spent = basis.nmv >= maxmv
        if verbose > 0:
            print("block_davidson_mps it", it, "basis", len(basis), "nmv",
                    basis.nmv, "theta", np.round(theta[want], 8),
                    "rho", ["%.1e" % rho[k] for k in want])
        expand = {} # position in o -> direction vector
        free = [rho[o[j]] for j in range(nw) if j not in lockedslots]
        hist.append(max(free) if free else 0.)
        W = MPS_STALL_WINDOW
        stall = (len(hist) >= 2 * W and
                 min(hist[-W:]) > MPS_STALL_FACTOR * min(hist[:-W]))
        if stall or spent or stalled or all(rho[o[j]] <= trigger or
                j in lockedslots for j in range(nw)):
            hist = []
            if stall: nstall += 1
            # the measurement of every wanted pair
            out, used, lockedslots = [], set(), set()
            win = _tie_window(theta)
            for j, k in enumerate(want):
                e, x, r = measure(_combine(self, basis.Z, C[:, k]))
                nmeasure += 1
                ra = r * (rscale + abs(e - e_id))
                i = _match_record(records, e, ra, win, used)
                if r <= tol:
                    if i is not None: records[i][2] = 0
                else:
                    if i is None:
                        records.append([e, ra, 0])
                        i = len(records) - 1
                        used.add(i)
                    records[i][0], records[i][1] = e, ra
                    if _at_maxm(self, x): records[i][2] += 1
                    if records[i][2] >= MPS_MEASURES: lockedslots.add(j)
                out.append((e, x, r))
            fail = [j for j, (e, x, r) in enumerate(out)
                    if not r <= tol and j not in lockedslots]
            done = not fail
            if done or spent or stalled:
                es = np.array([e for e, x, r in out])
                rs = np.array([r for e, x, r in out])
                if cut:
                    warnings.warn("block_davidson_mps: the tied set at the "
                            "edge of the wanted levels is cut at %d" % cap,
                            RuntimeWarning, stacklevel=2)
                bad = [j for j in range(nw) if not rs[j] <= tol]
                if bad:
                    why = []
                    if any(j in lockedslots for j in bad):
                        why.append("the bond dimension maxm=%d (cutoff %g) "
                                "limits %d of them, which reached maxm and "
                                "failed %d measurements" % (self.maxm,
                                self.cutoff, len(lockedslots), MPS_MEASURES))
                    if fail and spent:
                        why.append("the budget of %d products is spent" % maxmv)
                    if fail and stalled:
                        why.append("no new direction could be added to the "
                                "basis")
                    warnings.warn("block_davidson_mps: %d of %d pairs are "
                            "above the tolerance %.1e (largest measured "
                            "relative residual %.1e): %s"
                            % (len(bad), nw, tol, np.nanmax(rs[bad]),
                               "; ".join(why)),
                            RuntimeWarning, stacklevel=2)
                info = {"nmv": basis.nmv, "iterations": it, "converged":
                        not bad, "measures": nmeasure, "stalls": nstall,
                        "locked": sorted(lockedslots),
                        "matrix_residuals": rho[want]}
                return es, [x for e, x, r in out], rs, info
            for j in fail: # expanded with the residual of the compressed state
                e, x, r = out[j]
                expand[want[j]] = compressed_residual(x, e)
        if len(basis) + b > mmax:
            # thick restart on the first 2b Ritz vectors, S-orthonormal in
            # coefficient space, compressed, with their products formed anew
            keep = o[:max(1, min(2 * b, nlook, mmax - b - len(expand)))]
            Cn = []
            for k in keep:
                c = C[:, k].copy()
                for _ in range(2):
                    for q in Cn:
                        c = c - np.vdot(q, basis.S @ c) * q
                nc = np.sqrt(abs(np.vdot(c, basis.S @ c)))
                if nc > REJECT: Cn.append(c / nc)
            new = _MPSBasis(self, M, hz_maxm)
            new.nmv = basis.nmv
            for c in Cn:
                v, ratio = new.orthogonalize(_combine(self, basis.Z, c))
                if ratio > MPS_REJECT: new.add(v)
            basis = new
            # the residual vectors of the pairs that failed a measurement
            # are kept: their failure counts only with the expansion
            for r in expand.values():
                v, ratio = basis.orthogonalize(r)
                if ratio > MPS_REJECT: basis.add(v)
            continue
        for k in o[:b]:
            if k in expand or rho[k] <= trigger: continue
            if direction == "product":
                x = _combine(self, basis.Z, C[:, k])
                x = x * (1. / np.sqrt(abs(x.dot(x))))
                expand[k] = compressed_residual(x, theta[k])
            else:
                c = C[:, k]
                expand[k] = _combine(self, basis.HZ + basis.Z,
                        list(c) + list(-theta[k] * c))
        added = 0
        for k, r in expand.items():
            v, ratio = basis.orthogonalize(r)
            if ratio > MPS_REJECT:
                basis.add(v)
                added += 1
        if added == 0:
            v, ratio = basis.orthogonalize(_seeded_mps(self, rng, m0))
            if ratio > MPS_REJECT: basis.add(v)
            else: stalled = True # measured and returned at the next iteration


# ---------------------------------------------------------------------------
# Phase 4 of docs/nh_eigensolver_plan.md: the biorthogonal pairs.

def block_davidson_pairs(self, H, nwant, mps=None, **kwargs):
    """The nwant levels of smallest real part of H as biorthogonal pairs,
    Phase 4 of docs/nh_eigensolver_plan.md. Not wired into
    get_excited_states (the author's choices 1 and 4 of the plan).

    The right states come from block_davidson (ED vectors) or
    block_davidson_mps (mps=True; default: MPS unless the chain is pinned
    to ED or arnolditk.arnoldimode is "ED"), with kwargs passed on. The
    solver is then run on H^dagger with the conjugates of the right levels
    as targets (_target_order), so that a tied set cut by nwant gets the
    left states of its own members. pair_left_right pairs the two sides
    (the author's choice 6 of 2026-11-30) and rotates the left states of
    every group so that L'^dag R = 1; inside a group of more than one
    level both sides are then rotated by the two-sided Rayleigh-Ritz, the
    eigenvectors of L'^dag H R (the author's pick of 2026-11-30, measured
    in docs/nh_eigensolver_plan/phase4_variants_ed.out). Every reported
    number is measured on the final states: the energy is the biorthogonal
    value <l|H|r> with <l|r> = 1, and both residuals are taken at it
    (untruncated on MPS).

    Returns (energies, rights, lefts, info), in eigen_order of the
    energies, with real parts tied inside the largest absolute
    certificate. The rights are of unit norm and
    <l|r> = 1 for each pair; a right state of a group of more than one
    level is a combination of the right states of the group (compressed on
    MPS). info holds
    - `residuals`: the certificate of each pair, the larger of the right
      and the left residual at the biorthogonal energy, each per unit norm
      of its state and relative to c + |E - e_id| (nhdmrg()'s scale), with
      `right_residuals` and `left_residuals` apart; `tol` the tolerance of
      the two runs and `converged` per pair, the certificate at or below
      it. Each run converges its residual at its own Rayleigh quotient,
      and the certificate takes both at the biorthogonal energy, about
      kappa*r away, so the certificate of a pair left as the runs gave it
      can reach roughly kappa times tol while its biorthogonal energy is
      the better one (1.7 tol at kappa 16, 30 to 50 tol at kappa 1.2e3);
      no warning reads that. The two-sided step of a group can raise a
      right residual far above what the right run gave (to 2e-2 on the
      Hatano-Nelson chain at t_r/t_l = 0.05 and tol 1e-6, where the
      biorthogonal energies were still closer to the levels than the
      one-sided ones): a pair whose states were recombined warns when its
      certificate is above PAIR_WARN times tol;
    - `kappa`: ||l|| ||r|| / |<l|r>| of the final pair, and `kappa_r`,
      kappa times the certificate, relative as the certificate: times
      c + |E - e_id| it is the error the value can carry (the residual is
      a backward error); no warning reads it (the author's pick of
      2026-11-30);
    - `one_sided`: the Rayleigh quotients of the right run, `left_values`
      the values of the left run, `groups` the (rights, lefts) index lists
      of the pairing, `biorthogonality` the measured matrix L'^dag R;
    - `right_info` and `left_info`, the info of the two runs."""
    from . import algebra
    if mps is None:
        pinned = getattr(self, "mode", None) == "ED"
        mps = not pinned and arnolditk.arnoldimode != "ED"
    Hd = H.get_dagger()
    rscale, e_id = _scale(H)
    if mps:
        from ..mpsalgebra import residual_norm_untruncated
        solve = lambda Op, n, **kw: block_davidson_mps(self, Op, n, **kw)
        def residual(Op, x, e):
            return residual_norm_untruncated(self, Op, x, x * e)
        def braket(l, Op, r): return complex(l.aMb(Op, r))
    else:
        mo = {}
        def apply(Op, x):
            key = id(Op)
            if key not in mo: mo[key] = self.toMPO(Op, mode="ED")
            return mo[key] * x
        solve = lambda Op, n, **kw: block_davidson(self, Op, n, mode="ED", **kw)
        def residual(Op, x, e):
            v = apply(Op, x) - e * x
            return np.sqrt(abs(v.dot(v)))
        def braket(l, Op, r): return complex(l.dot(apply(Op, r)))
    def absres(rrel, e, eid): return rrel * (rscale + abs(e - eid))
    es, R, rs, info_r = solve(H, nwant, **kwargs)
    ra = np.array([absres(r, e, e_id) for r, e in zip(rs, es)])
    el, L, rls, info_l = solve(Hd, len(es), targets=np.conjugate(es),
            target_residuals=ra, **kwargs)
    rl = np.array([absres(r, e, np.conjugate(e_id)) for r, e in zip(rls, el)])
    M = np.array([[l.dot(r) for r in R] for l in L])
    G = np.array([[a.dot(b) for b in L] for a in L])
    groups, X, kappa0, assigned = pair_left_right(es, ra, el, rl, M, G)
    n = len(es)
    def lincomb(vs, c):
        if len(vs) == 1: return vs[0] * c[0] # no compression of a single state
        return _combine(self, vs, c)
    # the two-sided Rayleigh-Ritz inside each group (the author's pick of
    # 2026-11-30, after phase4_variants_ed.out): with the left states
    # L~ = L X of the pairing, the pencil (X^dag L^dag H R, X^dag L^dag R)
    # is solved, both matrices measured on the uncompressed L and R, and
    # both sides are rotated by its right and left eigenvectors, R y and
    # L (X z), so that each left state is one compressed sum of the
    # original ones. On ED X^dag L^dag R is the identity; on MPS L~ would
    # be a compressed sum, and the identity would hold only to the
    # truncation. Rotating the left states alone to L'^dag R = 1 mixed the
    # left states of distinct levels on the Hatano-Nelson chain at
    # t_r/t_l = 0.05 and raised their residuals from 1e-6 to 1e-2.
    import scipy.linalg as sla
    from scipy.optimize import linear_sum_assignment
    rights, lefts = [None] * n, [None] * n
    for (ri, lidx), Xg in zip(groups, X):
        Lg = [L[j] for j in lidx]
        if len(ri) == 1:
            rights[ri[0]], lefts[ri[0]] = R[ri[0]], lincomb(Lg, Xg[:, 0])
            continue
        Rg = [R[i] for i in ri]
        Traw = np.array([[braket(l, H, r) for r in Rg] for l in Lg])
        Tt = Xg.conj().T @ Traw
        Mt = Xg.conj().T @ M[np.ix_(lidx, ri)]
        theta, YR = sla.eig(Tt, Mt)
        # the left eigenvectors as Z = (Mt YR)^-dag, so that Z^dag Mt YR = 1:
        # Z^dag Tt = diag(theta) Z^dag Mt follows from Tt YR = Mt YR
        # diag(theta), and unlike the left vectors of eig they stay
        # biorthogonal inside a repeated eigenvalue (0.086 off the diagonal
        # of L^dag R on a degenerate level of the non-reciprocal chain)
        ZL = np.linalg.inv(Mt @ YR).conj().T
        # the new pairs take the slots of the right values nearest to them
        a, b = linear_sum_assignment(np.abs(np.asarray(es)[ri][:, None]
                - theta[None, :]))
        for x, y in zip(a, b):
            r = lincomb(Rg, YR[:, y])
            rights[ri[x]] = r * (1. / np.sqrt(abs(r.dot(r))))
            lefts[ri[x]] = lincomb(Lg, Xg @ ZL[:, y])
    for i in range(n): # <l|r> = 1, measured on the final (compressed) states
        lefts[i] = lefts[i] * (1. / np.conjugate(lefts[i].dot(rights[i])))
    energies = np.array([braket(lefts[i], H, rights[i]) for i in range(n)])
    rres, lres, kappa = np.empty(n), np.empty(n), np.empty(n)
    for i in range(n):
        e = energies[i]
        nl = np.sqrt(abs(lefts[i].dot(lefts[i])))
        nr = np.sqrt(abs(rights[i].dot(rights[i])))
        sc = rscale + abs(e - e_id)
        rres[i] = residual(H, rights[i], e) / nr / sc
        lres[i] = residual(Hd, lefts[i], np.conjugate(e)) / nl / sc
        kappa[i] = nl * nr / abs(lefts[i].dot(rights[i]))
    cert = np.maximum(rres, lres)
    if mps:
        tol = kwargs.get("tol")
        if tol is None:
            tol = max(MPS_TOL_MIN, MPS_CUTOFF_FACTOR * np.sqrt(self.cutoff))
    else: tol = kwargs.get("tol", 1e-8)
    # returned in eigen_order of the final energies, real parts tied inside
    # the larger of the Ritz tie window and the largest absolute
    # certificate, so that the order of a complex-conjugate pair is that of
    # the imaginary part and not the noise of the real parts
    cabs = cert * (rscale + np.abs(energies - e_id))
    p = algebra.eigen_order(energies, tol=max(_tie_window(energies),
            float(np.max(cabs))))
    mixed = np.zeros(n, dtype=bool) # the states of the pair were recombined
    for ri, lidx in groups:
        if len(ri) > 1 or len(lidx) > 1: mixed[ri] = True
    bad = np.flatnonzero(mixed & (cert > PAIR_WARN * tol))
    if len(bad):
        j = bad[int(np.argmax(cert[bad]))]
        warnings.warn("block_davidson_pairs: %d pairs recombined inside a "
                "kappa*r group by the two-sided Rayleigh-Ritz have a "
                "certificate above %g times the tolerance %.1e (largest "
                "%.1e, kappa*r %.1e, at E = %s): the pairs of an "
                "ill-conditioned group are mixed, and their values carry "
                "errors up to kappa*r" % (len(bad), PAIR_WARN, tol, cert[j],
                kappa[j] * cert[j], np.round(energies[j], 8)),
                RuntimeWarning, stacklevel=2)
    inv = np.empty(n, dtype=int)
    inv[p] = np.arange(n)
    rights, lefts = [rights[i] for i in p], [lefts[i] for i in p]
    B = np.array([[l.dot(r) for r in rights] for l in lefts])
    groups = [([int(inv[i]) for i in ri], lidx) for ri, lidx in groups]
    info = {"residuals": cert[p], "right_residuals": rres[p],
            "left_residuals": lres[p], "kappa": kappa[p],
            "kappa_r": (kappa * cert)[p], "one_sided": np.asarray(es)[p],
            "left_values": np.asarray(el), "groups": groups,
            "biorthogonality": B, "right_info": info_r, "left_info": info_l,
            "tol": tol, "converged": cert[p] <= tol}
    return energies[p], rights, lefts, info
