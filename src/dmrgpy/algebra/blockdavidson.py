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
    raise NotImplementedError("block_davidson: ED vectors only; MPS go "
            "to block_davidson_mps")


def _tie_grow(theta, o, res, nwant, cap, nlook, rscale, e_id):
    """(nw, cut): the size of the wanted set, grown over a tie at its edge
    inside the larger of the Ritz tie window and the sum of the two
    absolute residuals, up to cap; cut is True when the tied set goes on
    past cap."""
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
        nw, cut = _tie_grow(theta, o, res, nwant, cap, nlook, rscale, e_id)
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
        c = self.chain
        c._session.set_sweep_params(self.cap, c.nsweeps, 0., c.noise)

    def __exit__(self, *args):
        c = self.chain
        c._session.set_sweep_params(c.maxm, c.nsweeps, c.cutoff, c.noise)


def _seeded_mps(self, rng, m):
    """A random normalized MPS of bond dimension m from the seeded
    generator rng: pyitensor's randomMPS with rng= on "python", the
    std::mt19937_64 starts of clik_random_starts on v3."""
    from ..mps import MPS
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
        seed=0, direction="product", hz_maxm=None, verbose=0):
    """block_davidson on MPS ("python", v3 outside a conserved sector), as
    Phase 3 of docs/nh_eigensolver_plan.md describes it. Not wired into
    get_excited_states: that is the first of the author's choices of the
    plan, after Phase 5.

    - tol: relative to the scale of nhdmrg()'s certificate, default the
      larger of MPS_TOL_MIN and MPS_CUTOFF_FACTOR*sqrt(cutoff); below it
      the compression of the returned state alone sets the residual.
    - direction: how a residual vector that expands the basis is formed,
      "product" (H applied to the compressed Ritz vector, one product) or
      "sum" (sum_i c_i (HZ_i - theta Z_i), no product, 2*len(Z) terms).
    - hz_maxm: the bond dimension of the stored products, None for no cap.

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
    if getattr(self, "conserved_sector", None):
        raise NotImplementedError("block_davidson_mps: a conserved sector "
                "is not supported yet")
    if direction not in ("product", "sum"):
        raise ValueError("block_davidson_mps: direction must be \"product\" "
                "or \"sum\", not %r" % (direction,))
    if nwant < 1: raise ValueError("block_davidson_mps: nwant must be >= 1")
    if mmax < 3 * (nwant + 2):
        raise ValueError("block_davidson_mps: mmax=%d is below "
                "3*(nwant+2)=%d" % (mmax, 3 * (nwant + 2)))
    send_session_parameters(self)
    rscale, e_id = _scale(H)
    if tol is None:
        tol = max(MPS_TOL_MIN, MPS_CUTOFF_FACTOR * np.sqrt(self.cutoff))
    trigger = max(tol, MPS_TRIGGER_MIN)
    if maxmv is None: maxmv = 100 * mmax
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
        o = _order(theta)
        nlook = min(len(o), cap + 2)
        rho = np.full(len(theta), np.inf)
        for k in o[:nlook]:
            rho[k] = rel(theta[k], basis.matrix_residual(theta[k], C[:, k]))
        nw, cut = _tie_grow(theta, o, rho, nwant, cap, nlook, rscale, e_id)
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
