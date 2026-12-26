"""The level of smallest real part of a non-Hermitian Hamiltonian by a
restarted Chebyshev filter on an ellipse, nh_gs_method="filter", on
itensor_version=3 and "python".

The idea is that of a polynomial filter. A polynomial p(H) multiplies the
weight of each right eigenvector by p(E_n), so a p that is large at the
wanted level and small on the rest of the spectrum projects onto it, as
e^{-tau H} does in imaginary time, with a degree K in place of a time.
For a spectrum inside an ellipse with foci c +- d the Chebyshev polynomial
T_K((z - c)/d) is the best such p (Manteuffel, Numer. Math. 28, 307; Saad,
Math. Comp. 42, 567): it grows as rho(z)^K, where rho(z) = |w| with
w + 1/w = 2(z - c)/d labels the confocal ellipse through z. Scaled to be 1
at the target gamma, the weight of a level E against gamma's goes as
(rho(E)/rho(gamma))^K, so every level inside the ellipse through the
unwanted spectrum dies at the rate max rho(unwanted)/rho(gamma) per
degree. Each step of Saad's three-term recurrence,
x_{k+1} = (2 s_{k+1}/d)(H - c) x_k - s_k s_{k+1} x_{k-1}, is one sum of
three terms, truncated once by the random sketch (pyitensor/sketch.py,
docs/development.md 4.17).

The route, in order:

1. A sketched Arnoldi of ARNOLDI_DIM vectors from a random MPS gives Ritz
   values that outline the spectrum.
2. The ellipse (_ellipse). The target gamma is the Ritz value of smallest
   real part. The left vertex a is the real part of the (p+1)-th Ritz
   value, kept LEFT_GAP of the width right of gamma. Every Ritz value seen
   right of a is unwanted, inflated by ELLIPSE_MARGIN about its centroid
   and clipped at a. The foci c +- d are complex and free: they minimize
   max(rho(unwanted), RHO_FLOOR)/rho(gamma) by Nelder-Mead, from the best
   of an axis-aligned ellipse over the band of the unwanted values and
   the same ellipse along their principal axes. So the ellipse may be
   tilted, off the real axis and asymmetric in Im, and every unwanted
   value right of a is damped relative to gamma, also one of large |Im|
   that an ellipse along the real axis would leave outside. RHO_FLOOR
   keeps the semi-minor axis at least FLAT_FLOOR times the semi-major one
   about the unwanted values: on a real spectrum the optimum is a segment,
   and a non-normal H then amplifies directions just off it. Two more
   constraints: no converged level between gamma and a may grow faster
   than gamma, and no point left of gamma over the band of Im seen may be
   damped against it, which keeps a lower level that no Ritz value has
   found yet (the guard, GUARD; kept while it costs at most GUARD_COST
   times the degree of the ellipse without it).
3. A block of p = FILTER_BLOCK vectors (FILTER_BLOCK_V3 on v3) is
   filtered to the degree that damps the unwanted values by DAMPING
   (FILTER_DEGREE to MAX_DEGREE), and the last FILTER_KEEP iterates of
   each go to a Rayleigh-Ritz with exact overlaps <i|j>, <i|H|j>
   (mpsalgebra.overlap_matrix on "python"). The residual of each Ritz pair
   near the bottom comes from <i|H^dagger H|j> on "python", with nothing
   truncated, and on v3 from the norm of one sketched sum of all the terms
   (Chain::combination_norms) at RESIDUAL_RANK times maxm.
4. The pair is taken as nhlevels.ground_pair takes it: the accepted pairs
   (residual below RITZ_TOL), the smallest real part among those below the
   certificate's tolerance, a tie inside the Ritz tie window by residual
   (nhlevels._select_ground). The pass of best progress is kept, and
   progress is a lower level first, then a smaller residual. Two Ritz
   values are one level within LEVEL_FACTOR times their residuals in the
   complex plane, and two levels are ordered by real part only beyond the
   sum of their residuals and the tie window. The block restarts from the
   picked vector and the lowest Ritz vectors, and the ellipse is drawn
   again.
5. The passes stop at STOP_FACTOR times the certificate's tolerance, below
   NEAR_FACTOR times it at a pass that does not halve the residual (each
   such pass runs at the smallest degree), or
   when the best relative residual has not dropped below STALL_GAIN of
   the best before over STALL_PASSES passes (a stall); the pass after one
   without gain runs at the smallest degree. A stop waits while a Ritz
   value below the pair, at a residual from the tolerance to HOLD_TOL,
   still drops (the hold), until the residual of the pair is below
   GAP_STOP times its distance to the closest certified Ritz value, and
   to CLUSTER_STOP times the tolerance next to a Ritz value of the same
   real part other than its conjugate; when such values fill the block,
   it grows, up to BLOCK_MAX vectors.

The left state is conj(psir) when H^T = H is proven
(canonical.is_complex_symmetric), exactly as in nhlevels._left_state.
Otherwise the same filter runs under H^dagger, whose spectrum is the
conjugate of H's and so is its ellipse, from conj(psir) with the target
fixed at conj(theta); the left Ritz vector closest to conj(theta) is
taken, and within the window of nhlevels._left_state the one that pairs
best with psir. A left run that ends above LEFT_RETRY runs again from a
random start. The pair is biorthonormalized as ground_pair's is.

On "python" a step is one sketched sum of three terms
(mpsalgebra.sketched_sum). v3 exposes no sketched sum with an MPO term, so
there a step is the session's sketched apply (apply_pure_operator)
followed by its sketched sum (sum_mps_weighted, method="exact"): two
truncations at maxm per step in place of one.

gs_energy_filter is the certificate path of
nhlevels.gs_energy_imaginary_time: the truncated certificate routes,
nhdmrg.measure_exact is the verdict, and nhdmrg.store_nh_pair stores.
Every switch of route warns (UserWarning), every warning about the pair
returned is a RuntimeWarning. When the filter raises, or fails the
truncated certificate without a stall, or with its two runs on two
levels, the imaginary-time route runs, and the pair of smaller exact
backward error is kept, unless that pair lies above the filter's. A lower
Ritz value left unresolved, or a stall where maxm holds the whole space,
asks the imaginary-time route for its level (_resolve_lower). A filter
that stalled with both runs on one level while maxm truncates keeps its
pair and warns naming maxm: the imaginary-time route at the same maxm
never did better. On top of the certificate, a pair whose kappa b^2 times
the scale over the gap is not below the tolerance warns
(_check_condition): on an ill-conditioned level, or next to a close one, a
small residual does not fix the eigenvalue.
"""

import time
import warnings

import numpy as np

from . import mps
from . import nhlevels as _nl
from .multioperatortk.staticoperator import symbolic

# p and q: (2, 2) took 0.61, 0.61 and 0.76 of the time of (3, 3) at the
# same exact certificate on "python" (40 sites, maxm 32: the Heisenberg
# chain with 0.3i Sz_0, the non-reciprocal t-V chain, the PT chain), and
# (3, 2) 0.82, 0.91 and 1.22; a smallest degree of 24 or 32 was not
# faster. But p = 2 converged to a higher level of the random chain (12
# sites) in 1 of 6 starts on "python", warned, and found no accepted Ritz
# pair in 3 of 3 on v3, where a step is cut twice; p = 3 found the level
# in every start on both (q = 2 or 3)
FILTER_BLOCK = 3      # p on "python", vectors in the block
FILTER_BLOCK_V3 = 3   # p on v3
FILTER_KEEP = 2       # q, last iterates of each vector in the Rayleigh-Ritz
FILTER_DEGREE = 16    # K, the smallest degree of one pass
MAX_DEGREE = 64       # the largest
DAMPING = 0.1         # the damping of the unwanted levels a pass aims at
ARNOLDI_DIM = 16      # vectors of the sketched Arnoldi that draws the ellipse
MAX_PASSES = 40
STOP_FACTOR = 0.1     # stop at this times the certificate's tolerance
# Below NEAR_FACTOR times the tolerance a pass that does not bring the
# residual below NEAR_GAIN of the last one stops. The stop reads the right
# run's residual, and the certificate of the pair is about sqrt(kappa)
# times it: at 0.5 the random chain (12 sites, kappa 5) stopped at
# certificates of 5e-5 to 1.4e-4, one of them above the tolerance
NEAR_FACTOR = 0.2
NEAR_GAIN = 0.5
STALL_PASSES = 2      # passes without gain that stop the filter
STALL_GAIN = 0.95     # a pass gains when it is below this times the best before
GUARD = "auto"        # the points left of gamma: "on", "off", or "auto", on
                      # while it costs at most GUARD_COST times the degree
GUARD_COST = 2.0
GUARD_LEFT_RUN = True # the left run holds the points left of its target too
LEFT_RETRY = 1e-2     # a left run above this relative residual runs again
                      # from a random start
LEVEL_FACTOR = 10.0   # two Ritz values of the right run are one level within
                      # this times the residual (relative) in the complex plane
# A Ritz value below the pair taken, with a relative residual from the
# certificate's tolerance up to HOLD_TOL, may be a lower level that has not
# converged yet: while its residual still drops the passes do not stop
# (_filter_run). One that stops dropping is unresolved, and the
# imaginary-time route is asked (gs_energy_filter)
HOLD_TOL = 3e-2
# When the levels within the certificate's tolerance of the pair taken, in
# real part, fill the block, the block grows to two more than them, up to
# BLOCK_MAX: a filter does not separate such levels, and a block that
# cannot hold them all drops one of them, possibly the lowest
BLOCK_MAX = 8
# The right run stops only when the residual of its pair is below
# GAP_STOP times the distance to the closest other Ritz value that passes
# the tolerance, since the eigenvector mixes with that level by about
# their ratio
GAP_STOP = 0.01
# Next to another Ritz value within the certificate's tolerance in real
# part, other than the conjugate of the pair, the right run stops only
# below CLUSTER_STOP times that tolerance: a level closer still may have no
# Ritz value yet, and the eigenvector mixes with it by about the residual
# over their distance (the same chain on v3: <Sz_total> = -0.994 at a
# relative residual of 1e-6). The conjugate partner of a PT-symmetric
# chain (E0 -+ i gamma) is the generic tie and does not count: counted, it
# held every PT chain to its maxm floor
CLUSTER_STOP = 1e-3
# the largest residual over distance to a level seen by the filter that the
# pair of the other route keeps without a warning (_keep_other)
MIX_TOL = 0.1
PAIR_MATCH = 10.0     # the Ritz values of the two runs on one level: within
                      # this times tol (relative) of the two-sided E
LEFT_GAP = 1e-3       # a >= Re(gamma) + LEFT_GAP*(width of the spectrum)
ELLIPSE_MARGIN = 0.05  # inflation of the unwanted Ritz values
FLAT_FLOOR = 0.1      # semi-minor over semi-major axis, at least
RHO_FLOOR = np.sqrt((1.0 + FLAT_FLOOR) / (1.0 - FLAT_FLOOR))  # e^{atanh}
# The Ritz residuals of a pass are sketched sums capped at this times maxm,
# a lower bound low by the weight the cap drops: 2% at 2 maxm against 0.05%
# at clik.RESIDUAL_RANK = 4 (docs/development.md 4.17). They route only:
# the verdict is nhdmrg.measure_exact. At 4 maxm they were 51% to 58% of
# the whole solve (Heisenberg chain with 0.3i Sz_0, 20 to 60 sites, maxm 32)
RESIDUAL_RANK = 2
# On "python" the Ritz residuals of a pass from <i|H^dagger H|j>, with
# nothing truncated, in place of the sketched sums (_Ops.residuals)
EXACT_RITZ_RESIDUALS = True
GRAM_FLOOR = _nl.GRAM_FLOOR
RITZ_TOL = _nl.RITZ_TOL


def available(self):
    """True when the filter can run on this chain: a v3 (3 sites or more)
    or "python" (2 or more) session without a conserved sector, whose
    sums take the sketch (compress_method other than "deterministic"),
    since the steps and the residuals are sketched sums."""
    if self.itensor_version not in (3, "python"): return False
    if getattr(self, "conserved_sector", None): return False
    if self.itensor_version == 3 and self.ns < 3: return False
    if self.ns < 2: return False
    if getattr(self, "compress_method", "auto") == "deterministic":
        return False
    s = getattr(self, "_session", None)
    need = ("build_operator", "overlap_aMb_operator", "sum_mps_weighted",
            "conjugate", "begin_sketch_stream")
    if self.itensor_version == 3:
        need = need + ("combination_norms", "apply_pure_operator",
                       "clik_random_starts")
    return s is not None and all(hasattr(s, n) for n in need)


class _Ops:
    """The MPS operations of the route on one session, for the operator
    Hop: the sketched sums, the overlaps, the random starts and the Ritz
    residuals. All states are session handles."""

    def __init__(self, chain, Hop):
        self.chain = chain
        self.s = chain._session
        self.Hop = Hop
        self.python = chain.itensor_version == "python"
        self.maxm = int(chain.maxm)
        self.cutoff = float(chain.cutoff)
        self.nsums = 0
        self._w = None  # the site arrays of Hop for hmat on "python"

    def gram(self, bras, kets):
        """The matrix <b_i|k_j>; on "python" contracted on the site
        arrays (mpsalgebra.overlap_matrix), on v3 one session overlap per
        entry"""
        if self.python:
            from .pyitensor import mpsalgebra as pma
            return pma.overlap_matrix(bras, kets)
        return np.array([[complex(self.s.overlap(a, b)) for b in kets]
                         for a in bras], dtype=complex).reshape(len(bras),
                                                                len(kets))

    def hmat(self, bras, kets):
        """The matrix <b_i|H|k_j>, as gram"""
        if self.python:
            from .pyitensor import mpsalgebra as pma
            if self._w is None:
                self._w = pma.overlap_mpo_arrays(self.Hop, kets[0])
            return pma.overlap_matrix(bras, kets, self._w)
        return np.array([[complex(self.s.overlap_aMb_operator(a, self.Hop, b))
                          for b in kets] for a in bras],
                        dtype=complex).reshape(len(bras), len(kets))

    def inner(self, a, b):
        return complex(self.gram([a], [b])[0, 0])

    def sandwich(self, a, b):
        return complex(self.hmat([a], [b])[0, 0])

    def norm(self, x):
        return float(np.sqrt(abs(self.inner(x, x))))

    def scale(self, x, z):
        return self.s.scale_mps(x, complex(z))

    def normalized(self, x):
        n = self.norm(x)
        if not (n > 0.0):
            raise RuntimeError("nhfilter: a vector of the filter vanished")
        return self.scale(x, 1.0 / n)

    def conj(self, x):
        return self.s.conjugate(x)

    def lincomb(self, terms):
        """sum_i c_i K_i|x_i> for terms [(c, applies_H, x)], truncated at
        maxm and cutoff: one sketched sum on "python", the sketched apply
        and then the sketched sum on v3."""
        self.nsums += 1
        if self.python:
            from .pyitensor import mpsalgebra as pma
            t = [(complex(c), self.Hop if h else None, x) for c, h, x in terms]
            if not pma.sketchable(t):
                raise RuntimeError("nhfilter: the sketch does not take "
                                   "these states")
            return pma.sketched_sum(t, cutoff=self.cutoff, maxdim=self.maxm,
                                    rng=self.s._stream)
        wfs, cs = [], []
        for c, h, x in terms:
            wfs.append(self.s.apply_pure_operator(self.Hop, x) if h else x)
            cs.append(complex(c))
        if len(wfs) == 1:
            return self.s.scale_mps(wfs[0], cs[0])
        return self.s.sum_mps_weighted(wfs, cs, method="exact")

    def combine(self, states, c):
        return self.lincomb([(z, False, x) for z, x in zip(c, states)])

    def random(self, seed):
        """A normalized random MPS at bond dimension maxm from a generator
        seeded with seed, the same on both backends in law, not in value"""
        if self.python:
            from .pyitensor import mpsalgebra as pma
            x = pma.randomMPS(self.s.sites, self.maxm,
                              rng=np.random.default_rng(int(seed)))
        else:
            x = self.s.clik_random_starts(self.maxm, int(seed))[0]
        return self.normalized(x)

    def residuals(self, th, C, S, states, M):
        """||H y_k - th_k y_k|| for the unit-norm Ritz vectors
        y_k = sum_i C[i,k] states[i]. On "python" with nothing truncated,
        from the matrices <i|j>, <i|H|j> (M) and <i|H^dagger H|j>
        (mpsalgebra.overlap_matrix, square=True):
        ||H y - t y||^2 = c^H A c - 2 Re(t* c^H M c) + |t|^2 c^H S c, which
        loses nothing that matters down to a relative residual of about
        1e-7, against a tolerance of 1e-4. It cost 0.54 to 0.88 of the
        norms of sketched sums at 2 maxm (40 sites, maxm 32, the chains of
        FILTER_BLOCK), and it is not low by the weight the cap drops; the
        passes and the pair were the same. On v3 each is the norm of one
        sketched sum at bond dimension at most RESIDUAL_RANK*maxm, as
        cliksession.Session.ritz_residuals."""
        cap = int(RESIDUAL_RANK * self.maxm)
        if self.python and not EXACT_RITZ_RESIDUALS:
            from .pyitensor.clik import sketched_residuals
            r = sketched_residuals(th, C, S, self.Hop, states, maxdim=cap)
            if r is None:
                raise RuntimeError("nhfilter: the sketch does not take "
                                   "the residuals of these states")
            return np.asarray(r, dtype=float)
        if self.python:
            from .pyitensor import mpsalgebra as pma
            if self._w is None:
                self._w = pma.overlap_mpo_arrays(self.Hop, states[0])
            A = pma.overlap_matrix(states, states, self._w, square=True)
            out = []
            for k, t in enumerate(th):
                c = C[:, k]
                n2 = max(np.real(np.vdot(c, S @ c)), 1e-300)
                r2 = (np.real(np.vdot(c, A @ c))
                      - 2.0 * np.real(np.conj(t) * np.vdot(c, M @ c))
                      + abs(t) ** 2 * n2)
                out.append(np.sqrt(max(r2, 0.0) / n2))
            return np.array(out)
        a = [[complex(z) for z in C[:, k]] for k in range(len(th))]
        b = [[-th[k] * z for z in col] for k, col in enumerate(a)]
        norms = list(self.s.combination_norms(self.Hop, states, a, b, cap))
        if len(norms) != len(th) or min(norms, default=0.0) < 0:
            raise RuntimeError("nhfilter: the session does not take the "
                               "sketch of the residuals")
        return np.array([nr / np.sqrt(max(np.real(np.vdot(C[:, k],
                                                          S @ C[:, k])),
                                          1e-300))
                         for k, nr in enumerate(norms)])


def _ritz(S, M):
    """(theta, C) of the pencil (M, S), sorted by real part and then
    imaginary part, C with columns of unit norm in the metric S; the
    directions below GRAM_FLOOR of the largest Gram eigenvalue are left
    out"""
    S = 0.5 * (S + S.conj().T)
    w, U = np.linalg.eigh(S)
    keep = w > GRAM_FLOOR * w.max()
    X = U[:, keep] / np.sqrt(w[keep])
    th, Y = np.linalg.eig(X.conj().T @ M @ X)
    C = X @ Y
    for j in range(C.shape[1]):
        C[:, j] /= np.sqrt(max(np.real(C[:, j].conj() @ S @ C[:, j]), 1e-300))
    o = np.lexsort((th.imag, th.real))
    return th[o], C[:, o]


def _rayleigh_ritz(ops, states):
    S = ops.gram(states, states)
    M = ops.hmat(states, states)
    S = 0.5 * (S + S.conj().T)
    th, C = _ritz(S, M)
    return th, C, S, M


def _arnoldi(ops, v0, m, scale):
    """(theta, C, V): the Ritz values and vectors of a sketched Arnoldi of
    m vectors from v0. Each new vector is H v_k minus its oblique
    projection on the basis, one sketched sum; the basis stops early when
    the new vector is below 1e-10 of scale (an invariant subspace)."""
    V = [ops.normalized(v0)]
    S = np.zeros((m, m), complex)
    M = np.zeros((m, m), complex)
    S[0, 0] = ops.inner(V[0], V[0])
    n = m
    for k in range(m):
        M[:k + 1, k] = ops.hmat(V[:k + 1], [V[k]])[:, 0]
        if k > 0:
            M[k, :k] = ops.hmat([V[k]], V[:k])[0]
        if k == m - 1:
            break
        h = np.linalg.lstsq(S[:k + 1, :k + 1], M[:k + 1, k], rcond=None)[0]
        new = ops.lincomb([(1.0, True, V[-1])]
                          + [(-complex(z), False, v) for z, v in zip(h, V)])
        nr = ops.norm(new)
        if not (nr > 1e-10 * scale):
            n = k + 1
            break
        V.append(ops.scale(new, 1.0 / nr))
        S[:k + 2, k + 1] = ops.gram(V[:k + 2], [V[k + 1]])[:, 0]
        S[k + 1, :k + 2] = np.conj(S[:k + 2, k + 1])
    S, M = S[:n, :n], M[:n, :n]
    th, C = _ritz(0.5 * (S + S.conj().T), M)
    return th, C, V


def rho(z, c, d):
    """|w| of the confocal ellipse with foci c +- d through z, where
    w + 1/w = 2(z - c)/d; 1 on the segment between the foci"""
    xi = (np.asarray(z, dtype=complex) - c) / d
    s = np.sqrt(xi * xi - 1.0)
    return np.maximum(np.abs(xi + s), np.abs(xi - s))


def _rate(U, gamma, c, d, E=(), L=()):
    """max(rho(U), RHO_FLOOR)/rho(gamma): the damping per degree of the
    unwanted values against the target. The values E between gamma and
    the left vertex are carried by the block and are not damped, but none
    may grow faster than gamma: above 1 their ratio is the rate, which
    rejects the ellipse. The points L left of gamma stand for levels no
    Ritz value has found yet, below the target: none may be damped against
    gamma, so a ratio rho(gamma)/rho(L) above 1 is the rate too."""
    if not (abs(d) > 0.0):
        return np.inf
    rg = float(rho(np.array([gamma]), c, d)[0])
    r = max(float(np.max(rho(U, c, d))), RHO_FLOOR) / rg
    if len(E):
        re = float(np.max(rho(E, c, d))) / rg
        if re > 1.0:
            r = max(r, re)
    if len(L):
        rl = rg / float(np.min(rho(L, c, d)))
        if rl > 1.0:
            r = max(r, rl)
    return r


def _box_ellipse(U, phi):
    """(c, d) of the ellipse along the direction e^{i phi} over the box of
    the points U in that frame: semi-axes A along it and B across, B
    sqrt(2) times the half-height of the box, at least FLAT_FLOOR A"""
    rot = np.exp(-1j * phi)
    V = U * rot
    x0, x1 = V.real.min(), V.real.max()
    y0, y1 = V.imag.min(), V.imag.max()
    A = 0.5 * (x1 - x0)
    B = max(np.sqrt(2.0) * 0.5 * (y1 - y0), FLAT_FLOOR * A, 1e-12)
    cr = 0.5 * (x0 + x1) + 0.5j * (y0 + y1)
    d = np.sqrt(complex(A * A - B * B))
    return cr / rot, d / rot


def _ellipse(hull, ritz, gamma, p, known=(), guard=True):
    """(c, d, rate, a): the ellipse of a pass (module docstring, step 2).
    hull holds every Ritz value that outlines the spectrum, ritz the
    current ones, gamma the target, known the accepted Ritz values of the
    last pass (the converged levels). guard: hold the points left of
    gamma undamped. Both runs take it (GUARD_LEFT_RUN): without it the left
    run of the random chain (12 sites, v3) stalled far from conj(theta) in
    3 of 3 starts, with it none did (and 0 of 6 on "python")"""
    hull = np.asarray(hull, dtype=complex)
    srt = np.asarray(ritz, dtype=complex)
    srt = srt[np.argsort(srt.real)]
    b = max(hull.real.max(), srt.real.max())
    width = b - gamma.real
    if not (width > 0.0):
        width = max(abs(gamma), 1.0)
        b = gamma.real + width
    a = gamma.real + LEFT_GAP * width
    if len(srt) > p:
        a = max(a, srt[p].real)
    U = hull[hull.real >= a]
    # the converged levels between gamma and a: in the block, and slower
    # than gamma (_rate), so that gamma stays among the p that grow most;
    # an ellipse that ignored them let a level of large |Im| outgrow it
    # (the left run on the random chain, 12 sites)
    known = np.asarray(known, dtype=complex)
    E = known[(known.real < a) & (np.abs(known - gamma) > LEFT_GAP * width)]
    if len(U) == 0:
        U = np.array([a, b], dtype=complex)
    cen = U.mean()
    U = cen + (1.0 + ELLIPSE_MARGIN) * (U - cen)
    U = np.maximum(U.real, a) + 1j * U.imag
    # the left vertex at a, at the middle of the band of U
    U = np.concatenate([U, [a + 1j * cen.imag,
                            b + ELLIPSE_MARGIN * width + 1j * cen.imag]])
    # A level below gamma that no Ritz value has found yet must not be
    # damped against it: with p = 2 the ellipse that fitted the Ritz values
    # best damped the true ground level of the random chain (12 sites),
    # found by no pass, and the filter converged to a higher one. The
    # points L, left of gamma by 0.1%, 1% and 5% of the width over the band
    # of Im of every value seen, hold the ellipse to that (_rate).
    ims = np.concatenate([hull.imag, srt.imag, [gamma.imag]])
    L = (np.add.outer(gamma.real - np.array([1e-3, 1e-2, 5e-2]) * width,
                      1j * np.linspace(ims.min(), ims.max(), 9)).ravel()
         if guard else ())
    cands = [_box_ellipse(U, 0.0)]
    if len(U) > 2:  # along the principal axes of the unwanted values
        X = np.array([U.real - U.real.mean(), U.imag - U.imag.mean()])
        w, v = np.linalg.eigh(X @ X.T)
        cands.append(_box_ellipse(U, np.arctan2(v[1, -1], v[0, -1])))
    # the box of U made symmetric about Im gamma: its axes are along the
    # real and imaginary directions through Im gamma, so gamma is the left
    # end of the confocal ellipse through it and every point left of gamma
    # grows faster
    sym = np.concatenate([U, U.real + 1j * (2.0 * gamma.imag - U.imag)])
    free = _fit(U, gamma, E, (), cands, width)
    if not guard or not len(L):
        return free + (a,)
    held = _fit(U, gamma, E, L, cands + [_box_ellipse(sym, 0.0)], width)
    # the guard is kept while it costs at most GUARD_COST times the degree
    # of the free ellipse: where the levels spread far in Im next to gamma
    # (the PT chain at 60 sites) it allows no damping at all, and the
    # filter found no Ritz pair
    use = GUARD == "on" or (GUARD == "auto"
                            and np.log(held[2]) <= np.log(free[2]) / GUARD_COST)
    return (held if use else free) + (a,)


def _fit(U, gamma, E, L, cands, width):
    """(c, d, rate): the ellipse of least rate (_rate) from the candidates
    cands, polished by Nelder-Mead over (c, d) in units of width"""
    rates = [_rate(U, gamma, c, d, E, L) for c, d in cands]
    c0, d0 = cands[int(np.argmin(rates))]
    from scipy.optimize import minimize

    def f(x):
        c, d = (x[0] + 1j * x[1]) * width, (x[2] + 1j * x[3]) * width
        r = _rate(U, gamma, c, d, E, L)
        return np.log(r) if np.isfinite(r) and r > 0 else 1e3
    x0 = np.array([c0.real, c0.imag, d0.real, d0.imag]) / width
    res = minimize(f, x0, method="Nelder-Mead",
                   options=dict(xatol=1e-6, fatol=1e-8, maxiter=800))
    c, d = c0, d0
    if np.isfinite(res.fun) and res.fun < np.log(min(rates)):
        c = (res.x[0] + 1j * res.x[1]) * width
        d = (res.x[2] + 1j * res.x[3]) * width
    return c, d, _rate(U, gamma, c, d, E, L)


def _filter(ops, x0, c, d, gamma, K, q):
    """The last q iterates of Saad's scaled Chebyshev filter of degree K
    on the ellipse (c, d), 1 at gamma, from x0; each normalized"""
    s1 = d / (gamma - c)
    sig = s1
    xp = x0
    xc = ops.lincomb([(s1 / d, True, x0), (-s1 * c / d, False, x0)])
    out = []
    for k in range(1, K):
        sn = 1.0 / (2.0 / s1 - sig)
        xn = ops.lincomb([(2.0 * sn / d, True, xc),
                          (-2.0 * sn * c / d, False, xc),
                          (-sig * sn, False, xp)])
        xp, xc, sig = xc, xn, sn
        nr = ops.norm(xc)
        if not (nr > 0.0):
            raise RuntimeError("nhfilter: the filtered vector vanished")
        if not (1e-4 < nr < 1e4):
            xp, xc = ops.scale(xp, 1.0 / nr), ops.scale(xc, 1.0 / nr)
        if k >= K - q:
            out.append(ops.normalized(xc))
    return out


class _Run:
    """One filter run under Hop (H or H^dagger), from the record of its
    passes: the best pass, its states and the Ritz data."""

    def __init__(self):
        self.passes = 0
        self.history = []   # best relative residual of each pass
        self.best = None    # (rel, theta, residual, c, states, ritz, low)
        self.best_pairs = None  # the (theta, residual, c) of that pass
        self.stalled = False
        self.cand = []        # the residual of the lower candidate, by pass
        self.unresolved = None  # (theta, relative residual) of one left
        self.lower_tie = None  # the last certified pick below the pair
        self.block = 0        # the block size at the end
        self.wait = 0         # passes left before a stop after a growth
        self.rates = []
        self.degrees = []
        self.time = 0.0


def _filter_run(ops, H, cert_tol, start, select, gamma_fixed=None,
                p=None, q=FILTER_KEEP, K=FILTER_DEGREE,
                m0=ARNOLDI_DIM, maxpass=MAX_PASSES):
    """The passes of the filter under the operator of ops, whose
    MultiOperator is H (for its scale). start: the first vector of the
    Arnoldi (a random MPS when None). select(acc, ritz, pairs) returns
    (pick, low) with pick a (theta, residual, c) tuple or None.
    gamma_fixed pins the target (the left run); otherwise it is the Ritz
    value of smallest real part of each pass. p=None is FILTER_BLOCK on
    "python" and FILTER_BLOCK_V3 on v3."""
    if p is None:
        p = FILTER_BLOCK if ops.python else FILTER_BLOCK_V3
    t0 = time.time()
    run = _Run()
    rscale, e_id = _nl._scale(H)
    seed = int(np.random.randint(0, 2**31 - 1))
    if start is None:
        start = ops.random(seed)
        seed += 1
    th, C, V = _arnoldi(ops, start, m0, rscale + abs(e_id))
    hull0 = np.array(th, dtype=complex)
    block = [start]
    o = np.argsort(th.real)
    for j in o:
        if len(block) >= p: break
        block.append(ops.normalized(ops.combine(V, C[:, j])))
    while len(block) < p:
        block.append(ops.random(seed))
        seed += 1
    ritz = th
    known = []
    full = False  # the next pass runs at the degree of its rate
    for ip in range(maxpass):
        run.passes += 1
        srt = ritz[np.argsort(ritz.real)]
        gamma = srt[0] if gamma_fixed is None else complex(gamma_fixed)
        c, d, rate, a = _ellipse(np.concatenate([hull0, ritz]), ritz, gamma,
                                 p, known, guard=GUARD_LEFT_RUN
                                 or gamma_fixed is None)
        run.rates.append(rate)
        # the degree that damps the unwanted levels by DAMPING per pass,
        # between K and MAX_DEGREE
        deg = K
        if 0.0 < rate < 1.0:
            deg = int(min(max(K, np.ceil(np.log(DAMPING) / np.log(rate))),
                          MAX_DEGREE))
        if (len(run.history) > 1
                and run.history[-1] > STALL_GAIN * min(run.history[:-1])):
            # the last pass did not gain: this one only confirms a stall
            deg = K
        if (run.best is not None and run.best[0] < NEAR_FACTOR * cert_tol
                and not full):
            # near the stop: a pass at the smallest degree tells whether
            # the floor of maxm is reached (the Heisenberg chain with 0.3i
            # Sz_0, 60 sites, maxm 64: two passes of degree 64 and 19 after
            # 1.6e-5 gained 1.2 times together, 26% of the solve); not
            # while a lower candidate converges or after the block grew
            deg = K
        run.degrees.append(deg)
        states = []
        for x in block:
            states += _filter(ops, x, c, d, gamma, deg, q)
        ritz, Cs, S, Mh = _rayleigh_ritz(ops, states)
        # the residuals of the Ritz pairs up to the (p+1)-th real part and
        # its ties, and, for a pinned target, of the pairs next to it
        win = _nl._tie_window(ritz)
        cut = ritz[min(p, len(ritz) - 1)].real + win
        ks = [j for j in range(len(ritz)) if ritz[j].real <= cut]
        if gamma_fixed is not None:
            near = np.argsort(np.abs(ritz - gamma))[:p]
            ks = sorted(set(ks) | set(int(j) for j in near))
        res = ops.residuals(ritz[ks], Cs[:, ks], S, states, Mh)
        pairs = [(complex(ritz[j]), float(r), Cs[:, j]) for j, r in zip(ks, res)]
        acc = _nl._accepted(pairs, H, RITZ_TOL)
        known = [p_[0] for p_ in acc]
        pick, low, rel = select(acc, ritz, pairs)
        if ops.chain.verbose > 0:
            print("nhfilter: pass %d rate %.4f theta %s rel %.3g"
                  % (ip, rate, None if pick is None else pick[0], rel))
        # progress is lexicographic: a lower level (beyond the tie window)
        # first, then the residual. A pass whose lowest accepted pair is a
        # higher level than one taken before is no progress, and a lower
        # level starts the history again: on the random chain (12 sites,
        # v3) a higher level held the best residual while the lowest one
        # converged later at a larger one, and the run returned the higher
        # level, certified (0.57 off)
        lower = higher = False
        replace = pick is not None and run.best is None
        tw = _nl._tie_window(ritz)
        if (pick is not None and run.best is not None
                and gamma_fixed is None):
            # one level when the two values are within LEVEL_FACTOR times
            # the residuals in the complex plane (a Ritz value of one level
            # moves from pass to pass by about its residual; the tie window
            # alone made every pass a new level and stalled the runs). Two
            # levels are ordered by real part only beyond their two
            # residuals, the radius of the disk that holds each level: a
            # window in real part alone merged a lower level accepted at
            # 1e-3 with a higher one 0.26 away in Im, and the run stopped on
            # the higher one (the PT chain in a field 5e-3, 10 sites); the
            # tie window in its place made a tie in real part, read at the
            # accuracy of the residuals, a new level at every pass
            win = max(tw, LEVEL_FACTOR * max(rel, run.best[0])
                      * (rscale + abs(pick[0] - e_id)))
            replace = rel < run.best[0]
            if abs(pick[0] - run.best[1]) > win:
                sep = tw + pick[1] + run.best[2]
                lower = pick[0].real < run.best[1].real - sep
                higher = pick[0].real > run.best[1].real + sep
                # which pair is kept: between two certified levels the
                # smaller real part beyond the two residuals, the residual
                # inside them (the tie window alone kept a pair at 8e-5
                # that read 5e-6 low over one at 3e-6 of the triple tie
                # E0, E0 +- i gamma of the 12-site PT chain); a certified
                # level over an uncertified one unless that is lower beyond
                # the two residuals, and an uncertified one over a
                # certified one only then. The history restarts only
                # beyond them
                cp, cb = rel < cert_tol, run.best[0] < cert_tol
                if cp and cb:
                    replace = lower or (not higher and replace)
                elif cp:
                    replace = not higher
                elif cb:
                    replace = lower
                else:
                    replace = lower or (not higher and replace)
        elif pick is not None and gamma_fixed is not None:
            replace = run.best is None or rel < run.best[0]
        if replace:
            run.best = (rel, pick[0], pick[1], pick[2], states, ritz, low)
            run.best_pairs = pairs
        if lower:
            run.history = []
        # a certified pick lower in real part than the pair kept, inside
        # the two residuals, so not taken: the last one is asked about in
        # gs_energy_filter. On the 6-site PT chain in a field 5e-5 the
        # lowest level, 5e-5 below E0 +- i gamma, sat there at 3.8e-5
        if gamma_fixed is None and pick is not None:
            run.lower_tie = None
            if (not replace and rel < cert_tol and run.best is not None
                    and pick[0].real < run.best[1].real - tw):
                run.lower_tie = (complex(pick[0]), float(rel))
        run.history.append(rel if not higher else max(rel, run.best[0]))
        stop = (pick is not None and not higher and rel < STOP_FACTOR * cert_tol
                and run.best[0] < STOP_FACTOR * cert_tol)
        # below NEAR_FACTOR tol and a pass that did not halve the residual:
        # the floor that maxm sets, below the tolerance
        stop = stop or (len(run.history) > 1 and run.best is not None
                        and run.best[0] < NEAR_FACTOR * cert_tol
                        and run.history[-1] > NEAR_GAIN * run.history[-2])
        # A Ritz value below the pair kept, beyond its residual, at a
        # relative residual from cert_tol to HOLD_TOL, may be a lower level
        # that the filter has not converged yet: no stop while its residual
        # drops. On the PT chain in a field 5e-3 (10 sites) the lowest
        # level sat at 1e-3 to 6e-3 while a higher one passed the stop.
        # At a stop, the same holds for a value within cert_tol of the
        # pair in real part that has not converged as far as the pair
        # (STOP_FACTOR cert_tol): the filter does not separate such
        # levels, and a mix of two of them sits there. When those levels
        # fill the block, it grows to two more than them (up to
        # BLOCK_MAX), one of the new vectors random, and the run goes on
        # for two passes at least: on the 6-site PT chain in a field 5e-5
        # (four levels within 1e-4) a block of 3 held E0 +- i gamma and a
        # mix of the two real levels, and the run stopped on E0 - i gamma
        hold = False
        grow = 0
        clus = []
        if gamma_fixed is None and run.best is not None:
            th_b, r_b = run.best[1], run.best[2]

            def relp(q_):
                return q_[1] / (rscale + abs(q_[0] - e_id))
            cands = [q_ for q_ in pairs
                     if q_[0].real < th_b.real - max(tw, r_b)
                     and cert_tol <= relp(q_) < HOLD_TOL]
            if stop:
                w_c = cert_tol * (rscale + abs(th_b - e_id))
                clus = [q_ for q_ in pairs
                        if abs(q_[0].real - th_b.real) <= w_c
                        and abs(q_[0] - th_b) > max(tw, r_b)
                        and relp(q_) < HOLD_TOL]
                cands += [q_ for q_ in clus
                          if relp(q_) >= STOP_FACTOR * cert_tol
                          and all(q_ is not c_ for c_ in cands)]
                if len(clus) + 1 >= p and p < BLOCK_MAX:
                    grow = min(len(clus) + 3, BLOCK_MAX) - p
            if cands:
                lowp = min(cands, key=relp)
                cur = relp(lowp)
                run.cand.append(cur)
                k = STALL_PASSES
                hold = not (len(run.cand) > k and min(run.cand[-k:])
                            > STALL_GAIN * min(run.cand[:-k]))
                run.unresolved = (complex(lowp[0]), float(cur))
            else:
                run.cand, run.unresolved = [], None
        if run.wait > 0:  # the passes after the block grew
            run.wait -= 1
            hold = True
        full = hold or bool(grow)
        if stop and gamma_fixed is None:
            # the residual against the gap to the closest other Ritz value
            # that passes the tolerance (GAP_STOP); a stall ends a run that
            # cannot get there. Unconverged Ritz values next to the pair
            # are not levels: with them every PT chain at 12 sites ran to
            # its stall
            th_b, r_b = run.best[1], run.best[2]
            gaps = [abs(q_[0] - th_b) for q_ in pairs
                    if abs(q_[0] - th_b) > max(tw, r_b)
                    and q_[1] / (rscale + abs(q_[0] - e_id)) < cert_tol]
            if gaps and r_b > GAP_STOP * min(gaps):
                stop = False
            elif (run.best[0] > CLUSTER_STOP * cert_tol
                  and any(abs(q_[0] - np.conj(th_b)) > max(tw, r_b + q_[1])
                          for q_ in clus)):
                stop = False
        if stop and not hold and not grow:
            break
        if not hold and not grow and len(run.history) > STALL_PASSES:
            before = min(run.history[:-STALL_PASSES])
            if min(run.history[-STALL_PASSES:]) > STALL_GAIN * before:
                run.stalled = True
                break
        # the restart: the picked vector first, then the lowest ones; a
        # grown block takes one random vector, a direction the Ritz
        # vectors of this pass may not hold
        order = [j for j in np.argsort(ritz.real)]
        if pick is not None:
            jp = int(np.argmin(np.abs(ritz - pick[0])))
            order = [jp] + [j for j in order if j != jp]
        if grow:
            p += grow
            run.wait = 1
        block = [ops.normalized(ops.combine(states, Cs[:, j]))
                 for j in order[:p - (1 if grow else 0)]]
        while len(block) < p:
            block.append(ops.random(seed))
            seed += 1
    run.block = p
    run.time = time.time() - t0
    return run


def _right_select(rscale, e_id, cert_tol):
    """select() of the right run: (pick, low, rel) with pick and low those
    of nhlevels._select_ground, and rel the progress of the pass, the best
    relative residual among the accepted pairs tied with the lowest
    accepted one (the Ritz tie window). A higher level that converged
    first is not progress: the passes go on until the lowest one does."""
    def rel_of(p):
        return p[1] / (rscale + abs(p[0] - e_id))

    def select(acc, ritz, pairs):
        if not acc:
            return None, None, min(rel_of(p) for p in pairs)
        win = _nl._tie_window(ritz)
        group = [p for p in acc if p[0].real <= acc[0][0].real + win]
        rel = min(rel_of(p) for p in group)
        pick, low = _nl._select_ground(acc, list(ritz), rscale, e_id, cert_tol)
        if not any(pick is p for p in group):
            # _select_ground took a higher level that converged first; the
            # filter goes on with the lowest one, which the certificate
            # then judges (the random chain on v3, 12 sites: a higher
            # level was taken at the pass of best progress)
            pick, low = min(group, key=lambda p: p[1]), None
        return pick, low, rel
    return select


def _left_select(theta, rscale, e_id):
    """select() of the left run under H^dagger: the accepted pair closest
    to conj(theta), within the window of nhlevels._left_state the one of
    smallest residual, and its relative residual as the progress"""
    window = 1e-4 * (rscale + abs(theta - e_id))
    target = np.conj(theta)
    lscale = rscale
    le_id = np.conj(e_id)

    def rel_of(p):
        return p[1] / (lscale + abs(p[0] - le_id))

    def select(acc, ritz, pairs):
        near = [p for p in acc if abs(p[0] - target) <= window]
        if near:
            pick = min(near, key=lambda p: p[1])
        elif acc:
            # none at conj(theta) yet: the distance counts as a residual,
            # so a pair converged elsewhere is not progress
            pick = min(acc, key=lambda p: abs(p[0] - target))
            dist = abs(pick[0] - target) / (lscale + abs(target - le_id))
            return pick, None, max(rel_of(pick), dist)
        else:
            return None, None, min(rel_of(p) for p in pairs)
        return pick, None, rel_of(pick)
    return select


def _left_state(self, H, Hd, psir, theta, cert_tol, info):
    """The left state of the level theta (module docstring)"""
    from .multioperatortk import canonical
    s = self._session
    rscale, e_id = _nl._scale(H)
    if canonical.is_complex_symmetric(H):
        psil = mps.MPS(self, cpp_handle=s.conjugate(psir.cpp_handle))
        if abs(psil.dot(psir)) > 1e-10 * np.sqrt(psil.dot(psil).real):
            info["left"] = "conjugate"
            return psil
    Hdop = s.build_operator(Hd.to_terms())
    ops = _Ops(self, Hdop)
    start = ops.normalized(ops.conj(psir.cpp_handle))
    run = _filter_run(ops, Hd, cert_tol, start,
                      _left_select(theta, rscale, e_id),
                      gamma_fixed=np.conj(theta))
    passes, ltime = run.passes, run.time
    if run.best is None or run.best[0] > LEFT_RETRY:
        # conj(psir) is the left eigenvector only when H^T = H; on the
        # random chain (12 sites) it held the left run away from conj(theta)
        # in 1 of 6 starts (stalled at 0.13, the distance to the closest
        # Ritz value), and a random start is the other guess
        again = _filter_run(ops, Hd, cert_tol, None,
                            _left_select(theta, rscale, e_id),
                            gamma_fixed=np.conj(theta))
        passes, ltime = passes + again.passes, ltime + again.time
        if again.best is not None and (run.best is None
                                       or again.best[0] < run.best[0]):
            run = again
        info["left_retried"] = True
    info.update(left="filter", left_passes=passes, left_time=ltime,
                left_stalled=run.stalled, left_sums=ops.nsums)
    if run.best is None:
        raise RuntimeError("nhfilter: no left Ritz pair reached the "
                           "residual tolerance")
    rel, th_l, _, c, states, ritz, _ = run.best
    info.update(left_rel=rel, theta_left=complex(th_l))
    psil = mps.MPS(self, cpp_handle=ops.normalized(ops.combine(states, c)))
    # within the window of conj(theta), among the pairs of that pass whose
    # residual is as good as the one taken (at most 10 times it, or below
    # the tolerance), the one that pairs best with psir: a level shared by
    # two symmetry sectors has a left vector of each
    window = 1e-4 * (rscale + abs(theta - e_id))
    lscale, le_id = _nl._scale(Hd)
    bound = max(cert_tol, 10.0 * rel)
    best = abs(psil.dot(psir))
    for t, r, cj in run.best_pairs:
        if (abs(t - np.conj(theta)) <= window and abs(t - th_l) > 0
                and r / (lscale + abs(t - le_id)) < bound):
            cand = mps.MPS(self, cpp_handle=ops.normalized(
                ops.combine(states, cj)))
            ov = abs(cand.dot(psir))
            if ov > best:
                psil, best = cand, ov
    return psil


def ground_pair(self, H=None, cert_tol=1e-4):
    """(E, psil, psir, info): the level of smallest real part of H with its
    right and left eigenvectors, <psil|psir> = 1, by the filter (module
    docstring). info holds the passes, the times and the relative
    residuals of the filter. Raises RuntimeError when no Ritz pair is
    accepted or the two vectors do not pair."""
    H = symbolic(self.hamiltonian if H is None else H)
    s = _nl._prepare(self)
    info = {}
    t0 = time.time()
    s.begin_sketch_stream()
    try:
        Hop = s.build_operator(H.to_terms())
        ops = _Ops(self, Hop)
        rscale, e_id = _nl._scale(H)
        run = _filter_run(ops, H, cert_tol, None,
                          _right_select(rscale, e_id, cert_tol))
        info.update(right_passes=run.passes, right_time=run.time,
                    right_stalled=run.stalled, block=run.block,
                    rates=list(run.rates),
                    degrees=list(run.degrees),
                    right_history=list(run.history), right_sums=ops.nsums)
        if run.best is None:
            raise RuntimeError("nhfilter: no Ritz pair of the filter "
                               "reached the residual tolerance")
        rel, theta, _, c, states, ritz, low = run.best
        info.update(right_rel=rel, theta=complex(theta))
        # a Ritz value below the level taken that did not converge, for
        # gs_energy_filter, which asks the imaginary-time route about it
        unresolved = run.unresolved
        if unresolved is None:
            unresolved = run.lower_tie
        if unresolved is None and low is not None:
            unresolved = (complex(low[0]),
                          float(low[1] / (rscale + abs(low[0] - e_id))))
        info["unresolved"] = unresolved
        # the scale over the distance to the closest other Ritz value beyond
        # the residual of the pair, for _check_condition
        den = rscale + abs(theta - e_id)
        gaps = [abs(t - theta) for t, r, _ in run.best_pairs
                if abs(t - theta) > run.best[2]
                and r / (rscale + abs(t - e_id)) < HOLD_TOL]
        info["gap_ratio"] = den / min(gaps) if gaps else 1.0
        # the Ritz values of the right run and their absolute residuals,
        # for the pair of the other route (_keep_other)
        info["ritz_right"] = [(complex(t), float(r))
                              for t, r, _ in run.best_pairs]
        psir = mps.MPS(self, cpp_handle=ops.normalized(ops.combine(states, c)))
        t1 = time.time()
        psil = _left_state(self, H, H.get_dagger(), psir, theta, cert_tol,
                           info)
        info["left_total"] = time.time() - t1
        ov = complex(s.overlap(psil.cpp_handle, psir.cpp_handle))
        if not (abs(ov) > 1e-10 * np.sqrt(abs(psil.dot(psil)))):
            raise RuntimeError("nhfilter: the left and right Ritz vectors "
                               "do not pair (<psil|psir> = %r)" % (ov,))
        sq = np.sqrt(ov)
        psil = psil * (1.0 / np.conj(sq))
        psir = psir * (1.0 / sq)
        E = (complex(s.overlap_aMb_operator(psil.cpp_handle, Hop,
                                            psir.cpp_handle))
             / complex(s.overlap(psil.cpp_handle, psir.cpp_handle)))
    finally:
        s.end_sketch_stream()
    info["time"] = time.time() - t0
    return complex(E), psil, psir, info


def _store(self, fnh, E, psil, psir, resid, tol, b, kappa, truncated):
    self._nh_last_backward = (b, kappa)
    self._nh_last_residual = (resid, tol)
    self._nh_last_truncated = truncated
    out = fnh.store_nh_pair(self, E, psil, psir)
    info = getattr(self, "_nh_filter_info", None)
    ratio = info.get("gap_ratio", 1.0) if isinstance(info, dict) else 1.0
    _check_condition(self, resid, tol, b, kappa, ratio)
    return out


def _check_condition(self, resid, tol, b, kappa, ratio=1.0):
    """Warn when the error that the condition of the level allows, kappa
    b^2 times ratio, is not below tol, and mark the pair unconverged then,
    with that number.

    b is the backward error of the pair (relative to c + |E - e_id|), kappa
    = ||l|| ||r|| / |<l|r>| the condition number of the level, and the
    certificate is b sqrt(kappa) (nhdmrg.backward_error). E is the
    two-sided quotient <l|H|r>/<l|r>, whose error is of second order in
    the two residuals: |dE| <= |<rho_l|S|rho_r>| / |<l|r>|, with S the
    reduced resolvent, about 1/gap, so relative to the scale it is about
    kappa b^2 times the scale over the gap. ratio is that factor, the scale
    over the distance to the closest other Ritz value of the right run
    beyond the residual of the pair (ground_pair), at least 1. kappa b,
    the first-order bound of a quotient of the right vector alone, warned
    on 35 of 468 certified pairs on the right level (rel error / kappa b at
    most 0.3, median 2e-6; kappa up to 148); this one on none. Neither
    sees a wrong level: of 29 certified pairs on a higher level, kappa b
    warned on 2, this one on none. A pair whose residual is already above tol has warned
    for it and is marked."""
    est = kappa * b * b * max(float(ratio), 1.0)
    if not (est < tol) and resid < tol:
        warnings.warn("gs_energy (filter route): the pair passes the residual "
                      "check (exact relative residual %.3g, tol %g), but its "
                      "level is ill-conditioned (kappa = %.3g) or close to "
                      "another one (scale over gap %.3g), and the error they "
                      "allow, kappa b^2 times that ratio, is %.3g, above "
                      "tol; raise maxm (now %d) to lower the residual, or "
                      "treat E as uncertified"
                      % (resid, tol, kappa, ratio, est, self.maxm),
                      RuntimeWarning, stacklevel=4)
        self._gs_unconverged = (self.wf0, est, tol)
    info = getattr(self, "_nh_filter_info", None)
    if isinstance(info, dict):
        info["kappa_b"] = kappa * b
        info["kappa_est"] = est


def _maxm_holds_all(self):
    """True when maxm holds every state of the chain: the largest bond
    dimension of the whole space, the product of the site dimensions on
    the smaller side of a bond, is at most maxm. A stall at such a maxm
    is the filter's own, not the bond dimension's."""
    s = self._session
    d = [int(s.site_dim(j)) for j in range(1, int(self.ns) + 1)]
    total = 1
    for x in d:
        total *= x
    left = 1
    for x in d[:-1]:
        left *= x
        if min(left, total // left) > self.maxm:
            return False
    return True


def _other_route(self, kwargs, Hc, Hcd, up, rscale, e_id):
    """The imaginary-time route on this chain, its warnings caught: a dict
    with E, the truncated and exact certificates, the backward error
    (b, kappa) of its pair, the warnings, and exc when it raised (then
    nothing else)."""
    from . import nhdmrg as fnh
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            E2 = _nl.gs_energy_imaginary_time(self, **kwargs)
        except Exception as e:  # the filter's pair is kept, warned
            return dict(exc=e, caught=list(caught))
    resid2 = self._nh_last_residual[0]
    truncated2 = getattr(self, "_nh_last_truncated", None)
    if truncated2 is None: truncated2 = resid2
    b2 = getattr(self, "_nh_last_backward", None)
    if b2 is None:
        b2 = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id, self.e0,
                               self.nh_left_wf, self.wf0)[1:]
    return dict(exc=None, E=complex(E2), truncated=truncated2, resid=resid2,
                b=b2, caught=list(caught))


def _replay(caught, runtime=True):
    """Warn again the warnings of the other route, its RuntimeWarnings
    (about its own pair) only with runtime"""
    for w in caught:
        if runtime or not issubclass(w.category, RuntimeWarning):
            warnings.warn_explicit(w.message, w.category, w.filename,
                                   w.lineno)


def _keep_other(self, o, tol, info, t0, reason, scales, mix=False):
    """Return the other route's pair, which it has stored, with its
    warnings. With mix=True (the pair is a level the filter did not
    converge, so no Ritz value of the filter is that level) a Ritz value
    of the filter's right run closer to the pair than its residual over
    MIX_TOL is a level its state may mix with, or a mix with one, and
    warns: on the 6-site PT chain in a field 5e-5 the
    imaginary-time pair of the lowest level, at certificates of 2e-5 to
    9e-5, had <Sz_total> = -0.91 to -0.998 for -1 in 15 of 120 calls on
    v3, with E0 + eps 1e-4 away and a Ritz value 5.6e-5 away, a mix of the
    two; at certificates below 3e-6 it was within 1e-5 of -1"""
    _replay(o["caught"])
    info.update(fell_back=True, reason=reason, other_resid=o["resid"],
                other_backward=o["b"][0], time=time.time() - t0)
    self._nh_filter_info = info
    E2 = o["E"]
    rscale, e_id = scales[3], scales[4]
    den2 = rscale + abs(E2 - e_id)
    r2 = o["resid"] * den2
    near = [abs(t - E2) for t, r in info.get("ritz_right") or []
            if abs(t - E2) > 1e-9 * den2] if mix else []
    ratio = den2 / min(near) if near else 1.0
    if near and r2 / min(near) > MIX_TOL:
        warnings.warn("gs_energy (filter route): the pair of the "
                      "imaginary-time route, %s, has a residual %.3g times "
                      "its distance to the next level the filter saw, so "
                      "its state may mix with that level; E is within the "
                      "residual check, observables of the state may not "
                      "be" % (complex(E2), r2 / min(near)),
                      RuntimeWarning, stacklevel=4)
        info["mix"] = r2 / min(near)
    if np.isfinite(o["b"][0]):
        _check_condition(self, o["resid"], tol, o["b"][0], o["b"][1],
                         ratio)
    return o["E"]


def _disk_margin(info, Eret, rret, den, rscale, e_id):
    """The lowest reach below Re Eret, in units of den, of the residual
    disk of a Ritz value of the filter's right run (relative residual below
    HOLD_TOL) that is neither the level returned nor its conjugate, both
    within the two residuals; None when there is none. Negative: such a
    disk reaches below the pair, and a level may sit there"""
    m = None
    for t, r in info.get("ritz_right") or []:
        if not (r / (rscale + abs(t - e_id)) < HOLD_TOL):
            continue
        if abs(t - Eret) <= r + rret or abs(t - np.conj(Eret)) <= r + rret:
            continue
        x = (t.real - r - Eret.real) / den
        m = x if m is None else min(m, x)
    return m


def _resolve_lower(self, kwargs, tol, E, resid, den, info, t0, scales):
    """The filter's pair is certified but a Ritz value below it or next to
    it did not converge (info["unresolved"]): the imaginary-time route is
    asked. Its pair is returned when it passes the truncated certificate
    and lies below the filter's beyond the tie window, the rule of
    nhlevels._select_ground between two certified pairs; otherwise None,
    and the filter's pair is kept, with a warning unless the other route
    gave the same level."""
    o = _other_route(self, kwargs, *scales)
    rscale, e_id = scales[3], scales[4]
    if o["exc"] is None and o["truncated"] < tol:
        E2 = o["E"]
        den2 = rscale + abs(E2 - e_id)
        r = resid * den + o["resid"] * den2
        # a pair of two levels closer than the residual allows passes the
        # certificate (the 6-site PT chain in a field 5e-5: 2e-5 off the
        # lowest level, between it and the level 1e-4 above), so the lower
        # certified value is taken even inside the two residuals, beyond
        # 1e-6 of the scale (the two-sided quotient of a certified pair of
        # one level moves at second order in the residual)
        if E2.real < E.real - 1e-6 * den:
            return _keep_other(self, o, tol, info, t0,
                               "a lower level the filter did not converge",
                               scales, mix=True)
        # the Ritz value left unresolved lies below both pairs beyond 1e-6
        # of the scale: neither route settled it. On the 6-site PT chain
        # in a field 5e-5 both routes returned E0 +- i gamma in 2 of 24
        # calls, with the unresolved value 5e-5 lower; kept silently
        # as a tie, that was a higher level, certified and silent
        t_u = complex(info["unresolved"][0])
        own = abs(t_u - complex(info.get("theta", E))) <= 1e-12 * den
        below = (not own) and t_u.real < min(E.real, E2.real) - 1e-6 * den
        # and a Ritz value of the filter whose residual disk reaches below
        # the pair kept, other than that level and its conjugate: both
        # routes returned E0 +- i gamma in 2 of 48 calls on v3, with a mix
        # of E0 -+ eps at -1.396128 and residual 2.7e-4 in the filter's run
        better = E2.real <= E.real + r and o["resid"] < resid
        Er, rr_ = (E2, o["resid"] * den2) if better else (E, resid * den)
        dm = _disk_margin(info, Er, rr_, rscale + abs(Er - e_id), rscale,
                          e_id)
        info["disk_margin"] = dm
        below = below or (dm is not None and dm < -1e-6)
        if better:
            # inside the two residuals the better converged pair: the mix
            # above sat 2.6e-6 below the level, at 8e-6 against 1e-6
            out = _keep_other(self, o, tol, info, t0,
                              "the same level, better converged", scales)
            if not below:
                return out
            E, resid = E2, o["resid"]
        elif abs(E2.real - E.real) <= r + 1e-6 * den and not below:
            # the other route's level of smallest real part has the real
            # part of the filter's, within the two residuals: a tie (the
            # PT chain, E0 and E0 +- i gamma), and no lower level
            info["unresolved_confirmed"] = True
            return None
        else:
            out = None
    else:
        out = None
    t, rl = info["unresolved"]
    if info.get("stalled_exact"):
        why = ("the right run stalled at relative residual %.3g although "
               "maxm holds every state of the chain, so a level next to it "
               "may be unresolved" % (rl,))
    else:
        why = ("the Ritz value %s lies below it or within tol of it, at "
               "relative residual %.3g, and may be a level that did not "
               "converge" % (complex(t), rl))
    warnings.warn("gs_energy (filter route): for the level taken, %s, %s; "
                  "the imaginary-time route did not settle it (%s), so E "
                  "may not be the level of smallest real part"
                  % (complex(E), why,
                     ("it raised %r" % (o["exc"],)) if o["exc"] is not None
                     else "it gave %s at relative residual %.3g"
                     % (o["E"], o["resid"])),
                  RuntimeWarning, stacklevel=4)
    return out


def _below_product(self, kwargs, tol, E, den, info, t0, scales):
    """A certified pair above the lowest product state p of the chain, in
    Re <p|H|p>: the imaginary-time route is asked, and its pair is returned
    when it is certified and lower, otherwise None. The random starts of the
    filter hold a level in a block of few states, as the vacuum of a chain of
    fermions, with a weight of about one over the dimension, and a level a
    few hundredths above it converged first with no Ritz value left below
    (silent in 3 of 24 runs in the record of 2026-12-25). On a non-normal H a
    product state can lie below every level, and then both routes give the
    same one."""
    from .groundstate import _sector_product_bound
    bound = _sector_product_bound(self)
    if bound is None or not bound[0] < E.real - max(bound[2], 1e-6 * den):
        return None
    info["product_bound"] = bound[0]
    o = _other_route(self, kwargs, *scales)
    if (o["exc"] is None and o["truncated"] < tol
            and o["E"].real < E.real - 1e-6 * den):
        return _keep_other(self, o, tol, info, t0,
                           "a lower level than the one of the filter", scales)
    return None


def gs_energy_filter(self, **kwargs):
    """gs_energy() for a non-Hermitian Hamiltonian by the filter
    (nh_gs_method="filter"): ground_pair(), nhdmrg()'s two-sided
    certificate at its tol= (nhdmrg.certificate_tol), and the pair stored
    as NH-DMRG's is (nhdmrg.store_nh_pair), as
    nhlevels.gs_energy_imaginary_time does. A chain the filter cannot run
    on (available) goes to the imaginary-time route with a warning, and
    so does a filter that raises. The route is decided by the certificate
    formed with truncated MPS arithmetic. A pair that misses it only by
    the sqrt(kappa) of the certificate (its backward error passes) is
    solved once more at tol/sqrt(kappa). A pair that still misses it
    without a stall of the filter, or with its two runs on two levels, or
    with a stall where maxm holds the whole space, goes to the
    imaginary-time route; its pair is kept when it passes that test, and
    otherwise the pair of smaller exact backward error, with the warnings
    of the pair kept and a warning naming the switch. A stalled filter
    whose maxm truncates keeps its own pair and warns. A certified pair
    with a Ritz value below it that did not converge asks the
    imaginary-time route, and the lower certified pair is kept
    (_resolve_lower). Every pair returned is also checked by
    _check_condition. The certificate stored in self._nh_last_residual
    and warned on is the exact one (nhdmrg.measure_exact).
    self._nh_filter_info holds the passes, the times, the residuals of
    the filter and whether it fell back."""
    from . import nhdmrg as fnh
    if "H" in kwargs:
        return fnh.gs_energy_nhdmrg(self, **kwargs)
    if not available(self):
        warnings.warn("nh_gs_method='filter' needs an itensor_version=3 (3 "
                      "sites or more) or 'python' (2 or more) chain without "
                      "a conserved sector and with sketched sums "
                      "(compress_method not 'deterministic'); using the "
                      "imaginary-time route (got itensor_version=%r, %d "
                      "sites, sector %r, compress_method %r)"
                      % (self.itensor_version, self.ns,
                         getattr(self, "conserved_sector", None),
                         getattr(self, "compress_method", None)),
                      UserWarning, stacklevel=3)
        self._nh_filter_info = dict(fell_back=True, reason="unavailable")
        return _nl.gs_energy_imaginary_time(self, **kwargs)
    tol = fnh.certificate_tol(self, kwargs.get("tol"))
    H = symbolic(self.hamiltonian)
    scales = fnh.certificate_scales(H)
    Hc, Hcd, up, rscale, e_id = scales
    t0 = time.time()
    try:
        E, psil, psir, info = ground_pair(self, H, cert_tol=tol)
        truncated = fnh._certificate(Hc, Hcd, up, rscale, e_id, E, psil, psir)
    except (RuntimeError, np.linalg.LinAlgError) as e:
        warnings.warn("gs_energy (filter route): the filter failed (%s); "
                      "using the imaginary-time route" % (e,), UserWarning,
                      stacklevel=3)
        out = _nl.gs_energy_imaginary_time(self, **kwargs)
        self._nh_filter_info = dict(fell_back=True, reason=repr(e),
                                    time=time.time() - t0)
        b2 = getattr(self, "_nh_last_backward", None)
        if b2 is not None and np.isfinite(b2[0]):
            _check_condition(self, self._nh_last_residual[0], tol, *b2)
        return out

    def same_level(E, info):
        # the Ritz values of both runs within PAIR_MATCH tol of E
        den = rscale + abs(E - e_id)
        th_r = info.get("theta", E)
        th_l = np.conj(info.get("theta_left", np.conj(th_r)))
        return max(abs(E - th_r), abs(E - th_l)) < PAIR_MATCH * tol * den

    stalled = bool(info.get("right_stalled") or info.get("left_stalled"))
    info.update(truncated=truncated, E=E)
    if truncated < tol:
        resid, b, kappa = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id,
                                            E, psil, psir)
        info.update(fell_back=False, resid=resid, backward=b, kappa=kappa)
        if (info.get("unresolved") is None and info.get("right_stalled")
                and _maxm_holds_all(self)):
            # a stall where nothing is truncated is the filter's own: a mix
            # of two levels closer than the residual can sit there
            info["unresolved"] = (info["theta"], info["right_rel"])
            info["stalled_exact"] = True
        if info.get("unresolved") is not None:
            out = _resolve_lower(self, kwargs, tol, E, resid,
                                 rscale + abs(E - e_id), info, t0, scales)
            if out is not None:
                return out
        else:
            out = _below_product(self, kwargs, tol, E, rscale + abs(E - e_id),
                                 info, t0, scales)
            if out is not None:
                return out
        if not (resid < tol):
            warnings.warn(fnh.uncertified_message(
                self, "gs_energy (filter route)", resid, tol, truncated),
                RuntimeWarning, stacklevel=3)
        info["time"] = time.time() - t0
        self._nh_filter_info = info
        return _store(self, fnh, E, psil, psir, resid, tol, b, kappa,
                      truncated)
    if (stalled and same_level(E, info) and not _maxm_holds_all(self)
            and info.get("unresolved") is None):
        # The filter stopped at the floor that maxm sets, with its two runs
        # on one level (the Ritz values of both within PAIR_MATCH tol of
        # E): the imaginary-time route runs at the same maxm, and it never
        # did better there while it cost 1 to 3.5 times the filter (60
        # sites, maxm 32: the PT chain 6.9e-3 against 6.5e-3 in 388 s
        # against 112 s, the Heisenberg chain with 0.3i Sz_0 2.9e-4
        # against 2.7e-4, the non-reciprocal t-V chain a backward error
        # 7.1e-3 against 2.0e-3; 20 sites, random couplings, equal). Two
        # runs on two levels, a maxm that holds the whole space (the stall
        # is then the filter's own), or a lower Ritz value that did not
        # converge go to the imaginary-time route.
        resid, b, kappa = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id,
                                            E, psil, psir)
        if not (resid < tol):
            warnings.warn("gs_energy (filter route): the filter stopped "
                          "improving at relative residual %.3g with MPS "
                          "arithmetic truncated at maxm, and the exact "
                          "relative residual of its pair is %.3g, above tol "
                          "%g (kappa %.3g). maxm (now %d) truncates the "
                          "states of this chain, so raising it may lower "
                          "the residual; the imaginary-time route is not "
                          "tried, since the same maxm limits it"
                          % (truncated, resid, tol, kappa, self.maxm),
                          RuntimeWarning, stacklevel=3)
        info.update(fell_back=False, resid=resid, backward=b, kappa=kappa,
                    time=time.time() - t0)
        self._nh_filter_info = info
        return _store(self, fnh, E, psil, psir, resid, tol, b, kappa,
                      truncated)
    # The filter's pair misses the truncated test: the imaginary-time
    # route runs, and its pair is kept when it passes that test; when both
    # miss, the pair of smaller exact backward error is kept, as between
    # the imaginary-time pair and NH-DMRG's (the certificate carries
    # sqrt(kappa), nhdmrg.backward_error).
    if self.verbose > 0:
        print("nhfilter: the filter's pair at relative residual", truncated,
              "above", tol, "- trying the imaginary-time route")
    resid, b, kappa = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id,
                                        E, psil, psir)
    info.update(resid=resid, backward=b, kappa=kappa)
    o = _other_route(self, kwargs, *scales)
    above = False
    if o["exc"] is None:
        # the other pair above the filter's beyond the two residuals: a
        # level lies below it, near the filter's pair, so the other route
        # took a higher level (on the random chain with rng 37 at 8
        # sites, v3, it was 0.39 off and certified)
        E2 = o["E"]
        r = resid * (rscale + abs(E - e_id)) + o["resid"] * (rscale
                                                            + abs(E2 - e_id))
        above = E2.real > E.real + r + _nl._tie_window([E, E2])
    if above:
        _replay(o["caught"], runtime=False)
        warnings.warn("gs_energy (filter route): the filter's pair, %s at "
                      "relative residual %.3g (tol %g), lies below the "
                      "imaginary-time route's, %s at %.3g, beyond the two "
                      "residuals: the other route took a higher level, and "
                      "the filter's pair is kept, uncertified"
                      % (complex(E), resid, tol, complex(o["E"]),
                         o["resid"]), RuntimeWarning, stacklevel=3)
        info.update(other_resid=o["resid"], other_backward=o["b"][0],
                    other_E=o["E"], fell_back=False, time=time.time() - t0)
        self._nh_filter_info = info
        return _store(self, fnh, E, psil, psir, resid, tol, b, kappa,
                      truncated)
    if o["exc"] is None and (o["truncated"] < tol or o["b"][0] <= b):
        warnings.warn("gs_energy (filter route): the filter's pair missed "
                      "the residual check (relative residual %.3g with MPS "
                      "arithmetic truncated at maxm, tol %g); the pair of "
                      "the imaginary-time route is kept" % (truncated, tol),
                      UserWarning, stacklevel=3)
        return _keep_other(self, o, tol, info, t0, "missed the certificate",
                           scales)
    if o["exc"] is not None:
        _replay(o["caught"], runtime=False)
        warnings.warn("gs_energy (filter route): the filter's pair missed "
                      "the residual check (relative residual %.3g, tol %g), "
                      "and the imaginary-time route raised %r; the filter's "
                      "pair is kept" % (resid, tol, o["exc"]),
                      RuntimeWarning, stacklevel=3)
    else:
        _replay(o["caught"], runtime=False)
        if not (resid < tol):
            warnings.warn("the filter's pair, at relative residual %.3g "
                          "(backward error %.3g, kappa %.3g), is kept over "
                          "the imaginary-time route's (%.3g, backward error "
                          "%.3g); both are above tol %g; consider raising "
                          "maxm (now %d)"
                          % (resid, b, kappa, o["resid"], o["b"][0], tol,
                             self.maxm), RuntimeWarning, stacklevel=3)
        info["other_resid"] = o["resid"]
        info["other_backward"] = o["b"][0]
    info["fell_back"] = False
    info["time"] = time.time() - t0
    self._nh_filter_info = info
    return _store(self, fnh, E, psil, psir, resid, tol, b, kappa, truncated)
