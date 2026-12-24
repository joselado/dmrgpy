"""Two-site and one-site TDVP real-time evolution.

One time step of size dt is two half-sweeps (mirrors mpscpp3's own
tdvp_step()/TDVP/README.md convention: a left-to-right pass evolving by
dt/2, then a right-to-left pass evolving by another dt/2). At each bond in
a half-sweep (say the left-to-right one, at bond (i,i+1)):

  1. Forward-evolve the 2-site tensor theta=A(i)*A(i+1) by tau=dt/2 under
     the local 2-site effective Hamiltonian (dmrg.py's two_site_heff,
     shared with the ground-state solver -- same operator, just
     exponentiated via a short Krylov subspace instead of diagonalized).
  2. SVD-split the evolved theta into U (kept, left-orthogonal) and C=S*V.
     Set A(i) = U.
  3. If there's a next bond to process (i < N-1): *backward*-evolve the
     whole of C (bond *and* physical leg together -- a proper one-site
     tensor, dmrg.py's one_site_heff, not just the bare singular values)
     by tau, using the environment through site i (freshly rebuilt with
     the just-updated U) on one side and the *original, not-yet-touched*
     environment through site i+2 onward on the other -- crucially *not*
     an environment through site i+1, whose basis wouldn't match C's own
     bond leg (a fresh SVD-truncated one). Set A(i+1) to the result.
  4. At the sweep's last bond, skip the backward step -- C is simply
     written directly to A(i+1).

This backward correction is the whole reason two-site TDVP isn't simply
"apply the forward step at every bond and stop": it is what makes each
half-sweep equivalent (up to the truncation already being enforced by SVD)
to evolving the full N-site state by tau under all of H at once, rather
than under a sequence of independent 2-site pieces of H -- see Haegeman
et al., "Unifying time evolution and optimization with matrix product
states".

Real-time evolution needs tau purely imaginary (coeff = -i*tau forward,
+i*tau backward) -- see _lanczos_expm_multiply's docstring for the
Krylov-exponentiation method itself.

Every half-sweep has a *gauge precondition*: the left-to-right one needs
psi right-canonical (orthogonality center at site 1) on entry, the
right-to-left one needs it left-canonical (center at site n). See
_gauge_center() below for why that is a correctness requirement and not a
tidiness one; tdvp_step() enforces it, exactly as the vendored reference
TDVP/tdvp.h does with its own `if(!isOrtho(psi) || psi.leftLim()!=0)
psi.position(1)`.

As in dmrg.py, every environment here is a <psi|...|psi> self-overlap and
built incrementally while the sweep rewrites psi's own tensors, so it
reuses dmrg.py's _extend_left/_extend_right (and their _relabel_bra_local
fix for the bra/ket link-identity collision). One extra wrinkle specific
to this module: right after SVD-splitting at bond i, site i's tensor has
a *new* link (freshly minted by svd()) that site i+1 doesn't share yet --
_extend_left/_extend_right identify a site's link by looking at its
neighbor, so each half-sweep writes a consistent (if not yet
backward-evolved) placeholder to the neighbor *before* extending the
environment past the just-updated site.

One-site TDVP (tdvp_step's num_center=1) follows the identical two-half-
sweep structure, one tensor rank lower throughout: forward-evolve psi.A(i)
alone (dmrg.py's one_site_heff, not two_site_heff -- no SVD truncation,
since one-site TDVP must conserve bond dimension exactly), split it
*losslessly* into a left/right-orthogonal site tensor and a bond tensor C,
backward-evolve C (dmrg.py's zero_site_heff -- one_site_heff's own
"backward correction" piece, one rank lower again, since a bond carries no
physical leg), and absorb it into the next site. Since one-site TDVP alone
never grows bond dimension, it needs pairing with gse.py's
global_subspace_expand() (the Yang-White Krylov global-subspace-expansion
scheme, arXiv:2005.06104/Phys. Rev. B 102, 094315) beforehand, mirroring
mpscpp3/chain_session.h's tdvp_step()/global_subspace_expand() and
TDVP/tdvp.h+TDVP/basisextension.h's own NumCenter=1 + addBasis() pairing.
"""

import numpy as np
from scipy.linalg import eigh_tridiagonal, expm
from scipy.linalg.lapack import get_lapack_funcs

from . import backend as bk
from .dmrg import (_all_left_environments, _all_right_environments,
                    _block_reorthogonalize, _extend_left, _extend_right,
                    _lanczos_residual, one_site_heff, two_site_heff,
                    zero_site_heff)
from .mpsalgebra import _link_at, mpo_is_hermitian
from .svd import qr_split, svd
from .tensor import ITensor


# Convergence target for the Krylov exponentiation below, the same number
# as the compiled backend's hard-wired value (ITensor's applyExp(),
# iterativesolvers.h, defaults its "ErrGoal" to 1e-10 and
# mpscpp3/chain_session.h's tdvp_step() never overrides it). It is compared
# with a *relative, dimensionless* error estimate, see
# _lanczos_expm_multiply's docstring, so it means the same thing whatever
# the Hamiltonian's units, whatever constant it contains and whatever the
# norm of the vector evolved. Not exposed as a knob for the same reason
# `niter` isn't on that side.
_KRYLOV_ERRGOAL = 1e-10

# How many sub-steps one call may split its time step into once the
# Krylov budget `niter` runs out before the error estimate converges (see
# _lanczos_expm_multiply). Each sub-step costs at most `niter` matvecs, so
# this bound is only reached by a step that is wildly too long for the
# budget, and then raising says so instead of spending 10^4 matvecs on
# one local update.
_KRYLOV_MAX_SUBSTEPS = 1000


def _lanczos_expm_multiply(matvec, v0, coeff, niter=30, tol=1e-12,
                            errgoal=_KRYLOV_ERRGOAL):
    """expm(coeff * A) @ v0 for a Hermitian linear operator A (given as a
    matvec function) via a Krylov (Lanczos) subspace of dimension up to
    `niter`: build an orthonormal basis {v0, A v0, A^2 v0, ...} via the
    Lanczos recursion (with full reorthogonalization -- the subspace is
    small enough, niter ~ tens, that this costs nothing relative to the
    matvec itself and buys real numerical stability), project A onto it as
    a small tridiagonal matrix, exponentiate it, and map back. Standard
    Krylov-propagator technique for real-time quantum dynamics; this is
    what tdvp_step()'s "niter=50 bounds the Lanczos iterations" comment in
    mpscpp3/chain_session.h refers to on the compiled-backend side.

    `niter` is an upper *bound*, not the iteration count: the recursion
    stops as soon as the Krylov approximation has converged, measured by
    Saad's a posteriori error estimate (Y. Saad, SIAM J. Numer. Anal. 29,
    209 (1992), Sec. 5.1; the "er1" form, which Expokit also uses)

        err_k / ||v0|| ~ |coeff| * beta_k * |e_k^T exp(coeff T_k) e_1|,

    against errgoal times ||exp(coeff T_k) e_1||, the norm of the result
    over ||v0||. A unitary step has that norm at 1. In imaginary time it
    is e^{-tau E}, which a constant in A moves to any value, so an error
    goal relative to v0 would stop after one iteration once e^{-tau E} is
    below it and return v0 times a number. The estimate is the size of
    the coupling from the last basis vector actually kept into the one
    the recursion would build next, times the time it acts for. Both
    factors of that matter, and both were missing until 2026-09-26: the
    test used to read ||v0|| * beta_k * |...| < errgoal, with no |coeff|
    and with the norm of v0 in place of 1. The first made
    the test carry the units of A -- for s*A evolved for tau/s, the same
    dimensionless problem, the Krylov dimension fell from 11 to 4 at
    s=1e-8 and to 1 at s=1e-11, and the error rose from 1e-11 to 2.6e-3
    and 0.49 -- and the second made the error goal absolute in the vector,
    so a state of norm 1e-8 came back with a relative error of 2.6e-3.
    That was the "absolute Krylov error goal" the 2026-09-25 record left
    open (submode="TD" at an operator scale of 1e-8 was 8.8e-2 off). The
    estimate is now scale-free in both, and at an ordinary scale it moves
    results only below errgoal: for tau=dt/2=0.05 it reads 20 times
    smaller than the old one, which saves 5-11% of the matvecs (6.00 to
    5.35 per call at dt=0.1 on a 30-site Heisenberg chain at maxm=64).

    The Lanczos-exhaustion test is relative for the same reason: beta_k
    below `tol` times the largest alpha or beta seen so far (an invariant
    subspace was found, and the approximation is exact), compared with <=
    so that an exact zero mode (every alpha and beta 0) stops rather than
    dividing by zero. A Krylov space as large as the vector itself is
    exact too, whatever the estimate says.

    If `niter` runs out before the estimate converges, the time step is
    too long for the budget, and this used to return the unconverged
    vector silently (30% off at |coeff| times the spectral width = 100,
    niter=50). Now the step is split, reusing the basis already built: the
    largest dyadic fraction of the step whose estimate on that same T_k
    converges is taken with it, and the rest follows as further sub-steps
    of at most that size, each a fresh Krylov run from the vector reached
    so far (the approach of Expokit, R. B. Sidje, ACM TOMS 24, 130
    (1998), with halving in place of its step-size formula). A step the
    budget can take in one go -- every step of every ordinary run -- never
    reaches this branch and costs exactly what it did.

    `c` (the first column of exp(coeff*T_k)) is needed to assemble the
    result anyway, so the test costs one eigh_tridiagonal of the k x k
    projected matrix per iteration -- O(k^2), against an O(D^3) MPS-level
    matvec -- and nothing else. Without it this function ran the full
    `niter` matvecs on *every* local update of *every* bond of *every*
    TDVP step, whether or not the subspace had converged 40 iterations
    earlier: with the callers' niter=50, a submode="TD" dynamical
    correlator on an L=30 Heisenberg chain spent 1082 s where ~9 matvecs
    per call suffice.

    Reorthogonalization is done as two BLAS matrix-vector products against
    the (preallocated, incrementally filled) basis built so far, not a
    per-vector Python loop -- confirmed via cProfile that this function's
    *own* bookkeeping (independent of matvec cost) became the dominant
    remaining cost of a dynamical-METTS run after kernels.py's matvec-
    planning fix (see that module's docstring), and the O(niter) Python-
    level np.vdot calls per Lanczos step (O(niter^2) total per call here)
    were the biggest piece of it. The projected Krylov matrix is real
    tridiagonal by construction (alpha=vdot(...).real, beta=norm(...) are
    both always real), so it's exponentiated via eigh_tridiagonal's direct
    eigendecomposition rather than a generic dense expm() Pade computation
    -- cheaper, and only the first column of the exponentiated matrix is
    ever used, so the full matrix is never assembled.

    The Krylov vectors live wherever `v0` does (on the device, for a
    device backend -- see backend.py): each is chi^2 d^2 long and there are
    up to `niter` of them, so moving them is the one thing this function
    must never do. Exactly two numbers per iteration come back to the host,
    alpha and beta, because the projected tridiagonal matrix, its
    eigendecomposition and Saad's residual test are all k x k with k under
    ~10 -- host work by design, the same split dmrg.py's
    _lanczos_ground_state uses.

    Those two numbers per iteration are cheap to *move* and expensive to
    *wait for*. JAX dispatch is asynchronous: the host runs ahead
    enqueueing kernels while the device works, which is the only thing
    that hides the ~0.35 ms per-call dispatch floor this port fights
    everywhere else. `float(bk.to_host(...))` is a synchronization point,
    so reading alpha and beta every iteration drains that queue twice per
    Lanczos step -- at n=30 a single two-site TDVP step is 2 half-sweeps x
    29 bonds x ~9 iterations, i.e. ~1000 full pipeline stalls per time
    step, and a submode="TDZ" run is hundreds of time steps of exactly
    that. So on a device the recursion keeps alpha/beta as 0-d device
    arrays (`w - alpha*q` and `w/beta` need no host value) and reads a
    whole *block* of them home in one transfer -- see
    _krylov_run_device below, which speculates past the stopping point
    and then rolls back to the exact same k the host loop would have
    chosen, so the two paths still return the same vector. Both paths
    return their basis and coefficients here rather than a vector, so the
    sub-stepping above is shared and cannot drift between them.

    Inside backend.real_arithmetic() a real coeff (imaginary time) on a
    real v0 stays in float64."""
    _xp = bk.xp()
    if bk.real_ok() and complex(coeff).imag == 0.0:
        coeff = complex(coeff).real
    beta0 = float(bk.to_host(_xp.linalg.norm(v0)))
    if beta0 == 0:
        return v0.copy()

    n = v0.size
    m = min(niter, n)
    run = _krylov_run_device if krylov_defer_sync() else _krylov_run_host
    v = v0
    remaining = 1.0  # fraction of coeff not yet applied
    frac = 1.0       # fraction the current sub-step attempts
    # Dyadic fractions throughout, so remaining and frac are exact.
    for _ in range(_KRYLOV_MAX_SUBSTEPS):
        basis = _KrylovBasis(v / beta0, m)
        Qk, alphas, betas, k, converged, c = run(
                matvec, basis, coeff * frac, m, n, tol, errgoal)
        if not converged:
            frac, c = _largest_converged_substep(alphas, betas, k, coeff,
                                                 frac, errgoal)
        # c is k numbers computed on the host; this is the only
        # host->device move in the whole routine, and it is O(k).
        v = beta0 * (Qk @ bk.asarray(c))
        if converged and frac >= remaining:
            return v
        remaining -= frac
        frac = min(frac, remaining)
        beta0 = float(bk.to_host(_xp.linalg.norm(v)))
        if beta0 == 0:
            return v
    raise RuntimeError(
        "Krylov exponentiator: the step |coeff|=%.3g needed more than %d "
        "sub-steps of niter=%d Lanczos iterations each; the time step is "
        "far too long for the operator's spectral width -- reduce dt"
        % (abs(coeff), _KRYLOV_MAX_SUBSTEPS, niter))


def _krylov_verdict(alphas, betas, coeff, k, m, n, tol, errgoal):
    """The stopping test after k Lanczos iterations, shared verbatim by
    the host loop and the device path's rollback (_first_converged_k):
    (None, None) to continue, else (converged, c) with c the first column
    of exp(coeff*T_k). `converged` is False only when the budget m ran out
    first. See _lanczos_expm_multiply's docstring for each test."""
    beta = betas[k - 1]
    scale = max(max(abs(a) for a in alphas[:k]), max(betas[:k]))
    c = _exp_first_column(alphas, betas, coeff, k)
    if beta <= tol * scale or k >= n:
        return True, c
    if abs(coeff) * beta * abs(c[-1]) < errgoal * np.linalg.norm(c):
        return True, c
    if k == m:
        return False, c
    return None, None


def _largest_converged_substep(alphas, betas, k, coeff, frac, errgoal):
    """The largest frac/2^j (j >= 1) whose error estimate converges on the
    k x k projected matrix already built, and the first column of its
    exponential: the sub-step _lanczos_expm_multiply takes when the budget
    runs out. Always terminates, since the estimate falls as |coeff|^k."""
    beta = betas[k - 1]
    s = frac
    for _ in range(60):
        s = s / 2.0
        c = _exp_first_column(alphas, betas, coeff * s, k)
        if (abs(coeff * s) * beta * abs(c[-1])
                < errgoal * np.linalg.norm(c)):
            return s, c
    raise RuntimeError("Krylov exponentiator: no sub-step of the "
                       "unconverged Krylov space meets the error goal")


def _host_reorthogonalize(Q, w):
    """w minus its projection onto the columns of Q, for the host basis of
    _KrylovBasis: Q^dagger w is formed as conj(w^* Q), so no conjugated
    copy of the basis is made (Q.conj().T @ w copies all of it, every
    iteration). The same numbers as _block_reorthogonalize to rounding."""
    return w - Q @ (w.conj() @ Q).conj()


def _krylov_run_host(matvec, basis, coeff, m, n, tol, errgoal):
    """The per-iteration host Lanczos loop of _lanczos_expm_multiply.
    Returns (Q, alphas, betas, k, converged, c): the k basis vectors kept,
    the projected coefficients, and the stopping verdict.

    With NumPy arrays and HOST_IN_PLACE on, the three-term residual, the
    reorthogonalization and the normalization write into the matvec's
    own output and into the next row of the basis, instead of making a
    new vector at each operation. The operations and their order are
    those of the expressions they replace, so the numbers are the same
    bit for bit (tests/test_tdvp_reuse.py)."""
    if HOST_IN_PLACE and basis.in_place_ok():
        return _krylov_run_host_in_place(matvec, basis, coeff, m, n, tol,
                                         errgoal)
    _xp = bk.xp()
    alphas = []
    betas = []
    for it in range(m):
        q = basis.column(it)
        w = matvec(q)
        alpha = float(bk.to_host(_xp.vdot(q, w).real))
        alphas.append(alpha)
        if it > 0:
            w = _lanczos_residual(w, alpha, q, betas[it - 1],
                                  basis.column(it - 1))
        else:
            w = w - alpha * q
        Qk = basis.matrix()  # every basis vector built so far
        w = _host_reorthogonalize(Qk, w)
        beta = float(bk.to_host(_xp.linalg.norm(w)))
        betas.append(beta)

        k = it + 1
        converged, c = _krylov_verdict(alphas, betas, coeff, k, m, n, tol,
                                       errgoal)
        if converged is not None:
            return Qk, alphas, betas, k, converged, c
        basis.append(w / beta)

    raise AssertionError("unreachable: the k == m verdict always returns")


# Whether the host Lanczos loop of the Krylov exponential works in place
# (_krylov_run_host_in_place). The same numbers either way; False is the
# reference the regression test compares against.
HOST_IN_PLACE = True


def _krylov_run_host_in_place(matvec, basis, coeff, m, n, tol, errgoal):
    """_krylov_run_host on NumPy arrays, with no new vector per operation:
    w -= alpha q, w -= beta q_prev, w -= Q (Q^dagger w), and w / beta
    written straight into the next row of the basis. Each line computes
    the same temporaries in the same order as the expression it replaces,
    so the result is identical. The matvec output is copied first when it
    cannot be written or may alias the basis, which a user matvec such as
    `lambda x: x` would."""
    buf = basis._buf
    alphas = []
    betas = []
    for it in range(m):
        q = buf[it]
        w = matvec(q)
        if (not isinstance(w, np.ndarray) or not w.flags.writeable
                or w.dtype != buf.dtype or np.may_share_memory(w, buf)):
            w = np.array(w, dtype=np.result_type(w, buf))
        alpha = float(np.vdot(q, w).real)
        alphas.append(alpha)
        w -= alpha * q
        if it > 0:
            w -= betas[it - 1] * buf[it - 1]
        Qk = basis.matrix()  # every basis vector built so far
        w -= Qk @ (w.conj() @ Qk).conj()
        beta = float(np.linalg.norm(w))
        betas.append(beta)

        k = it + 1
        converged, c = _krylov_verdict(alphas, betas, coeff, k, m, n, tol,
                                       errgoal)
        if converged is not None:
            return Qk, alphas, betas, k, converged, c
        np.divide(w, beta, out=buf[k])
        basis._k += 1

    raise AssertionError("unreachable: the k == m verdict always returns")


# How many further Lanczos iterations the device path speculates through
# before bringing a block of (alpha, beta) home. Every iteration past the
# true stopping point is a wasted matvec, and every block boundary is a
# pipeline stall, so this trades one against the other; 4 is small enough
# that the waste stays bounded even when the hint below is useless.
_KRYLOV_CHECK_BLOCK = 4

# Where to place the *first* checkpoint: the k at which the previous call
# converged. Krylov convergence here is set by the local effective
# Hamiltonian's spectral width times |coeff|, which barely moves from bond
# to bond or from step to step, so the previous k is an excellent
# predictor and the common case becomes "check once, at exactly the right
# place, waste nothing". This is a pure *scheduling* hint: it decides how
# far the recursion runs ahead, never where it stops (that is
# _first_converged_k's job, below), so a stale or wildly wrong value costs
# a few matvecs and cannot change the returned vector. Hence a plain
# process-global rather than per-chain state.
_KRYLOV_K_HINT = [1]

# Whether the Krylov exponentiator uses the deferred-synchronization path
# below. None (the default) means "on exactly when the arrays are on a
# device", which is the only case where it can help: on the host
# bk.to_host() is a no-op and speculating past the stopping point would be
# pure waste. True/False force it either way, which is what
# benchmarks/gpu/tdz_bench.py uses to attribute a device speedup to this
# change rather than to the others in the same run -- the same reason
# backend.set_jit() can be forced.
_KRYLOV_DEFER_SYNC = [None]


def set_krylov_defer_sync(mode=None):
    """Force (True) or disable (False) the deferred-synchronization Krylov
    path; None restores the automatic "on iff on a device" default. Both
    paths return the same vector -- see _krylov_run_device -- so this is
    a performance knob only."""
    if mode not in (True, False, None):
        raise ValueError("set_krylov_defer_sync: mode must be True, False "
                         "or None, got %r" % (mode,))
    _KRYLOV_DEFER_SYNC[0] = mode
    return mode


def krylov_defer_sync():
    """Whether the deferred-synchronization Krylov path is currently in
    use."""
    if _KRYLOV_DEFER_SYNC[0] is None:
        return bk.is_device()
    return bool(_KRYLOV_DEFER_SYNC[0])


def _exp_first_column(alphas, betas, coeff, k):
    """First column of exp(coeff * T_k), where T_k is the k x k real
    symmetric tridiagonal matrix with diagonal alphas[:k] and
    off-diagonal betas[:k-1]. Host-side by design: k is under ~10, and
    only this first column is ever used, so the full matrix exponential
    is never assembled (see _lanczos_expm_multiply's docstring)."""
    if k == 1:
        return np.array([np.exp(coeff * alphas[0])])
    evals, evecs = _eigh_tridiagonal_robust(np.array(alphas[:k]),
                                             np.array(betas[:k - 1]))
    return evecs @ (np.exp(coeff * evals) * evecs[0, :])


def _first_converged_k(alphas, betas, coeff, m, n, tol, errgoal,
                        scan_from=1):
    """(k, converged, c) for the smallest k in [scan_from, len(alphas)] at
    which the host loop in _krylov_run_host would have stopped, or None if
    it would have run past the coefficients available so far.

    This is deliberately the host loop's own stopping test,
    _krylov_verdict, rather than an approximation of it, because the
    device path's whole claim is that speculating ahead changes only
    *when* the test is evaluated, never *what* it decides. The caller
    discards every basis vector past the returned k."""
    for k in range(max(scan_from, 1), len(alphas) + 1):
        converged, c = _krylov_verdict(alphas, betas, coeff, k, m, n, tol,
                                       errgoal)
        if converged is not None:
            return k, converged, c
    return None


def _krylov_run_device(matvec, basis, coeff, m, n, tol, errgoal):
    """_krylov_run_host's device path: the identical recursion with the
    per-iteration host synchronization removed.

    Two changes, and only the second one is visible from outside:

    1. alpha and beta stay 0-d device arrays. Nothing in the recursion
       needs their values on the host -- `w - alpha*q - beta*q_prev` and
       `w / beta` are array operations either way -- so keeping them where
       they are produced lets JAX's asynchronous dispatch keep running
       ahead instead of stalling twice per iteration.
    2. The stopping test therefore cannot be evaluated per iteration. So
       the recursion *speculates*: it runs to the next checkpoint, brings
       that whole block of coefficients home in one transfer, and asks
       _first_converged_k where the host loop would have stopped. If that
       point is inside the block, the extra basis vectors built past it
       are simply dropped -- they cost matvecs, they do not affect the
       answer, which is assembled from exactly the first k columns with
       exactly the same k the host path would have used.

    The one numerical wrinkle speculation introduces is that the
    recursion can step *past* a beta of ~0 (Lanczos exhaustion), where
    the host loop would already have returned. Dividing by it would put
    inf/nan into the basis and, through the reorthogonalization, into
    every later column. Clamping the divisor to 1 exactly where the host
    loop's exhaustion test fires (beta <= tol times the largest alpha or
    beta so far, kept here as a running device maximum) instead makes
    those speculative columns exactly zero, which is harmless: they are
    orthogonal to everything, they are discarded by the rollback, and
    they cannot poison the columns that are kept."""
    _xp = bk.xp()
    alphas_d, betas_d = [], []      # 0-d device arrays, never transferred
    alphas, betas = [], []          # their host mirrors, one block at a time
    scale_d = None                  # running max(|alpha|, beta), on device
    home = 0                        # coefficients already brought home
    next_check = min(max(_KRYLOV_K_HINT[0], 1), m)

    for it in range(m):
        q = basis.column(it)
        w = matvec(q)
        alpha = _xp.vdot(q, w).real
        alphas_d.append(alpha)
        if it > 0:
            w = _lanczos_residual(w, alpha, q, betas_d[it - 1],
                                  basis.column(it - 1))
        else:
            w = w - alpha * q
        Qk = basis.matrix()         # exactly k = it+1 columns
        w = _block_reorthogonalize(Qk, w)
        beta = _xp.linalg.norm(w)
        betas_d.append(beta)
        step_max = _xp.maximum(_xp.abs(alpha), beta)
        scale_d = step_max if scale_d is None else _xp.maximum(scale_d,
                                                               step_max)

        k = it + 1
        if k >= next_check or k == m:
            # One transfer for the whole block: the 2*(k-home) new
            # coefficients as a single stacked array, so a checkpoint
            # costs one synchronization rather than 2 per iteration.
            nnew = k - home
            block = bk.to_host(_xp.stack(alphas_d[home:] + betas_d[home:])).real
            alphas.extend(float(x) for x in block[:nnew])
            betas.extend(float(x) for x in block[nnew:])
            found = _first_converged_k(alphas, betas, coeff, m, n, tol,
                                       errgoal, scan_from=home + 1)
            home = k
            if found is not None:
                stop_k, converged, c = found
                # Only a converged run says where the next one will stop;
                # a budget-exhausted one stops at m whatever the operator,
                # and would send the next call's speculation all the way.
                if converged:
                    _KRYLOV_K_HINT[0] = stop_k
                return Qk[:, :stop_k], alphas, betas, stop_k, converged, c
            next_check = min(k + _KRYLOV_CHECK_BLOCK, m)

        # Clamped so a speculative step past Lanczos exhaustion produces a
        # zero column rather than nan; see this function's docstring.
        basis.append(w / _xp.where(beta > tol * scale_d, beta, 1.0))

    raise AssertionError("unreachable: the k == m checkpoint always returns")


class _KrylovBasis:
    """The growing orthonormal Krylov basis of _lanczos_expm_multiply,
    stored the way the active array backend wants it stored.

    On the host it is one preallocated (m, n) buffer whose rows are
    filled in place, one contiguous row per vector, so that appending a
    vector and reading one back are contiguous copies; matrix() hands out
    the transposed view of the rows built so far, the (n, k) basis the
    callers expect, and the reorthogonalization stays two BLAS calls
    against one contiguous block. Rows rather than the columns of an
    (n, m) buffer were 1.17x to 1.24x faster end to end on real-time
    evolution at 20 to 60 sites (2026-12-06).

    On a device that same buffer would be the worst available layout: JAX
    arrays are immutable, so every column assignment would copy the entire
    (n, m) block (n = chi^2 d^2, m up to 50 as the callers set it), i.e.
    O(n m) of device traffic per iteration to write O(n) of new data.
    Keeping the columns in a list and stacking the k built so far costs
    O(n k) with k typically under 10, and -- the part that actually
    matters on a device -- it is one dispatch rather than one per column.
    The stack is cached between calls to matrix() and invalidated on
    append(), so the two uses per iteration share it."""

    __slots__ = ("_on_device", "_buf", "_cols", "_k", "_stacked")

    def __init__(self, q0, m):
        self._on_device = bk.is_device()
        self._k = 1
        self._stacked = None
        if self._on_device:
            self._cols = [q0]
            self._buf = None
        else:
            self._cols = None
            real = bk.real_ok() and not np.iscomplexobj(q0)
            self._buf = np.empty((m, q0.size), dtype=float if real else complex)
            self._buf[0] = q0

    def append(self, q):
        if self._on_device:
            self._cols.append(q)
            self._stacked = None
        else:
            self._buf[self._k] = q
        self._k += 1

    def column(self, i):
        return self._cols[i] if self._on_device else self._buf[i]

    def in_place_ok(self):
        """Whether the basis is the host row buffer of this class, which
        _krylov_run_host_in_place writes into. A subclass with another
        layout (the column reference of test_tdvp_krylov_host_basis.py)
        keeps the loop that only calls its methods."""
        return type(self) is _ROW_BASIS and not self._on_device

    def matrix(self):
        """The (n, k) basis built so far."""
        if not self._on_device:
            return self._buf[:self._k].T
        if self._stacked is None:
            self._stacked = bk.xp().column_stack(self._cols)
        return self._stacked


# The class itself, kept apart from the module name _KrylovBasis, which a
# test may point at a subclass of another layout.
_ROW_BASIS = _KrylovBasis


def _eigh_tridiagonal_robust(alphas, betas):
    """eigh_tridiagonal's default lapack_driver='stemr' can raise
    LinAlgError("stemr ... did not converge") on some tridiagonal
    matrices with (near-)degenerate eigenvalues -- confirmed directly on
    a real-time TDVP quench (20-orbital native-Hubbard chain, niter=50):
    reproducible at a fixed Lanczos step, not transient/load-dependent.
    'stebz' (bisection + inverse iteration) is slower but does not share
    this failure mode, so it's used as a fallback rather than letting a
    single degenerate Krylov step abort an entire quench.

    The first try is LAPACK's stevd called directly, the driver
    eigh_tridiagonal's 'auto' picks on recent scipy, without the checks
    of its wrapper: the matrix is a few Lanczos steps, and the wrapper
    took most of the 10 us of a call, 5% to 13% of a real-time evolution
    at 20 to 30 sites (2026-12-06). On an older scipy, whose default was
    'stemr', the results move at rounding level."""
    w, v, info = _STEVD(alphas, betas, compute_v=True)
    if info == 0:
        return w, v
    try:
        return eigh_tridiagonal(alphas, betas)
    except np.linalg.LinAlgError:
        return eigh_tridiagonal(alphas, betas, lapack_driver="stebz")


_STEVD, = get_lapack_funcs(("stevd",), dtype=np.float64)


def _arnoldi_expm_multiply(matvec, v0, coeff, niter=30, tol=1e-12,
                           errgoal=_KRYLOV_ERRGOAL):
    """expm(coeff * A) @ v0 for a general, possibly non-Hermitian linear
    operator A: the Arnoldi counterpart of _lanczos_expm_multiply, used by
    tdvp_step() whenever its MPO is not Hermitian.

    The Lanczos routine cannot simply be fed a non-Hermitian matvec. A
    Krylov exponential is only as good as the relation A Q_k = Q_k T_k +
    f e_k^T it rests on, and the Lanczos code breaks that relation for a
    non-Hermitian A in two places: it keeps only the real part of
    <q|A|q>, and its full reorthogonalization removes the components of
    A q along the older basis vectors without recording them anywhere in
    the tridiagonal T_k. For a Hermitian A both are zero up to rounding.
    For a non-Hermitian one they are not, and two-site TDVP came out
    3.6e-3 off the exact normalized evolution on a 4-site Heisenberg
    chain with 0.7i*Sz_0 added, where v3 is 9e-7 off. (v3's applyExp is a
    three-term recursion with no reorthogonalization, so its oblique
    basis keeps the relation exact and it is right for that reason.)

    Here the whole projection column h = Q_k^dagger A q is recorded,
    which makes T_k the upper Hessenberg matrix Q_k^dagger A Q_k and the
    relation exact with an orthonormal basis. The column is taken in two
    classical Gram-Schmidt passes, the same two products the Lanczos
    route's reorthogonalization forms, so a matvec costs the same. The
    stopping test, the exhaustion test and the sub-stepping are the
    Lanczos route's, with h_{k+1,k} in place of beta_k: Saad's estimate
    |coeff| h_{k+1,k} |e_k^T exp(coeff T_k) e_1| holds for any such
    Krylov decomposition, Hermitian or not.

    On a device the basis stays there and the k numbers of each new
    column come home once per iteration, a synchronization the Lanczos
    route's deferred path avoids; the k x k exponential is host work in
    both. Nothing in this routine assumes A is non-Hermitian: on a
    Hermitian A it agrees with the Lanczos route to rounding."""
    _xp = bk.xp()
    beta0 = float(bk.to_host(_xp.linalg.norm(v0)))
    if beta0 == 0:
        return v0.copy()

    n = v0.size
    m = min(niter, n)
    v = v0
    remaining = 1.0
    frac = 1.0
    on_device = bk.is_device()
    for _ in range(_KRYLOV_MAX_SUBSTEPS):
        if on_device:
            basis = _KrylovBasis(v / beta0, m)
        else:
            basis = np.empty((m, n), dtype=complex)
            basis[0] = v / beta0
        Qk, Hk, hnext, k, converged, c = _arnoldi_run(
                matvec, basis, coeff * frac, m, n, tol, errgoal)
        if not converged:
            frac, c = _arnoldi_converged_substep(Hk, hnext, coeff, frac,
                                                 errgoal)
        if on_device:
            v = beta0 * (Qk @ bk.asarray(c))
        else:
            v = beta0 * (c @ Qk)
        if converged and frac >= remaining:
            return v
        remaining -= frac
        frac = min(frac, remaining)
        beta0 = float(bk.to_host(_xp.linalg.norm(v)))
        if beta0 == 0:
            return v
    raise RuntimeError(
        "Krylov exponentiator: the step |coeff|=%.3g needed more than %d "
        "sub-steps of niter=%d Arnoldi iterations each; the time step is "
        "far too long for the operator's spectral width -- reduce dt"
        % (abs(coeff), _KRYLOV_MAX_SUBSTEPS, niter))


def _hessenberg_exp_first_column(Hk, coeff):
    """First column of exp(coeff * Hk) for the small k x k Hessenberg
    matrix of _arnoldi_run, on the host."""
    if Hk.shape[0] == 1:
        return np.array([np.exp(coeff * Hk[0, 0])], dtype=complex)
    return expm(coeff * Hk)[:, 0]


def _arnoldi_run(matvec, basis, coeff, m, n, tol, errgoal):
    """The Arnoldi loop of _arnoldi_expm_multiply. Returns (Q, Hk, hnext,
    k, converged, c): the k basis vectors kept, the k x k Hessenberg
    matrix, h_{k+1,k}, and the stopping verdict, tested exactly as
    _krylov_verdict tests the Lanczos one.

    `basis` is a _KrylovBasis on a device, and Q is then (n, k), columns
    as the Lanczos route keeps them. On the host it is a preallocated
    (m, n) NumPy array whose rows are the vectors, and Q is its first k
    rows: both Gram-Schmidt products are then GEMVs on one contiguous
    block, with no conjugated copy of the basis. With columns,
    Qk.conj().T copied the whole basis twice per iteration, about 17% of
    a two-site TDVP step on the 5-site Bose-Hubbard Lindbladian."""
    _xp = bk.xp()
    rows = isinstance(basis, np.ndarray)
    Hm = np.zeros((m + 1, m), dtype=complex)
    scale = 0.0
    for it in range(m):
        k = it + 1
        if rows:
            Qk = basis[:k]
            w = matvec(basis[it])
            h = np.conj(Qk @ np.conj(w))
            w = w - h @ Qk
            h2 = np.conj(Qk @ np.conj(w))  # second pass
            w = w - h2 @ Qk
            hcol = h + h2
            hnext = float(np.linalg.norm(w))
        else:
            q = basis.column(it)
            w = matvec(q)
            Qk = basis.matrix()
            h = Qk.conj().T @ w
            w = w - Qk @ h
            h2 = Qk.conj().T @ w  # second pass, as _block_reorthogonalize's two
            w = w - Qk @ h2
            hcol = np.asarray(bk.to_host(h + h2))
            hnext = float(bk.to_host(_xp.linalg.norm(w)))
        Hm[:k, it] = hcol
        Hm[k, it] = hnext
        scale = max(scale, float(np.max(np.abs(hcol))), hnext)

        Hk = Hm[:k, :k]
        c = _hessenberg_exp_first_column(Hk, coeff)
        if hnext <= tol * scale or k >= n:
            return Qk, Hk, hnext, k, True, c
        if _arnoldi_estimate_ok(coeff, hnext, c, errgoal):
            return Qk, Hk, hnext, k, True, c
        if k == m:
            return Qk, Hk, hnext, k, False, c
        if rows:
            basis[k] = w / hnext
        else:
            basis.append(w / hnext)

    raise AssertionError("unreachable: the k == m verdict always returns")


def _arnoldi_estimate_ok(coeff, hnext, c, errgoal):
    """Saad's estimate |coeff| h_{k+1,k} |e_k^T exp(coeff H_k) e_1| against
    errgoal times ||exp(coeff H_k) e_1||: relative to the result, not to
    the input vector, as _krylov_verdict. For a unitary step
    the two are the same number. For a dissipative one they are not: the
    result can be many orders of magnitude smaller than the input, and an
    error small against the input is then larger than the result itself.
    On the 5-site Bose-Hubbard Lindbladian at dt=0.5 (local rates near
    100, so a TDVP half step damps by about e^-22), steps stopped after
    one iteration with a result 5e-19 of the input; TDVP's backward
    half-steps, which undo the damping, then amplified that error, and one
    step grew the norm by e^6 and left the particle-number sector entirely
    (<(N-q)^2> = 100). At the default goal the same step was already 3e-4
    out of the sector."""
    return abs(coeff) * hnext * abs(c[-1]) < errgoal * np.linalg.norm(c)


def _arnoldi_converged_substep(Hk, hnext, coeff, frac, errgoal):
    """_largest_converged_substep for the Hessenberg matrix of
    _arnoldi_run: the largest frac/2^j (j >= 1) whose error estimate
    converges on the Krylov space already built."""
    s = frac
    for _ in range(60):
        s = s / 2.0
        c = _hessenberg_exp_first_column(Hk, coeff * s)
        if _arnoldi_estimate_ok(coeff * s, hnext, c, errgoal):
            return s, c
    raise RuntimeError("Krylov exponentiator: no sub-step of the "
                       "unconverged Krylov space meets the error goal")


def _krylov_expm(hermitian):
    """The local exponentiator for a generator that is (True) or is not
    (False) Hermitian; see tdvp_step's `hermitian`."""
    return _lanczos_expm_multiply if hermitian else _arnoldi_expm_multiply


# Whether the local matvecs of a Hermitian TDVP sweep take the plan in
# which the vector is never transposed (kernels._plan_vector_in_place,
# True since 2026-12-06), as the DMRG local solves do. It covers the
# two-site, one-site and zero-site chains, and so real time, imaginary
# time (METTS) and complex time (TDZ) with a Hermitian H.
# The non-Hermitian sweeps keep the transposing plan bit for bit: the
# stiff Lindbladian of test_lindblad.py cancels to 1e-8 of its terms near
# the steady state, and a perturbation of 1e-11 of its matvec output moved
# the occupations by 7e-4 to 1e-2 against ED. With a Hermitian generator
# the move was measured to be rounding: on a Neel quench of the
# Heisenberg chain at maxm 64, 100 steps of 0.05, <Sz> moved by 8e-15 at
# 30 sites and 4.5e-15 at 60, with the quench 1.09x faster at 30 sites and 1.08x to 1.10x at 60; a
# TD spectrum at 30 sites, maxm 40, moved by 3.3e-9 of its peak, 1.05x
# faster.
IN_PLACE_HERMITIAN = True


def _in_place(hermitian):
    return IN_PLACE_HERMITIAN and bool(hermitian)


def _shifted(matvec, shift):
    """The matvec of the local operator minus shift times the identity. H
    minus a constant has this local operator at every step of the sweep,
    one-site and zero-site ones included, since the center is orthogonal
    and the identity projects onto the identity."""
    if shift == 0.0:
        return matvec
    return lambda x: matvec(x) - shift * x


def _evolve_two_site(L, Lbra, H, ket, i, R, Rbra, tau, niter, hermitian=True,
                     shift=0.0):
    matvec, order_in, shape, x0 = two_site_heff(L, Lbra, H, ket, i, R, Rbra,
                                                in_place=_in_place(hermitian))
    evolved = _krylov_expm(hermitian)(_shifted(matvec, shift), x0,
                                      -1j * tau, niter=niter)
    return ITensor(tuple(order_in), evolved.reshape(shape))


def _evolve_one_site(L, Lbra, H, ket, i, R, Rbra, tau, niter, hermitian=True,
                     shift=0.0):
    matvec, order_in, shape, x0 = one_site_heff(L, Lbra, H, ket, i, R, Rbra,
                                                in_place=_in_place(hermitian))
    evolved = _krylov_expm(hermitian)(_shifted(matvec, shift), x0,
                                      1j * tau, niter=niter)
    return ITensor(tuple(order_in), evolved.reshape(shape))


def _evolve_one_site_forward(L, Lbra, H, ket, i, R, Rbra, tau, niter,
                             hermitian=True, shift=0.0):
    """Forward (-i*tau) one-site evolution -- one-site TDVP's own local
    update, using the same one_site_heff() as _evolve_one_site() above
    (there used only for two-site TDVP's *backward* correction, +i*tau)."""
    matvec, order_in, shape, x0 = one_site_heff(L, Lbra, H, ket, i, R, Rbra,
                                                in_place=_in_place(hermitian))
    evolved = _krylov_expm(hermitian)(_shifted(matvec, shift), x0,
                                      -1j * tau, niter=niter)
    return ITensor(tuple(order_in), evolved.reshape(shape))


def _evolve_zero_site(L, Lbra, R, Rbra, C, left_link, right_link, tau, niter,
                      hermitian=True, shift=0.0):
    """Backward (+i*tau) evolution of a bond tensor -- one-site TDVP's
    counterpart to _evolve_one_site() above, one rank lower (see
    dmrg.py's zero_site_heff())."""
    matvec, order_in, shape, x0 = zero_site_heff(L, Lbra, R, Rbra, C,
                                                 left_link, right_link,
                                                 in_place=_in_place(hermitian))
    evolved = _krylov_expm(hermitian)(_shifted(matvec, shift), x0,
                                      1j * tau, niter=niter)
    return ITensor(tuple(order_in), evolved.reshape(shape))


def _shift_center_right(psi, i):
    """Move psi's orthogonality center from site i to site i+1, exactly,
    via QR (see _gauge_center for why QR and not an SVD)."""
    left_link = _link_at(psi, i, i - 1)
    s_i = next(ind for ind in psi.A(i).inds if ind.hastags("Site"))
    Q, C, _ = qr_split(psi.A(i), ([left_link] if left_link else []) + [s_i],
                        orthonormal="left")
    psi.set_A(i, Q)
    psi.set_A(i + 1, C * psi.A(i + 1))


def _shift_center_left(psi, i):
    """Mirror of _shift_center_right: center from site i to site i-1."""
    right_link = _link_at(psi, i, i + 1)
    s_i = next(ind for ind in psi.A(i).inds if ind.hastags("Site"))
    right_of_bond = [s_i] + ([right_link] if right_link else [])
    left_of_bond = [ind for ind in psi.A(i).inds if ind not in right_of_bond]
    C, V, _ = qr_split(psi.A(i), left_of_bond, orthonormal="right")
    psi.set_A(i, V)
    psi.set_A(i - 1, psi.A(i - 1) * C)


def _gauge_center(psi, target):
    """Put psi in mixed-canonical form with its orthogonality center at
    site `target`, losslessly and without changing any bond dimension.

    This is a *correctness* precondition of every half-sweep below, not a
    tidiness one. The local generators the sweep exponentiates are built
    from plain <psi|...|psi> environments, and such an environment is the
    projection of H onto the tangent space only when the tensors it was
    contracted from are orthogonal -- left-orthogonal to the left of the
    site being updated, right-orthogonal to its right. Hand
    _half_sweep_lr a state that is *left*-canonical instead (center at
    site n -- which is what mpsalgebra.applyMPO returned when this was
    found, and what any position(n) still leaves behind), and every right
    environment it uses is a non-orthogonal overlap matrix, not an isometry:
    the "effective Hamiltonian" is then not H's projection at all and the
    step evolves under the wrong generator.

    Measured before this was enforced, on a 6-site Heisenberg chain at
    full bond dimension (maxm=128, cutoff=0), evolving Sz[0]|gs> by a
    single tdvp_step: the error against the exact expm(-i*dt*H) was
    2.9e-02/1.5e-02/7.4e-03 at dt=0.2/0.1/0.05, i.e. *first order in dt*
    where two-site TDVP at full bond dimension is exact. Only the first
    step of a trajectory was affected -- _half_sweep_rl leaves psi
    genuinely right-canonical, so every later step found the gauge it
    wanted -- which is why the symptom at fixed total time looked like a
    first-order integrator rather than like one broken step. With the
    gauge fixed the same single step is exact to ~1e-12 at every dt.
    (n<=4 hid it: there every two-site block already spans the whole
    Hilbert space, so each local flow is the exact global one.)

    QR rather than MPS.position(): position()'s SVD, even at its lossless
    cutoff=0.0 default, still *drops* exactly-zero singular values, and
    the directions gse.global_subspace_expand() adds for the one-site
    sweep carry exactly zero weight by construction -- that is what makes
    the expansion state-preserving. Canonicalizing with an SVD right
    before the sweep that exists to use them would throw them all away
    again. QR is not rank-revealing, so it leaves every bond dimension
    exactly as it found it."""
    n = psi.length()
    # An unknown center means an unknown gauge: start the sweep from the
    # far end, which canonicalizes every tensor it passes regardless of
    # what gauge it was in (same argument as _shift_right's docstring in
    # mpscontainer.py).
    center = n if psi.center is None else psi.center
    while center < target:
        _shift_center_right(psi, center)
        center += 1
    while center > target:
        _shift_center_left(psi, center)
        center -= 1
    psi.center = target
    return psi


# Whether the two-site split of a Hermitian TDVP sweep tries the Gram route
# of svd._svd_truncated first (True) or takes the thin SVD at once (False,
# since 2026-12-06), as the DMRG split does. The split of a two-site TDVP
# step is a square (chi d, d chi) matrix, where the Gram route costs an
# eigh of the same size plus a thin SVD of the kept block, more than the
# one thin SVD: on a TD correlator at 30 sites, maxm 40, cutoff 1e-12, it
# was tried on 4600 of 6090 splits and fell back on 1709 of those. One
# split is 1.2x to 1.8x faster by the thin SVD at chi 40 to 64, and a Neel
# quench at 30 sites, maxm 64, 70 steps, 1.08x faster (median of 3, one
# P-core thread), with <Sz> moved by 1e-13. The non-Hermitian sweeps keep
# the Gram route: its threshold _GRAM_MIN_RELATIVE_SV was set on the stiff
# Lindbladian of test_lindblad.py, which this leaves bit for bit where it
# was.
SPLIT_GRAM_HERMITIAN = False


def _split_gram(hermitian):
    return SPLIT_GRAM_HERMITIAN or not hermitian


# Whether a Hermitian half-sweep moves over the ends of the chain by a QR
# alone where the two exponentials of a site cancel. Take the left-to-right
# sweep at a site i whose block, the bond left of it times the physical leg,
# is as large as the bond right of it. Its split gives a square, so
# unitary, U, and nothing is truncated. The one-site operator of the
# backward step is then U^dagger H2 U with H2 the operator of the forward
# step, and
#     U exp(+i tau U^dagger H2 U) U^dagger exp(-i tau H2) theta = theta
# for any H2 and any real or complex tau. The one-site sweep has the same
# identity with the bond in place of the site. It holds on the bonds that
# are at the full dimension of the shorter side, about half of a half-sweep
# at 10 or 12 sites and only the ends on a long chain.
# The non-Hermitian sweeps have the same identity and keep the two
# exponentials, bit for bit, for the reason given at IN_PLACE_HERMITIAN.
# False is the reference of tests/test_audit_2026_12_23_pytdvp.py.
SKIP_FULL_ENDS = True


def _site_dim(psi, i):
    return next(ind for ind in psi.A(i).inds if ind.hastags("Site")).dim


def _full_block(psi, i, step, maxdim=None):
    """Whether the block of site i on the side the sweep comes from (left
    for step=1, right for step=-1) is square with the bond ahead, no wider
    than maxdim, so that its exponentials cancel (SKIP_FULL_ENDS). The
    split of the forward step must also be able to keep that bond whole,
    which needs at least as many states on the two legs ahead of it."""
    if not SKIP_FULL_ENDS or bk.pad_bonds() is not None:
        return False
    def dim(link):
        return 1 if link is None else link.dim
    chi = dim(_link_at(psi, i, i + step))
    behind = dim(_link_at(psi, i, i - step))
    ahead = dim(_link_at(psi, i + step, i + 2 * step))
    return (chi == behind * _site_dim(psi, i)
            and chi <= ahead * _site_dim(psi, i + step)
            and (maxdim is None or chi <= maxdim))


def _half_sweep_lr(psi, H, tau, cutoff, maxdim, niter, hermitian=True,
                   right_env=None, shift=0.0):
    """Returns the left environments it built, those of the final tensors
    of sites 1..n-1, which _half_sweep_rl takes as its own (see
    tdvp_step). `right_env` is the environments of psi as it enters, when
    the caller has them."""
    n = psi.length()
    if right_env is None:
        right_env = _all_right_environments(H, psi)  # sites i+1..N, ket = psi BEFORE this half-sweep
    left_env = {0: (None, None)}
    for i in range(1, n):
        L, Lbra = left_env[i - 1]
        if hermitian and i < n - 1 and _full_block(psi, i, 1, maxdim):
            _shift_center_right(psi, i)
            left_env[i] = _extend_left(L, Lbra, H, psi, i)
            continue
        R2, R2bra = right_env[i + 2]
        theta = _evolve_two_site(L, Lbra, H, psi, i, R2, R2bra, tau, niter, hermitian, shift)

        left_link = _link_at(psi, i, i - 1)
        s_i = next(ind for ind in psi.A(i).inds if ind.hastags("Site"))
        U, S, V, spec = svd(theta, ([left_link] if left_link else []) + [s_i],
                             cutoff=cutoff, maxdim=maxdim,
                             gram=_split_gram(hermitian))
        psi.set_A(i, U)
        C = S * V
        # Write the (not yet backward-evolved) placeholder so site i+1
        # shares site i's freshly minted link before any neighbor-lookup
        # (_extend_left/one_site_heff's own _link_at calls) happens.
        psi.set_A(i + 1, C)
        left_env[i] = _extend_left(L, Lbra, H, psi, i)

        if i < n - 1:
            Lnew, Lnewbra = left_env[i]
            R2next, R2nextbra = right_env[i + 2]  # sites i+2..N, ORIGINAL/untouched
            C_evolved = _evolve_one_site(Lnew, Lnewbra, H, psi, i + 1, R2next, R2nextbra, tau, niter, hermitian, shift)
            psi.set_A(i + 1, C_evolved)
    psi.center = n
    return left_env


def _half_sweep_rl(psi, H, tau, cutoff, maxdim, niter, hermitian=True,
                   left_env=None, shift=0.0):
    """Mirror of _half_sweep_lr: returns the right environments of the
    final tensors of sites 2..n, and takes `left_env` when given."""
    n = psi.length()
    if left_env is None:
        left_env = _all_left_environments(H, psi)  # sites 1..i-1, ket = psi BEFORE this half-sweep
    right_env = {n + 1: (None, None)}
    for i in range(n - 1, 0, -1):
        L2, L2bra = left_env[i - 1]
        R, Rbra = right_env[i + 2]
        if hermitian and i > 1 and _full_block(psi, i + 1, -1, maxdim):
            _shift_center_left(psi, i + 1)
            right_env[i + 1] = _extend_right(R, Rbra, H, psi, i + 1)
            continue
        theta = _evolve_two_site(L2, L2bra, H, psi, i, R, Rbra, tau, niter, hermitian, shift)

        right_link = _link_at(psi, i + 1, i + 2)
        s_j = next(ind for ind in psi.A(i + 1).inds if ind.hastags("Site"))
        right_of_bond = [s_j] + ([right_link] if right_link else [])
        left_of_bond = [ind for ind in theta.inds if ind not in right_of_bond]
        U, S, V, spec = svd(theta, left_of_bond, cutoff=cutoff, maxdim=maxdim,
                             gram=_split_gram(hermitian))
        psi.set_A(i + 1, V)
        C = U * S
        psi.set_A(i, C)
        right_env[i + 1] = _extend_right(R, Rbra, H, psi, i + 1)

        if i > 1:
            L2prev, L2prevbra = left_env[i - 1]  # sites 1..i-1, ORIGINAL/untouched
            Rnew, Rnewbra = right_env[i + 1]
            C_evolved = _evolve_one_site(L2prev, L2prevbra, H, psi, i, Rnew, Rnewbra, tau, niter, hermitian, shift)
            psi.set_A(i, C_evolved)
    psi.center = 1
    return right_env


def _half_sweep_lr_onesite(psi, H, tau, niter, hermitian=True, right_env=None,
                           shift=0.0):
    """One-site analogue of _half_sweep_lr() above: at each site i,
    forward-evolve psi.A(i) alone (one_site_heff, not two_site_heff -- no
    truncation, since one-site TDVP must conserve bond dimension exactly),
    split it *losslessly* via QR (svd.py's qr_split -- cheaper than a full
    SVD since no truncation/singular values are needed here) into a
    left-orthogonal Q kept at site i and a bond tensor C, then
    backward-evolve C (zero_site_heff, dmrg.py) and absorb
    it into site i+1 before that site's own forward step. Mirrors
    TDVP/tdvp.h's NumCenter=1 sweep. Pair with global_subspace_expand()
    (gse.py) beforehand -- this alone never grows bond dimension."""
    n = psi.length()
    if right_env is None:
        right_env = _all_right_environments(H, psi)  # sites i+1..N, BEFORE this half-sweep
    left_env = {0: (None, None)}
    for i in range(1, n + 1):
        L, Lbra = left_env[i - 1]
        if hermitian and i < n and _full_block(psi, i, 1):
            _shift_center_right(psi, i)
            left_env[i] = _extend_left(L, Lbra, H, psi, i)
            continue
        Rn, Rnbra = right_env[i + 1]
        left_link = _link_at(psi, i, i - 1)
        right_link = _link_at(psi, i, i + 1)
        A_new = _evolve_one_site_forward(L, Lbra, H, psi, i, Rn, Rnbra, tau, niter, hermitian, shift)
        if i == n:
            psi.set_A(i, A_new)
            continue
        s_i = next(ind for ind in A_new.inds if ind.hastags("Site"))
        Q, C, new_link = qr_split(A_new, ([left_link] if left_link else []) + [s_i],
                                   orthonormal="left")
        psi.set_A(i, Q)
        orig_next = psi.A(i + 1)
        # Write a consistent (if not yet backward-evolved) placeholder to
        # site i+1 *before* extending the environment past site i: Q's own
        # new link isn't shared with orig_next yet, and _extend_left looks
        # up a site's link by its neighbor (mirrors _half_sweep_lr's own
        # same wrinkle, see this module's docstring -- except there C is
        # already a full site-shaped tensor from splitting a 2-site blob,
        # so it doubles directly as the placeholder; here C is bond-only,
        # so C*orig_next is used instead).
        psi.set_A(i + 1, C * orig_next)
        left_env[i] = _extend_left(L, Lbra, H, psi, i)
        Lnew, Lnewbra = left_env[i]
        C_evolved = _evolve_zero_site(Lnew, Lnewbra, Rn, Rnbra, C, new_link, right_link, tau, niter, hermitian, shift)
        psi.set_A(i + 1, C_evolved * orig_next)
    psi.center = n
    return left_env


def _half_sweep_rl_onesite(psi, H, tau, niter, hermitian=True, left_env=None,
                           shift=0.0):
    """Mirror of _half_sweep_lr_onesite() above, sweeping right to left;
    the environments go in and out as in _half_sweep_rl."""
    n = psi.length()
    if left_env is None:
        left_env = _all_left_environments(H, psi)  # sites 1..i-1, BEFORE this half-sweep
    right_env = {n + 1: (None, None)}
    for i in range(n, 0, -1):
        L2, L2bra = left_env[i - 1]
        R, Rbra = right_env[i + 1]
        if hermitian and i > 1 and _full_block(psi, i, -1):
            _shift_center_left(psi, i)
            right_env[i] = _extend_right(R, Rbra, H, psi, i)
            continue
        left_link = _link_at(psi, i, i - 1)
        right_link = _link_at(psi, i, i + 1)
        A_new = _evolve_one_site_forward(L2, L2bra, H, psi, i, R, Rbra, tau, niter, hermitian, shift)
        if i == 1:
            psi.set_A(i, A_new)
            continue
        s_i = next(ind for ind in A_new.inds if ind.hastags("Site"))
        right_of_bond = [s_i] + ([right_link] if right_link else [])
        left_of_bond = [ind for ind in A_new.inds if ind not in right_of_bond]
        C, V, new_link = qr_split(A_new, left_of_bond, orthonormal="right")
        psi.set_A(i, V)
        orig_prev = psi.A(i - 1)
        # Placeholder write before extending past site i -- see
        # _half_sweep_lr_onesite's matching comment.
        psi.set_A(i - 1, orig_prev * C)
        right_env[i] = _extend_right(R, Rbra, H, psi, i)
        Rnew, Rnewbra = right_env[i]
        C_evolved = _evolve_zero_site(L2, L2bra, Rnew, Rnewbra, C, left_link, new_link, tau, niter, hermitian, shift)
        psi.set_A(i - 1, orig_prev * C_evolved)
    psi.center = 1
    return right_env


# Whether a TDVP step reuses environments it already has: the left ones
# of its left-to-right half-sweep in the right-to-left one, and, with an
# `env_cache` from the caller, the right ones of the previous step in the
# next. The same contractions of the same tensors either way, so the
# numbers are the same bit for bit; False is the reference the regression
# test compares against (tests/test_tdvp_reuse.py).
REUSE_ENVIRONMENTS = True


def _stored_right_environments(env_cache, psi, H):
    """The right environments the previous step left in `env_cache`, when
    they are still those of psi and H, else None.

    They are the environments of the tensors of sites 2..n as the last
    right-to-left half-sweep left them, so they hold exactly when every
    one of those tensors, and every tensor of H, is the same object it
    was. The cache keeps the objects themselves, so an identity test
    cannot be fooled by a reused id. The loops of chain.py only rescale
    site 1 between steps (normalize, _renormalized), which keeps them."""
    if env_cache is None or not REUSE_ENVIRONMENTS:
        return None
    entry = env_cache.get("right")
    if entry is None:
        return None
    H_tensors, psi_tensors, env = entry
    n = psi.length()
    if len(psi_tensors) != n or len(H_tensors) != H.length():
        return None
    if any(H.A(k) is not H_tensors[k - 1] for k in range(1, H.length() + 1)):
        return None
    if any(psi.A(k) is not psi_tensors[k - 1] for k in range(2, n + 1)):
        return None
    return env


def tdvp_step(psi, H, dt, cutoff, maxdim, niter=50, num_center=2,
              hermitian=None, env_cache=None, shift=0.0, charges=None):
    """One real-time step exp(-i*dt*H) via TDVP: a left-to-right half-sweep
    evolving by dt/2, then a right-to-left half-sweep evolving by another
    dt/2 -- mirrors mpscpp3/chain_session.h's tdvp_step(). num_center=2
    (default, matches every pre-existing caller) runs two-site TDVP,
    which grows bond dimension via each bond's SVD truncation (cutoff,
    maxdim used); num_center=1 runs one-site TDVP, which conserves bond
    dimension exactly (cutoff/maxdim unused -- pair with
    gse.global_subspace_expand() to grow it beforehand, the Yang-White
    scheme this module's own one-site path is meant to be paired with).
    Mutates psi in place.

    `hermitian` picks the local exponentiator: True is the Lanczos one,
    False the Arnoldi one (_arnoldi_expm_multiply's docstring says why a
    non-Hermitian H needs it), and None, the default, decides from H
    itself through mpsalgebra.mpo_is_hermitian, once per call. It is a
    property of the operator and never of dt: an imaginary or complex dt
    with a Hermitian H (METTS, TDZ) stays on Lanczos. A caller looping
    over many steps with one H can decide once and pass the answer.

    `env_cache` is a dict the caller owns for one trajectory under one H:
    the step leaves the right environments of its last half-sweep in it,
    and the next step starts from them when psi's tensors of sites 2..n
    and H's tensors are still the ones they were built from
    (_stored_right_environments). Never share one dict between two states
    evolved in turn; it is only slower then, not wrong.

    `shift`, a real number, makes the step exp(-i*dt*(H-shift)), which is
    the step under H times exp(i*dt*shift): a caller that reads the norm
    or the phase puts that factor back. In imaginary time the energy of
    psi is the right shift, since exp(-tau H) alone leaves the range of a
    double once tau times the energy reaches 700.

    `charges`, the blocks.candidate_charges of the chain, lets a two-site
    step run on charge blocks where H conserves one of
    them and psi has one value of it (qntdvp.py). The state is the same up
    to the truncation."""
    if hermitian is None:
        hermitian = mpo_is_hermitian(H)
    tau = dt / 2.0
    # The left-to-right half-sweep below needs psi right-canonical; see
    # _gauge_center(). A no-op (both while loops skip) on a state that
    # already is one, which every step after the first one is, so this
    # costs a single QR sweep per trajectory, not per step. Mirrors
    # TDVP/tdvp.h's own `if(!isOrtho(psi) || psi.leftLim()!=0)
    # psi.position(1)` guard.
    _gauge_center(psi, 1)
    # the block form cuts by weight, and so drops the directions of zero
    # weight that an expansion adds for this very step
    expanded, psi.expanded = psi.expanded, False
    if (charges and num_center == 2 and not expanded
            and not bk.is_device() and bk.pad_bonds() is None):
        from . import qntdvp
        if qntdvp.try_step(psi, H, dt, cutoff, maxdim, niter, shift, charges,
                           {} if env_cache is None else env_cache,
                           hermitian):
            return psi
    right_env = _stored_right_environments(env_cache, psi, H)
    if num_center == 1:
        left_env = _half_sweep_lr_onesite(psi, H, tau, niter, hermitian,
                                          right_env=right_env, shift=shift)
        right_env = _half_sweep_rl_onesite(
                psi, H, tau, niter, hermitian,
                left_env=left_env if REUSE_ENVIRONMENTS else None,
                shift=shift)
    else:
        left_env = _half_sweep_lr(psi, H, tau, cutoff, maxdim, niter,
                                  hermitian, right_env=right_env,
                                  shift=shift)
        right_env = _half_sweep_rl(
                psi, H, tau, cutoff, maxdim, niter, hermitian,
                left_env=left_env if REUSE_ENVIRONMENTS else None,
                shift=shift)
    if env_cache is not None:
        env_cache["right"] = (
                tuple(H.A(k) for k in range(1, H.length() + 1)),
                tuple(psi.A(k) for k in range(1, psi.length() + 1)),
                right_env)
    return psi
