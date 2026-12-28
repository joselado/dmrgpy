"""Two-site DMRG ground-state solver.

Standard two-site sweep: build left/right environments of <psi|H|psi>,
diagonalize the local two-site effective Hamiltonian at each bond with a
few steps of a diagonally preconditioned Davidson solver
(_davidson_ground_state below, as ITensor's dmrg() does; the spectral-bound
solve keeps the Lanczos solver _lanczos_ground_state -- the 2-site block is
never densified beyond what its own matvec needs),
SVD-split the result back into two site tensors with truncation, move the
orthogonality center, and repeat sweeps per the given Sweeps schedule.

_lanczos_ground_state() replaces an earlier scipy.sparse.linalg.eigsh
(ARPACK) call. Measured directly via cProfile on a representative sweep,
ARPACK's own per-call iteration/dispatch bookkeeping
(scipy/sparse/linalg/eigen/arpack/arpack.py's iterate loop) accounted for
1.45s of tottime by itself, separate from and on top of the matvec calls
it drives -- overhead intrinsic to going through ARPACK's reverse-
communication Fortran interface for a problem this small (k=1, small
Krylov dimension), not to the eigenproblem itself. The replacement
mirrors tdvp.py's _lanczos_expm_multiply's Krylov construction (Lanczos
recursion with full reorthogonalization -- the subspace is small enough,
niter ~ tens, for this to cost nothing and buy real numerical stability),
except it tracks the lowest Ritz value's own convergence (stopping once
it stabilizes) rather than running a fixed number of steps, since unlike
expm_multiply's smooth exponential map, a ground-state eigenvalue can
stabilize well before niter steps -- exiting early both matches ARPACK's
own tol-based early exit and skips wasted matvecs.

The one subtlety worth a comment (see _relabel_bra_local): every
environment here is a <psi|...|psi>-style self-overlap, so it hits the
exact same bra/ket link-identity collision mpsalgebra.py's inner() had to
work around (_fresh_link_copy) -- except here the environment is built
*incrementally*, one site at a time, interleaved with a sweep that
actively rewrites psi's own tensors as it goes, so the fix has to be
applied per-site-as-we-go rather than once upfront.

ITensor's density-matrix noise term is not implemented. Its job, getting
DMRG out of a symmetric local minimum, is done instead by _noisy_start:
on the first sweep from a fresh start, when the schedule gives that sweep
noise, dmrg() mixes a random vector of relative weight `noise` into each
Lanczos start, drawn from its own generator. A random
MPS start is not enough on its own: the first local solve can land exactly
in one sector of a symmetry H conserves (two equivalent sites inside one
two-site block), and a Krylov space grown from there never leaves it
(2026-10-23 hole hunt, leads, finding 11). The excited-state and
generalized searches below still take no noise.

dmrg_generalized() below solves the *generalized* eigenproblem
H|psi>=lambda*A|psi> (A Hermitian positive definite) by reusing the same
per-sweep machinery (_dmrg_one_sweep, factored out of dmrg()'s own loop
body) against a shifted operator H-lambda*A, self-consistently updating
lambda between sweeps -- see its own docstring for the derivation.
"""

from contextlib import contextmanager

import numpy as np

from . import backend as bk

from . import kernels
from .mpsalgebra import _link_at, inner
from .mpsalgebra import sum as mps_sum
from .svd import svd
from .tensor import ITensor, commonIndex, contract_many, dag
from .tensor import prime as _t_prime


def _tridiag_matrix(alphas, betas):
    """The dense symmetric tridiagonal Lanczos matrix, built with np.diag
    rather than an element-by-element Python loop."""
    a = np.asarray(alphas, dtype=float)
    if len(a) == 1:
        return a.reshape(1, 1)
    b = np.asarray(betas, dtype=float)
    return np.diag(a) + np.diag(b, 1) + np.diag(b, -1)


def _tridiag_ground_value(alphas, betas):
    """Lowest eigenVALUE only of the Lanczos tridiagonal matrix -- all the
    per-iteration convergence test needs. The eigenvector is built once, on
    the iteration that actually returns.

    `eigvalsh` rather than `eigh` because the eigenvectors were being
    computed and discarded on every iteration (5799 of them in a 30-site
    maxm=30 solve). Benchmarked at the k that actually occur here (k=3..20,
    the Lanczos subspace rarely grows past ~10): this form costs 17-39us
    against 19-90us for the original loop-built `eigh`. scipy's dedicated
    `eigvalsh_tridiagonal` was tried and is *worse* at these sizes (39-76us)
    -- its Python-level argument-validation wrapper costs more than the O(k^3)
    it saves, which only pays off for k well beyond anything Lanczos reaches
    here."""
    return float(np.linalg.eigvalsh(_tridiag_matrix(alphas, betas))[0])


def _tridiag_ground_ritz(alphas, betas):
    """Lowest eigenpair of the real symmetric tridiagonal Lanczos matrix
    built from `alphas` (diagonal) and `betas` (off-diagonal) so far."""
    w, v = np.linalg.eigh(_tridiag_matrix(alphas, betas))
    return w[0], v[:, 0]


def _lanczos_residual_impl(w, alpha, q, beta, q_prev):
    """The Lanczos three-term recurrence, w <- w - alpha q_k - beta q_{k-1},
    as one function so it fuses into a single kernel under `backend.jit`
    (three eager dispatches otherwise). alpha/beta stay traced values, not
    static ones -- specializing on their *values* would retrace every
    iteration."""
    return w - alpha * q - beta * q_prev


_lanczos_residual = bk.jit(_lanczos_residual_impl)


def _block_reorthogonalize_impl(Q, w):
    """w minus its projection onto the span of Q's columns, as two matmuls
    (one kernel under jit) instead of one dispatch per basis vector."""
    return w - Q @ (Q.conj().T @ w)


_block_reorthogonalize = bk.jit(_block_reorthogonalize_impl)


def _lanczos_ground_state(matvec, v0, niter=30, tol=1e-12, residual_tol=None,
                          scale=None):
    """Lowest eigenpair of a Hermitian linear operator (given as a matvec
    function) via Lanczos with full reorthogonalization, stopping early
    once the lowest Ritz value stabilizes to `tol` (relative). See this
    module's docstring for why this replaces scipy.sparse.linalg.eigsh
    here. Returns (eigenvalue, eigenvector) with eigenvector normalized
    (v0 need not be).

    `residual_tol`, when given, replaces that eigenVALUE test with the
    Ritz RESIDUAL test ||(H-lambda)v|| < residual_tol*max(1,|lambda|),
    computed for free from the tridiagonal problem as beta_{k+1}*|s_k|
    (the last component of the tridiagonal eigenvector). The two are not
    interchangeable, and which one a caller wants depends on whether it
    consumes the eigenvalue or the eigenvector:

    For a Hermitian operator the Ritz value error is QUADRATIC in the
    eigenvector error, so stopping when the value stops moving at 1e-12
    leaves the vector accurate only to ~sqrt(1e-12) = 1e-6. That is
    exactly right for finite DMRG, which reports energies; it is exactly
    wrong for VUMPS, whose convergence criterion is a norm difference
    between two independently-solved EIGENVECTORS (AC and C). Measured
    directly on a D=8 TFIM chain: with the eigenvalue test the VUMPS gauge
    mismatch floors at ~1e-6 and `tol=1e-10` is unreachable no matter how
    many outer iterations are spent, while the same solve with the
    eigenvalue test disabled reaches 2.8e-15 at the SAME `niter=30` --
    i.e. the Krylov space was always big enough, the stopping rule was
    just measuring the wrong thing. This is also the criterion
    ITensorInfiniteMPS.jl's own `solver_tol` is defined on (KrylovKit's
    `eigsolve` tolerance is a residual norm, not a value difference).

    The eigenvalue test is skipped entirely when `residual_tol` is set --
    it is the looser of the two here and would otherwise always fire
    first. `tol` keeps its second job either way (the `beta < tol`
    breakdown test, which declares the Krylov space invariant).

    Callers that pass nothing are byte-identical to before this parameter
    existed.

    `scale`, when given together with `residual_tol`, is the operator's
    own unit (the VUMPS drivers pass `vumps._hamiltonian_unit`): the
    residual test becomes ||(H-lambda)v|| <= residual_tol*min(scale,
    max(1,|lambda|)) and the breakdown beta <= tol*min(1,scale).
    max(1,|lambda|) alone is neither free of the units nor of an energy
    offset, and VUMPS's gauge mismatch floors at about
    2.7*residual_tol*max(1,|lambda_AC|)/gap: above the requested tol on a
    D=8 transverse-field Ising cell at s*H from s=1e-2 down (7.2e-10 at
    1e-2, 1.1e-7 at 1e-4) and at s=1 with an onsite constant of 100
    (3.0e-9), all converged=False (2026-09-25b audit, finding 24). Capping
    it by the unit cures both (an offset can only push |lambda| up, and the
    cap is offset-free) while leaving the old test exactly as it was
    whenever max(1,|lambda|) <= unit, i.e. for every ordinary Hamiltonian
    at unit scale or above; the unit alone is too loose above 1 (on the v3
    twin it made the critical -4 SxSx - 2 Sz chain at D=8 miss tol). The
    breakdown moves with it, since an absolute 1e-12 would otherwise be
    the test that binds at small scale. `scale=None` is byte-identical to
    before, which is what every non-VUMPS caller passes."""
    # The Krylov vectors stay wherever v0 lives (on the device, for a
    # device backend). Only the tridiagonal coefficients alpha/beta come
    # back to the host -- two numbers per iteration, against O(chi^2 d^2)
    # of vector that never moves. The tridiagonal eigenproblem itself is
    # at most 30x30 and runs on the host by design.
    _xp = bk.xp()
    on_device = bk.is_device()
    beta0 = float(bk.to_host(_xp.linalg.norm(v0)))
    if beta0 == 0:
        v0 = bk.asarray(np.random.default_rng(0).standard_normal(v0.shape) + 0j)
        beta0 = float(bk.to_host(_xp.linalg.norm(v0)))
    q = v0 / beta0
    qs = [q]
    alphas = []
    betas = []
    w = matvec(q)
    alpha = float(bk.to_host(_xp.vdot(q, w).real))
    alphas.append(alpha)
    w = w - alpha * q

    prev_eval = _tridiag_ground_value(alphas, betas)
    m = min(niter, v0.size)
    for _ in range(1, m):
        beta = float(bk.to_host(_xp.linalg.norm(w)))
        if residual_tol is not None:
            # The k=1 Ritz vector is q itself and its residual is exactly
            # ||w|| = beta, so an already-converged warm start returns
            # after a SINGLE matvec -- which is where a late VUMPS
            # iteration lives, and why this check sits before the loop
            # body rather than at the end of it.
            val, svec = _tridiag_ground_ritz(alphas, betas)
            resid = beta * abs(float(svec[-1]))
            if scale is not None:
                done = not (resid > residual_tol * min(scale, max(1.0, abs(val))))
            else:
                done = resid < residual_tol * max(1.0, abs(val))
            if done:
                Q = _xp.column_stack(qs)
                return val, Q @ bk.asarray(svec)
        if residual_tol is not None and scale is not None:
            if not beta > tol * min(1.0, scale):
                break
        elif beta < tol:
            break
        betas.append(beta)
        q_new = w / beta
        qs.append(q_new)
        w = matvec(q_new)
        alpha = float(bk.to_host(_xp.vdot(q_new, w).real))
        alphas.append(alpha)
        w = _lanczos_residual(w, alpha, q_new, beta, qs[-2])
        if on_device:
            # One block projection instead of one dispatch per basis
            # vector: at the subspace sizes Lanczos reaches here (k up to
            # 30) the loop below issues 2k tiny kernels, each paying the
            # ~0.35 ms device dispatch floor -- more, at small chi, than
            # the matvec they orthogonalize against. The host keeps the
            # loop: it is modified Gram-Schmidt, marginally more stable
            # than this classical/block form, it costs nothing there, and
            # the NumPy path of this port is meant to stay bit-identical
            # to what it was before the port existed.
            w = _block_reorthogonalize(_xp.column_stack(qs[:-1]), w)
        else:
            for qk in qs[:-1]:
                # the overlap stays on the device: it is immediately
                # multiplied back into a device vector, so pulling it home
                # would be a round trip for nothing
                w = w - _xp.vdot(qk, w) * qk

        # eigenvalue only for the convergence test; the eigenvector is
        # built once, on the iteration that actually returns
        if residual_tol is not None:
            continue                 # the residual test above owns stopping
        cur_eval = _tridiag_ground_value(alphas, betas)
        if abs(cur_eval - prev_eval) < tol * max(1.0, abs(cur_eval)):
            cur_eval, cur_vec = _tridiag_ground_ritz(alphas, betas)
            Q = _xp.column_stack(qs)
            return cur_eval, Q @ bk.asarray(cur_vec)
        prev_eval = cur_eval

    cur_eval, cur_vec = _tridiag_ground_ritz(alphas, betas)
    Q = _xp.column_stack(qs)
    return cur_eval, Q @ bk.asarray(cur_vec)


def _relabel_bra_local(T, chain, i, left_bra, right_bra):
    """chain.A(i), turned into one more bra-local piece of a left/right
    environment: its own Link legs are relabeled (left -> left_bra if
    given, else a fresh Index; same for right), then its physical leg is
    primed (to match H's output leg) and the tensor conjugated. Mirrors
    mpsalgebra.py's _fresh_link_copy, done one site at a time so it can be
    interleaved with a sweep that rewrites chain's own tensors as it goes."""
    old_left = _link_at(chain, i, i - 1)
    old_right = _link_at(chain, i, i + 1)
    if old_left is not None and left_bra is None:
        left_bra = old_left.sim()
    if old_right is not None and right_bra is None:
        right_bra = old_right.sim()
    new_inds = []
    for ind in T.inds:
        if old_left is not None and ind == old_left:
            new_inds.append(left_bra)
        elif old_right is not None and ind == old_right:
            new_inds.append(right_bra)
        else:
            new_inds.append(ind)
    bra_piece = dag(_t_prime(ITensor(tuple(new_inds), T.array), "Site"))
    return bra_piece, left_bra, right_bra


def _extend_left(L, left_bra, H, ket, i, bra=None):
    """One more site of the left environment <bra|H|ket>. `bra` defaults
    to `ket` (the ordinary self-overlap environments of ground-state
    DMRG); nhdmrg.py passes a *different* MPS as bra (its two-sided
    environments), which works unchanged because the fidelity-truncated
    left/right MPS share link Index objects, hitting the exact same
    bra/ket link-identity collision _relabel_bra_local exists to solve."""
    if bra is None:
        bra = ket
    T = ket.A(i)
    bra_piece, _, right_bra = _relabel_bra_local(bra.A(i), bra, i, left_bra, None)
    # contract_many(), not a left-to-right `piece = bra_piece*H.A(i)*T;
    # new_L = piece if L is None else L*piece` chain: that ordering builds
    # bra_piece*H.A(i)*T *before* L ever gets a chance to cancel away one
    # side of bra_piece's/T's own link legs, so the intermediate carries
    # both of them simultaneously -- measured directly at maxdim=60 on a
    # 14-site chain, a 92-million-element intermediate (1.5s) instead of
    # a few thousand elements (0.0006s) for the mathematically identical
    # contract_many() result. See tensor.py's contract_many() docstring.
    pieces = [p for p in (L, bra_piece, H.A(i), T) if p is not None]
    new_L = contract_many(pieces)
    return new_L, right_bra


def _extend_right(R, right_bra, H, ket, i, bra=None):
    if bra is None:
        bra = ket
    T = ket.A(i)
    bra_piece, left_bra, _ = _relabel_bra_local(bra.A(i), bra, i, None, right_bra)
    pieces = [p for p in (R, bra_piece, H.A(i), T) if p is not None]
    new_R = contract_many(pieces)
    return new_R, left_bra


def _all_right_environments(H, ket, bra=None):
    """{i: (R_tensor_or_None, dangling_bra_link_or_None)} for i = N+1..2."""
    n = ket.length()
    env = {n + 1: (None, None)}
    for i in range(n, 1, -1):
        R_next, bra_next = env[i + 1]
        env[i] = _extend_right(R_next, bra_next, H, ket, i, bra=bra)
    return env


def _all_left_environments(H, ket):
    """{i: (L_tensor_or_None, dangling_bra_link_or_None)} for i = 0..N-1."""
    n = ket.length()
    env = {0: (None, None)}
    for i in range(1, n):
        L_prev, bra_prev = env[i - 1]
        env[i] = _extend_left(L_prev, bra_prev, H, ket, i)
    return env


def two_site_heff(L, Lbra, H, ket, i, R, Rbra, in_place=False):
    """The 2-site effective Hamiltonian at bond (i,i+1), as a matvec over
    flat arrays shaped like ket.A(i)*ket.A(i+1) -- shared by dmrg.py's own
    Lanczos ground-state search and tdvp.py's Krylov real-time propagation,
    so both build the identical operator. Returns (matvec, order_in,
    shape, x0) where x0 is ket's own current 2-site tensor, flattened in
    `order_in`'s axis order (which the caller reshapes results back into
    to build an ITensor). in_place=True, which the DMRG local solves and
    the Hermitian TDVP steps pass, takes the matvec plan in which the
    vector is never transposed (kernels._plan_vector_in_place); the same
    operator, its sums in another order."""
    Ti, Tj = ket.A(i), ket.A(i + 1)
    left_link = _link_at(ket, i, i - 1)
    right_link = _link_at(ket, i + 1, i + 2)
    s_i = next(ind for ind in Ti.inds if ind.hastags("Site"))
    s_j = next(ind for ind in Tj.inds if ind.hastags("Site"))

    order_in = ([left_link] if left_link else []) + [s_i, s_j] + ([right_link] if right_link else [])
    shape = tuple(ind.dim for ind in order_in)
    x0 = (Ti * Tj).transpose_to(order_in).reshape(-1)

    s_i_out, s_j_out = s_i.prime(1), s_j.prime(1)
    order_out = ([Lbra] if Lbra else []) + [s_i_out, s_j_out] + ([Rbra] if Rbra else [])
    H_i, H_j = H.A(i), H.A(i + 1)
    pieces = [p for p in (L, H_i, H_j, R) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out,
                                 in_place=in_place)

    return matvec, order_in, shape, x0


def one_site_heff(L, Lbra, H, ket, i, R, Rbra, in_place=False):
    """The 1-site effective Hamiltonian at site i alone -- the "backward
    evolution" piece that is specifically what makes two-site TDVP
    different from two independent single-bond time-evolution steps (see
    tdvp.py's module docstring). Acts on ket.A(i) itself (bond * physical
    leg together, e.g. S*V from a neighboring bond's SVD split, temporarily
    written into ket.A(i) by the caller so link identities resolve
    consistently -- see tdvp.py's half-sweep functions). Same shape of
    return value as two_site_heff(), and the same in_place."""
    T = ket.A(i)
    left_link = _link_at(ket, i, i - 1)
    right_link = _link_at(ket, i, i + 1)
    s_i = next(ind for ind in T.inds if ind.hastags("Site"))

    order_in = ([left_link] if left_link else []) + [s_i] + ([right_link] if right_link else [])
    shape = tuple(ind.dim for ind in order_in)
    x0 = T.transpose_to(order_in).reshape(-1)

    s_i_out = s_i.prime(1)
    order_out = ([Lbra] if Lbra else []) + [s_i_out] + ([Rbra] if Rbra else [])
    H_i = H.A(i)
    pieces = [p for p in (L, H_i, R) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out,
                                 in_place=in_place)

    return matvec, order_in, shape, x0


def zero_site_heff(L, Lbra, R, Rbra, C, left_link, right_link,
                   in_place=False):
    """The 0-site ("bond") effective Hamiltonian sitting between two
    already-extended environments L (through some site i) and R (through
    site i+1 onward), with no local MPO tensor of its own in between since
    a bond carries no physical index -- the backward-evolution piece that
    makes one-site TDVP's forward site-update sweep equivalent to
    evolving the whole state by tau under all of H at once (Haegeman et
    al., "Unifying time evolution and optimization with matrix product
    states"), exactly one_site_heff's role in two-site TDVP but one rank
    lower. C is the current bond tensor (indices left_link, right_link
    only); left_link must be the index shared with L's own dangling ket
    leg, right_link the one shared with R's. Same shape of return value
    as one_site_heff/two_site_heff, and the same in_place."""
    order_in = ([left_link] if left_link else []) + ([right_link] if right_link else [])
    shape = tuple(ind.dim for ind in order_in)
    x0 = C.transpose_to(order_in).reshape(-1)

    order_out = ([Lbra] if Lbra else []) + ([Rbra] if Rbra else [])
    pieces = [p for p in (L, R) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out,
                                 in_place=in_place)

    return matvec, order_in, shape, x0


# its own stream, so that noise leaves numpy's global one, which seeds the
# random start states, exactly where it was
_NOISE_RNG = np.random.default_rng(0)


# Davidson steps per two-site ground-state solve, at least: the counterpart
# of chain_session.h's dmrg_niter_ (see the comment there for why ITensor's
# own default of 2 is too few). The sweep schedule's niter can raise it.
DAVIDSON_NITER = 4
# The local solves of the first sweep of a fresh plain solve (dmrg() with
# noisy_start, no charge penalty, no Lanczos floor of its own) are Lanczos
# with this many steps, not the Davidson solve. The first sweep starts from
# a random state whose energy is far above the ground state, and the Jacobi
# correction (D - theta)^-1 r of a few Davidson steps grows the components
# whose diagonal is near that energy. When H conserves a local charge, those
# are the blocks a penalty puts high. On ysr.anderson_spin_chain(3, 3,
# site=1) (np.random.seed(739)) the first local solve, with the frozen spin
# of site 0 inside it and a gap of 5 between its one-electron block and the
# others, ended at a Ritz value of +4.88 and took the weight of one electron
# there from 0.32 to 0.03. The sweep left 2e-9 of it, no later solve brings
# a block of a conserved charge back from there, and the state ended 4.89
# above the ground state with converged sweeps and no warning. Lanczos has
# no preconditioner to steer it. Fresh starts of that chain at 30 sweeps,
# maxm 64, with the frozen spins below one half of their one-electron weight
# after the first sweep / ending above the ground state: 12 / 1 of 1500 with
# 4 Davidson steps and no start gauge (_start_at_site_one), 0 / 0 of 1500
# with this and the gauge, and on the ramp started at maxdim 2, 8 of 300
# ending above against 0 of 600. More Davidson steps help only by
# overpowering the steering (at 40 sweeps with the gauge, 10 steps: 12 of
# 1500 ending above, 20: 1, 40: 0) and cost 1.70x on a 40-site Heisenberg
# chain at maxm 128 without the ramp, where this costs 1.09x; on the ramp
# (100 sites at maxm 128, 40-site Hubbard at maxm 64) the cost is within the
# noise of the timing (test_frozen_spin_charge.py).
FRESH_SWEEP_LANCZOS = 10
# and those of the slow sweeps of dmrg_excited: two vectors, the state and H
# on it, as one Davidson step
SLOW_SWEEP_LANCZOS = 2
# The excited-state (overlap-penalized) solve needs more on its last sweeps:
# with 4 or 8 steps the excited-state tests missed ED by up to 3e-4 and lost
# orthogonality at 2.6e-5, while 20 steps with a 1e-8 residual stop reach ED.
# The budget is used in full on long chains: get_excited(n=2) on the S=1/2
# Heisenberg chain H = 2 sum S_i.S_{i+1} (maxm=40, nsweeps=8, cutoff=1e-8)
# took 14.0 matvecs per penalized solve on average at N=22, with 46% of the
# solves at the cap, and 19.7 s in the penalized sweeps, against 9.3 s with
# 8 steps and 6.8 s with 4; at N=14 7.0, 3.3 and 2.5 s; at N<=10 about 4
# matvecs per solve whatever the budget. The accuracy on those chains was
# unchanged at 4 steps, but a fixed budget below 20 fails the tests: at 8
# steps the native spinful-fermion excited energies of
# test_excited_states_pyitensor.py miss ED by more than 1e-6; at 4 steps
# both spinful-fermion cases fail, test_returned_states_are_orthonormal sees
# an overlap of 5.6e-5, and in a conserved sector the three lowest levels of
# test_sector_penalty_scales.py's Sz=1 sector (two_sz=2) miss sector ED and
# test_sector_conservation_python.py's states leave the sector
# (<(Q-q)^2> = 9.15e-6).
DAVIDSON_NITER_PENALIZED = 20
# The budget can depend on the sweep (_penalized_budget): the last
# PENALIZED_FULL_SWEEPS sweeps of dmrg_excited take DAVIDSON_NITER_PENALIZED,
# the earlier ones DAVIDSON_NITER_PENALIZED_EARLY, with the same 1e-8
# residual stop in every sweep. By default the two are equal, which is the
# fixed budget exactly. A cheaper start was measured and refused: 4 steps
# before the last 2 full sweeps took the N=22 chain above from 23.5 s to
# 15.5 s (N=14: 8.6 s to 5.4 s, same energies), but the native
# spinful-fermion test of test_excited_states_pyitensor.py then misses ED at
# levels 5 and 6 (4e-3 apart) by 1.7e-5, with energy fluctuations up to
# 6.4e-5: the cheap early sweeps leave those states where two full sweeps
# do not bring them back.
DAVIDSON_NITER_PENALIZED_EARLY = 20
PENALIZED_FULL_SWEEPS = 2
# dmrg_excited stops its sweeps once they no longer move the state: when
# every local eigenvalue of a sweep, bond by bond, is within
# EXCITED_STOP_TOL times the scale the caller passes (stop_scale, the
# bandwidth of H for Chain.excited_states) of the same bond's eigenvalue in
# the previous sweep, for EXCITED_STOP_PAIRS consecutive pairs of sweeps.
# Only full-budget sweeps count (_penalized_budget). None or 0 runs every
# sweep of the schedule, as before 2026-12-06. Measured on d22 at maxm 64
# (15 sweeps): the energy of every penalized state of a Heisenberg chain of
# 20 and 40 sites, an XXZ chain in a field and a spinless t-V chain of 20
# sites settles to 1e-13 after 2 to 3 sweeps and then moves by 1e-15 to
# 6e-13 over the remaining 12, so the stop keeps the levels and saves most
# of the sweeps. A state that keeps moving runs the whole schedule, and a
# state whose last scheduled sweep still moved a local eigenvalue by more
# than EXCITED_EXTEND_TOL times the scale keeps sweeping, at the last
# sweep's settings, until the stop above or EXCITED_EXTRA_FACTOR times the
# schedule's length in extra sweeps. Such a state is one that escapes a
# saddle of the penalized energy slowly: on the native spinful-fermion
# chain of test_excited_states_pyitensor.py (seed 1, maxm 30, 15 sweeps)
# the fifth penalized state moves by 3e-7 to 2e-4 of the bandwidth per
# sweep for 13 sweeps before it settles on its level, 4e-3 below the next
# one. The full schedule settled it at its 15th sweep; with the stop, the
# earlier states differ at 1e-11 and its escape took longer, so 15 sweeps
# left it 2.2e-6 off ED. The extension is the same on every route: it
# turns a state that would be returned unconverged (and warned about by
# its fluctuation) into a converged one.
EXCITED_STOP_TOL = 1e-12
EXCITED_STOP_PAIRS = 2
EXCITED_EXTEND_TOL = 1e-9
EXCITED_EXTRA_FACTOR = 1
_DAVIDSON_RTOL = 1e-12
_DAVIDSON_RTOL_PENALIZED = 1e-8
_DAVIDSON_VTOL = 1e-14
_EPS = float(np.finfo(np.float64).eps)
# The largest scale the stops of the local solves are relative to, inside
# stop_scale_cap(), or None
_SCALE_CAP = None
# Whether the sweeps inside stop_scale_cap() take _LargeTermBases
_LARGE_TERMS = False


@contextmanager
def stop_scale_cap(cap, large_terms=False):
    """The local solves inside stop relative to at most cap (None: no
    limit). The diagonal of H holds large terms that no level feels, such as
    a penalty P (Sz-m)^2, and a residual of 1e-8 P is far from an eigenstate:
    at P = 1e7 next to couplings of 1 the excited levels of six spins were up
    to 0.11 off, with sweeps that no longer moved. large_terms says that H
    has such terms (_LargeTermBases)."""
    global _SCALE_CAP, _LARGE_TERMS
    old = _SCALE_CAP, _LARGE_TERMS
    _SCALE_CAP, _LARGE_TERMS = cap, large_terms
    try:
        yield
    finally:
        _SCALE_CAP, _LARGE_TERMS = old


def _capped(scale):
    return scale if _SCALE_CAP is None else min(scale, _SCALE_CAP)


class _LargeTermBases:
    """Bond bases in which the large diagonal terms of H are diagonal.

    The local solves take the diagonal of H_eff for its large part. This is
    true when every bond state has one value of the charge that a penalty P
    (Q-q)^2 fixes, as when the low states have one value of Q. With P Sz^2 on
    an odd number of spins 1/2 both Sz = 1/2 and -1/2 pay the same, a
    transverse field joins them, and the Schmidt states mix values of Q: P was
    in the off-diagonal elements, and the levels of seven spins at P = 1e4 were
    up to 0.2 off, with a warning. A bond basis is free, so after each split it
    is turned to the eigenvectors of one combination of the block operators of
    H, each with the weight of its partner on the other side."""

    def __init__(self, H):
        n, rng = H.length(), np.random.RandomState(5)
        ws = []
        for i in range(1, n + 1):
            W, l, r = H.A(i), _link_at(H, i, i - 1), _link_at(H, i, i + 1)
            s = [x for x in W.inds if x not in (l, r)]
            order = ([l] if l is not None else []) + s + ([r] if r is not None else [])
            ws.append(np.asarray(bk.to_host(W.transpose_to(order))).reshape(
                l.dim if l is not None else 1, -1, r.dim if r is not None else 1))

        def weights(G): # a random vector times the root of the Gram matrix
            w, v = np.linalg.eigh((G + G.conj().T)/2)
            root = (v*np.sqrt(np.maximum(w, 0)))@v.conj().T
            return bk.asarray(rng.normal(size=len(w))@root)
        self.coefs = {}
        G = np.ones((1, 1))
        for i in range(1, n): # the operators of the sites up to i
            W = ws[i - 1]
            G = np.einsum("asr,ast->rt", W.conj(), np.einsum("ab,bst->ast", G, W))
            G = G/np.trace(G).real
            self.coefs["right", i + 1] = weights(G)
        G = np.ones((1, 1))
        for i in range(n, 1, -1): # and of those from i on
            W = ws[i - 1]
            G = np.einsum("rsa,tsa->rt", W.conj(), np.einsum("tsb,ab->tsa", W, G))
            G = G/np.trace(G).real
            self.coefs["left", i - 1] = weights(G)

    def turn(self, psi, i, env, side, block=None):
        """Turn the bond of site i next to the environment env of its side
        ("left" holds the sites up to i, "right" those from i on), in psi, in
        env and in the center block next to it, when given. Returns env, or
        (env, block)."""
        xp = bk.xp()
        E, bra = env
        near = i + 1 if side == "left" else i - 1
        ket = _link_at(psi, i, near)
        a = next(x for x in E.inds if x not in (ket, bra))
        T = E.transpose_to([ket, a, bra])
        M = xp.einsum("lar,a->rl", T, self.coefs[side, i])
        V = xp.linalg.eigh((M + M.conj().T)/2)[1]

        def on_link(A, V):
            rest = [x for x in A.inds if x != ket]
            m = A.transpose_to(rest + [ket])
            return ITensor(tuple(rest) + (ket,),
                           (m.reshape(-1, ket.dim)@V).reshape(m.shape))
        psi.set_A(i, on_link(psi.A(i), V))
        psi.set_A(near, on_link(psi.A(near), V.conj()))
        # one bond at a time: the three at once are a loop over D^4 elements
        T = xp.einsum("lk,lar->kar", V, T)@V.conj()
        env = ITensor((ket, a, bra), T), bra
        return env if block is None else (env, on_link(block, V.conj()))


def _bases_for(H):
    """The _LargeTermBases of H inside stop_scale_cap(large_terms=True)"""
    return _LargeTermBases(H) if _LARGE_TERMS and H.length() > 1 else None


def _right_environments(H, psi, bases):
    """_all_right_environments, with the bonds of psi turned by bases"""
    if bases is None:
        return _all_right_environments(H, psi)
    n = psi.length()
    env = {n + 1: (None, None)}
    for i in range(n, 1, -1):
        env[i] = bases.turn(psi, i, _extend_right(*env[i + 1], H, psi, i),
                            "right")
    return env


def _heff_diagonal(L, Lbra, H, i, R, Rbra, order_in):
    """The diagonal of the two-site effective Hamiltonian of
    two_site_heff(), flattened in `order_in`'s axis order: the diagonals of
    L, W_i, W_{i+1} and R (over their ket/bra pairs) contracted over the
    MPO links, with no full matvec. Real, since Heff is Hermitian."""
    xp = bk.xp()
    H_i, H_j = H.A(i), H.A(i + 1)
    mid = commonIndex(H_i, H_j)
    s_i, s_j = [ind for ind in order_in if ind.hastags("Site")]
    if L is not None:
        a = commonIndex(L, H_i)
        dL = xp.einsum("lal->la", L.transpose_to([order_in[0], a, Lbra]))
        Wi = H_i.transpose_to([a, s_i, s_i.prime(1), mid])
    else:
        dL = bk.asarray(np.ones((1, 1)))
        Wi = H_i.transpose_to([s_i, s_i.prime(1), mid])[None]
    if R is not None:
        c = commonIndex(R, H_j)
        dR = xp.einsum("rcr->rc", R.transpose_to([order_in[-1], c, Rbra]))
        Wj = H_j.transpose_to([mid, s_j, s_j.prime(1), c])
    else:
        dR = bk.asarray(np.ones((1, 1)))
        Wj = H_j.transpose_to([mid, s_j, s_j.prime(1)])[..., None]
    # la,asb,btc,rc->lstr as three matrix products: the path search of one
    # einsum took longer than the sums at small bond dimension
    Wi, Wj = xp.einsum("assb->asb", Wi), xp.einsum("bttc->btc", Wj)
    b = Wj.shape[0]
    left = dL @ Wi.reshape(Wi.shape[0], -1)
    right = Wj.reshape(-1, Wj.shape[2]) @ dR.T
    return (left.reshape(-1, b) @ right.reshape(b, -1)).reshape(-1).real


def _davidson_ground_state(matvec, x0, diag, niter, rtol, hdiag=None, vtol=None,
                           shift=0.0):
    """Lowest eigenpair of a Hermitian matvec by Davidson with the Jacobi
    (diagonal) preconditioner, ITensor's davidson() in what matters: at most
    `niter` matvecs, the correction (H_ii - theta)^-1 r, and an early stop
    once the Ritz residual is below rtol times the operator's scale, the
    larger of |theta| and max|hdiag|, hdiag being diag itself unless the
    caller passes the diagonal of H without a penalty it added (whose weight
    would otherwise loosen the stop). With vtol it also stops once the Ritz
    value moves by less than vtol times that scale between two steps, the
    stop _lanczos_ground_state uses. shift is the constant of H (the
    coefficient of its identity terms), taken out of theta and hdiag before
    the scale is read, so that the stop does not loosen with a constant:
    at a constant 4700 times the scale of H, penalized excited states of a
    Heisenberg chain were 2e-8 to 3e-8 of the scale off ED, at any maxm
    (2026-12-10 audit). Both stops are floored at 10 eps times the scale
    with the constant, the rounding of theta and of the residual, which
    is below them at shift=0, so a solve without a constant is the same
    bit for bit. A converged sweep then takes 2 or 3
    matvecs per bond instead of 4, about a third of the time on a 4-cell
    sector chain at maxm=300. The vector is converged less than by the
    200-step Lanczos solve this replaces: the energy variance of an exact
    gapped product state (a staggered field) is 2e-12 against 7e-15, while
    a truncation-limited state is unchanged (9.7e-6 against 9.8e-6, 16-site
    Heisenberg chain at maxm=64). vtol=1e-14 rather than 1e-12 costs
    nothing measurable there and keeps two runs of that product state in
    different gauges within 4e-7 over a 40-step TDVP-GSE quench, where 1e-12
    left 1.4e-6. Returns (eigenvalue, normalized eigenvector).

    Why Davidson rather than the Lanczos above for a DMRG local solve: the
    preconditioner is what lets a few steps per bond suffice. A sector's
    charge penalty (sector.py) widens Heff's spectrum, and a residual-
    stopped Lanczos then needed 140 to 200 matvecs per bond where the
    unpenalized operator needed 2; the penalty is diagonal in the charge
    basis, so the diagonal preconditioner absorbs it. On a 4-cell sector
    chain at maxm=300 a 20-sweep solve went from 323 s to about 20 s on one
    core (15 s on v3), with the energy unchanged at 1e-11.

    The basis lives on the backend (the device, for a device backend); the
    k x k Rayleigh matrix, k <= niter, comes back to the host for eigh.

    The basis and its products are rows of two stores allocated once, of
    niter rows (bk.setrow writes them), and the Rayleigh matrix grows by
    one column per step, <v_i|A v_m>, mirrored into its row, instead of
    a column_stack of the whole basis and a full V^H A V at every step. A
    vector is projected out of the basis as t - (V t*)* V, which
    conjugates the vector and never the store. The steps and the stops
    are those of the full product; the Ritz values move by rounding. On
    get_excited_states(n=3) of a 20-site Heisenberg chain (20 steps per
    penalized solve) this took the call from 6.93 s to 6.05 s in float64
    and from 14.51 s to 11.75 s in complex128."""
    xp = bk.xp()
    nx = float(bk.to_host(xp.linalg.norm(x0)))
    if nx == 0:
        x0 = bk.asarray(np.random.default_rng(0).standard_normal(x0.shape) + 0j)
        nx = float(bk.to_host(xp.linalg.norm(x0)))
    hdiag = diag if hdiag is None else hdiag
    dscale = float(bk.to_host(xp.max(xp.abs(hdiag)))) if hdiag.size else 0.0
    dscale0 = dscale
    if shift:
        dscale0 = (float(bk.to_host(xp.max(xp.abs(hdiag - shift))))
                   if hdiag.size else 0.0)
    v = x0 / nx
    av = matvec(v)
    rows = max(1, int(niter))
    # float64 only inside real_arithmetic with a real start and a real
    # product, complex128 otherwise (backend.zeros_for), and the Rayleigh
    # matrix of the same kind, so that a real solve stays real
    V = bk.zeros_for((rows, v.size), (v, av))
    AV = bk.zeros_for((rows, v.size), (v, av))
    M = np.zeros((rows, rows), dtype=np.dtype(V.dtype))
    V = bk.setrow(V, 0, v)
    AV = bk.setrow(AV, 0, av)
    M[0, 0] = bk.to_host(xp.vdot(v, av)).real
    m = 1
    theta_prev = None
    for k in range(niter):
        w, s = np.linalg.eigh(M[:m, :m])
        theta = float(w[0])
        s0 = bk.asarray(s[:, 0])
        u = s0 @ V[:m]
        r = s0 @ AV[:m] - theta * u
        scale = max(abs(theta - shift), dscale0)
        # the rounding of theta and r is set by the scale with the constant
        rounding = 10.0 * _EPS * max(abs(theta), dscale)
        stop = _capped(scale)
        rn = float(bk.to_host(xp.linalg.norm(r)))
        if k == niter - 1 or not rn > max(rtol * stop, rounding):
            break
        if (vtol is not None and theta_prev is not None
                and abs(theta - theta_prev) < max(vtol * stop, rounding)):
            break
        theta_prev = theta
        # a denominator near zero is clamped relative to the operator's
        # scale, not to an absolute number, so the correction does not
        # depend on the units of H
        floor = 1e-12 * scale if scale > 0 else 1.0
        den = diag - theta
        den = xp.where(xp.abs(den) < floor, floor, den)
        t = r / den
        nt0 = float(bk.to_host(xp.linalg.norm(t)))
        for _ in range(2):
            _, t = bk.project_rows(V, t, m)
        nt = float(bk.to_host(xp.linalg.norm(t)))
        if not nt > 1e-10 * nt0:
            # The preconditioned correction lies in the basis. This happens
            # when H is nearly diagonal, since (D - theta)^-1 r is then
            # almost u itself, and stopping here left a residual of 5e-4 on
            # a field-polarized S=1 chain whose energies are 1e-2 (excited
            # states 1e-5 to 6e-5 off ED). Take the residual itself, the
            # Lanczos direction, and stop only when that lies in the basis.
            t = r
            nt0 = rn
            for _ in range(2):
                _, t = bk.project_rows(V, t, m)
            nt = float(bk.to_host(xp.linalg.norm(t)))
            if not nt > 1e-10 * nt0:
                break                # the residual lies in the basis
        v = t / nt
        av = matvec(v)
        V = bk.setrow(V, m, v)
        AV = bk.setrow(AV, m, av)
        # the new column <v_i|A v_m>, i <= m, and its mirror in row m: the
        # matrix is Hermitian by construction, with a real diagonal
        col = bk.to_host(bk.row_overlaps(V, av, m + 1))[:m + 1]
        M[:m + 1, m] = col
        M[m, :m] = np.conj(col[:m])
        M[m, m] = col[m].real
        m += 1
    return theta, u / xp.linalg.norm(u)


def _noisy_start(x0, noise):
    """The Lanczos start x0 plus a random vector of relative weight noise
    (norm sqrt(noise)*||x0||). A Krylov space grown from a vector inside a
    sector H conserves never leaves it, so without this a state that falls
    into the wrong sector at its first local solve stays there: two
    equivalent spins of a SpinBoson_Chain ended in the swap-antisymmetric
    sector, -4.470573 for an exact -5.917370, in 11 of 12 runs (2026-10-23
    hole hunt, leads, finding 11). It plays the role of ITensor's noise term.
    dmrg() uses it on the first sweep of a fresh start only: on every sweep
    of the noise schedule it left the eigenvectors of a short run less
    converged, and on a warm start it moved the state inside a degenerate
    level the caller had chosen a member of."""
    if not noise > 0: return x0
    _xp = bk.xp()
    r = _NOISE_RNG.standard_normal(x0.size)
    if np.iscomplexobj(x0): r = r + 1j*_NOISE_RNG.standard_normal(x0.size)
    r = bk.asarray(r)
    nx = _xp.linalg.norm(x0)
    return x0 + (np.sqrt(noise)*nx/_xp.linalg.norm(r))*r


def _local_ground_state(L, Lbra, R, Rbra, H, ket, i, niter, niter_floor=None,
                        noise=0.0, penalty=None, shift=0.0):
    """Diagonalize the 2-site effective Hamiltonian at bond (i,i+1) for its
    lowest eigenpair. Returns (energy, theta_ITensor).

    The solve is _davidson_ground_state with max(niter, DAVIDSON_NITER)
    steps, which leaves the converging to the sweeps, as ITensor's dmrg()
    does. niter_floor, when given, selects the Lanczos solve with that
    minimum Krylov dimension instead (see the comment below); the
    spectral-bound solve passes it, whose answer is a window edge rather
    than a state, and so does the first sweep of a fresh plain solve
    (FRESH_SWEEP_LANCZOS). noise, when positive, mixes a random vector
    into the start (_noisy_start). penalty, when given, is (P, PL,
    PLbra, PR, PRbra): an MPO that H already contains and its
    environments, whose diagonal is taken out of the one that sets the
    Davidson stop (see dmrg()). shift
    is the constant of H, taken out of that scale too
    (_davidson_ground_state)."""
    matvec, order_in, shape, x0 = two_site_heff(L, Lbra, H, ket, i, R, Rbra,
                                                in_place=True)
    x0 = _noisy_start(x0, noise)

    dim = x0.size
    if dim <= 3:
        # too small a space for Lanczos to be meaningful; diagonalize directly.
        # dim <= 3, so this whole matrix is at most 3x3: build it with the
        # active namespace (matvec returns device arrays for a device
        # backend) and diagonalize it there rather than transferring.
        _xp = bk.xp()
        basis = bk.eye(dim)
        Hmat = _xp.column_stack([matvec(basis[:, k]) for k in range(dim)])
        w, v = _xp.linalg.eigh((Hmat + Hmat.conj().T) / 2)
        eval0, evec0 = w[0], v[:, 0]
    else:
        # The Sweeps schedule's own niter (e.g. ITensor's usual default of
        # 2) is deliberately small -- it relies on DMRG's many sweeps to
        # refine the state rather than fully converging each local
        # diagonalization -- but that only works once the sweep is already
        # close to converged; the OLD eigsh call floored this at
        # max(niter,200) (via maxiter=) for exactly this reason, and
        # dropping that floor when eigsh was replaced was a real
        # regression, confirmed directly: without it, larger local Hilbert
        # spaces (e.g. spin-3/2) and the excited-states penalty method
        # stopped converging to the true ground/target state (up to 4.7e-4
        # energy error on a case that should match ED to ~1e-14, and a
        # first-excited-state gap off by 2.7x). _lanczos_ground_state's own
        # early-stop-on-stable-Ritz-value logic means this floor costs
        # little in practice -- most bonds still exit in far fewer than
        # 200 iterations once bond dimension saturates.
        # (This floor protected the full Lanczos solve, which stopped on a
        # stable Ritz value; the Davidson solve below replaces it for every
        # caller but the spectral bound, and its own step counts are set by
        # DAVIDSON_NITER and DAVIDSON_NITER_PENALIZED.)
        if niter_floor is not None:
            eval0, evec0 = _lanczos_ground_state(matvec, x0,
                                                 niter=max(niter, niter_floor))
        else:
            diag = _heff_diagonal(L, Lbra, H, i, R, Rbra, order_in)
            hdiag = None
            if penalty is not None:
                P, PL, PLbra, PR, PRbra = penalty
                hdiag = diag - _heff_diagonal(PL, PLbra, P, i, PR, PRbra,
                                              order_in)
            eval0, evec0 = _davidson_ground_state(
                matvec, x0, diag, max(niter, DAVIDSON_NITER), _DAVIDSON_RTOL,
                hdiag=hdiag, vtol=_DAVIDSON_VTOL, shift=shift)

    theta = ITensor(tuple(order_in), evec0.reshape(shape))
    return float(eval0.real), theta


# Whether the local solves of dmrg() and dmrg_excited() try svd()'s Gram
# route before the thin SVD (_apply_local_update's gram=). At a cutoff of
# 1e-12 the smallest kept singular value is below _GRAM_MIN_RELATIVE_SV of
# the largest on most bulk bonds, so the Gram attempt was thrown away
# there; the thin SVD alone is exact. Measured on d22, median of 3 against
# the Gram attempt: Heisenberg chain of 60 sites at maxm 64 3.58 s to
# 3.34 s, 100 sites at maxm 128 21.7 s to 19.3 s, spinless fermions at 40
# sites 2.22 s to 2.03 s, Hubbard chain of 20 orbitals 2.55 s to 2.51 s;
# energies moved by 1e-11. A split by the density matrix of the side that
# stays orthonormal, with no SVD at all, was 16% faster still, and was
# refused: it rotates the kept vectors of small singular value s by about
# eps (s_max/s)^2, and the real-gauge residual of an NRG head
# (test_nrgmps.py) went from 8.8e-12 to 1.7e-10.
_DMRG_SPLIT_GRAM = False


def _apply_local_update(ket, i, theta, cutoff, maxdim, direction,
                        gram=True):
    """SVD-split theta (spanning sites i,i+1) back into ket.A(i)/ket.A(i+1)
    with truncation, moving the orthogonality center in `direction`
    ('right': keep U left-orthogonal at i, absorb S*V into i+1; 'left':
    mirror). Returns the Spectrum of the split; its truncerr is the
    discarded weight, the fraction of |theta|^2 the truncation dropped.
    gram=False takes the thin SVD with no Gram attempt, as the local solves
    of dmrg() and dmrg_excited() ask (_DMRG_SPLIT_GRAM); every other
    caller (ddmrg.py, implicit.py) keeps svd() as it was."""
    left_link = _link_at(ket, i, i - 1)
    s_i = next(ind for ind in ket.A(i).inds if ind.hastags("Site"))
    left_inds = ([left_link] if left_link else []) + [s_i]
    U, S, V, spec = svd(theta, left_inds, cutoff=cutoff, maxdim=maxdim,
                        gram=gram)
    # S is diagonal: S * V and U * S scale the rows and the columns
    s = bk.xp().diagonal(S.array)
    if direction == "right":
        ket.set_A(i, U)
        ket.set_A(i + 1, ITensor(S.inds[:1] + V.inds[1:], s.reshape(
            (-1,) + (1,)*(V.rank - 1)) * V.array))
        ket.center = i + 1
    else:
        ket.set_A(i, ITensor(U.inds[:-1] + S.inds[1:], U.array * s))
        ket.set_A(i + 1, V)
        ket.center = i
    return spec


def _dmrg_one_sweep(psi, H, maxdim, cutoff, niter, niter_floor=None,
                    noise=0.0, penalty=None, record=None, envs=None,
                    shift=0.0, bases=None):
    """One full right-then-left two-site ground-state sweep against a
    fixed H, mutating psi in place. Returns the last local bond's
    eigenvalue (dmrg()'s own returned-`energy` convention -- see its
    docstring). Factored out of dmrg()'s own per-sweep loop body so
    dmrg_generalized() below can reuse the identical sweep machinery
    while rebuilding H itself between sweeps. penalty is an MPO that H
    contains (see dmrg()); its environments are carried along, at the
    cost of its own small bond dimension. record, when a list, gets the
    local eigenvalue and the truncation error of every bond, in sweep
    order, as (energy, truncerr) pairs (dmrg()'s sweep record).

    envs, when a dict, carries the right environments from one sweep to
    the next: the backward half-sweep leaves them in it ("right", and
    "pright" with a penalty), and a sweep that finds them there starts
    from them instead of building them again. They are built from psi's
    final tensors of that sweep with the same _extend_right calls a fresh
    build makes, so they are the same numbers; only their dangling bra
    links are other Index objects. The caller passes the same dict only
    while H, the penalty and psi stay as the last sweep left them, as
    dmrg() does (100-site Heisenberg chain at maxm 64: 7.75 s to 7.23 s
    for the solve). bases is the _LargeTermBases of H, or None."""
    n = psi.length()
    energy = None

    if envs is not None and "right" in envs:
        right_env = envs.pop("right")
        pright = envs.pop("pright", None)
    else:
        right_env = _right_environments(H, psi, bases)
        pright = None
    left_env = {0: (None, None)}
    if penalty is not None:
        if pright is None:
            pright = _all_right_environments(penalty, psi)
        pleft = {0: (None, None)}
    for i in range(1, n):
        L, Lbra = left_env[i - 1]
        R, Rbra = right_env[i + 2]
        pen = None
        if penalty is not None:
            pen = (penalty,) + pleft[i - 1] + pright[i + 2]
        energy, theta = _local_ground_state(L, Lbra, R, Rbra, H, psi, i, niter,
                                            niter_floor, noise, pen,
                                            shift=shift)
        spec = _apply_local_update(psi, i, theta, cutoff, maxdim, "right",
                                   gram=_DMRG_SPLIT_GRAM)
        if record is not None:
            record.append((energy, float(spec.truncerr)))
        left_env[i] = _extend_left(L, Lbra, H, psi, i)
        if bases is not None:
            left_env[i] = bases.turn(psi, i, left_env[i], "left")
        if penalty is not None:
            pleft[i] = _extend_left(pleft[i - 1][0], pleft[i - 1][1],
                                    penalty, psi, i)

    right_env = {n + 1: (None, None)}
    if penalty is not None:
        pright = {n + 1: (None, None)}
    for i in range(n - 1, 0, -1):
        L, Lbra = left_env[i - 1]
        R, Rbra = right_env[i + 2]
        pen = None
        if penalty is not None:
            pen = (penalty,) + pleft[i - 1] + pright[i + 2]
        energy, theta = _local_ground_state(L, Lbra, R, Rbra, H, psi, i, niter,
                                            niter_floor, noise, pen,
                                            shift=shift)
        spec = _apply_local_update(psi, i, theta, cutoff, maxdim, "left",
                                   gram=_DMRG_SPLIT_GRAM)
        if record is not None:
            record.append((energy, float(spec.truncerr)))
        right_env[i + 1] = _extend_right(R, Rbra, H, psi, i + 1)
        if bases is not None:
            right_env[i + 1] = bases.turn(psi, i + 1, right_env[i + 1], "right")
        if penalty is not None:
            pright[i + 1] = _extend_right(pright[i + 2][0], pright[i + 2][1],
                                          penalty, psi, i + 1)

    if envs is not None:
        envs["right"] = right_env
        if penalty is not None:
            envs["pright"] = pright
    return energy


def _start_at_site_one(psi, penalty=None):
    """Bring psi to mixed-canonical form with its center on site 1, by a
    lossless QR sweep (tdvp._gauge_center), before the first sweep of
    dmrg(), dmrg_excited() and dmrg_generalized() outside a sector. The
    first half-sweep runs left to right, and its local problem at bond
    (i, i+1) is the projection of H only when the tensors right of i+1 are
    right-orthogonal. randomMPS returns the center on the last site, so
    every right environment of that half-sweep was the overlap matrix of a
    left-canonical block, not an isometry, and the local solve was a
    generalized eigenproblem solved as a plain one. On
    ysr.anderson_spin_chain(3, 3, site=1) (bond-ramp start at maxdim 10,
    np.random.seed(453)) the gap of about 5 between one electron and none
    on a frozen spin came out as 0.02 at the first bond, and the first
    sweep left 2e-5 of the weight of one electron there, 4.89 above the
    ground state at the end. That start is right with the gauge, but the
    gauge alone does not lower the rate of such misses (4 of 1500 starts
    against 1 of 1500 without it); the Lanczos first sweep
    (FRESH_SWEEP_LANCZOS) does. On the 8-site spin chain on a metal of
    test_gs_convergence_check.py at maxm 32, three sweeps ended 3e-7 to
    2e-6 above ED with the gauge and 2e-6 to 2e-5 without it, over six
    starts. ITensor's dmrg() calls psi.position(1), as tdvp_step and the
    CBE sweep do here.

    A sector solve (penalty given) keeps its start as it is: its start,
    sector.sector_mps, also has its center on the last site, and the gauge
    there moves the leak of the truncated splits that
    test_audit_2026_12_10_sector_leak.py exercises (an 80-site chain at
    maxm 4, one sweep: largest <(Q-q)^2> before the projection 1.1e-7 with
    it, above 1e-6 without), so it was left to the work on the sector
    route. A no-op on a state already centered on site 1, which every
    solve leaves behind."""
    if penalty is not None:
        return
    from .tdvp import _gauge_center
    if psi.center != 1:
        _gauge_center(psi, 1)


def dmrg(psi, H, sweeps, quiet=True, niter_floor=None, noisy_start=True,
         penalty=None, record=None, shift=0.0, fresh_lanczos=False,
         charges=None):
    """Two-site ground-state DMRG. Mutates psi in place and returns the
    final energy -- mirrors ITensor's own dmrg(psi,H,sweeps,args) signature
    (minus the Args bag, which this package uses explicit kwargs for
    throughout, and minus the excited-state penalty overload -- see
    dmrg_excited() for that). niter_floor switches _local_ground_state to
    its Lanczos solve with that minimum Krylov dimension; leave it alone
    except for a spectral-bound solve. Without it and without penalty, a
    fresh start (noisy_start) takes that Lanczos solve on its first sweep,
    with FRESH_SWEEP_LANCZOS steps, and psi is first brought to its center
    on site 1 (_start_at_site_one).
    noisy_start=False keeps psi's own sector (_noisy_start), for a warm
    start the caller chose, such as one member of a degenerate level.

    penalty is an MPO that H already contains, the charge penalty of a
    conserved sector (chain.py's _penalized). The Davidson stop of every
    local solve is relative to the scale of the operator, max|diag| of
    H_eff, and the penalty's diagonal is lambda (Q-q)^2 on every
    configuration of the bond that is off the sector, so with it the scale
    is that of the penalty: 2.2e3 against 1.1 without it, in the median,
    on a coupled surrogate dimer (8 sites, maxm=64, lambda=62). The local
    solves then stopped after 2 matvecs once the energy was converged to
    1e-10, and the state kept an admixture of about 1e-4 in amplitude
    (1.4e-8 in weight), almost all of it on the first excited state of the
    sector, 4.3e-3 higher, which the sweeps removed only slowly. With
    penalty given, the scale is taken from diag(H_eff) minus
    the penalty's own diagonal, which is the unpenalized operator's, as in
    dmrg_excited(); the preconditioner keeps the full diagonal. This costs
    one more set of environments, of the penalty's bond dimension.

    record, when a list, gets one entry per sweep, the record the
    convergence check of the ground state reads (groundstate.py's
    check_gs_convergence): a dict with the sweep's energy (that of its last
    local solve, the value returned), the lowest and highest local
    eigenvalue of the sweep, its largest truncation error and its maxdim.
    It costs nothing: the numbers are the sweep's own.

    shift is the constant of H, which the Davidson stop of the local
    solves leaves out of its scale (_davidson_ground_state).

    fresh_lanczos takes the Lanczos first sweep of a fresh start with a
    penalty too, for a sector solve whose H conserves a charge the sector
    does not fix (Chain._gs_sweeps).

    charges, a blocks.PlainCharges for a chain with no sector, lets
    the sweeps that follow a dense one at the full bond dimension run on
    charge blocks (qndmrg.plain_sweeps). The ramp and that first full sweep
    stay dense, so that the state is free to choose its charge."""
    global _NOISE_RNG
    _NOISE_RNG = np.random.default_rng(0) # the same solve twice, bit for bit
    _start_at_site_one(psi, penalty)
    energy = None
    # the right environments one sweep leaves for the next (see
    # _dmrg_one_sweep): H, the penalty and psi are fixed between sweeps here
    envs, bases = {}, _bases_for(H)
    for sweep_i in range(sweeps.nsweep):
        maxdim, cutoff, noise, niter = sweeps.at(sweep_i)
        floor = niter_floor
        if (noisy_start and sweep_i == 0 and niter_floor is None
                and (penalty is None or fresh_lanczos)):
            # a fresh plain solve, first sweep (0 or None: Davidson)
            floor = FRESH_SWEEP_LANCZOS or None
        bonds = [] if record is not None else None
        energy = _dmrg_one_sweep(psi, H, maxdim, cutoff, niter, floor,
                                 noise if noisy_start and sweep_i == 0 else 0.0,
                                 penalty, record=bonds, envs=envs,
                                 shift=shift, bases=bases)
        if record is not None and bonds:
            record.append(sweep_entry(energy, bonds, maxdim))
        if not quiet:
            print("sweep {}: energy = {}".format(sweep_i, energy))
        if (charges and penalty is None and sweep_i + 1 < sweeps.nsweep
                and maxdim == sweeps.at(sweeps.nsweep - 1)[0]):
            from . import qndmrg
            if (qndmrg.PLAIN and not bk.is_device()
                    and bk.pad_bonds() is None):
                e = qndmrg.plain_sweeps(psi, H, charges, sweeps, sweep_i + 1,
                                        record, shift, quiet)
                if e is not None:
                    return e

    return energy


def sweep_entry(energy, bonds, maxdim):
    """One sweep of dmrg()'s record from its (energy, truncerr) pairs."""
    es = [float(e) for e, _ in bonds]
    return dict(energy=float(energy), emin=min(es), emax=max(es),
                truncerr=max(t for _, t in bonds), maxdim=int(maxdim))


def lam0_is_unset(lam0):
    """True if lam0 (a dmrg_generalized()/nhdmrg_generalized() starting
    lambda estimate) means "unset": None, or a float/complex/numpy scalar
    whose real part is NaN. Both a bare None and a NaN sentinel are
    accepted (see dmrg_generalized()'s own docstring for why NaN needs to
    be accepted at all -- the C++/pybind11 session methods have no None
    equivalent). Coerces via complex(lam0) rather than gating on a
    specific type (isinstance(..., float) or isinstance(..., complex))
    precisely because either gate misses the *other* numeric type: a
    caller passing a bare float NaN to nhdmrg_generalized() (whose own
    check used to require isinstance(..., complex)) or a complex lam0 to
    dmrg_generalized() (whose own check used to require
    isinstance(..., float)) would otherwise silently skip the auto-seed
    fallback and feed a live NaN straight into the first outer
    iteration's Heff construction -- confirmed directly, found via code
    review."""
    if lam0 is None:
        return True
    try:
        return np.isnan(complex(lam0).real)
    except (TypeError, ValueError):
        return False


def dmrg_generalized(psi, H, A, sweeps, quiet=True, lam0=None, penalty=None):
    """Generalized-eigenvalue ground-state DMRG: finds the smallest
    lambda solving $H|\\psi\\rangle=\\lambda A|\\psi\\rangle$ for a Hermitian
    positive-definite metric MPO A (A = the identity MPO reduces this
    exactly to plain dmrg()). Mutates psi in place and returns the final
    lambda. H itself is assumed Hermitian too (same precondition plain
    dmrg() already has -- unlike gs_energy(), which dispatches non-
    Hermitian H to NH-DMRG, nothing at this level checks this, and the
    local two-site solver silently Hermitizes its effective-Hamiltonian
    matrix before diagonalizing regardless; groundstate.py's Python-level
    wrapper is where this actually gets validated for real callers).

    Unlike Chain::gs_energy_generalized's ITensor v3 C++ port
    (mpscpp3/chain_session.h), this pure-Python engine never implements
    DMRG's noise term at all (see this module's own docstring) -- so for
    a Hamiltonian/metric pair whose self-consistent iteration has a
    symmetric local minimum, the two backends are not guaranteed to
    converge to the same lambda beyond ordinary numerical tolerance
    (the v3 port can use noise to escape such a minimum; this one
    cannot).

    The trick: minimizing $\\langle\\psi|H|\\psi\\rangle$ subject to the
    *metric* normalization $\\langle\\psi|A|\\psi\\rangle=1$ has stationarity
    condition $(H-\\lambda A)|\\psi\\rangle=\\mu|\\psi\\rangle$ for Lagrange
    multiplier lambda -- the ordinary (mu,psi) eigenproblem of the
    *plain*-normalized ($\\langle\\psi|\\psi\\rangle=1$) shifted operator
    $H-\\lambda A$, exactly what a standard two-site DMRG sweep already
    finds. At $\\mu=0$ this is precisely $H|\\psi\\rangle=\\lambda
    A|\\psi\\rangle$, so each outer iteration here (i) builds the MPO
    $H_\\mathrm{eff}=H-\\lambda A$ from the current lambda estimate, (ii)
    runs one ordinary DMRG sweep (_dmrg_one_sweep, unmodified) against
    $H_\\mathrm{eff}$, then (iii) updates lambda to the freshly-swept
    state's generalized Rayleigh quotient
    $\\langle\\psi|H|\\psi\\rangle/\\langle\\psi|A|\\psi\\rangle$ -- a
    self-consistent-field-style fixed-point iteration on lambda that also
    drives mu to 0 at convergence. One outer iteration per Sweeps
    schedule entry, so bond dimension/cutoff/niter ramp exactly as an
    ordinary dmrg() run's own schedule specifies. $H_\\mathrm{eff}$ is
    rebuilt from the *original* H, A each outer iteration (never
    accumulated), so its own bond dimension never grows across outer
    iterations -- always at most bondDim(H)+bondDim(A), summed exactly
    (cutoff=0, maxdim=None: H and A are typically already-compressed,
    modest-bond-dimension Hamiltonian-like MPOs, so an exact sum costs
    little and avoids silently truncating the shift term).

    lam0 (optional): starting lambda estimate; None or NaN both mean
    "unset" (NaN accepted too since Chain::gs_energy_generalized's own
    C++/pybind11 binding has no None equivalent and uses NaN as its own
    "unset" sentinel -- accepting both here keeps the two session-level
    APIs interchangeable). Unset defaults to psi's own current
    generalized Rayleigh quotient $\\langle\\psi|H|\\psi\\rangle/
    \\langle\\psi|A|\\psi\\rangle$, which costs two cheap inner()s and gives
    the first outer sweep a head start over starting from lambda=0.

    Raises RuntimeError if <psi|A|psi> ever collapses to ~0 mid-iteration
    (only expected if A isn't actually positive definite, or a sweep
    drives psi toward A's near-null-space) -- dividing through such a
    value would otherwise silently poison every later outer iteration
    with inf/NaN instead of failing loudly.

    penalty is the charge penalty MPO H already contains in a conserved
    sector, as in dmrg(): every H - lam*A of the iteration contains it too,
    and passing it takes its diagonal out of the Davidson stop scale of the
    local solves. None (outside a sector) leaves the sweeps as they were.
    """
    _start_at_site_one(psi, penalty)
    lam = lam0
    if lam0_is_unset(lam):
        a0 = inner(psi, A, psi).real
        h0 = inner(psi, H, psi).real
        lam = h0 / a0 if abs(a0) > 1e-14 else 0.0

    for sweep_i in range(sweeps.nsweep):
        maxdim, cutoff, noise, niter = sweeps.at(sweep_i)
        Heff = mps_sum(H, A * (-lam))
        _dmrg_one_sweep(psi, Heff, maxdim, cutoff, niter, penalty=penalty,
                        bases=_bases_for(Heff))
        a_psi = inner(psi, A, psi).real
        # positive, not only nonzero: A=-1 returned the largest
        # eigenvalue and an indefinite A a number that is no eigenvalue
        if not (a_psi > 1e-14):
            # written as "not (> tol)" rather than "< tol": a NaN a_psi
            # (e.g. from numerical blowup elsewhere) fails *both*
            # comparisons, so the more obvious "< tol" form would let a
            # NaN silently slip past this guard and propagate as a
            # seemingly-converged NaN lambda -- confirmed by code review.
            raise RuntimeError(
                "dmrg_generalized: <psi|A|psi> = {} is not positive "
                "mid-iteration (A is not positive definite, or the "
                "sweep drove psi toward A's near-null-space) -- cannot "
                "form a meaningful generalized Rayleigh quotient".format(a_psi))
        h_psi = inner(psi, H, psi).real
        lam = h_psi / a_psi
        if not quiet:
            print("sweep {}: lambda = {}".format(sweep_i, lam))

    return lam


# -- excited states: overlap-penalty method --------------------------------
#
# mirrors chain_session.h's excited_states(): dmrg(psi1,H_,wfs,sweeps,args)
# with a "Weight" arg augments the objective with weight*sum_k|wfs_k><wfs_k|,
# penalizing overlap with already-found lower states. Since there's no H
# operator mediating a projector term, its 2-site-local contribution is
# just a plain overlap: for a fixed already-found state wfs_k, precompute
# proj_k = <wfs_k(left)|psi(left)> * wfs_k's own 2-site tensor *
# <wfs_k(right)|psi(right)> once per bond (independent of the Krylov
# vector) -- since proj_k ends up expressed in exactly psi's own current
# link+physical indices (see the derivation this was checked against in
# selftest_dmrg.py), its contribution to the effective-Hamiltonian matvec
# is just weight * <proj_k|v> * proj_k, a rank-1 update computed directly
# on flat numpy arrays alongside the ordinary two_site_heff matvec.
#
# No bra/ket link-identity collision risk here (unlike the H-environments'
# _relabel_bra_local dance): wfs_k and psi are always genuinely different
# MPS objects with independently-minted link ids, so a plain dag() on
# wfs_k's tensors is safe.

def _extend_overlap_left(L, wfs_k, psi, i):
    # Environment first, then psi, then the bra (makeL! of ITensorMPS.jl):
    # d*chi^3, where dag(wfs_k.A(i)) * psi.A(i) alone has four link legs
    # (d*chi^4). Free indices stay (wfs_k's link, psi's link).
    if L is None:
        return dag(wfs_k.A(i)) * psi.A(i)
    return dag(wfs_k.A(i)) * (L * psi.A(i))


def _extend_overlap_right(R, wfs_k, psi, i):
    if R is None:
        return dag(wfs_k.A(i)) * psi.A(i)
    return dag(wfs_k.A(i)) * (psi.A(i) * R)


def _all_overlap_right(wfs_k, psi):
    n = psi.length()
    env = {n + 1: None}
    for i in range(n, 1, -1):
        env[i] = _extend_overlap_right(env[i + 1], wfs_k, psi, i)
    return env


def _bond_projections(penalty_states, left_ov, right_ov, i):
    """The rank-1 penalty direction for each already-found state, in psi's
    own current 2-site index space: `proj_k` is defined by
    `vdot(proj_k, v) == <wfs_k|Psi(v)>` for the full MPS Psi(v) obtained by
    putting the 2-site tensor `v` into psi's window at bond i.

    The two overlap environments are conjugated here, and that is not
    cosmetic. `_extend_overlap_left/right` build them as
    `dag(wfs_k.A) * psi.A`, i.e. they already carry conj(wfs_k) -- while
    the in-window tensors `wk.A(i)`/`wk.A(i+1)` do not. Since
    `_local_ground_state_penalized`'s matvec pairs the result with
    `vdot(proj_k, v)`, which conjugates the WHOLE vector, leaving the
    environments unconjugated here would conjugate them a second time and
    the penalty would project onto the wrong direction. Conjugating them
    now means `vdot` restores them, so exactly the window ends up
    conjugated, which is what `<wfs_k|Psi(v)>` needs.

    This is invisible for real-valued tensors (conj is the identity), and
    that is why it survived: it silently mis-projects only once the states
    are genuinely complex, which pyitensor's are in general -- a DMRG
    solve started from a random complex MPS carries an arbitrary global
    phase even for a real Hamiltonian. The symptom was excited states that
    were not orthogonal to the ones they were penalized against at all
    (measured `max|<i|j>| = 0.81` on an 8-site spin-1/2 chain) and hence
    excitation energies off by ~0.5-1.2 where the compiled backends agree
    with ED to ~1e-6. Verified directly: with the conjugation, contracting
    `proj_k` against psi's own 2-site tensor reproduces the exact full-MPS
    overlap `<wfs_k|psi>` to ~2e-17 at every bond, and gives the SAME
    number at every bond (it is one scalar, however the MPS is sliced);
    without it, the values were bond-dependent and off by 0.05-0.14."""
    projs = []
    for k, wk in enumerate(penalty_states):
        Lk, Rk = left_ov[k].get(i - 1), right_ov[k].get(i + 2)
        if Lk is not None:
            Lk = dag(Lk)
        if Rk is not None:
            Rk = dag(Rk)
        pieces = [p for p in (Lk, wk.A(i), wk.A(i + 1), Rk) if p is not None]
        projs.append(contract_many(pieces))
    return projs


def _local_ground_state_penalized(L, Lbra, R, Rbra, H, ket, i, niter, projs, weight,
                                  penalty=None, budget=None, shift=0.0,
                                  noise=0.0, lanczos=None):
    """Same as _local_ground_state, but the matvec also adds
    weight*sum_k|proj_k><proj_k| (see this section's module-level note).
    penalty, when given, is (P, PL, PLbra, PR, PRbra) as in
    _local_ground_state: a charge penalty H already contains, whose
    diagonal is taken out of the Davidson stop scale too. budget is the
    Davidson step budget, floored by niter; None takes
    DAVIDSON_NITER_PENALIZED, and dmrg_excited passes _penalized_budget's
    value for the sweep. noise is that of _local_ground_state. lanczos,
    when given, takes that many Lanczos steps in place of the Davidson
    ones."""
    if budget is None:
        budget = DAVIDSON_NITER_PENALIZED
    matvec_H, order_in, shape, x0 = two_site_heff(L, Lbra, H, ket, i, R, Rbra,
                                                  in_place=True)
    x0 = _noisy_start(x0, noise)
    proj_flats = [p.transpose_to(order_in).reshape(-1) for p in projs]

    def matvec(v):
        out = matvec_H(v)
        for pf in proj_flats:
            # overlap stays on the device: it is multiplied straight back
            # into a device vector
            out = out + weight * bk.xp().vdot(pf, v) * pf
        return out

    dim = x0.size
    if dim <= 3:
        # dim <= 3, so this whole matrix is at most 3x3: build it with the
        # active namespace (matvec returns device arrays for a device
        # backend) and diagonalize it there rather than transferring.
        _xp = bk.xp()
        basis = bk.eye(dim)
        Hmat = _xp.column_stack([matvec(basis[:, k]) for k in range(dim)])
        w, v = _xp.linalg.eigh((Hmat + Hmat.conj().T) / 2)
        eval0, evec0 = w[0], v[:, 0]
    elif lanczos:
        eval0, evec0 = _lanczos_ground_state(matvec, x0, lanczos)
    else:
        # The Sweeps schedule's own niter (e.g. ITensor's usual default of
        # 2) is deliberately small -- it relies on DMRG's many sweeps to
        # refine the state rather than fully converging each local
        # diagonalization -- but that only works once the sweep is already
        # close to converged; the OLD eigsh call floored this at
        # max(niter,200) (via maxiter=) for exactly this reason, and
        # dropping that floor when eigsh was replaced was a real
        # regression, confirmed directly: without it, larger local Hilbert
        # spaces (e.g. spin-3/2) and the excited-states penalty method
        # stopped converging to the true ground/target state (up to 4.7e-4
        # energy error on a case that should match ED to ~1e-14, and a
        # first-excited-state gap off by 2.7x). _lanczos_ground_state's own
        # early-stop-on-stable-Ritz-value logic means this floor costs
        # little in practice -- most bonds still exit in far fewer than
        # 200 iterations once bond dimension saturates.
        # (The Davidson solve keeps the larger budget this floor stood for:
        # DAVIDSON_NITER_PENALIZED steps with a 1e-8 residual stop on the
        # last sweeps, fewer before them, see _penalized_budget. The
        # penalty's diagonal, weight*|proj_k|^2 elementwise, goes into the
        # preconditioner.) The stop scale is that of H alone: without the
        # overlap penalty and, in a conserved sector, without the charge
        # penalty, whose diagonal stays in the preconditioner as well.
        hdiag = _heff_diagonal(L, Lbra, H, i, R, Rbra, order_in)
        diag = hdiag
        for pf in proj_flats:
            diag = diag + weight * bk.xp().abs(pf) ** 2
        if penalty is not None:
            P, PL, PLbra, PR, PRbra = penalty
            hdiag = hdiag - _heff_diagonal(PL, PLbra, P, i, PR, PRbra,
                                           order_in)
        eval0, evec0 = _davidson_ground_state(
            matvec, x0, diag, max(niter, budget),
            _DAVIDSON_RTOL_PENALIZED, hdiag=hdiag, shift=shift)

    theta = ITensor(tuple(order_in), evec0.reshape(shape))
    return float(eval0.real), theta


def _penalized_budget(sweep_i, nsweep):
    """Davidson step budget of dmrg_excited's sweep sweep_i (0-based) out
    of nsweep: DAVIDSON_NITER_PENALIZED on the last PENALIZED_FULL_SWEEPS
    sweeps, so on every sweep when nsweep <= PENALIZED_FULL_SWEEPS, and
    DAVIDSON_NITER_PENALIZED_EARLY before them. The first sweep of a fresh
    excited state takes Lanczos steps instead (FRESH_SWEEP_LANCZOS), and
    this budget is not read there. The module values are read at call
    time."""
    if sweep_i >= nsweep - PENALIZED_FULL_SWEEPS:
        return DAVIDSON_NITER_PENALIZED
    return DAVIDSON_NITER_PENALIZED_EARLY


class _PenalizedSchedule:
    """The sweeps of an excited-state solve and the rule that ends them,
    shared by dmrg_excited and the block route (qndmrg.py). Iterating gives
    (sweep index, maxdim, cutoff, noise, niter, Davidson budget) per sweep,
    the slow ones first with budget None,
    and after each one done() takes the local eigenvalues of its bonds. The
    rule is described in dmrg_excited's docstring (stop_scale)."""

    def __init__(self, sweeps, stop_scale=None, record=None, slow=0):
        self.sweeps, self.record, self.slow = sweeps, record, slow
        self.scale = None if stop_scale is None else _capped(abs(float(stop_scale)))
        # not below the rounding of the local eigenvalues
        self.stop_tol = (max(EXCITED_STOP_TOL * self.scale,
                             10.0 * _EPS * abs(float(stop_scale)))
                         if self.scale is not None and EXCITED_STOP_TOL
                         else None)
        self.prev = self.change = None
        self.quiet_pairs = 0

    def __iter__(self):
        nsweep = self.sweeps.nsweep
        extra = (int(EXCITED_EXTRA_FACTOR * nsweep)
                 if self.stop_tol is not None and EXCITED_EXTEND_TOL else 0)
        for k in range(self.slow):
            maxdim, cutoff, noise, niter = self.sweeps.at(0)
            self.budget = None
            yield k, maxdim, cutoff, noise if k == 0 else 0.0, niter, None
        for k in range(nsweep + extra):
            # past the schedule (see EXCITED_EXTEND_TOL): only a state
            # whose last scheduled sweep still moved goes on
            if k == nsweep and not (
                    self.change is not None
                    and self.change > EXCITED_EXTEND_TOL * self.scale):
                return
            maxdim, cutoff, noise, niter = self.sweeps.at(min(k, nsweep - 1))
            self.budget = (_penalized_budget(k, nsweep) if k < nsweep
                           else DAVIDSON_NITER_PENALIZED)
            yield (k + self.slow, maxdim, cutoff,
                   noise if k + self.slow == 0 else 0.0, niter, self.budget)
            if self.quiet_pairs >= EXCITED_STOP_PAIRS:
                return

    def done(self, bonds):
        if self.budget is None:  # a slow sweep
            return
        self.change = None
        if self.prev is not None:
            self.change = max(abs(a - b) for a, b in zip(bonds, self.prev))
        self.prev = bonds
        if self.record is not None:
            self.record.append(self.change)
        if self.stop_tol is not None:
            if (self.change is not None and self.change <= self.stop_tol
                    and self.budget == DAVIDSON_NITER_PENALIZED):
                self.quiet_pairs += 1
            else:
                self.quiet_pairs = 0


def dmrg_excited(psi, H, penalty_states, weight, sweeps, quiet=True,
                 penalty=None, stop_scale=None, record=None, shift=0.0,
                 slow=0):
    """Two-site DMRG penalized against overlap with `penalty_states` (each
    weighted by `weight`) -- mirrors chain_session.h's
    dmrg(psi1,H_,wfs,sweeps,args-with-Weight) overload, used by
    excited_states() to find higher eigenstates one at a time. Mutates psi
    in place; returns the (penalized) objective's final local eigenvalue,
    which chain_session.h doesn't actually use as the reported energy
    either -- see excited_states() in chain.py, which recomputes
    <psi|H|psi> directly once converged.

    == A correction, kept because the reasoning that produced it was wrong ==

    This docstring used to describe the penalized search as having "real
    stationary points of the wrong energy" that no amount of sweeping or
    penalty weight could escape, citing an 8-site transverse-field Ising
    chain whose first-excited gap settled ~6e-4 off the exact value while
    being "*completely* insensitive to maxdim, sweep count (tested to 100)
    and scale_lagrange (tested 1x-100x bandwidth)", and concluded that only
    a noise-term escape mechanism could close that class of gap.

    Every measurement there was real. The conclusion was wrong. That
    insensitivity to every convergence knob was not evidence of a hard
    stationary point; it was evidence of a plain bug, which no convergence
    parameter can fix. `_bond_projections` conjugated the penalty
    projector's overlap environments once too few times, so the penalty
    projected onto the wrong direction for any complex-valued state and
    barely orthogonalized at all -- see that function's own docstring for
    the derivation and the numbers. With it fixed, that same 8-site Ising
    gap agrees with v2 and v3 to ~1e-14
    (`examples/excited_states/v2_VS_v3_excited_states_gap`), and excited
    energies match ED to ~1e-13 on spin, spinful-fermion and native
    spinful-fermion chains alike -- tighter than the compiled backends,
    which sit at ~1e-4..1e-6 on the same cases.

    So: there is no known wrong-energy-stationary-point pathology here.
    What remains true, and is ordinary DMRG practice rather than a defect,
    is that this search has noise in its first sweep only (below), so
    a genuinely hard landscape can still need more sweeps or more penalty
    weight than the defaults -- and `excited_states()` returns a
    `fluctuations` entry per state precisely so a caller can tell. An entry
    that is not small means that state is not an eigenstate, whatever its
    energy looks like.

    penalty is the charge penalty MPO of a conserved sector that H already
    contains, as in dmrg(), not to be confused with the overlap penalty
    above. Its environments are carried along and its diagonal is taken
    out of the Davidson stop scale, as the overlap penalty's already was:
    with it in the scale the local solves stopped on the scale of the
    charge penalty rather than of H. None, outside a sector, changes
    nothing.

    The Davidson step budget of the local solves depends on the sweep
    (_penalized_budget, see DAVIDSON_NITER_PENALIZED): full on the last
    PENALIZED_FULL_SWEEPS sweeps, DAVIDSON_NITER_PENALIZED_EARLY before.

    The first sweep mixes the noise of the schedule into its local starts
    (_noisy_start), as that of a fresh ground-state solve. psi has to be a
    fresh start. Without it a level that the bonds of the start do not
    hold was missed: on a boson chain in a sector the second level was
    absent in 5 of 6 solves, with no sign of it. The local
    solves of that sweep are Lanczos ones (FRESH_SWEEP_LANCZOS steps), as in
    a fresh plain solve: the Davidson steps settle in one block of a charge
    before the sweep has seen the chain.

    stop_scale, when given with EXCITED_STOP_TOL set, ends the sweeps
    early once they no longer move the state: every local eigenvalue of a
    sweep within EXCITED_STOP_TOL*stop_scale of the same bond's in the
    previous sweep, for EXCITED_STOP_PAIRS consecutive pairs of
    full-budget sweeps. It also lets a state that still moves by more than
    EXCITED_EXTEND_TOL*stop_scale at the end of the schedule sweep on, up
    to EXCITED_EXTRA_FACTOR times the schedule's length more, until that
    stop. The stop falls after a backward half-sweep, as the
    last sweep of the schedule does, so the state leaves in the same
    gauge. It reads host floats only (the local eigenvalues), so it runs
    unchanged on a device backend. record, when a list, gets one entry per
    sweep run: the largest change of a local eigenvalue against the
    previous sweep (None for the first one). shift is the constant of H,
    as in dmrg().

    slow puts that many sweeps of SLOW_SWEEP_LANCZOS steps per bond before
    the schedule, the noise in their first one, and the first sweep of the
    schedule is then a plain one. They are for an H that conserves a charge
    its sector does not fix: with more steps the first bonds settle for one
    value of that charge while the rest of the chain is still random, and no
    later sweep leaves it. The slow sweeps keep all the values in the state
    until their environments are good, and are not in record."""
    global _NOISE_RNG
    _NOISE_RNG = np.random.default_rng(0) # as in dmrg()
    _start_at_site_one(psi, penalty)
    n = psi.length()
    k_states = len(penalty_states)
    charge_penalty = penalty
    energy, bases = None, _bases_for(H)
    schedule = _PenalizedSchedule(sweeps, stop_scale, record, slow)
    for sweep_i, maxdim, cutoff, noise, niter, budget in schedule:
        bonds = []
        # the steps of a Lanczos solve, None for a Davidson one
        lanczos = (SLOW_SWEEP_LANCZOS if sweep_i < slow
                   else FRESH_SWEEP_LANCZOS if sweep_i == 0 else None)

        if sweep_i == 0:
            # Only the first sweep builds the right environments from
            # scratch. A later sweep starts from the ones the previous
            # backward half-sweep left: it rebuilt right_env, right_ov and
            # pright from the n+1 sentinel down to key 2, each from
            # psi's final tensors of that sweep, with the same
            # _extend_right/_extend_overlap_right calls a fresh build
            # makes, so the forward half-sweep below reads (keys 3..n+1)
            # the same numbers. Only the dangling bra links have other
            # ids, and nothing contracted depends on an id's value.
            right_env = _right_environments(H, psi, bases)
            right_ov = [_all_overlap_right(wk, psi) for wk in penalty_states]
            if charge_penalty is not None:
                pright = _all_right_environments(charge_penalty, psi)
        left_env = {0: (None, None)}
        left_ov = [{0: None} for _ in range(k_states)]
        if charge_penalty is not None:
            pleft = {0: (None, None)}
        for i in range(1, n):
            L, Lbra = left_env[i - 1]
            R, Rbra = right_env[i + 2]
            pen = None
            if charge_penalty is not None:
                pen = (charge_penalty,) + pleft[i - 1] + pright[i + 2]
            projs = _bond_projections(penalty_states, left_ov, right_ov, i)
            energy, theta = _local_ground_state_penalized(
                L, Lbra, R, Rbra, H, psi, i, niter, projs, weight, pen,
                budget=budget, shift=shift, noise=noise,
                lanczos=lanczos)
            bonds.append(energy)
            _apply_local_update(psi, i, theta, cutoff, maxdim, "right",
                                   gram=_DMRG_SPLIT_GRAM)
            left_env[i] = _extend_left(L, Lbra, H, psi, i)
            if bases is not None:
                left_env[i] = bases.turn(psi, i, left_env[i], "left")
            if charge_penalty is not None:
                pleft[i] = _extend_left(pleft[i - 1][0], pleft[i - 1][1],
                                        charge_penalty, psi, i)
            for k, wk in enumerate(penalty_states):
                left_ov[k][i] = _extend_overlap_left(left_ov[k][i - 1], wk, psi, i)

        right_env = {n + 1: (None, None)}
        right_ov = [{n + 1: None} for _ in range(k_states)]
        if charge_penalty is not None:
            pright = {n + 1: (None, None)}
        for i in range(n - 1, 0, -1):
            L, Lbra = left_env[i - 1]
            R, Rbra = right_env[i + 2]
            pen = None
            if charge_penalty is not None:
                pen = (charge_penalty,) + pleft[i - 1] + pright[i + 2]
            projs = _bond_projections(penalty_states, left_ov, right_ov, i)
            energy, theta = _local_ground_state_penalized(
                L, Lbra, R, Rbra, H, psi, i, niter, projs, weight, pen,
                budget=budget, shift=shift, noise=noise,
                lanczos=lanczos)
            bonds.append(energy)
            _apply_local_update(psi, i, theta, cutoff, maxdim, "left",
                                   gram=_DMRG_SPLIT_GRAM)
            right_env[i + 1] = _extend_right(R, Rbra, H, psi, i + 1)
            if bases is not None:
                right_env[i + 1] = bases.turn(psi, i + 1, right_env[i + 1],
                                              "right")
            if charge_penalty is not None:
                pright[i + 1] = _extend_right(pright[i + 2][0],
                                              pright[i + 2][1],
                                              charge_penalty, psi, i + 1)
            for k, wk in enumerate(penalty_states):
                right_ov[k][i + 1] = _extend_overlap_right(right_ov[k][i + 2], wk, psi, i + 1)

        if not quiet:
            print("sweep {}: penalized energy = {}".format(sweep_i, energy))

        schedule.done(bonds)

    return energy
