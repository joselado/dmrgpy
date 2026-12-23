"""Dynamical DMRG: the correction vector as a *variational* minimum
(Jeckelmann, Phys. Rev. B 66, 045114 (2002), cond-mat/0203500), instead of
a globally conjugate-gradient-solved linear system.

What this replaces, and why
---------------------------
`src/dmrgpy/cvm.py` solves

    M |x> = |b>,    M = (H - E0 - omega)^2 + eta^2,   |b> = -eta B|GS>

with a conjugate gradient built out of whole-MPS primitives: every CG
iterate is formed by applying an MPO to an MPS and adding MPS together,
and *each* of those steps compresses the result back down to `cvm_maxm`.
The compression is what breaks it. CG's residual recurrence assumes exact
arithmetic; a lossy projection after every operation puts a floor under
the reachable residual, and past that floor the recurrence does not merely
stall, it diverges -- which is why cvm.py carries `cvm_patience` /
`cvm_blowup` guards and returns the best iterate it happened to visit
rather than the one the loop ended on. Measured on a 16-site Heisenberg
chain at `cvm_maxm=40`, that floor sits at a residual of ~3e-2 against a
requested tolerance of 1e-5.

The variational formulation removes the floor at its source. Jeckelmann's
functional

    W(x) = <x|M|x> - 2 Re <b|x>

has its minimum exactly at M|x> = |b>, with W(x_min) = -<b|x_min>, and
minimizing it *inside* the MPS manifold -- one two-site tensor at a time,
sweeping, exactly as ground-state DMRG minimizes <psi|H|psi> -- means the
truncation is part of the variational ansatz rather than an error injected
after the fact. Each local problem is solved exactly (a small linear solve
on the two-site tensor), so there is no global recurrence to destabilize,
and the sequence of sweeps is monotonically non-increasing in W by
construction.

The value is second-order accurate on top of that: W is stationary at the
minimum, so an O(eps) error in x costs only O(eps^2) in W. Note that
cvm.py's own estimator already inherits this when A = B^dagger -- for that
case -Im<GS|A|x>/pi and -W_min/(pi*eta) are the same number, which is
Jeckelmann's point -- so the accuracy gained here comes from the better
x, not from a different formula applied to the same x.

Scope
-----
`itensor_version="python"` here, and the same sweep on v3 in
`Chain::ddmrg_correction_vector` (mpscpp3/chain_session.h). M is an
operator set (mposet.py): two layers of the uncompressed H, H itself and
the number c^2 + eta^2, never compressed into one MPO. The compressed MPO
of (H-E0-omega)^2 + eta^2 that both backends used before lost positivity
from about 16 sites on a Kondo chain, so W had no minimum there
(docs/known_issue_ddmrg_compressed_operator.md). `cvm.py` keeps its
global CG as the default and for every other backend --
`Many_Body_Chain.cvm_solver` picks between them.

Off-diagonal correlators
------------------------
The variational principle is a statement about a real, bounded-below
quadratic form, which requires |b> to be the same operator on both sides:
it computes <GS|B^dagger (z-H)^-1 B|GS>. `cvm.py` supports a general
<GS|A (z-H)^-1 B|GS>, so this solver is used only when A = B^dagger (the
common case: any `name="XX"`-style diagonal correlator, and every i == j
correlator of a Hermitian operator). `cvm.py` checks and falls back.
"""

from . import backend as bk
from .tensor import ITensor, dag, contract_many
from .mpsalgebra import _fresh_link_copy, inner
from .dmrg import _apply_local_update


def _fresh_copy(chain):
    """The same MPS with every Link index freshly minted.

    Needed because this solver builds overlap environments between the
    ansatz `x` and the right-hand side `b`, and `x` is *initialized from*
    `b`: `dag(x.A(i)) * b.A(i)` on two chains that share Link Index
    objects would auto-contract the link legs as well as the physical one,
    silently collapsing the environment (the same trap `_fresh_link_copy`
    documents for inner()'s bra side)."""
    cls = type(chain)
    out = cls(list(_fresh_link_copy(chain)))
    out.center = chain.center
    return out


def _overlap_left(L, x, b, i):
    """One more site of the left environment <x_{<=i}|b_{<=i}>: free
    indices are (x's right link, b's right link). The environment is
    contracted with b first and then with the bra (makeL! of
    ITensorMPS.jl), d*chi^3, never through the four-link product
    dag(x.A(i)) * b.A(i) (d*chi^4)."""
    if L is None:
        return dag(x.A(i)) * b.A(i)
    return dag(x.A(i)) * (L * b.A(i))


def _overlap_right(R, x, b, i):
    if R is None:
        return dag(x.A(i)) * b.A(i)
    return dag(x.A(i)) * (b.A(i) * R)


def _all_overlap_right(x, b):
    n = x.length()
    env = {n + 1: None}
    for i in range(n, 1, -1):
        env[i] = _overlap_right(env[i + 1], x, b, i)
    return env


def _local_rhs(Lov, Rov, b, i, order_in, shape):
    """The right-hand side |b> projected onto the two-site tangent space
    at bond (i,i+1), flattened in the same axis order `two_site_heff`
    hands back for the ansatz's own two-site tensor.

    Index bookkeeping: `Lov`/`Rov` carry one leg from x and one from b, so
    contracting them against b's two site tensors closes every b link and
    leaves exactly x's own (left link, s_i, s_j, right link) -- the space
    the local solve lives in."""
    pieces = [p for p in (Lov, b.A(i), b.A(i + 1), Rov) if p is not None]
    v = contract_many(pieces)
    return v.transpose_to(order_in).reshape(-1)


def _local_solve(matvec, rhs, x0, tol, maxiter):
    """Conjugate gradient on the *small* two-site system M_eff theta = rhs.

    CG is safe here in a way it is not for cvm.py's global loop: M_eff is
    Hermitian positive definite (it is the projection of
    (H-E0-omega)^2 + eta^2 onto a subspace, which the operator set of
    mposet.py keeps exact) and, crucially, nothing truncates between
    iterations -- these are dense flat arrays, so the residual recurrence
    holds exactly and the usual convergence guarantee applies. Runs on
    whatever namespace the backend is using, so on a device the whole
    local solve stays on the device.

    Returns (theta, stats), stats a dict with the iterations, whether the
    recurrence residual met tol (converged), whether a direction of
    negative curvature p.Mp < 0 was met (negative), and the relative
    recurrence residual at exit (residual) and the smallest curvature
    p.Mp/p.p met (min_curvature)."""
    xp = bk.xp()
    x = x0
    r = rhs - matvec(x)
    p = r
    rs = bk.scalar(xp.vdot(r, r)).real
    b_norm = bk.scalar(xp.vdot(rhs, rhs)).real ** 0.5
    if b_norm == 0.0:
        return xp.zeros_like(rhs), dict(iterations=0, converged=True,
                                        negative=False, residual=0.0,
                                        min_curvature=float("inf"))
    it, negative, converged, qmin = 0, False, False, float("inf")
    for _ in range(maxiter):
        if rs ** 0.5 <= tol * b_norm:
            converged = True
            break
        Ap = matvec(p)
        denom = bk.scalar(xp.vdot(p, Ap)).real
        qmin = min(qmin, denom / bk.scalar(xp.vdot(p, p)).real)
        if denom < 0.0:
            negative = True
        if denom == 0.0:
            break
        alpha = rs / denom
        x = x + alpha * p
        r = r - alpha * Ap
        rs_new = bk.scalar(xp.vdot(r, r)).real
        p = r + (rs_new / rs) * p
        rs = rs_new
        it += 1
    if not converged and rs ** 0.5 <= tol * b_norm:
        converged = True
    return x, dict(iterations=it, converged=converged, negative=negative,
                   residual=rs ** 0.5 / b_norm, min_curvature=qmin)


# The sweeps end when W moved by at most this fraction of itself, or of what
# the truncations of an average half sweep lost.
STOP_W = 1e-6
STOP_LOSS = 0.1


def _settled(sweeps):
    """Whether the last sweep of `sweeps` no longer moved W. W is stationary
    at the solution, so an error eps of x is eps^2 in W, and with a start
    from the neighbouring frequency two sweeps are usually enough. A sweep
    with a local solve at its iteration cap does not count: the next sweep
    goes on from there. The same rule is in Chain::ddmrg_correction_vector
    of v3 and in mpsjulialive/ddmrg.jl."""
    if len(sweeps) < 2 or sweeps[-1]["at_cap"] > 0:
        return False
    W = sweeps[-1]["W"]
    return (abs(W - sweeps[-2]["W"]) <=
            max(STOP_W*abs(W), STOP_LOSS*0.5*abs(sweeps[-1]["loss"])))


def _as_operator_set(op):
    from .mposet import OperatorSet, from_mpo
    return op if isinstance(op, OperatorSet) else from_mpo(op)


def correction_vector(op, b, sweeps_maxdim, nsweeps, cutoff,
                      local_tol=1e-10, local_maxiter=200, x0=None,
                      quiet=True):
    """Minimize W(x) = <x|M|x> - 2 Re<b|x> over MPS of bond dimension at
    most `sweeps_maxdim`, by two-site sweeping, at most `nsweeps` sweeps:
    they end once W no longer moves (_settled).

    `op` is M as an operator set (mposet.OperatorSet), kept as a sum of
    terms that is never compressed, or a single MPO.

    Returns (x, W_min, info). At the minimum M x = b, so W_min = -<b|x>;
    both are returned because the caller wants the *value* (second-order
    accurate) and, for the sum rule and for reporting, the vector. `info`
    has one entry per sweep: W, the number of local solves, those that
    ended at `local_maxiter`, those that met negative curvature, the
    smallest curvature p.Mp/p.p, the largest exit residual, the
    matrix-vector products, the seconds, and "loss": the sum over the
    two-site updates of the sweep of W(after the split) - W(after the
    local solve), the local functional of the two-site tensor before and
    after its truncation. Half of it, over pi*eta and relative to the
    weight, is the certificate cvm.py reports: measured against ED on a
    Kondo chain it is 0.99 to 1.55 times the true relative error of the
    weight below 0.2, and above it at larger errors.

    `x0` optionally seeds the ansatz -- unlike cvm.py's global CG, where
    warm-starting from a neighbouring frequency was measured to be
    actively harmful, a variational sweep can only ever be helped by a
    better starting point: every sweep is non-increasing in W regardless
    of where it starts.
    """
    import time
    op = _as_operator_set(op)
    x = _fresh_copy(x0 if x0 is not None else b)
    n = x.length()
    # Start the ansatz right-canonical so the first left-to-right sweep's
    # environments are the ones the local solve assumes, truncated to
    # sweeps_maxdim from a left-canonical form (b is formed exactly, at
    # the bond dimension of the ground state times that of B), as v3's
    # Chain::ddmrg_correction_vector does.
    x.position(n)
    x.position(1, cutoff=0.0, maxdim=sweeps_maxdim)

    W = None
    sweeps = []
    for _ in range(nsweeps):
        t0 = time.time()
        rec = dict(solves=0, at_cap=0, negative=0, max_residual=0.0,
                   matvecs=0, min_curvature=float("inf"), loss=0.0)
        xp = bk.xp()

        def wloc(matvec, rhs, th):
            # the local functional <th|M|th> - 2 Re<rhs|th>, one product
            return (bk.scalar(xp.vdot(th, matvec(th))).real
                    - 2.0 * bk.scalar(xp.vdot(rhs, th)).real)

        def local(Lenv, Renv, Lov, Rov, i):
            matvec, order_in, shape, xflat = op.two_site_matvec(
                Lenv, Renv, x, i)
            rhs = _local_rhs(Lov, Rov, b, i, order_in, shape)
            theta_flat, st = _local_solve(matvec, rhs, xflat,
                                          local_tol, local_maxiter)
            rec["solves"] += 1
            rec["at_cap"] += int(not st["converged"])
            rec["negative"] += int(st["negative"])
            rec["max_residual"] = max(rec["max_residual"], st["residual"])
            rec["matvecs"] += st["iterations"] + 1
            rec["min_curvature"] = min(rec["min_curvature"],
                                       st["min_curvature"])
            w_sol = wloc(matvec, rhs, theta_flat)
            rec["matvecs"] += 1
            theta = ITensor(tuple(order_in), theta_flat.reshape(shape))
            return theta, (matvec, rhs, order_in, w_sol)

        def lost(i, aux):
            # W of the split two-site tensor against W of the solved one
            matvec, rhs, order_in, w_sol = aux
            tht = (x.A(i) * x.A(i + 1)).transpose_to(order_in).reshape(-1)
            rec["loss"] += wloc(matvec, rhs, tht) - w_sol
            rec["matvecs"] += 1

        right_env = op.right_environments(x)
        right_ov = _all_overlap_right(x, b)
        left_env = {0: (None, None)}
        left_ov = {0: None}
        for i in range(1, n):
            theta, aux = local(left_env[i - 1], right_env[i + 2],
                               left_ov[i - 1], right_ov[i + 2], i)
            _apply_local_update(x, i, theta, cutoff, sweeps_maxdim, "right")
            lost(i, aux)
            left_env[i] = op.extend_left(left_env[i - 1], x, i)
            left_ov[i] = _overlap_left(left_ov[i - 1], x, b, i)

        right_env = {n + 1: (None, None)}
        right_ov = {n + 1: None}
        for i in range(n - 1, 0, -1):
            theta, aux = local(left_env[i - 1], right_env[i + 2],
                               left_ov[i - 1], right_ov[i + 2], i)
            _apply_local_update(x, i, theta, cutoff, sweeps_maxdim, "left")
            lost(i, aux)
            right_env[i + 1] = op.extend_right(right_env[i + 2], x, i + 1)
            right_ov[i + 1] = _overlap_right(right_ov[i + 2], x, b, i + 1)

        W = _functional(op, x, b)
        rec["W"] = W
        rec["seconds"] = time.time() - t0
        sweeps.append(rec)
        if not quiet:
            print("ddmrg sweep: W = %.12g" % W)
        if _settled(sweeps):
            break

    return x, W, sweeps


def _functional(op, x, b):
    """W(x) = <x|M|x> - 2 Re<b|x>, evaluated globally.

    Used as the sweep-to-sweep convergence monitor and as the estimator
    the caller turns into a spectral weight. Computed from whole-MPS
    primitives rather than from the last local bond's value, so it is the
    honest functional of the *whole* returned state."""
    quad = _as_operator_set(op).expect(x).real
    lin = inner(b, x).real
    return quad - 2.0 * lin
