"""Spectrum of a generator from a Krylov space of time-evolved MPS.

Port to this engine of the eigensolver of Westhoff, Moroder, Schollwoeck
and Paeckel, arXiv:2509.07709 (CLIK-MPS), for any generator G given as an
MPO, Hermitian or not: the slowest-decaying eigenvalues of G, those of
largest real part. For a Hamiltonian, G = -H and they are the lowest
energies; for a Lindbladian, G = L and they are the steady state and the
slowest modes.

The Krylov space is not built from powers of G but from snapshots of two
time evolutions, rho(m) = exp(G z m) rho(0), m = 0..nk-1:

  * a real contour, z = dt, from one random start, which resolves the
    slowest mode, and
  * a complex contour, z = dt exp(-i alpha), from a second random start.
    Along it mode k decays at the rate
        xi_k = -Re(lambda_k) cos(alpha) - Im(lambda_k) sin(alpha),
    so modes with Im(lambda_k) > 0 decay slower and stay in the space long
    enough to be resolved. Above an angle alpha_max, set by the bulk of the
    spectrum, some mode overtakes the slowest one and the branch is
    useless; `probe_alpha_max` estimates it, and the default angle is a
    quarter of it.

Each evolution step is one tdvp_step with dt -> i z (tdvp_step applies
exp(-i dt M), and the MPO passed is G itself, so -i (i z) G = z G). The
exponentiator is decided once for G (Lanczos when G is Hermitian, Arnoldi
otherwise). Every snapshot is stored normalized: the span does not
change, and the norms of exp(G z m) would otherwise overflow or underflow.

The projection: with M_ij = <rho_i|rho_j> and G_ij = <rho_i|G|rho_j>, M is
diagonalized, directions below gram_tol times its largest eigenvalue are
dropped, X = U S^{-1/2} spans the rest orthonormally, and the small
non-Hermitian G_eff = X^dag G X is diagonalized. An eigenvector is the
coefficient list c = X R over the stored states and is never summed into
one MPS: overlaps and expectation values are read off matrix elements.
X amplifies the error of every G_ij by 1/S, so gram_tol also sets how
accurate the eigenvalues can be.

The matrix elements are grown one snapshot at a time (Section II.5 of the
paper): a new snapshot costs one overlap and two elements of G with each
stored state, linear work per step, and nothing is recomputed when the
second branch is added.

Convergence is judged as in the paper, by tracking the spectrum. The
eigenvalues are solved a second time on the space without the last
snapshot of each branch, which only restricts the matrices already
computed (Appendix G), and the change of each eigenvalue is its
convergence estimate. A converged mode does not move; an unconverged one
does. It orders the modes by convergence correctly but is not an error
bar: on 6-site chains against ED it was 3 to 40 times smaller than the
true error of the eigenvalue.

The residual of an eigenpair, ||G r - lambda r|| with ||r|| = 1, is
available on request (exact_residuals=True). It is c^dag (W - lambda G^dag
- conj(lambda) G + |lambda|^2 M) c with W_ij = <rho_i|G^dag G|rho_j> over
every pair, through the MPO of G^dag G, whose bond dimension is the square
of G's; that makes it the costliest part of a run, which is why the paper
uses <<rho|L^dag L|rho>> only for the steady-state error bound. It is also
a difference of numbers of order ||G||^2, so it resolves the residual only
down to about 1e-8 of the operator scale, and on v3, where the product
G^dag G is truncated, it was off by 6% to 40% on 10 to 16 spins. Where the
chain takes the random sketch (sketch=True) each residual is instead the
norm of one sketched sum of the terms c_i G|rho_i> and -lambda c_i|rho_i>
(sketched_residuals), capped at RESIDUAL_RANK times maxdim.

Device: the overlaps go through mpsalgebra.inner, on the active array
backend; the 2nk x 2nk algebra is host work, as in task.py.
"""

import numpy as np

from . import backend as bk
from .mpsalgebra import (BatchedBras, _bond_dims, inner, mpo_arrays_device,
                         mpo_dagger, mpo_is_hermitian, nmultMPO, randomMPS,
                         sum as mps_sum)
from .gse import global_subspace_expand
from .tdvp import tdvp_step


def _scalar(x):
    return complex(bk.to_host(x)) if not isinstance(x, complex) else x


def mpo_product(A, B):
    """The MPO of the operator product A B (B acts first), exact.
    nmultMPO(X, prime(Y)) followed by mapPrime(2, 1) is Y X (X acts
    first), measured against MPS applications, hence the swap."""
    out = nmultMPO(B, A.copy().prime(), cutoff=0.0, maxdim=None)
    out.mapPrime(2, 1)
    return out


# _step takes the energy <G> of the state out of G when |z| times it is above
# this, and puts exp(z <G>) back in the log-norm: the norm of exp(z G) leaves
# the range of a double near 700. Below it the step is the one under G.
SHIFT_ABOVE = 100.0


def _step(psi, G, z, cutoff, maxdim, niter, hermitian, one_site=False,
          substeps=1, project=None, expand=False):
    """exp(G z)|psi>, normalized, and the log of the norm it had, as
    `substeps` TDVP steps of z/substeps (see krylov_spectrum for why a
    strongly dissipative G needs more than one). expand=True expands the
    state before every one of them (_GSE_STEPS).
    one_site=True is one-site TDVP after a global subspace expansion of
    every step, the pairing of the paper; otherwise two-site TDVP.

    one_site=True is experimental and off everywhere, for two measured
    reasons. First, on a generator with a conserved charge it leaks out of
    the sector. The expansion makes bonds wider than the state's rank, and
    the one-site sweep splits each evolved tensor with a QR, which is not
    rank revealing: it completes the bond basis with arbitrary vectors that
    mix charges, and the evolution then flows into them. On the seeded
    3-site Bose-Hubbard Lindbladian the charge variance grows from 1.6e-5
    after one step to 4.9e-4 after five, and stays at 1e-15 with a
    rank-revealing split instead. Second, even without the leak it is far
    less accurate there: against a 20 times finer two-site reference, the
    traceless branch is 5e-3, 4e-2, 0.23, 0.50 and 0.70 off over five
    steps of dt=0.5, against 6e-6 to 1.6e-3 for two-site TDVP, because its
    trace error grows to 0.99. It is not faster either on the 5-site case
    (90 to 137 s per step against 73 to 144 s, on a loaded machine), since
    the expansion itself is costly. The paper avoids the leak with
    block-sparse U(1) symmetries; see docs/clik_mps_lindblad_plan.md,
    "Status 2026-10-30" and "Night of 2026-10-30"."""
    if project is not None: # a state of a sector, see krylov_spectrum
        lognorm = 0.0
        for _ in range(substeps):
            psi, part = _step(psi, G, z / substeps, cutoff, maxdim, niter,
                              hermitian, one_site, expand=expand)
            lognorm += part
            psi = project(psi)
            psi.normalize()
        return psi, lognorm
    if substeps > 1:
        lognorm = 0.0
        for _ in range(substeps):
            psi, part = _step(psi, G, z / substeps, cutoff, maxdim, niter,
                              hermitian, one_site, expand=expand)
            lognorm += part
        return psi, lognorm
    if expand and not one_site:
        psi = _expanded(psi, G, cutoff, maxdim)
    e = (complex(_scalar(inner(psi, G, psi))).real
         / complex(_scalar(inner(psi, psi))).real)
    shift = e if abs(z * e) > SHIFT_ABOVE else 0.0
    if one_site:
        with bk.pad_bonds_suspended():
            psi = global_subspace_expand(G, psi, _GSE_ORDER, cutoff,
                                         maxdim=maxdim, bond_maxdim=maxdim,
                                         route="CLIK-MPS")
            out = tdvp_step(psi.copy(), G, 1j * z, cutoff=cutoff,
                            maxdim=maxdim, niter=niter, num_center=1,
                            hermitian=hermitian, shift=shift)
    else:
        out = tdvp_step(psi.copy(), G, 1j * z, cutoff=cutoff, maxdim=maxdim,
                        niter=niter, hermitian=hermitian, shift=shift)
    nrm = float(np.sqrt(abs(_scalar(inner(out, out)))))
    out.normalize()
    return out, np.log(nrm) + np.real(z) * shift


# Steps of each branch preceded by a global subspace expansion, and its
# Krylov order. Two-site TDVP cannot move a product state under terms that
# couple next-nearest neighbors, which on the doubled chain of a
# Lindbladian is every hopping and every dissipator: the projected
# generator is then diagonal, and a seeded product start never moved
# (two eigenvalues, residual 10, on the 5-site Bose-Hubbard check).
# Expanding with G|psi> and G^2|psi> first gives the bonds the directions
# those terms need; after a few steps two-site TDVP grows them itself.
# A snapshot made of several TDVP steps has the expansion before each of
# them: one alone reaches two applications of G, and the rest of a long
# snapshot then ran in a space too small, with the same error at any number
# of sub-steps. On 4 seeded fermions with hopping jumps the first snapshot
# lost 0.024 of its trace with 4 sub-steps and with 64, and the call raised.
_GSE_STEPS = 3
_GSE_ORDER = 3


def _expanded(psi, G, cutoff, maxdim):
    """psi with the global subspace expansion of the first steps"""
    with bk.pad_bonds_suspended(), np.errstate(over="warn", invalid="warn"):
        return global_subspace_expand(G, psi, _GSE_ORDER, cutoff,
                                      maxdim=maxdim, bond_maxdim=maxdim,
                                      route="CLIK-MPS")


def evolve_branch(G, psi0, z, nk, cutoff, maxdim, niter=50, hermitian=None,
                  one_site=False, deflate=None, substeps=1, meter=None,
                  bounded=False, growth_bound=None, project=None):
    """(states, substeps): nk normalized snapshots exp(G z m)|psi0>,
    m = 0..nk-1, with a global subspace expansion before each TDVP step of
    the first _GSE_STEPS ones (of all for one_site=True), and the number
    of TDVP steps per snapshot it ended with.

    `deflate`, an MPS d with <d|G = 0, is projected out after every step:
    the exact evolution keeps <d|psi> where it started, and TDVP does not
    (see krylov_spectrum). `meter`, another such left zero mode with
    <meter|psi0> != 0, makes the step adaptive: the exact flow conserves
    <meter|psi>, so a step that changes it grossly, or grows the norm in
    a way the exact flow cannot, is rejected, and the branch starts over
    with twice the sub-steps (see _growth, _step_accepted and
    _branch_attempt). bounded=True, for a G whose spectrum has Re <= 0
    (a Lindbladian, where a left steady state exists), applies the norm
    growth and overflow tests without a meter, as on the traceless
    branch. A step that overflows inside the sweep (a LinAlgError or a
    floating-point overflow) counts as rejected. `growth_bound` is the
    largest log-norm the exact flow can gain, (1/2) ln D for a Lindbladian
    on a Hilbert space of dimension D; it holds for real z only and is
    ignored otherwise."""
    if hermitian is None:
        hermitian = mpo_is_hermitian(G)
    gated = meter is not None or bounded
    if np.imag(z) != 0:
        growth_bound = None
    while True:
        grown = []
        states = _branch_attempt(G, psi0, z, nk, cutoff, maxdim, niter,
                                 hermitian, one_site, deflate, substeps,
                                 meter, gated, growth_bound, grown, project)
        if states is not None:
            _warn_takeover(grown, z)
            return states, substeps
        if substeps >= _MAX_SUBSTEPS:
            raise RuntimeError(
                "krylov_spectrum: a step of |z|=%.3g is still unstable with "
                "%d TDVP sub-steps; reduce dt" % (abs(z), substeps))
        substeps *= 2


def _branch_attempt(G, psi0, z, nk, cutoff, maxdim, niter, hermitian,
                    one_site, deflate, substeps, meter, gated, bound=None,
                    grown=None, project=None):
    """One run of evolve_branch at a fixed sub-step count: the
    snapshots, or None at the first rejected step. A rejection restarts
    the whole branch, so that no snapshot taken at a count found unstable
    stays in the Krylov space: on the seeded 5-site Bose-Hubbard
    Lindbladian the first step at one sub-step passed the gate (trace off
    by 6e-3 of ||1_q||, the state already 3e-4 out of the sector) and only
    the second failed (log-norm 16.8). Instabilities show up within the
    first snapshots, so the restarts are cheap."""
    psi = psi0.copy()
    psi.normalize()
    states = [psi]
    total = 0.0   # log-norm gained since the start of the branch
    for m in range(nk - 1):
        expand = m < _GSE_STEPS
        if not gated:
            psi, _ = _step(psi, G, z, cutoff, maxdim, niter, hermitian,
                           one_site, substeps, project, expand)
        else:
            try:
                with np.errstate(over="raise", invalid="raise"):
                    new, lognorm = _step(psi, G, z, cutoff, maxdim, niter,
                                         hermitian, one_site, substeps,
                                         project, expand)
                    verdict = _growth(lognorm, total, bound)
                    if verdict == "redo":
                        new, again = _step(psi, G, z, cutoff, maxdim, niter,
                                           hermitian, one_site, 2 * substeps,
                                           project, expand)
                        if not abs(again - lognorm) <= _GROWTH_REPEAT * lognorm:
                            verdict = "reject"
                        lognorm = again
            except (np.linalg.LinAlgError, FloatingPointError):
                return None   # overflowed inside the sweep
            if verdict == "reject" or not _step_accepted(meter, psi, new,
                                                         lognorm):
                return None
            if verdict == "redo" and grown is not None:
                grown.append(lognorm)
            total += lognorm
            psi = new
        if deflate is not None:
            psi = _deflated(psi, deflate, cutoff, maxdim)
            psi.normalize()
        states.append(psi)
    return states


# The adaptive step of evolve_branch. A step is rejected when its norm
# growth is not that of the exact flow (see _growth), when it overflows,
# or when it moves <meter|psi> by
# more than _METER_TOL times ||meter||, the component of the normalized
# state along the unit vector of the meter. Measured on the seeded 5-site
# Bose-Hubbard Lindbladian at dt=0.5: one step of 0.5 grew the log-norm by
# 16.8 at the second snapshot, while five steps of 0.1 kept it below 0.2
# and moved the trace by at most 1.3e-3 of ||1_q||.
#
# The growth test. exp(L t) is trace preserving and completely positive
# for every t > 0, so it contracts the trace norm of any X, Hermitian or
# not, traceless or not, and ||exp(L t) X||_2 <= ||exp(L t) X||_1 <=
# ||X||_1 <= sqrt(D) ||X||_2. The log-norm of a normalized vector then
# gains at most (1/2) ln D, in one step and in all steps together, with
# D = <<1|1>> the dimension of the Hilbert space (of the sector, for a
# start in it). The bound is reached: the identity under strong decay to
# a pure state gains exactly that. A step or a branch above it is wrong
# for certain. On the complex contour none of this holds: exp(L z) is not
# a quantum channel, a mode with Im(lambda) tan(alpha) > -Re(lambda)
# grows at every step, and the only bound is |z| times the largest
# eigenvalue of the Hermitian part of exp(-i alpha) L (the driven 4-site
# XXZ chain at dt=2, alpha=0.8 gains 2.70 against (1/2) ln 16 = 1.39).
# There, and below the bound, a growth above e^_GROWTH_TOL is redone at
# twice the sub-steps: the growth of the exact flow does not depend on
# the count, and the unstable backward step of TDVP does (48.4, 5.4 and
# 0.27 at 1, 2 and 4 sub-steps on the stiff 3-site Bose-Hubbard case,
# against 2.74282 at 4 and at 8 on the seeded 3-site case at dt=2,
# alpha=pi/8, where the coherence between the 2-boson ket and the full
# bra, an eigenmode with Re(lambda z) = 3.98305, takes over the complex
# branch). It is rejected unless the two agree to _GROWTH_REPEAT of it.
# _GROWTH_TOL only decides when that check is paid for.
#
# The trace test is a gross-error test, in
# units of the state norm, because truncation also moves the trace and no
# sub-step removes that: measured against the trace itself, a random start
# on a truncated 6-site XXZ chain was rejected at every count up to 64.
_METER_TOL = 1e-2
_GROWTH_TOL = 1.0
_GROWTH_REPEAT = 0.1
_MAX_SUBSTEPS = 64


# A complex branch that accepts this many steps above e^_GROWTH_TOL is
# taken over by one mode of G with Re(lambda z) > _GROWTH_TOL: it grows
# by the same factor at every step and crowds every other direction out
# of the later snapshots. On the seeded 3-site Bose-Hubbard Lindbladian
# at dt=2 the coherence between the 2-boson ket and the full bra, an
# eigenmode outside the sector with Re(lambda z) = 3.98305, filled
# snapshots 7 to 19, and the fifth level came out 0.25 off ED.
_TAKEOVER_STEPS = 3


def _warn_takeover(grown, z):
    """Warn when a complex branch was taken over by one growing mode
    (see _TAKEOVER_STEPS); `grown` holds the log-norms of the accepted
    steps above e^_GROWTH_TOL."""
    if np.imag(z) == 0 or len(grown) < _TAKEOVER_STEPS:
        return
    import warnings
    warnings.warn(
        "krylov_spectrum: %d steps of the complex branch grew the norm by "
        "more than e^%g each (up to e^%.3g): one mode of G with "
        "Re(lambda z) > %g takes over its snapshots, so the levels found "
        "after the first few can be off; a smaller dt or another alpha "
        "keeps it out" % (len(grown), _GROWTH_TOL, max(grown), _GROWTH_TOL),
        RuntimeWarning, stacklevel=3)


def _growth(lognorm, total, bound):
    """What the log-norm gained by one step asks for, `total` being what
    the branch gained before it and `bound` the most the exact flow can
    gain (None: unknown): "reject" above the bound, "redo" above
    _GROWTH_TOL, None otherwise. The bound is given the slack of the
    trace test."""
    if not np.isfinite(lognorm):
        return "reject"
    if bound is not None and (max(lognorm, total + lognorm)
                              > bound + np.log1p(_METER_TOL)):
        return "reject"
    return "redo" if lognorm > _GROWTH_TOL else None


def _step_accepted(meter, old, new, lognorm):
    """Whether a step from `old` to `new` (both normalized, the norm of
    the unnormalized result being e^lognorm) stayed finite and, with a
    meter, kept <meter|psi>. The norm growth is judged by _growth."""
    if not np.isfinite(lognorm):
        return False
    if meter is None:
        return True
    before = _scalar(inner(meter, old))
    after = _scalar(inner(meter, new)) * np.exp(lognorm)
    scale = np.sqrt(abs(_scalar(inner(meter, meter))))
    return abs(after - before) <= _METER_TOL * scale


def probe_alpha_max(G, psi0, lam0, dt, cutoff, maxdim, nsteps=8,
                    angles=None, niter=50, hermitian=None, one_site=False,
                    substeps=1, project=None, expand=False):
    """The first angle of the increasing grid `angles` at which the
    complex contour stops being stable, or pi/2 if none does (the paper's
    Algorithm 3), found by bisection.

    Along z = dt exp(-i a), the log-norm of exp(G z m)|psi0> is shifted by
    Re(lam0 z m), lam0 the slowest eigenvalue found on the real contour, so
    that the slowest mode stays at a constant shifted norm. In a stable
    run every other mode decays and the shifted log-norm settles from
    below; once a bulk mode overtakes it, the shifted log-norm grows. The
    angle is taken as unstable when the mean shifted increment over the
    second half of the nsteps steps is positive. This is a heuristic, as in
    the paper: a short window can miss a slowly overtaking mode, which is
    why the default angle is a quarter of what this returns.

    expand=True expands the first _GSE_STEPS steps as evolve_branch does. A
    product start needs it: without it the state does not move under the
    terms of a Lindbladian, its norm does not grow, and every angle passes.
    On 4 fermions with number-conserving jumps the angle came out as 0.34
    against 0.05, a mode with Im(lambda) = 10 |Re(lambda)| filled the complex
    branch, and the slowest mode was missed.

    For a Hermitian generator every Im(lambda) vanishes, nothing overtakes,
    and pi/2 comes back; the angle then only scales the damping, and
    krylov_spectrum does not call this at all."""
    if hermitian is None:
        hermitian = mpo_is_hermitian(G)
    if angles is None:
        angles = np.pi / 2 * np.arange(1, 8) / 8.0

    def unstable(a):
        z = dt * np.exp(-1j * a)
        psi = psi0.copy()
        psi.normalize()
        increments = []
        for m in range(nsteps):
            psi, lognorm = _step(psi, G, z, cutoff, maxdim, niter, hermitian,
                                 one_site, substeps, project,
                                 expand and m < _GSE_STEPS)
            increments.append(lognorm - (lam0 * z).real)
        return np.mean(increments[nsteps // 2:]) > 0.0

    # Bisection for the first unstable angle. For each mode, xi_k - xi_0 is
    # A cos(a) + B sin(a) with A > 0, which changes sign at most once on
    # (0, pi/2), so once some mode overtakes it stays ahead at every larger
    # angle. The smallest angle is tried first, since it is already
    # unstable on some chains (the driven 4-site XXZ chain), and the rest
    # of the grid is bisected: 1 to 4 probes on the default grid. The scan
    # this replaces ran all 7 (56 evolution steps) whenever every angle
    # was stable, as on the 3-site Bose-Hubbard Lindbladian, more than the
    # two branches together at nk=20.
    if len(angles) == 0 or unstable(angles[0]):
        return float(angles[0]) if len(angles) else np.pi / 2
    lo, hi = 1, len(angles)
    while lo < hi:
        mid = (lo + hi) // 2
        if unstable(angles[mid]):
            hi = mid
        else:
            lo = mid + 1
    return float(angles[lo]) if lo < len(angles) else np.pi / 2


def _deflated(psi, d, cutoff=0.0, maxdim=None):
    """psi - (<d|psi>/<d|d>) d, compressed to cutoff/maxdim, or psi
    itself when that component is already below 1e-14 of it (a seeded
    traceless start)."""
    c = _scalar(inner(d, psi)) / _scalar(inner(d, d))
    if abs(c) * np.sqrt(abs(_scalar(inner(d, d)))) <= (
            1e-14 * np.sqrt(abs(_scalar(inner(psi, psi))))):
        return psi
    return mps_sum(psi, (-c) * d, cutoff=cutoff, maxdim=maxdim)


class KrylovMatrices:
    """The stored states with M_ij = <rho_i|rho_j> and G_ij =
    <rho_i|G|rho_j>, grown one state at a time.

    A new state psi gets its column from batched sweeps over every stored
    state as a bra (mpsalgebra.BatchedBras): <rho_i|psi>, <rho_i|G|psi>,
    and its row as <psi|G|rho_i> = conj(<rho_i|G^dag|psi>), or as the
    conjugate of the column when G is Hermitian. That is three sweeps per
    state (two for a Hermitian G) instead of three inner() calls per pair,
    the same arithmetic with far fewer Python-level contractions. The
    bras go through the sweep in chunks of at most _CHUNK_ENTRIES entries
    of the largest intermediate, so memory stays bounded at large chi."""

    _CHUNK_ENTRIES = 2 ** 23

    def __init__(self, G, hermitian=None):
        self.G = G
        self.hermitian = (mpo_is_hermitian(G) if hermitian is None
                          else hermitian)
        self._Wa = mpo_arrays_device(G)
        self._Wd = None if self.hermitian else mpo_arrays_device(mpo_dagger(G))
        self.states = []
        self.M = np.zeros((0, 0), dtype=complex)
        self.Gm = np.zeros((0, 0), dtype=complex)

    def _chunks(self, psi):
        """The stored states split into groups whose batched sweep keeps
        its largest intermediate under _CHUNK_ENTRIES entries."""
        chi = max(_bond_dims(psi).values(), default=1)
        chi_b = max((max(_bond_dims(r).values(), default=1)
                     for r in self.states), default=1)
        w = max(a.shape[0] * a.shape[1] for a in self._Wa)
        per_bra = max(chi * chi_b * w * max(a.shape[2] for a in self._Wa), 1)
        size = max(1, self._CHUNK_ENTRIES // per_bra)
        return [self.states[i:i + size]
                for i in range(0, len(self.states), size)]

    def add(self, psi):
        n = len(self.states)
        self.states.append(psi)
        col_M, col_G, row_G = [], [], []
        for chunk in self._chunks(psi):
            k = len(chunk)
            if bk.is_device():
                # A device backend compiles every array operation once per
                # shape, and a batch that grows by one bra per snapshot
                # never repeats one: 2518 compiles, 87 s of a 6-site JAX
                # run. Padding the batch to a power of two with copies of
                # its first bra (their numbers are dropped) repeats them.
                chunk = chunk + [chunk[0]] * ((1 << (k - 1).bit_length()) - k)
            bb = BatchedBras(chunk)
            col_M.append(bb.overlaps(psi)[:k])
            col_G.append(bb.sandwiches(self._Wa, psi)[:k])
            if not self.hermitian:
                row_G.append(np.conj(bb.sandwiches(self._Wd, psi))[:k])
        col_M = np.concatenate(col_M)
        col_G = np.concatenate(col_G)
        row_G = np.conj(col_G) if self.hermitian else np.concatenate(row_G)
        M = np.zeros((n + 1, n + 1), dtype=complex)
        Gm = np.zeros((n + 1, n + 1), dtype=complex)
        M[:n, :n] = self.M
        Gm[:n, :n] = self.Gm
        M[:, n] = col_M
        M[n, :n] = np.conj(col_M[:n])
        Gm[:, n] = col_G
        Gm[n, :n] = row_G[:n]
        self.M, self.Gm = M, Gm


def matrix_elements(states, A=None):
    """<rho_i|A|rho_j> over the stored states (A=None: the overlaps)."""
    n = len(states)
    out = np.zeros((n, n), dtype=complex)
    for i in range(n):
        for j in range(n):
            if A is None:
                if j < i:
                    out[i, j] = np.conj(out[j, i])
                    continue
                out[i, j] = _scalar(inner(states[i], states[j]))
            else:
                out[i, j] = _scalar(inner(states[i], A, states[j]))
    return out


def project(M, Gm, gram_tol):
    """Eigenvalues of G on the span, sorted by decreasing real part, and
    their coefficient vectors over the stored states (columns with
    c^dag M c = 1)."""
    M = (M + M.conj().T) / 2
    s, U = np.linalg.eigh(M)
    keep = s > gram_tol * s.max()
    X = U[:, keep] / np.sqrt(s[keep])
    Geff = X.conj().T @ Gm @ X
    lam, R = np.linalg.eig(Geff)
    order = np.argsort(-lam.real, kind="stable")
    return lam[order], X @ R[:, order], int(keep.sum())


def eigenvalue_changes(lam, M, Gm, keep, gram_tol):
    """For each eigenvalue, the distance to the nearest eigenvalue of the
    space restricted to the states `keep`: the paper's tracking of the
    spectrum, with no new matrix element."""
    sub = project(M[np.ix_(keep, keep)], Gm[np.ix_(keep, keep)], gram_tol)[0]
    return np.array([np.min(np.abs(sub - l)) for l in lam])


RESIDUAL_RANK = 4  # the sketched residual keeps at most this many times
# the bond dimension of the Krylov states: the residual of a Ritz vector is
# the part of G r outside their span and needs more. On 16 spins with
# all-to-all couplings at maxdim 32 ("python", 37 levels) a cap of 4
# maxdim left the residuals 0.05% low, 2 maxdim 2% low in less than half
# the time and maxdim alone 16% low; with no cap the sketch took the whole
# rank of the Hilbert space. On v3 the cap of 4 maxdim gave the uncapped
# values to 2e-4, where the truncated product G^dag G left the smallest
# residual 6% low. The times are in docs/development.md 4.17


def sketched_residuals(lam, C, M, G, states, maxdim=None):
    """||G r - lambda r|| for each normalized eigenvector r = sum c_i rho_i,
    each as the norm of one sum of the terms c_i G|rho_i> and
    -lambda c_i |rho_i> by the random sketch (sketch.py), compressed to the
    weight implicit.RESIDUAL_WEIGHT shared by the bonds, as the residual of
    a linear solve, at bond dimension at most maxdim (None: no cap). The
    MPO of G^dag G is never formed, and the norm has no floor near 1e-8 of
    ||G||^2, since nothing cancels. It is a lower bound, low by the weight
    the cap drops (see RESIDUAL_RANK). None when the sketch does not take
    these states. The states and G are converted to arrays once, and the
    first sweep of the sketch, which reads no coefficient, runs once for
    all the eigenvectors (mpsalgebra.sketched_sum_norms)."""
    from .mpsalgebra import sketchable, sketched_sum_norms
    from .implicit import RESIDUAL_WEIGHT
    n = states[0].length()
    terms = []
    for x in states:
        terms += [(1.0, G, x), (1.0, None, x)]
    if not sketchable(terms):
        return None
    lists = []
    for k in range(len(lam)):
        lists.append([])
        for ci in C[:, k]:
            lists[-1] += [complex(ci), complex(-lam[k] * ci)]
    norms = sketched_sum_norms(terms, lists, cutoff=RESIDUAL_WEIGHT / (n - 1),
                               maxdim=maxdim)
    return np.array([nr / np.sqrt(max(np.real(np.vdot(C[:, k], M @ C[:, k])),
                                      1e-300))
                     for k, nr in enumerate(norms)])


def residuals(lam, C, M, Gm, W):
    """||G r - lambda r|| for each normalized eigenvector r = sum c_i rho_i;
    see the module docstring for its floor."""
    out = []
    for k in range(len(lam)):
        c = C[:, k]
        l = lam[k]
        Q = W - l * Gm.conj().T - np.conj(l) * Gm + abs(l) ** 2 * M
        out.append(np.sqrt(max(np.real(np.vdot(c, Q @ c)), 0.0)))
    return np.array(out)


class KrylovSpectrum:
    """What krylov_spectrum returns: the eigenvalues, their residuals, and
    the stored states with the matrix elements, so that an expectation value
    in each eigenvector costs one more matrix of overlaps."""

    def __init__(self, lam, C, res, states, M, ndim, alpha, changes=None):
        self.eigenvalues = lam
        self.coefficients = C
        self.residuals = res      # None unless exact_residuals=True
        self.changes = changes    # the tracking estimate, always there
        self.states = states
        self.M = M
        self.ndim = ndim    # Krylov dimension kept after deflation
        self.alpha = alpha  # contour angle used
        self.substeps = 1   # TDVP steps per snapshot, set by krylov_spectrum
        self.sector_deflation = False   # set by Chain.krylov_spectrum
        self.generator = None   # G, set by krylov_spectrum
        self.rank = None        # the cap of the sketched residuals, or None

    def exact_residuals(self, k):
        """||G r - lambda r|| of the normalized eigenvectors k (indices),
        each from one random sketch (sketched_residuals), or None where the
        chain does not take the sketch."""
        if self.residuals is not None:
            return self.residuals[k]
        if self.rank is None or len(k) == 0:
            return None
        return sketched_residuals(self.eigenvalues[k], self.coefficients[:, k],
                                  self.M, self.generator, self.states,
                                  maxdim=self.rank)

    def expectation(self, A, k):
        """<r_k|A|r_k>/<r_k|r_k> for an MPO A."""
        c = self.coefficients[:, k]
        Am = matrix_elements(self.states, A)
        return np.vdot(c, Am @ c) / np.vdot(c, self.M @ c)


def krylov_spectrum(G, sites, nk=20, dt=0.5, alpha=None, maxdim=64,
                    cutoff=1e-10, gram_tol=1e-12, seed=0, start_maxdim=10,
                    niter=50, starts=None, exact_residuals=False,
                    one_site=False, deflate=None, substeps=1, sketch=False,
                    onto=None):
    """The slowest eigenvalues of the MPO G (largest real part first) from
    the two-branch Krylov space described in the module docstring.

    nk snapshots per branch, time step dt, contour angle alpha of the
    second branch (None: a quarter of probe_alpha_max; 0 puts it on the
    real contour too, from its own random start), maxdim and
    cutoff for the TDVP evolution, gram_tol the relative deflation
    threshold of the Gram matrix, seed for the two random starts. `starts`,
    a pair of MPS, replaces the two random starts (real branch first): the
    way to keep the space inside one sector of a conserved quantity of G.
    exact_residuals=True adds ||G r - lambda r|| for every eigenvector (see
    the module docstring for its cost); sketch=True reads each one off a
    random sketch instead (sketched_residuals), at bond dimension at most
    RESIDUAL_RANK times maxdim, with no MPO of G^dag G. `deflate`, an MPS
    d, takes the
    component along d out of the second start, psi_u - (<d|psi_u>/<d|d>) d,
    at the cost of dim(d) more bond on that start, and again after every
    step of that branch. For a Lindbladian d is a left steady state, the
    identity |1>> or the identity of the start's sector, so the second
    branch is traceless, as in the paper: exp(L z) conserves the trace,
    the branch then never contains the steady state, and its snapshots go
    to the slowest decaying modes instead. On a driven 4-site XXZ chain
    the traceless start took the gap mode from 2.2e-4 to 8.9e-5 off ED at
    the Lindblad defaults. The projection after every step is needed
    because TDVP does not conserve the trace: on the seeded 4-site
    Bose-Hubbard Lindbladian at dt=0.5 the in-sector trace of the
    normalized snapshots grew to 1.1 without it, so the branch ended as
    mostly steady state, and with it each of the slowest eight
    eigenvalues came closer to ED, by factors 1.1 to 10 (1.3e-4 to 2.2e-5
    for one member of the slowest pair).

    `substeps` TDVP steps make each snapshot step. The snapshot spacing dt
    sets how well the Krylov space is conditioned, and nothing more; the
    integrator needs its own step once G is strongly dissipative. Two-site
    TDVP evolves each bond backward, by exp(-tau G_eff), and on fast-decaying
    directions that amplifies every truncation and Krylov error by up to
    exp(tau R), R the largest local decay rate. On the seeded 5-site
    Bose-Hubbard Lindbladian (4 bosons, rates near 100) one step of 0.5
    grew the norm by e^16.8 at the second snapshot and left the particle
    sector entirely, while five steps of 0.1 stayed bounded. With
    `deflate`, the real branch is metered (evolve_branch's `meter`) and
    doubles `substeps` until its steps keep the trace; the complex branch
    and the angle probe then use the same count, returned as
    KrylovSpectrum.substeps. The norm growth of a real branch is tested
    against (1/2) ln <d|d>, so `deflate` must be the identity itself, not
    a multiple of it, of a space that contains both starts.

    The defaults are measured, on 6-site chains against ED with the
    hopping as the unit. A small dt makes consecutive imaginary-time
    snapshots nearly parallel, and deflation then removes most of them:
    at dt=0.1 the lowest levels were off by 1e-3 or more, at dt=0.6 with
    nk=24 and gram_tol=1e-12 by 2e-12 to 5e-9 (Heisenberg) and 5e-7 to
    8e-6 (asymmetric hopping). At equal Krylov size the contour angle
    changed nothing measurable on those Hamiltonian chains; its gain in
    the paper is for Lindbladian modes that oscillate strongly next to
    their decay.

    onto(psi) puts a state back in a conserved sector after every step.
    The evolution is in imaginary time, so a rounding error in a sector
    whose levels lie higher would grow past the state."""
    if nk < 1:
        raise ValueError("krylov_spectrum: nk must be at least 1, got %r" % (nk,))
    if dt <= 0:
        raise ValueError("krylov_spectrum: dt must be positive, got %r" % (dt,))
    rng = np.random.default_rng(seed)
    herm = mpo_is_hermitian(G)
    m0 = max(1, min(int(maxdim), int(start_maxdim)))
    if starts is None:
        psi_p = randomMPS(sites, m0, rng=rng)
        psi_u = randomMPS(sites, m0, rng=rng)
    else:
        psi_p, psi_u = starts
    if deflate is not None:
        psi_u = _deflated(psi_u, deflate)
    km = KrylovMatrices(G, herm)
    meter = None
    if deflate is not None and abs(_scalar(inner(deflate, psi_p))) > 1e-8 * (
            np.sqrt(abs(_scalar(inner(deflate, deflate))
                        * _scalar(inner(psi_p, psi_p))))):
        meter = deflate
    # (1/2) ln D, D = <<1|1>>: see the comment above _GROWTH_TOL
    bound = (None if deflate is None
             else 0.5 * np.log(abs(_scalar(inner(deflate, deflate)))))
    states, substeps = evolve_branch(G, psi_p, dt, nk, cutoff, maxdim, niter,
                                     herm, one_site, substeps=substeps,
                                     meter=meter, bounded=deflate is not None,
                                     growth_bound=bound, project=onto)
    for psi in states:
        km.add(psi)
    if alpha is None and herm:
        # Every Im(lambda) of a Hermitian G vanishes, so alpha_max is pi/2
        # exactly; the probe would spend 7 x 8 evolution steps, more than
        # both branches together at nk=20, to say so.
        alpha = 0.25 * np.pi / 2
    elif alpha is None:
        lam0 = project(km.M, km.Gm, gram_tol)[0][0]
        alpha = 0.25 * probe_alpha_max(G, psi_u, lam0, dt, cutoff, maxdim,
                                       niter=niter, hermitian=herm,
                                       one_site=one_site, substeps=substeps,
                                       project=onto,
                                       expand=starts is not None)
    states, _ = evolve_branch(G, psi_u, dt * np.exp(-1j * alpha), nk, cutoff,
                              maxdim, niter, herm, one_site, deflate,
                              substeps=substeps,
                              bounded=deflate is not None,
                              growth_bound=bound, project=onto)
    for psi in states:
        km.add(psi)
    lam, C, ndim = project(km.M, km.Gm, gram_tol)
    keep = [i for i in range(2 * nk) if i not in (nk - 1, 2 * nk - 1)]
    changes = (eigenvalue_changes(lam, km.M, km.Gm, keep, gram_tol)
               if keep else np.full(len(lam), np.inf))
    res = None
    if exact_residuals:
        res = (sketched_residuals(lam, C, km.M, G, km.states,
                                  maxdim=RESIDUAL_RANK * maxdim)
               if sketch else None)
        if res is None:
            W = matrix_elements(km.states, mpo_product(mpo_dagger(G), G))
            res = residuals(lam, C, km.M, km.Gm, W)
    out = KrylovSpectrum(lam, C, res, km.states, km.M, ndim, float(alpha),
                         changes)
    out.substeps = substeps
    out.generator = G
    out.rank = RESIDUAL_RANK * maxdim if sketch else None
    return out
