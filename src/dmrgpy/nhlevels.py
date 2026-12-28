"""The levels of smallest real part of a non-Hermitian Hamiltonian by
imaginary time, on itensor_version=3, "python" and "julia_live".

The state e^{-tau H}|psi> of a non-Hermitian H is a sum of right
eigenvectors weighted by e^{-tau E_n}, so the levels of smallest real part
grow fastest and every other one dies out relative to them. The steps are
the implicit ones of imaginarytime.py (Zima, Stoudenmire, White, Parcollet
and Kaye, arXiv:2606.02930): x -> (1 + b(H - s))^-1 (1 - b(H - s)) x on a
logarithmic tau grid, each one half of a two-site Galerkin sweep with
local GMRES (the session's implicit_evolve_with, pyitensor/implicitevol.py;
mpsjulialive/evolver.jl on julia_live),
which takes a non-Hermitian H as it is. With Re s at the smallest real part
every eigenvalue has Re(E - s) >= 0, and the Cayley factor (1 - b z)/(1 + b z)
of such a z lies in the unit disk for b > 0, so the steps stay A-stable. The
shift used here is the running <H>, which needs no estimate of the answer.
It is complex: the factor of a level goes to -1 far along the imaginary
axis, so with Re <H> alone a level with a large Im is not told apart from
the ones above it. The state is normalized after every step.

One evolved state does not settle when several levels share the smallest
real part, which is what PT symmetry does to a complex-conjugate pair and
what a set of purely imaginary single-particle energies does to a whole
multiplet: the state ends in their span, their phases rotate at different
rates, and its own Rayleigh quotient keeps moving. The readout is
therefore a Rayleigh-Ritz in the span of the last NSNAP states, with the
residual of every Ritz pair formed from the Gram matrices <i|j>,
<i|H|j> and <Hi|Hj>, so a Ritz value of the projection that is not an
eigenvalue (they appear below the spectrum, as in NH-DMRG's projected
problems) is recognized by its residual and dropped. Measured on the
PT-symmetric XX chain with i 0.3 (-1)^i Sz_i, maxm=64
(docs/audit_2026_11_15_hole_hunt.md, finding 3): every distinct level of
smallest real part comes out, 3 of 3 on 10 to 14 sites and 9 of 9 on 16,
real parts within 1e-5 of the exact ones, where NH-DMRG stalls from 14
sites. A level exactly degenerate with one in another symmetry sector comes
out once, as one Ritz vector in their common eigenspace.

levels() returns the accepted Ritz pairs. ground_pair() takes, among the
ones whose relative residual is below the certificate's tolerance, the one
of smallest real part, and breaks only a tie at the accuracy of the Ritz
values (NH-DMRG's Ritz tie window) by residual (_select_ground). Levels
closer than their residual, and a lower pair that misses the tolerance, are
cleaned one by one and diagonalized again first (_refine), and a lower Ritz
value that has not converged is followed by itself (_resolve_low). It builds
its Ritz vector as one weighted sum of the last
states (sum_mps_weighted), takes its conjugate as the left state when
H^T = H is proven (canonical.is_complex_symmetric), since that is then
exactly the left eigenvector, and otherwise takes the left state from
resolvents of H^dagger at conj(E) that start from the right one
(_left_state), and biorthonormalizes the pair; gs_energy_imaginary_time
stores it as nhdmrg.gs_energy_nhdmrg stores NH-DMRG's, behind the same
two-sided certificate. The route reads that certificate formed with
truncated MPS arithmetic: when it fails, NH-DMRG runs and its pair is kept
if it passes the same test, and otherwise the pair of smaller exact
backward error. The certificate stored and warned on is the exact one
(nhdmrg.measure_exact). The Ritz vector is compressed to the chain's
maxm, which has to hold every tied level at once: on the 16-site PT chain
(16 tied levels) the levels come out at maxm=30, the stored pair passes the
certificate at maxm=64 only.
"""

from functools import wraps

import numpy as np

from . import imaginarytime as it
from . import mps
from .mpsalgebra import (arithmetic_params, handle_of, session_of, state_of,
                         truncation_override)
from .algebra import smalleig
from .multioperatortk.staticoperator import symbolic

TAU = 400.0      # the end of the grid, in units of 1/(largest coefficient of H)
TAU0 = 0.01      # the first panel, in the same units, as evolve_imaginary_time's default
NSTEPS = 8       # steps per panel of the logarithmic grid, in the last ones
READ_PANELS = 3  # these last ones, that NSNAP reads; half the steps before
# The longest step, in the units of TAU. A step (1-bz)/(1+bz), z = E - s,
# has modulus 1 far along the imaginary axis, so a level at a distance Y in
# Im from the state and D below it in Re gains on it only while dt Y < 1 or
# so: by e^(36 D/Y) at most over the whole of a grid of 8 steps per panel. On
# random chains with imaginary parts twice the real ones (6 sites, exact
# arithmetic) 16 of 300 runs ended on a higher level without this cap, and 4
# with it; the rest is what _resolve_low is for
DT_MAX = 6.0
# The cap where the levels cannot be far apart in Im: this over the bound of
# _im_spread, when it is larger than DT_MAX. A loss on one site leaves the
# grid as it is
DT_SPREAD = 18.0
# Up to this time, in the same units, the bond dimension is maxm/4 and not
# below EARLY_DIM. The random start fills any maxm there and most of it is
# levels that die out later, so these steps were half of the time at maxm=64
EARLY_TAU = 6.0
EARLY_DIM = 16
NSNAP = 24       # states of the end of the grid the Rayleigh-Ritz uses
GRAM_FLOOR = 1e-10  # Gram eigenvalues kept, relative to the largest
RITZ_TOL = 1e-3     # accepted Ritz pair: residual below this times c + |theta - e_id|
# relative tolerance of the local GMRES solves of each implicit step. 1e-6
# in place of 1e-10 made one evolution 1.3 to 2.2 times faster on 30 runs
# (PT chain, Heisenberg + 0.3i Sz_0, non-reciprocal fermions; 12 and 24
# sites; v3 and "python"; maxm=32), with the exact residual of the Ritz
# pair the same to 1% in 29 and the level moved by 6e-7 or less, 1.6e-6 on
# a pair maxm did not converge; the 30th, a tied member that had not
# converged, went from 8e-5 to 1.0e-4
LOCAL_TOL = 1e-6


def available(self):
    """True when gs_energy may take the imaginary-time route by itself:
    where it runs (_runs). In a conserved sector H must not conserve a
    further charge: one start need not hold the block of the lowest level
    then, whose Ritz pair would be missing without a sign of it, and
    NH-DMRG compares several starts there (nhdmrg._free_charge)."""
    if not _runs(self): return False
    if not getattr(self, "conserved_sector", None): return True
    from .nhdmrg import _free_charge
    H = symbolic(self.hamiltonian)
    return H is not None and _free_charge(self, H, H.get_dagger()) is None


def _runs(self):
    """True when the imaginary-time levels run on this chain: a v3 (3
    sites or more) or "python" (2 or more) session with
    implicit_step_with, or a julia_live chain (2 or more). In a conserved
    sector they are its levels."""
    if self.itensor_version not in (3, "python", "julia_live"): return False
    if self.itensor_version == 3 and self.ns < 3: return False
    if self.ns < 2: return False
    if self.itensor_version == "julia_live": return True
    return hasattr(getattr(self, "_session", None), "implicit_step_with")


def _require(self):
    if not _runs(self):
        raise NotImplementedError(
            "the imaginary-time levels need an itensor_version=3 (3 sites or "
            "more), 'python' or 'julia_live' (2 or more) chain (got "
            "itensor_version=%r, %d sites)" % (self.itensor_version, self.ns))


def _unit(H, full=False):
    """H's energy unit: its largest coefficient off the identity. A
    constant offset moves every level together and is taken out by the
    shift, so it must not set the time scale: with the offset's 1e6 as the
    unit, tau would end at 4e-4 and nothing would be projected out. The
    large diagonal terms of a stiff H (groundstate.is_stiff) set it neither,
    since its low levels differ by the terms that move something: those of
    more than MOVING_SHARE times the largest moving one count with their
    imaginary part, which the steps have to follow (DT_MAX). full=True counts
    them, for the first steps of the grid."""
    from .nhdmrg import _is_identity_term
    from .groundstate import MOVING_SHARE
    from .multioperatortk.canonical import moves_nothing
    terms = [(c, moves_nothing(ops)) for c, ops in H.to_terms()
             if not _is_identity_term(ops)]
    u = max([abs(c) for c, _ in terms] + [0.0])
    moving = [abs(c) for c, diagonal in terms if not diagonal]
    total = sum(abs(c) for c, _ in terms)
    if not full and 0. < MOVING_SHARE * sum(moving) < total:
        most = MOVING_SHARE * max(moving)
        u = max(moving + [abs(c) if abs(c) <= most else abs(complex(c).imag)
                          for c, diagonal in terms if diagonal])
    return u if u > 0. else 1.0


def _im_spread(self, H):
    """An upper bound of the difference between the Im of two levels of H.
    Im E is a value of the quadratic form of (H-H^dagger)/2i, so the norm of
    H-H^dagger bounds it, and that is at most the sum over its terms."""
    from .pyitensor.sites.siteset import _site_class
    from .nhdmrg import _is_identity_term
    norms, total = {}, 0.0
    for c, ops in (H - H.get_dagger()).simplify().to_terms():
        if _is_identity_term(ops): continue
        size = abs(c)
        for name, i in ops:
            key = self.sites[int(i) - 1], name
            if key not in norms:
                norms[key] = np.linalg.norm(
                    np.asarray(_site_class(key[0]).matrix(name)), 2)
            size *= norms[key]
        total += size
    return float(total)


def _grid(self, H, tau, nsteps):
    """The logarithmic grid in units of H's largest coefficient off the
    identity (_unit), so that the route is the same for s*H with tau/s. The
    last READ_PANELS panels have nsteps steps and the ones before half of
    them, more where a step would be longer than DT_MAX, or the longer one
    that DT_SPREAD allows."""
    u = _unit(H)
    tau = TAU / u if tau is None else float(tau)
    nsteps, half = int(nsteps), max(1, int(nsteps) // 2)
    # from the full scale of H on: a step of dt z >> 1 only turns the sign of
    # a level, so a penalty has to be taken out by the short steps
    panels = it.log_grid(tau, TAU0 / _unit(H, full=True), 1)
    cap = max(DT_MAX, DT_SPREAD * u / max(_im_spread(self, H), 1e-12 * u))
    out = []
    for k, t in enumerate(panels):
        m = nsteps if k >= len(panels) - READ_PANELS else half
        m = max(m, int(np.ceil(t * u / cap - 1e-9)))
        out += [t / m] * m
    return np.array(out)


def _last_step(H, tau, nsteps):
    """The step of the last panel without the cap DT_MAX, the resolution
    1/dt that _refine cleans to"""
    tau = TAU / _unit(H) if tau is None else float(tau)
    return tau / 2. / int(nsteps)


def _prepare(self):
    from .groundstate import send_hamiltonian, sweep_cutoff
    s = session_of(self)
    if self.itensor_version == "julia_live": return s # it holds no state
    s.set_sweep_params(self.maxm, self.nsweeps, sweep_cutoff(self), self.noise)
    s.set_verbose(self.verbose)
    s.set_mpomaxm(max(self.maxm, self.mpomaxm))
    # the evolution takes the MPO of the H of the call, get_nh_levels(H=)
    if self.hamiltonian is not None: send_hamiltonian(self)
    return s


def _at_sweep_cutoff(route):
    """The MPS arithmetic of the route truncates at the cutoff of the sweeps
    (groundstate.sweep_cutoff): under a penalty of 1e6 the residual of a state
    truncated at the cutoff of the chain is of order one. The steps at a small
    bond dimension (_evolve) sent the cutoff of the chain again."""
    @wraps(route)
    def run(self, *args, **kwargs):
        from .groundstate import sweep_cutoff
        if self.itensor_version not in (3, "python") or \
                getattr(self, "_session", None) is None or \
                getattr(self, "_truncation_override", None) is not None:
            return route(self, *args, **kwargs)
        cut = sweep_cutoff(self)
        if cut == self.cutoff: return route(self, *args, **kwargs)
        with truncation_override(self, self.maxm, cut):
            return route(self, *args, **kwargs)
    return run


def _mpo(self, H):
    """The MPO of H in the form the session takes"""
    if self.itensor_version == "julia_live": return self.toMPO(H).jlmpo
    return self._session.build_operator(H.to_terms())


def _evolve(self, handle, H, Hop, steps, nsnap):
    """The normalized states at the last nsnap points of the grid, evolved
    from the MPS handle under H, Hop its MPO, with the shift at the running
    <H>."""
    s = session_of(self)
    betas = [dt / 2. for dt in steps]
    m = max(EARLY_DIM, int(self.maxm) // 4)
    # in units of the full scale: what the truncation puts back of a penalty
    # is not damped by the longer steps, and it lifts <H>, their shift
    early = min(int(np.sum(np.cumsum(steps) * _unit(H, full=True) < EARLY_TAU)),
                len(betas) - 2 * nsnap)
    if early > 0 and m < self.maxm:
        with truncation_override(self, m, arithmetic_params(self)[1]):
            first = _implicit_steps(self, Hop, handle, betas[:early], 1)
        if first is not None:
            handle, betas = handle_of(first[0]), betas[early:]
    out = _implicit_steps(self, Hop, handle, betas, nsnap)
    if out is not None: return out
    # a state the session does not take: two half-sweeps per step, the shift
    # at Re <H>
    snaps = []
    for k, dt in enumerate(steps):
        handle = s.implicit_step_with(Hop, handle, it.step_factors(dt, 2),
                                      0.0, True, 1, LOCAL_TOL, 10, 100)
        if k >= len(steps) - nsnap:
            snaps.append(state_of(self, handle).copy())
    return snaps


def _implicit_steps(self, Hop, handle, betas, keep, shift=None):
    """The states of the session's implicit_evolve_with after the last
    `keep` steps, or None where the session does not make them."""
    s = session_of(self)
    if not hasattr(s, "implicit_evolve_with"): return None
    out = s.implicit_evolve_with(Hop, handle, betas, keep, shift=shift,
                                 tol=LOCAL_TOL, krylov=10, maxiter=100)
    if out is None: return None
    return [state_of(self, x) for x in out]


def _gram(bras, kets):
    """The matrix <b_i|k_j> of two lists of states, Hermitian for one list
    with itself, where one triangle is contracted"""
    if bras[0].MBO.itensor_version == "python":
        from .pyitensor.mpsalgebra import overlap_matrix
        b = [handle_of(x) for x in bras]
        k = b if bras is kets else [handle_of(x) for x in kets]
        return overlap_matrix(b, k)
    out = np.zeros((len(bras), len(kets)), dtype=complex)
    for i, a in enumerate(bras):
        for j, b in enumerate(kets):
            if bras is kets and j < i:
                out[i, j] = np.conj(out[j, i])
            else:
                out[i, j] = a.dot(b)
    return out


def _rayleigh_ritz(snaps, H):
    """[(theta, residual, c)] for every Ritz pair of H in the span of the
    states: c the coefficients of the unit-norm Ritz vector sum_i c_i
    snaps[i], residual ||H y - theta y|| for that vector, from the Gram
    matrices alone."""
    if snaps[0].MBO.itensor_version == "julia_live":
        H = snaps[0].MBO.toMPO(H)  # built once, not once per state
    Hs = [H * b for b in snaps]
    S, M, Q = _gram(snaps, snaps), _gram(snaps, Hs), _gram(Hs, Hs)
    if not any(np.any(x.imag != 0) for x in (S, M, Q)):
        S, M, Q = S.real, M.real, Q.real  # real levels come out real
    w, U = smalleig.eigh(S)
    keep = w > GRAM_FLOOR * w.max()
    X = U[:, keep] / np.sqrt(w[keep])
    th, Y = smalleig.eig(X.conj().T @ M @ X)
    C = X @ Y
    out = []
    for j in range(len(th)):
        c, t = C[:, j], complex(th[j])
        nrm = float((c.conj() @ S @ c).real)
        r2 = (c.conj() @ Q @ c - t * (c.conj() @ M.conj().T @ c)
              - np.conj(t) * (c.conj() @ M @ c) + abs(t)**2 * nrm).real
        out.append((t, np.sqrt(max(r2, 0.0) / nrm), c / np.sqrt(nrm)))
    return out


def _scale(H):
    from .nhdmrg import _residual_scale
    return _residual_scale(H.to_terms())


def _size(H, rscale, e_id):
    """c + |E - e_id| as the certificate counts it, where a penalty is capped
    by the terms that move something (nhdmrg._certificate_scale)"""
    from .nhdmrg import _capped_scale
    from .groundstate import MOVING_SHARE, _moving_sum
    moving = MOVING_SHARE * _moving_sum(H)
    return lambda E: _capped_scale(rscale + abs(E - e_id), moving)


def _tie_window(evals, H=None):
    """NH-DMRG's Ritz tie window (pyitensor/nhdmrg.py, _select_ritz):
    1e-6 of the real spread of the Ritz values plus 100 eps of the largest
    |value|, shift-invariant and scale-covariant. With H the spread is at most
    ten times the sum of its terms that move something: a Ritz value at a
    penalty of 1e6 made levels 2 units apart a tie."""
    evals = np.asarray(evals, dtype=complex)
    re = evals.real
    spread = re.max() - re.min()
    if H is not None:
        from .groundstate import MOVING_SHARE, _moving_sum
        moving = MOVING_SHARE * _moving_sum(H) # 0 for an MPO
        if moving > 0.: spread = min(spread, moving)
    return (1e-6 * spread
            + 100.0 * np.finfo(float).eps * np.max(np.abs(evals)))


def _select_ground(acc, ritz, rscale, e_id, cert_tol, size=None, H=None):
    """((theta, residual, c), skipped): the accepted pair ground_pair()
    takes, and the lowest pair skipped for its residual that lies below it
    by more than the tie window, or None.

    acc are the accepted pairs sorted by real part (_accepted), ritz the
    Ritz values of the whole projection, whose spread sets the window
    (_tie_window). The candidates are the pairs whose relative residual
    is below cert_tol, the tolerance of the certificate the pair goes to.
    Among them the smallest real part is taken, and the pairs within the
    window of it, one level at the accuracy of the Ritz values, give the
    best converged one. A window at the scale of the certificate,
    1e-4*(c+|E-e_id|), ties distinct levels: with a field of 5e-5 on the
    6-site PT-symmetric XX chain it took the level 5e-5 above the lowest,
    with Im E off by 0.20, whenever its residual was the smaller. When no
    pair reaches cert_tol the certificate is not expected to pass, and the
    best converged pair within that wider window of the smallest real
    part goes to it, with NH-DMRG tried after it. size is the scale of a
    residual at an energy (_size), c + |E - e_id| when it is None."""
    if size is None: size = lambda E: rscale + abs(E - e_id)
    def rel(p): return p[1] / size(p[0])
    good = [p for p in acc if rel(p) < cert_tol]
    if not good:
        w = 1e-4 * size(acc[0][0])
        tied = [p for p in acc if p[0].real <= acc[0][0].real + w]
        return min(tied, key=lambda p: p[1]), None
    win = _tie_window(ritz, H)
    tied = [p for p in good if p[0].real <= good[0][0].real + win]
    pick = min(tied, key=lambda p: p[1])
    below = [p for p in acc if rel(p) >= cert_tol
             and p[0].real < pick[0].real - win]
    return pick, (below[0] if below else None)


def _accepted(pairs, H, tol):
    rscale, e_id = _scale(H)
    size = _size(H, rscale, e_id)
    return sorted([p for p in pairs if p[1] < tol * size(p[0])],
                  key=lambda p: (p[0].real, p[0].imag))


def _combine(self, snaps, c):
    # the exact direct sum, truncated once: the coefficients cancel between
    # nearly parallel snapshots, and the default sums of the sessions (the
    # density-matrix one on "python", truncated pairwise ones on v3) floor
    # at about 1e-8 of the inputs, relative to the partial sums on v3
    sector = getattr(self, "conserved_sector", None)
    # v3 has no exact sum in a sector
    kwargs = {} if sector and self.itensor_version == 3 else {"method": "exact"}
    handle = session_of(self).sum_mps_weighted([handle_of(x) for x in snaps],
                                            [complex(z) for z in c], **kwargs)
    if sector and self.itensor_version == "python":
        session_of(self)._grade(handle, "nhlevels")
    return state_of(self, handle).copy()


def _is_real(Hop):
    """Whether every tensor of an MPO of the "python" backend is real"""
    return not any(np.any(np.imag(Hop.A(i).array) != 0)
                   for i in range(1, Hop.length() + 1))


def _right_states(self, H, tau, nsteps, nsnap):
    _require(self)
    s = _prepare(self)
    Hop = _mpo(self, H)
    # an MPS even on a chain pinned to mode="ED", whose random_state() is
    # an ED vector with no handle
    if self.itensor_version == "python" and _is_real(Hop):
        # a real start of a real H evolves in float64, 2 to 3 times faster.
        # It holds a level and its conjugate with the same weight. v3 draws
        # real starts always
        wf = mps.MPS(self, cpp_handle=s.random_mps(real=True))
    elif self.itensor_version == "julia_live":
        from .mpsjulialive.mps import start_mps
        wf = start_mps(self)
    else:
        wf = mps.random_mps(self)
    wf = wf * (1.0 / np.sqrt(wf.dot(wf).real))
    return _evolve(self, handle_of(wf), H, Hop,
                   _grid(self, H, tau, nsteps), nsnap)


def _levels_ed(self, H, vectors):
    """levels() of mode="ED": every level, from the dense matrix"""
    from .algebra import algebra
    from .edtk.edchain import State
    ed = self.get_ED_obj()
    m = np.asarray(algebra.todense(ed.get_operator(H)), dtype=complex)
    es, V = np.linalg.eig(m)
    order = algebra.eigen_order(es)
    es, V = es[order], V[:, order]
    if hasattr(H, "to_terms"):
        rscale, e_id = _scale(H)
    else: # an operator of toMPO(mode="ED") keeps no terms
        rscale, e_id = np.linalg.norm(m, 2), 0.
    # _moving_sum of an operator without terms is 0, which caps nothing
    size = _size(H, rscale, e_id)
    rs = np.linalg.norm(m @ V - V * es, axis=0) / np.array(
        [size(e) for e in es])
    if not vectors: return es, rs
    return es, rs, [State(v, ed) for v in V.T]


@_at_sweep_cutoff
def levels(self, H=None, nsnap=NSNAP, tau=None, nsteps=NSTEPS, tol=RITZ_TOL,
           vectors=False, mode="DMRG"):
    """(energies, residuals) of the levels of smallest real part of H
    (default self.hamiltonian), and their right eigenvectors with
    vectors=True: the Ritz pairs of the imaginary-time route (module
    docstring) whose residual is below tol times c + |E - e_id|, the
    scale of nhdmrg()'s certificate, sorted by real part. The residuals
    are relative in the same way. From one random start, so a level
    that start does not reach (a symmetry sector it has no weight in) is
    missing. mode="ED" gives every level of a small chain, and is also taken
    on a chain too short for the sweeps (mode.py)."""
    H = symbolic(self.hamiltonian if H is None else H)
    if H is None: raise ValueError("set a Hamiltonian first")
    if self.get_mode(mode=mode) == "ED": return _levels_ed(self, H, vectors)
    snaps = _right_states(self, H, tau, nsteps, int(nsnap))
    ritz = _rayleigh_ritz(snaps, H)
    acc = [(snaps, p) for p in _accepted(ritz, H, float(tol))]
    size = _size(H, *_scale(H))
    # a lower level that did not converge, followed as ground_pair does
    first = acc[0][1] if acc else None
    states, pick, low = _resolve_low(self, H, snaps, ritz, snaps, first, None,
                                     float(tol))
    if pick is not first: acc.insert(0, (states, pick))
    if low is not None: _warn_low(self, H, low, pick, float(tol))
    es = np.array([p[0] for _, p in acc], dtype=complex)
    rs = np.array([p[1] / size(p[0]) for _, p in acc])
    if not vectors: return es, rs
    return es, rs, [_combine(self, x, p[2]) for x, p in acc]


# Separation of levels closer than the residual of a Ritz pair (_refine)
REFINE_STEPS = 3    # cleaning steps of each vector, two solves each
REFINE_RADIUS = 3.  # levels within this over the step of a level join it
REFINE_BLOCK = 4    # vectors at most
REFINE_TOL = 1e-2   # their largest relative residual
REFINE_LOCAL_TOL = 1e-8  # of the local solves of the cleaning steps
MIXING = 0.01       # residual over distance above which two levels mix


def _clean(self, state, Hop, theta, dt, scale):
    """REFINE_STEPS steps of 1/p(z), z = dt (H-theta) and p(z) = 1+z+z^2/2,
    from the MPS state: every level a few 1/dt away from theta, above it or
    beside it in Im, falls off as 2/|z|^2. A factor (1-b(H-s))/(1+b(H-s))
    of implicit_step_with has its pole at s-1/b and its zero at s+1/b, so
    with s real and far above the zero drops out (imaginarytime.damped_step)."""
    far = it.FAR * max(scale, 1. / dt)
    s = float(theta.real) + far
    handle = handle_of(state)
    for _ in range(REFINE_STEPS):
        for r in (-1. + 1j, -1. - 1j):  # the roots of p
            handle = session_of(self).implicit_step_with(
                Hop, handle, [complex(1. / (s - theta - r / dt))], s, False,
                1, REFINE_LOCAL_TOL, 20, 400)
    return state_of(self, handle).copy()


def _refine(self, H, snaps, ritz, pick, low, dt, cert_tol):
    """(states, pair, low) that replace (snaps, pick, low).

    The span of the snapshots holds the levels, but two of them closer
    than the residual are nearly parallel in it: the residual of their
    mixture is small whatever the mixture, and a level the start holds
    with a small amplitude carries the errors of the steps, above cert_tol.
    So when a pair lies below pick (low, _select_ground), or the residual
    of pick is above MIXING times the distance to another level, the lowest
    of these pairs and the ones within REFINE_RADIUS/dt of it are cleaned
    one by one (_clean) and diagonalized again among themselves, without
    the errors that mixed them. The lowest result that meets cert_tol is
    taken when it lies below pick, or is the same level with a smaller
    residual. A given low comes back as the lowest unconverged pair of the
    cleaned vectors below the one taken, None when there is none."""
    from .groundstate import coefficient_scale
    rscale, e_id = _scale(H)
    size = _size(H, rscale, e_id)
    win = _tie_window([p[0] for p in ritz], H)
    def rel(p): return p[1] / size(p[0])
    first = pick if low is None else low
    def dist(p): return abs(p[0] - first[0])
    near = sorted([p for p in ritz if p is not first
                   and dist(p) * dt <= REFINE_RADIUS and rel(p) < REFINE_TOL],
                  key=lambda p: p[1])
    if low is None and not any(dist(p) > win and first[1] > MIXING * dist(p)
                               for p in near):
        return snaps, pick, None
    Hop = _mpo(self, H)
    scale = coefficient_scale(H)[0]
    states = [_clean(self, _combine(self, snaps, p[2]), Hop, p[0], dt, scale)
              for p in [first] + near[:REFINE_BLOCK - 1]]
    pairs = _rayleigh_ritz(states, H)
    # the Ritz value of a mixture can lie below both of its levels, by up to
    # about its residual
    reach = pick[0].real + max(win, pick[1])
    good = [p for p in pairs if rel(p) < cert_tol and p[0].real <= reach]
    if not good: return snaps, pick, low
    lowest = min(p[0].real for p in good)
    best = min([p for p in good if p[0].real <= lowest + win],
               key=lambda p: p[1])
    if best[0].real < pick[0].real - win or best[1] < pick[1]:
        snaps, pick = states, best
    below = [p for p in pairs if rel(p) >= cert_tol
             and p[0].real < pick[0].real - win]
    if low is not None:
        low = min(below, key=lambda p: p[0].real) if below else None
    return snaps, pick, low


LEFT_NSNAP = 8  # states of the resolvent steps that the left Ritz pair uses


def _left_betas(H):
    """The coefficients dt of the resolvent steps (1+z)^-1, z = dt
    (H^dagger-theta*), of the left state: twice each dt from 1/u to TAU/u by
    factors of two, u the unit of H. Every level above theta has Re z > 0
    and falls off as 1/|1+z|"""
    dts = TAU / _unit(H) / 2.**np.arange(int(np.log2(TAU)), -1, -1)
    return [float(dt) for dt in dts for _ in range(2)]


def _phase_out(c):
    """The coefficients c of a state times a phase, real numbers when a
    phase makes them so to rounding: real states then combine to a real
    one"""
    c = np.asarray(c, dtype=complex)
    k = np.argmax(np.abs(c))
    d = c * (np.conj(c[k]) / abs(c[k]))
    return d.real if np.max(np.abs(d.imag)) < 1e-13 * abs(d[k]) else c


# largest residual of a Ritz value taken up here, over the largest coefficient
# of H plus |theta - e_id|
LOW_TOL = 0.1
LOW_MAX = 3     # such values, the lowest ones
LOW_DTS = (2., 2., 5., 5., 12., 12., 25., 25.)  # resolvent steps, times u
LOW_NSNAP = 6   # states of them in the Rayleigh-Ritz
LOWER_STARTS = 2  # new starts when NH-DMRG ends above the imaginary-time value


def _resolve_low(self, H, ritz_states, ritz, snaps, pick, low, cert_tol):
    """(states, pair, low) that replace (snaps, pick, low): the Ritz values
    of H below pick that did not converge, followed one by one. ritz are the
    pairs in the span of ritz_states.

    A level at another Im than the state gains little on it (DT_MAX), so a
    lower one can be left with a small weight. The Rayleigh-Ritz shows it
    then, with a residual above cert_tol and often above the RITZ_TOL of an
    accepted pair. From its Ritz vector the resolvents (1+dt(H-theta))^-1 at
    its own complex theta make it grow against every other level, and a
    Ritz value that belongs to no level does not converge. pick is None when
    no pair was accepted."""
    rscale, e_id = _scale(H)
    size = _size(H, rscale, e_id)
    win = _tie_window([p[0] for p in ritz], H)
    def rel(p): return p[1] / size(p[0])
    def below(p): return pick is None or p[0].real < pick[0].real - win
    # c of the certificate is 1 at most, and the errors of the steps go with H
    more = max(_unit(H) - rscale, 0.)
    def reach(p):
        # the level can lie below its Ritz value by about the residual
        r = p[1] if rel(p) > 10. * cert_tol else 0.
        return pick is None or p[0].real - r < pick[0].real - win
    cands = sorted([p for p in ritz if cert_tol <= rel(p) and reach(p)
                    and p[1] < LOW_TOL * (more + size(p[0]))],
                   key=lambda p: p[0].real)[:LOW_MAX]
    if not cands: return snaps, pick, low
    Hop = _mpo(self, H)
    betas = [dt / _unit(H) for dt in LOW_DTS]
    missed, found = [], (snaps, pick)
    for p in cands:
        state = _combine(self, ritz_states, p[2])
        rounds, switched = 2, False
        while rounds > 0:
            rounds -= 1
            states = _implicit_steps(self, Hop, handle_of(state), betas,
                                     LOW_NSNAP, shift=complex(p[0]))
            if states is None: return snaps, pick, low
            pairs = _rayleigh_ritz(states, H)
            p = min(pairs, key=rel)
            # A value below the pick can show up only here, next to the
            # better converged level above the pick that was followed. It is
            # the one that matters, and it gets two rounds of its own,
            # once.
            new = [q for q in pairs if cert_tol <= rel(q) < REFINE_TOL
                   and below(q)] if not switched and not below(p) else []
            if new:
                p = min(new, key=rel)
                rounds, switched = 2, True
            elif rel(p) < 0.1 * cert_tol: break
            state = _combine(self, states, p[2])
        good = [q for q in pairs if rel(q) < cert_tol and below(q)]
        if good:
            q = min(good, key=lambda q: q[0].real)
            if found[1] is None or q[0].real < found[1][0].real - win:
                found = states, q
        elif rel(p) < RITZ_TOL and below(p):
            missed.append(p)
    snaps, pick = found
    missed = [p for p in missed if below(p)]
    return snaps, pick, (min(missed, key=lambda p: p[0].real) if missed
                         else None)


def _warn_low(self, H, low, pick, tol):
    """The warning of ground_pair() and levels() for the pair low, below the
    lowest level taken (pick, or None), that did not converge"""
    import warnings
    size = _size(H, *_scale(H))
    warnings.warn("nhlevels: the Ritz value %s lies below the level taken, "
                  "%s, but its relative residual %.3g stays above the "
                  "certificate tolerance %g; it may be a lower level that did "
                  "not converge; consider raising maxm (now %d)"
                  % (complex(low[0]), None if pick is None else complex(pick[0]),
                     low[1] / size(low[0]), tol, self.maxm),
                  RuntimeWarning, stacklevel=4)


def _left_ritz(self, Hd, snaps, psir, theta, scale):
    """(residual, state): the left Ritz vector of the level theta in the
    span of the states, within 1e-4 of scale around conj(theta) and among
    the pairs of nearly the smallest residual there the one that pairs best
    with psir, since a level shared by two sectors has a left vector of
    each. The residual is relative to scale, infinite when no Ritz value is
    that close and the closest one is taken."""
    pairs = _rayleigh_ritz(snaps, Hd)
    def dist(p): return abs(p[0] - np.conj(theta))
    near = [p for p in pairs if dist(p) <= 1e-4 * scale]
    if not near:
        return np.inf, _combine(self, snaps, min(pairs, key=dist)[2])
    least = min(p[1] for p in near)
    good = [p for p in near if p[1] <= max(10. * least, 1e-5 * scale)]
    cands = [(p, _combine(self, snaps, _phase_out(p[2]))) for p in good]
    p, psil = max(cands, key=lambda x: abs(x[1].dot(psir))
                  / np.sqrt(x[1].dot(x[1]).real))
    return p[1] / scale, psil


def _left_state(self, H, psir, theta, res, scale, tau, nsteps, nsnap):
    """The left state of the level theta, whose right state is psir.

    When H^T = H is proven (canonical.is_complex_symmetric) it is
    conj(psir) itself, exactly: H r = E r gives H^dagger conj(r) =
    conj(E) conj(r). Its residual is then exactly the right one, so a
    psir that misses the certificate gives a left state that misses it
    by the same amount, and evolving one under H^dagger costs 70 to 95%
    of the right evolution and returned a pair no better (the PT chain,
    20 sites, maxm=32). The pairing <conj(psir)|psir> = psir^T psir is
    tested as for an evolved state: a level shared by two sectors can
    make it small (0.08 to 0.13 at 20 sites, 0.3 at 12).

    Otherwise it is the inverse iteration under H^dagger at conj(theta)
    from psir itself (_left_betas). The part of psir in the left eigenspace
    is P^dagger psir, P the projector on the level of H, and its overlap
    with psir is <P^dagger psir|psir> = <psir|P psir> = 1: this start cannot
    miss the left state, which conj(psir) can. These are 18 steps against
    the 117 of an evolution under H^dagger from conj(psir), which runs when
    the residual of the result, relative to scale, is above both 1e-5 and
    ten times that of psir, res. The better one of the two is kept."""
    from .multioperatortk import canonical
    s = session_of(self)
    if canonical.is_complex_symmetric(H):
        psil = state_of(self, s.conjugate(handle_of(psir)))
        if abs(psil.dot(psir)) > 1e-10 * np.sqrt(psil.dot(psil).real):
            return psil
    Hd = H.get_dagger()
    Hdop = _mpo(self, Hd)
    snaps = _implicit_steps(self, Hdop, handle_of(psir), _left_betas(H),
                            LEFT_NSNAP, shift=complex(np.conj(theta)))
    found = []
    if snaps is not None:
        found.append(_left_ritz(self, Hd, snaps, psir, theta, scale))
        if found[0][0] <= max(1e-5, 10. * res / scale): return found[0][1]
    snaps = _evolve(self, s.conjugate(handle_of(psir)), Hd, Hdop,
                    _grid(self, H, tau, nsteps), int(nsnap))
    found.append(_left_ritz(self, Hd, snaps, psir, theta, scale))
    return min(found, key=lambda x: x[0])[1]


@_at_sweep_cutoff
def ground_pair(self, H=None, nsnap=NSNAP, tau=None, nsteps=NSTEPS,
                tol=RITZ_TOL, cert_tol=1e-4):
    """(E, psil, psir): the level of smallest real part of H with its right
    and left eigenvectors, <psil|psir> = 1 (module docstring). The level is
    taken among the accepted Ritz pairs whose relative residual is below
    cert_tol, the tolerance of the certificate the pair is checked against
    (_select_ground). A pair skipped for its residual that lies below the
    one taken, and a level closer to another than its residual resolves,
    are refined first (_refine), and a skipped pair that this does not
    converge is named in a warning. Raises RuntimeError when no Ritz pair
    is accepted or the two vectors do not pair."""
    H = symbolic(self.hamiltonian if H is None else H)
    snaps = _right_states(self, H, tau, nsteps, int(nsnap))
    ritz = _rayleigh_ritz(snaps, H)
    acc = _accepted(ritz, H, float(tol))
    # the poorly converged member of a tied set is skipped: on 16 sites
    # the lowest Ritz value of a 16-fold tied set had residual 5.7e-4
    # where the others had 2e-4 or less
    rscale, e_id = _scale(H)
    pick, low, first = None, None, snaps
    if acc:
        pick, low = _select_ground(acc, [p[0] for p in ritz], rscale, e_id,
                                   float(cert_tol), _size(H, rscale, e_id), H)
        snaps, pick, low = _refine(self, H, snaps, ritz, pick, low,
                                   _last_step(H, tau, nsteps),
                                   float(cert_tol))
    snaps, pick, low = _resolve_low(self, H, first, ritz, snaps, pick, low,
                                    float(cert_tol))
    if pick is None:
        raise RuntimeError("nhlevels: no Ritz pair of the imaginary-time "
                           "states reached the residual tolerance")
    if low is not None:
        _warn_low(self, H, low, pick, cert_tol)
    theta, res, c = pick
    psir = _combine(self, snaps, _phase_out(c))
    psir = psir * (1.0 / np.sqrt(psir.dot(psir).real))
    psil = _left_state(self, H, psir, theta, res,
                       _size(H, rscale, e_id)(theta), tau, nsteps, nsnap)
    ov = psil.dot(psir)
    if not (abs(ov) > 1e-10 * np.sqrt(psil.dot(psil).real)):
        raise RuntimeError("nhlevels: the left and right Ritz vectors do "
                           "not pair (<psil|psir> = %r)" % (ov,))
    # <psil|psir> = 1, the factor split as nhdmrg()'s pair has it
    sq = np.sqrt(complex(ov))
    psil = psil * (1.0 / np.conj(sq))
    psir = psir * (1.0 / sq)
    # the exact sandwich <l|H|r>/<l|r>, with H as an MPO and nothing
    # truncated, as nhfilter.ground_pair reads it (build_operator is in
    # the units of H). <l|H r> with H r a truncated apply is off at first
    # order in the truncation: on pairs of this route at 10 sites, 1.6e-8
    # against 2e-11 on a chain with random couplings, 5.7e-6 against
    # 5.5e-8 on the PT chain, 6.7e-5 against 1e-8 on the Hatano-Nelson
    # chain at t_r/t_l = 0.2 (kappa 148)
    s = session_of(self)
    Hop = _mpo(self, H)
    E = (complex(s.overlap_aMb_operator(handle_of(psil), Hop,
                                        handle_of(psir)))
         / complex(s.overlap(handle_of(psil), handle_of(psir))))
    return complex(E), psil, psir


def _lower_pair(self, H, tol, E, pair, certificate):
    """The pair (E2, psil, psir) of NH-DMRG, which meets the tolerance, or a
    lower one. NH-DMRG converges to an excited level at times, with a residual
    of zero. When the imaginary-time value E, whose own pair missed the
    tolerance, lies below E2, the route runs again from new starts, and the
    first pair that meets the tolerance below E2 is taken. Without one the
    pair of NH-DMRG is returned with a warning that names E."""
    rscale, e_id = _scale(H)
    size = _size(H, rscale, e_id)
    def lower(x): return x.real < pair[0].real - tol * size(x)
    if not lower(E): return pair
    for _ in range(LOWER_STARTS):
        try: new = ground_pair(self, H, cert_tol=tol)
        except (RuntimeError, np.linalg.LinAlgError): continue
        if lower(new[0]) and certificate(*new) < tol: return new
    import warnings
    warnings.warn("gs_energy: the level returned, %s, meets the tolerance %g, "
                  "but the imaginary-time route found %s below it, which does "
                  "not; it may be the lowest level; consider raising maxm "
                  "(now %d)" % (complex(pair[0]), tol, complex(E), self.maxm),
                  RuntimeWarning, stacklevel=5)
    return pair


@_at_sweep_cutoff
def gs_energy_imaginary_time(self, **kwargs):
    """gs_energy() for a non-Hermitian Hamiltonian by the imaginary-time
    route (nh_gs_method="imaginary_time"): ground_pair(), nhdmrg()'s
    two-sided certificate at its tol= (nhdmrg.certificate_tol: 1e-4, or
    5 sqrt(cutoff) when that is larger), and the pair stored as NH-DMRG's
    is (nhdmrg.store_nh_pair). When the route raises it hands the solve to
    NH-DMRG with the same keywords. The route is decided by the
    certificate formed with truncated MPS arithmetic: when it fails,
    NH-DMRG runs and its pair is kept if it passes that test, and
    otherwise the pair of smaller exact backward error, the residual per
    unit norm (nhdmrg.measure_exact, kept with kappa in
    self._nh_last_backward), so no chain NH-DMRG solves is worse off. The
    certificate stored in self._nh_last_residual and warned on is the
    exact one of the pair kept; a pair that passes the truncated test and
    fails the exact one warns that maxm limits it. H= is refused as on
    the NH-DMRG route, through it."""
    from . import nhdmrg as fnh
    if "H" in kwargs or not available(self):
        return fnh.gs_energy_nhdmrg(self, **kwargs)
    tol = fnh.certificate_tol(self, kwargs.get("tol"))
    H = symbolic(self.hamiltonian)
    try:
        E, psil, psir = ground_pair(self, H, cert_tol=tol)
    except (RuntimeError, np.linalg.LinAlgError) as e:
        import warnings
        warnings.warn("gs_energy (imaginary-time route): the route failed "
                      "(%s); using NH-DMRG" % (e,), UserWarning, stacklevel=3)
        return fnh.gs_energy_nhdmrg(self, **kwargs)
    Hc, Hcd, up, rscale, e_id = fnh.certificate_scales(H)
    # The route is decided by the certificate formed with truncated MPS
    # arithmetic, which still tells a stall (~1e-1) from a converged pair;
    # every verdict (the stored certificate, the backward errors, the
    # warnings) reads the exact one, fnh.measure_exact. Exact everywhere
    # sent a pair that maxm limits to NH-DMRG for nothing, 113 to 156 s
    # against 53 s at 24 sites (2026-12-18b hole hunt, finding 4).
    truncated = fnh._certificate(Hc, Hcd, up, rscale, e_id, E, psil, psir)
    if not (truncated < tol):
        if self.verbose > 0:
            print("nhlevels: imaginary-time pair at relative residual",
                  truncated, "above", tol, "- trying NH-DMRG")
        # NH-DMRG's best attempt, and the better of the two pairs is kept:
        # on the 16-site PT chain at maxm=30 the imaginary-time pair
        # missed the tolerance and NH-DMRG stalled further off, 3.3e-2. A
        # pair kept above the tolerance is marked unconverged and warns
        # (store_nh_pair), as NH-DMRG's own is.
        known = ("krylovdim", "restarts", "tol", "ntries")
        self._nh_last_backward = None  # nhdmrg() sets it for its pair
        self._nh_last_truncated = None  # and this
        E2, psil2, psir2 = fnh.nhdmrg(self, **{k: v for k, v in kwargs.items()
                                               if k in known})
        resid2, tol2 = self._nh_last_residual  # exact, nhdmrg()'s verdict
        truncated2 = self._nh_last_truncated
        if truncated2 is None: truncated2 = resid2
        if truncated2 < tol:  # NH-DMRG's pair passes, the route's test
            return fnh.store_nh_pair(self, *_lower_pair(
                self, H, tol, E, (E2, psil2, psir2),
                lambda *x: fnh._certificate(Hc, Hcd, up, rscale, e_id, *x)))
        # Both miss: the pair of smaller backward error is kept, the
        # residual per unit norm of each state (fnh.backward_error). The
        # certificate carries a factor sqrt(kappa), so on an ill-conditioned
        # level it kept a stalled NH-DMRG pair 0.43 to 0.71 below the
        # spectrum over an imaginary-time pair 0.01 to 0.03 from the level
        # (the open Hatano-Nelson chain at t_r/t_l = 0.05, 10 sites, kappa
        # 1.2e6; 2026-12-06 hole hunt, finding nh-3). Both exact.
        resid, b, kappa = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id,
                                            E, psil, psir)
        b2 = self._nh_last_backward  # nhdmrg()'s, of the pair it returned
        if b2 is None:
            b2 = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id, E2, psil2,
                                   psir2)[1:]
        if b2[0] <= b:
            return fnh.store_nh_pair(self, E2, psil2, psir2)
        if not (resid < tol):
            import warnings
            warnings.warn("the imaginary-time pair, at relative residual "
                          "%.3g (backward error %.3g, kappa %.3g), is kept "
                          "over NH-DMRG's (%.3g, backward error %.3g); both "
                          "are above tol %g; consider raising maxm (now %d) "
                          "or nsweeps (now %d)" % (resid, b, kappa, resid2,
                          b2[0], tol, self.maxm, self.nsweeps),
                          RuntimeWarning, stacklevel=3)
    else:
        resid, b, kappa = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id,
                                            E, psil, psir)
        if not (resid < tol):
            import warnings
            warnings.warn(fnh.uncertified_message(
                self, "gs_energy (imaginary-time route)", resid, tol, truncated),
                RuntimeWarning, stacklevel=3)
    self._nh_last_backward = (b, kappa)
    self._nh_last_residual = (resid, tol)
    self._nh_last_truncated = truncated
    return fnh.store_nh_pair(self, E, psil, psir)
