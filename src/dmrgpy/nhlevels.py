"""The levels of smallest real part of a non-Hermitian Hamiltonian by
imaginary time, on itensor_version=3 and "python".

The state e^{-tau H}|psi> of a non-Hermitian H is a sum of right
eigenvectors weighted by e^{-tau E_n}, so the levels of smallest real part
grow fastest and every other one dies out relative to them. The steps are
the implicit ones of imaginarytime.py (Zima, Stoudenmire, White, Parcollet
and Kaye, arXiv:2606.02930): x -> (1 + b(H - s))^-1 (1 - b(H - s)) x on a
logarithmic tau grid, each a two-site Galerkin sweep with local GMRES,
which takes a non-Hermitian H as it is. With the shift s at the smallest
real part every eigenvalue has Re(E - s) >= 0, and the Cayley factor
(1 - b z)/(1 + b z) of such a z lies in the unit disk for b > 0, so the
steps stay A-stable. The shift used here is the real part of the running
<H>, which needs no estimate of the answer. The state is normalized after
every step.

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
cleaned one by one and diagonalized again first (_refine). It builds
its Ritz vector as one weighted sum of the last
states (sum_mps_weighted), takes its conjugate as the left state when
H^T = H is proven (canonical.is_complex_symmetric), since that is then
exactly the left eigenvector, and otherwise evolves a left state under
H^dagger from the conjugate and reads the left Ritz vector closest to
conj(E) and maximally overlapping with the right one, and biorthonormalizes
the pair; gs_energy_imaginary_time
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

import numpy as np

from . import imaginarytime as it
from . import mps
from .multioperatortk.staticoperator import symbolic

TAU = 400.0      # the end of the grid, in units of 1/(largest coefficient of H)
TAU0 = 0.01      # the first panel, in the same units, as evolve_imaginary_time's default
NSTEPS = 8       # steps per panel of the logarithmic grid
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
    where it runs (_runs), and with no conserved sector, where the ground
    state stays on NH-DMRG."""
    return _runs(self) and not getattr(self, "conserved_sector", None)


def _runs(self):
    """True when the imaginary-time levels run on this chain: a v3 (3
    sites or more) or "python" (2 or more) session with
    implicit_step_with. In a conserved sector they are its levels."""
    if self.itensor_version not in (3, "python"): return False
    if self.itensor_version == 3 and self.ns < 3: return False
    if self.ns < 2: return False
    return hasattr(getattr(self, "_session", None), "implicit_step_with")


def _require(self):
    if not _runs(self):
        raise NotImplementedError(
            "the imaginary-time levels need an itensor_version=3 (3 sites or "
            "more) or 'python' (2 or more) chain (got itensor_version=%r, %d "
            "sites)" % (self.itensor_version, self.ns))


def _unit(H):
    """H's energy unit: its largest coefficient off the identity. A
    constant offset moves every level together and is taken out by the
    shift, so it must not set the time scale: with the offset's 1e6 as the
    unit, tau would end at 4e-4 and nothing would be projected out."""
    from .nhdmrg import _is_identity_term
    cs = [abs(c) for c, ops in H.to_terms() if not _is_identity_term(ops)]
    u = max(cs + [0.0])
    return u if u > 0. else 1.0


def _grid(H, tau, nsteps):
    """The logarithmic grid in units of H's largest coefficient off the
    identity (_unit), so that the route is the same for s*H with tau/s."""
    u = _unit(H)
    tau = TAU / u if tau is None else float(tau)
    return it.log_grid(tau, TAU0 / u, int(nsteps))


def _prepare(self):
    from .groundstate import send_hamiltonian
    s = self._session
    s.set_sweep_params(self.maxm, self.nsweeps, self.cutoff, self.noise)
    s.set_verbose(self.verbose)
    s.set_mpomaxm(max(self.maxm, self.mpomaxm))
    send_hamiltonian(self)
    return s


def _evolve(self, handle, Hop, steps, nsnap):
    """The normalized states at the last nsnap points of the grid, evolved
    from the MPS handle under the MPO Hop with the shift at the running
    Re <H>."""
    s = self._session
    snaps = []
    for k, dt in enumerate(steps):
        handle = s.implicit_step_with(Hop, handle, it.step_factors(dt, 2),
                                      0.0, True, 1, LOCAL_TOL, 10, 100)
        if k >= len(steps) - nsnap:
            snaps.append(mps.MPS(self, cpp_handle=handle).copy())
    return snaps


def _rayleigh_ritz(snaps, H):
    """[(theta, residual, c)] for every Ritz pair of H in the span of the
    states: c the coefficients of the unit-norm Ritz vector sum_i c_i
    snaps[i], residual ||H y - theta y|| for that vector, from the Gram
    matrices alone."""
    Hs = [H * b for b in snaps]
    S = np.array([[a.dot(b) for b in snaps] for a in snaps])
    M = np.array([[a.dot(hb) for hb in Hs] for a in snaps])
    Q = np.array([[ha.dot(hb) for hb in Hs] for ha in Hs])
    S = 0.5 * (S + S.conj().T)
    Q = 0.5 * (Q + Q.conj().T)
    w, U = np.linalg.eigh(S)
    keep = w > GRAM_FLOOR * w.max()
    X = U[:, keep] / np.sqrt(w[keep])
    th, Y = np.linalg.eig(X.conj().T @ M @ X)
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


def _tie_window(evals):
    """NH-DMRG's Ritz tie window (pyitensor/nhdmrg.py, _select_ritz):
    1e-6 of the real spread of the Ritz values plus 100 eps of the largest
    |value|, shift-invariant and scale-covariant."""
    evals = np.asarray(evals, dtype=complex)
    re = evals.real
    return (1e-6 * (re.max() - re.min())
            + 100.0 * np.finfo(float).eps * np.max(np.abs(evals)))


def _select_ground(acc, ritz, rscale, e_id, cert_tol):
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
    part goes to it, with NH-DMRG tried after it."""
    def rel(p): return p[1] / (rscale + abs(p[0] - e_id))
    good = [p for p in acc if rel(p) < cert_tol]
    if not good:
        w = 1e-4 * (rscale + abs(acc[0][0] - e_id))
        tied = [p for p in acc if p[0].real <= acc[0][0].real + w]
        return min(tied, key=lambda p: p[1]), None
    win = _tie_window(ritz)
    tied = [p for p in good if p[0].real <= good[0][0].real + win]
    pick = min(tied, key=lambda p: p[1])
    below = [p for p in acc if rel(p) >= cert_tol
             and p[0].real < pick[0].real - win]
    return pick, (below[0] if below else None)


def _accepted(pairs, H, tol):
    rscale, e_id = _scale(H)
    return sorted([p for p in pairs if p[1] < tol * (rscale + abs(p[0] - e_id))],
                  key=lambda p: (p[0].real, p[0].imag))


def _combine(self, snaps, c):
    # the exact direct sum, truncated once: the coefficients cancel between
    # nearly parallel snapshots, and the default sums of the sessions (the
    # density-matrix one on "python", truncated pairwise ones on v3) floor
    # at about 1e-8 of the inputs, relative to the partial sums on v3
    handle = self._session.sum_mps_weighted([x.cpp_handle for x in snaps],
                                            [complex(z) for z in c],
                                            method="exact")
    return mps.MPS(self, cpp_handle=handle).copy()


def _right_states(self, H, tau, nsteps, nsnap):
    _require(self)
    s = _prepare(self)
    # an MPS even on a chain pinned to mode="ED", whose random_state() is
    # an ED vector with no handle
    wf = mps.random_mps(self)
    wf = wf * (1.0 / np.sqrt(wf.dot(wf).real))
    Hop = s.build_operator(H.to_terms())
    return _evolve(self, wf.cpp_handle, Hop, _grid(H, tau, nsteps), nsnap)


def levels(self, H=None, nsnap=NSNAP, tau=None, nsteps=NSTEPS, tol=RITZ_TOL,
           vectors=False):
    """(energies, residuals) of the levels of smallest real part of H
    (default self.hamiltonian), and their right eigenvectors with
    vectors=True: the Ritz pairs of the imaginary-time route (module
    docstring) whose residual is below tol times c + |E - e_id|, the
    scale of nhdmrg()'s certificate, sorted by real part. The residuals
    are relative in the same way. From one random start, so a level
    that start does not reach (a symmetry sector it has no weight in) is
    missing."""
    H = symbolic(self.hamiltonian if H is None else H)
    if H is None: raise ValueError("set a Hamiltonian first")
    snaps = _right_states(self, H, tau, nsteps, int(nsnap))
    acc = _accepted(_rayleigh_ritz(snaps, H), H, float(tol))
    rscale, e_id = _scale(H)
    es = np.array([p[0] for p in acc], dtype=complex)
    rs = np.array([p[1] / (rscale + abs(p[0] - e_id)) for p in acc])
    if not vectors: return es, rs
    return es, rs, [_combine(self, snaps, p[2]) for p in acc]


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
    handle = state.cpp_handle
    for _ in range(REFINE_STEPS):
        for r in (-1. + 1j, -1. - 1j):  # the roots of p
            handle = self._session.implicit_step_with(
                Hop, handle, [complex(1. / (s - theta - r / dt))], s, False,
                1, REFINE_LOCAL_TOL, 20, 400)
    return mps.MPS(self, cpp_handle=handle).copy()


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
    win = _tie_window([p[0] for p in ritz])
    def rel(p): return p[1] / (rscale + abs(p[0] - e_id))
    first = pick if low is None else low
    def dist(p): return abs(p[0] - first[0])
    near = sorted([p for p in ritz if p is not first
                   and dist(p) * dt <= REFINE_RADIUS and rel(p) < REFINE_TOL],
                  key=lambda p: p[1])
    if low is None and not any(dist(p) > win and first[1] > MIXING * dist(p)
                               for p in near):
        return snaps, pick, None
    Hop = self._session.build_operator(H.to_terms())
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


def _left_state(self, H, psir, theta, rscale, e_id, tau, nsteps, nsnap):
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

    Otherwise it is evolved under H^dagger from conj(psir), and the left
    Ritz vector closest to conj(theta) is taken, within a level shared by
    two sectors the one that pairs best with psir."""
    from .multioperatortk import canonical
    s = self._session
    if canonical.is_complex_symmetric(H):
        psil = mps.MPS(self, cpp_handle=s.conjugate(psir.cpp_handle))
        if abs(psil.dot(psir)) > 1e-10 * np.sqrt(psil.dot(psil).real):
            return psil
    Hd = H.get_dagger()
    Hdop = s.build_operator(Hd.to_terms())
    lsnaps = _evolve(self, s.conjugate(psir.cpp_handle), Hdop,
                     _grid(H, tau, nsteps), int(nsnap))
    lpairs = _rayleigh_ritz(lsnaps, Hd)
    window = 1e-4 * (rscale + abs(theta - e_id))
    near = [p for p in lpairs if abs(p[0] - np.conj(theta)) <= window]
    if near:
        cands = [_combine(self, lsnaps, p[2]) for p in near]
        return max(cands, key=lambda l: abs(l.dot(psir)) / np.sqrt(l.dot(l).real))
    p = min(lpairs, key=lambda p: abs(p[0] - np.conj(theta)))
    return _combine(self, lsnaps, p[2])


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
    if not acc:
        raise RuntimeError("nhlevels: no Ritz pair of the imaginary-time "
                           "states reached the residual tolerance")
    # the poorly converged member of a tied set is skipped: on 16 sites
    # the lowest Ritz value of a 16-fold tied set had residual 5.7e-4
    # where the others had 2e-4 or less
    rscale, e_id = _scale(H)
    pick, low = _select_ground(acc, [p[0] for p in ritz], rscale, e_id,
                               float(cert_tol))
    snaps, pick, low = _refine(self, H, snaps, ritz, pick, low,
                               float(_grid(H, tau, nsteps)[-1]),
                               float(cert_tol))
    if low is not None:
        import warnings
        warnings.warn("nhlevels: the Ritz value %s lies below the level "
                      "taken, %s, but its relative residual %.3g stays above "
                      "the certificate tolerance %g; it may be a lower level "
                      "that did not converge; consider raising maxm (now %d)"
                      % (complex(low[0]), complex(pick[0]),
                         low[1] / (rscale + abs(low[0] - e_id)), cert_tol,
                         self.maxm), RuntimeWarning, stacklevel=2)
    theta, _, c = pick
    psir = _combine(self, snaps, c)
    psir = psir * (1.0 / np.sqrt(psir.dot(psir).real))
    psil = _left_state(self, H, psir, theta, rscale, e_id, tau, nsteps, nsnap)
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
    s = self._session
    Hop = s.build_operator(H.to_terms())
    E = (complex(s.overlap_aMb_operator(psil.cpp_handle, Hop,
                                        psir.cpp_handle))
         / complex(s.overlap(psil.cpp_handle, psir.cpp_handle)))
    return complex(E), psil, psir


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
                      "(%s); using NH-DMRG" % (e,), UserWarning, stacklevel=2)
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
            return fnh.store_nh_pair(self, E2, psil2, psir2)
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
                          RuntimeWarning, stacklevel=2)
    else:
        resid, b, kappa = fnh.measure_exact(self, Hc, Hcd, up, rscale, e_id,
                                            E, psil, psir)
        if not (resid < tol):
            import warnings
            warnings.warn(fnh.uncertified_message(
                self, "gs_energy (imaginary-time route)", resid, tol, truncated),
                RuntimeWarning, stacklevel=2)
    self._nh_last_backward = (b, kappa)
    self._nh_last_residual = (resid, tol)
    self._nh_last_truncated = truncated
    return fnh.store_nh_pair(self, E, psil, psir)
