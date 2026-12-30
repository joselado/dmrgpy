"""KPM dynamical correlator in a conserved sector for a pair of operators
that changes the conserved charge (docs/kpm_cross_sector_plan.md).

Let the measured state |0> sit in sector q and let B carry the charge dq.
Then B|0> lies in sector q+dq, and since H conserves the charge, every
Chebyshev vector T_k(H~) B|0> stays there. The correlator

    S(w) = sum_n <0|A|n><n|B|0> delta(w - (E_n - E_0))

is then the ordinary KPM recursion with three changes: the vectors live
in sector q+dq, the Chebyshev window is the band of H in that sector, and
the frequency origin stays E_0 of sector q. A pair with no definite charge
(Sx = (S+ + S-)/2) is split into channels of definite charge
(multioperatortk/charge.py::homogeneous_pairs); each channel has its own
window, so the channels are summed as curves on es, never as moments.

A pair that keeps the charge never comes here (channels() returns None),
so the in-sector route of kpmdmrg and of ED is unchanged for it.

Each backend contributes one primitive, the application of an operator of
charge dq to a state of the sector (apply_charged): a flux MPO on the QN
sites of julia_live, a term-by-term application of single-site operators
on the QN sites of v3 (its AutoMPO aborts on a flux term), the dense MPO
projected into the target sector by its grading on "python". The moments
are the session's general_kpm of the scaled H, with the truncation checks
of kpmdmrg. ED, the reference, builds the block of B from sector q to
sector q+dq and runs the same recursion on H of that sector.
"""

import warnings

import numpy as np

from .multioperatortk import charge as chargetk
from .multioperatortk.staticoperator import symbolic

CALLER = "submode=\"KPM\""


def channels(self, name):
    """(names, [(A_part, B_part, dq), ...]) for a pair in a sector that
    needs this module, or None: no sector, or a pair that keeps the charge
    as it is written (the existing in-sector route)."""
    sector = getattr(self, "conserved_sector", None)
    if not sector:
        return None
    names = tuple(sorted(sector))
    A, B = name
    from .multioperator import MultiOperator
    if not (isinstance(A, MultiOperator) and isinstance(B, MultiOperator)):
        # a prebuilt operator (toMPO, an ED operator) carries no terms to
        # read a charge from; it keeps the in-sector route, which builds
        # it or refuses it as before
        return None
    pairs = chargetk.homogeneous_pairs(self, A, B, names, CALLER)
    if (len(pairs) == 1 and pairs[0][0] is A and pairs[0][1] is B
            and not any(pairs[0][2])):
        return None
    return names, pairs


def _target(self, names, dq):
    return chargetk.shifted(self, self.conserved_sector, names, dq)


def _window_key(self, target, mode):
    from .groundstate import solver_key
    return (tuple(sorted(target.items())), mode, self.itensor_version,
            solver_key(self))


def target_window(self, target, mode):
    """(emin, emax) of H in the sector `target`, for the Chebyshev window
    of a channel. On DMRG two reduced-effort solves on a clone in that
    sector (min(maxm,20), min(nsweeps,5)), on H and on -H, the bound the
    backends take for their own upper edge: the window needs bounds, and
    kpm_scale leaves (1/kpm_scale - 1)/2 of the bandwidth of margin on
    each side for a variational estimate. On ED the exact extreme levels
    of the sector. Cached on the chain per Hamiltonian, sector and
    accuracy settings, for the current Hamiltonian object only, and
    dropped by set_hamiltonian() and restart()."""
    H = self.hamiltonian
    cache = getattr(self, "_kpm_window_cache", None)
    # the cache holds the Hamiltonian it was computed for and is valid
    # for that object only: keyed by id(H) it took the window of a freed
    # H whose id a new one reused (a curve 1e85 off, silent)
    if not (isinstance(cache, tuple) and cache[0] is H):
        cache = (H, {})
        self._kpm_window_cache = cache
    cache = cache[1]
    key = _window_key(self, target, mode)
    if key in cache:
        return cache[key]
    if mode == "ED":
        from .algebra import algebra
        obj = _ed_target(self, target)
        h = obj.get_hamiltonian()
        emin = float(np.real(algebra.lowest_eigenvalues(h, n=1)[0]))
        emax = -float(np.real(algebra.lowest_eigenvalues(-h, n=1)[0]))
    else:
        out = []
        for sign in (1.0, -1.0):
            # a chain of spinons solves P H P, and the band of H is asked
            c = (self._whole_space() if hasattr(self, "_whole_space")
                 else self.clone())
            c.set_conserved_sector(**target)
            c.maxm = min(self.maxm, 20)
            c.nsweeps = min(self.nsweeps, 5)
            c.set_hamiltonian(sign*H)
            with warnings.catch_warnings():
                # a bound, not a result: the convergence warnings of the
                # reduced-effort solves say nothing about the correlator
                warnings.simplefilter("ignore")
                out.append(sign*float(np.real(c.gs_energy())))
        emin, emax = out
    cache[key] = (emin, emax)
    return emin, emax


def _ed_target(self, target):
    """The ED object of a clone of the chain in the sector `target`"""
    c = self.clone()
    c.set_conserved_sector(**target)
    return c._ed_reader()


def check_call(self, mode, delta, kwargs):
    """The argument checks, before any solve: the keywords the KPM route
    refuses, and the energy filter on ED, which has none"""
    from . import kpmdmrg
    n_scale = kpmdmrg.check_kpm_arguments(self, delta=delta, **kwargs)
    if self.kpm_energy_truncate and mode == "ED":
        raise NotImplementedError(
            "kpm_energy_truncate is not implemented on the ED KPM route; "
            "set kpm_energy_truncate=False, or use submode='ED' for the "
            "exact spectrum")
    return n_scale


def dynamical_correlator(self, mode, name, chans=None, delta=1e-1, es=None,
                         kernel="jackson",
                         hodc_order=6, hodc_eta=None, **kwargs):
    """submode="KPM" in a sector for a pair that needs channels: the sum
    over channels of the KPM curve of each, measured from the energy of
    the state of the chain's own sector. A non-Hermitian H has no window per
    channel, and takes the non-Hermitian KPM outside of the sector."""
    from .sectorpair import hermitian_beyond
    if not hermitian_beyond(self):
        from .nonhermitian.kpm import charged_correlator
        if es is not None: kwargs["es"] = es
        return charged_correlator(self, mode, name, delta=delta,
                                  kernel=kernel, **kwargs)
    if es is None: es = np.linspace(-1., 10, 500)
    # the state that is measured, a keyword of every submode of ED
    wf0 = kwargs.pop("wf0", None) if mode == "ED" else None
    n_scale = check_call(self, mode, delta, kwargs)
    if self.kpm_energy_truncate and self.itensor_version == "julia_live":
        from .mpsjulialive.twin import python_twin
        twin = python_twin(self, "kpm_energy_truncate=True")
        out = dynamical_correlator(twin, mode, name, chans, delta, es, kernel,
                                   hodc_order, hodc_eta)
        self.kpm_window_certificate = twin.kpm_window_certificate
        return out
    names, pairs = channels(self, name) if chans is None else chans
    es = np.asarray(es, dtype=float)
    e0, state = _reference_state(self, mode, wf0)
    total = np.zeros(len(es), dtype=np.complex128)
    certificates = []  # of the energy filter, one per channel
    for A, B, dq in pairs:
        self.kpm_window_certificate = None
        if not any(dq):
            _, y = _neutral_channel(self, mode, A, B, delta, es, kernel,
                                    hodc_order, hodc_eta, wf0)
        else:
            y = _charged_channel(self, mode, names, A, B, dq, e0, state,
                                 delta, n_scale, es, kernel, hodc_order,
                                 hodc_eta)
        certificates.append(self.kpm_window_certificate)
        if y is not None:
            total = total + np.asarray(y)
    if self.kpm_energy_truncate:
        from .kpmwindow import keep_worst_certificate
        keep_worst_certificate(self, certificates)
    return es, total


def moments(self, mode, chans, delta=1e-1, **kwargs):
    """get_dynamical_correlator_moments in a sector for a pair that changes
    the charge. The parts of different charge of a pair (Sx is one of S+ and
    one of S-) share one window, the union of the bands of the sectors they
    reach, so that their moments add up. emin carries the energy of the
    chain's sector, from which the frequencies are measured."""
    from .kpmdmrg import BandEdge
    names, pairs = chans
    from .sectorpair import hermitian_beyond
    if not hermitian_beyond(self):
        raise NotImplementedError(
            "get_dynamical_correlator_moments needs a Hermitian Hamiltonian: "
            "the moments of the non-Hermitian KPM are different at every "
            "frequency")
    n_scale = check_call(self, mode, delta, kwargs)
    if self.kpm_energy_truncate and self.itensor_version == "julia_live":
        from .mpsjulialive.twin import python_twin
        twin = python_twin(self, "kpm_energy_truncate=True")
        out = moments(twin, mode, chans, delta)
        self.kpm_window_certificate = twin.kpm_window_certificate
        return out
    e0, state = _reference_state(self, mode)
    window = None
    if len(pairs) > 1:
        targets = [_target(self, names, dq) for _, _, dq in pairs]
        bands = [target_window(self, t, mode) for t in targets
                 if chargetk.sector_dimension(self, t)]
        if bands:
            window = min(b[0] for b in bands), max(b[1] for b in bands)
    parts = [charged_moments(self, mode, names, A, B, dq, e0, state, delta,
                             n_scale, window=window) for A, B, dq in pairs]
    parts = [p for p in parts if p is not None]
    if parts:
        out = (sum(p[0] for p in parts),) + parts[0][1:]
    else:
        raise ValueError("get_dynamical_correlator_moments: this pair takes "
                         "the state to no state of another sector, so its "
                         "spectrum is zero")
    return (out[0], BandEdge(out[1], e0)) + out[2:]


def charged_moments(self, mode, names, A, B, dq, e0, state, delta,
                    n_scale, window=None):
    """(mus, emin, emax, scale, n, delta) of one channel of charge dq, as
    kpmdmrg.dynamical_correlator_moments returns them, or None for a
    channel that is zero (a target sector with no states, or B|0> = 0).
    window is the band (emin, emax) to expand on, default that of the target
    sector."""
    from . import kpmdmrg
    from .algebra.kpm import polynomials_for_broadening
    target = _target(self, names, dq)
    if chargetk.sector_dimension(self, target) == 0:
        return None
    # the broadening that sets the window and the number of moments, as in
    # kpmdmrg.dynamical_correlator_moments
    wide = delta*self.kpm_extrapolate_factor if self.kpm_extrapolate else delta
    kpm_scale, truncate = self.kpm_scale, self.kpm_energy_truncate
    emin, emax = window or target_window(self, target, mode)
    if truncate and emax - emin < 10.0*wide:
        # as kpmdmrg._filtered_moments: no window to take out of the band
        kpmdmrg.warn_no_filter()
        truncate = False
        if kpm_scale < 0.5:
            kpm_scale = kpmdmrg.KPM_UNFILTERED_SCALE
    if truncate:
        # from below the lowest level of the target sector, at FILTER_LOW,
        # up to kpm_scale times its band above it, at FILTER_HIGH
        half = (emax - emin)*kpm_scale/(FILTER_HIGH - FILTER_LOW)
        c = emin - FILTER_LOW*half
        emin, emax = c - half, c + half
        scale = 1.0/half
    elif emax - emin < 10.0*wide:
        # a target sector of one level, or a band narrower than the
        # broadening: the window is widened about its centre, which still
        # holds the spectrum, so that the line has the width delta
        c = 0.5*(emin + emax)
        emin, emax = c - 5.0*wide, c + 5.0*wide
    if not truncate:
        scale = 1.0/((emax - emin)*kpm_scale)
    n = polynomials_for_broadening(1.0/scale, wide, n_scale=n_scale)
    if mode == "ED":
        out = _ed_moments(self, target, A, B, state, emin, emax, scale, n)
    else:
        out = _mps_moments(self, names, target, A, B, dq, state, emin,
                           emax, scale, n, truncate)
    if out is None:
        return None
    mus, bound = out
    mus = np.array(mus)[:n]
    if self.kpm_extrapolate:
        # in units of the norms of the two vectors, as on every KPM route
        mus = kpmdmrg.extrapolate(self, mus, bound)
    return mus, emin, emax, scale, n, delta


def _charged_channel(self, mode, names, A, B, dq, e0, state, delta,
                     n_scale, es, kernel, hodc_order, hodc_eta):
    from .kpmdmrg import dynamical_correlator_from_moments
    out = charged_moments(self, mode, names, A, B, dq, e0, state, delta,
                          n_scale)
    if out is None:
        return None
    mus, emin, emax, scale, n, delta = out
    _, y = dynamical_correlator_from_moments(
        mus, emin, emax, scale, n, es, kernel=kernel, delta=delta,
        hodc_order=hodc_order, hodc_eta=hodc_eta, origin=e0)
    return y


def _neutral_channel(self, mode, A, B, delta, es, kernel, hodc_order,
                     hodc_eta, wf0=None):
    """A channel of charge 0 of a split pair: the existing in-sector
    route on its two parts"""
    if mode == "ED":
        given = dict() if wf0 is None else dict(wf0=wf0)
        return self.get_dynamical_correlator(
            mode="ED", submode="KPM", name=(A, B), delta=delta, es=es,
            kernel=kernel, hodc_order=hodc_order, hodc_eta=hodc_eta, **given)
    from . import kpmdmrg
    return kpmdmrg.get_dynamical_correlator(
        self, name=(A, B), delta=delta, kernel=kernel, es=es,
        hodc_order=hodc_order, hodc_eta=hodc_eta)


def _reference_state(self, mode, wf0=None):
    """(E_0, state) of the chain's own sector: the ED object's ground
    state, or the state wf0, on ED, the chain's current state (solved if needed, or the one
    a caller set) on DMRG, handed to the session as every correlator
    does"""
    if mode == "ED":
        obj = self._ed_reader()
        if wf0 is None:
            v0 = obj.get_gs_array()
        else:
            from .edtk.edchain import State
            from .groundstate import unit_copy
            v0 = unit_copy(State(obj.state_vector(wf0, "wf0="), obj)).v
        v0 = np.asarray(v0).reshape(-1)
        # <psi|H|psi>, which is E_0 for the solved ground state and the
        # energy of a state set with set_gs(), as on the other routes
        h = obj.get_hamiltonian()
        e0 = float(np.real(np.vdot(v0, h @ v0)/np.vdot(v0, v0)))
        return e0, (obj, v0)
    if self.itensor_version == "julia_live":
        wf = self.get_gs()
    else:
        from .groundstate import ground_state_on_session
        ground_state_on_session(self)
        wf = self.get_gs()
    return float(np.real(self.e0)), wf


# -- the MPS backends ---------------------------------------------------

# The applied states B|0> and A^dag|0> are formed at a bond dimension
# this many times kpmmaxm and a cutoff of 1e-14: B is usually a sum of a
# few local terms, so this is exact, and the recursion truncates at
# kpmmaxm from its first step on anyway. The first-moment check compares
# the recursion against these vectors.
APPLY_BOND_FACTOR = 4
APPLY_CUTOFF = 1e-14

# Where the lowest level of the target sector and the top of the window of
# the energy filter sit on [-1, 1]. That level carries weight for a charged
# pair (the quasiparticle), so it is not put at the edge, as the window of
# scaled_hamiltonian_gs_anchored does with E_0: at -0.9875 the line has 0.16
# of its width and the frequency grid cuts it. At -0.7 it has the width of
# plain KPM, for 17% more moments.
FILTER_LOW, FILTER_HIGH = -0.7, 0.9875


def apply_charged(self, names, MO, dq, wf, maxm, cutoff):
    """The state MO|wf> on the chain's backend, MO of charge dq on the
    quantum numbers names, wf a state of the chain's sector: an MPS of the
    sector shifted by dq."""
    target = _target(self, names, dq)
    if self.itensor_version == "julia_live":
        from .mpsjulialive.mpo import MPO
        from .mpsjulialive.mps import MPS
        from .mpsjulialive.juliasession import Main
        op = MPO(MO, MBO=self, allow_charge=tuple(dq))
        jl = Main.apply_op(op.jlmpo, wf.jlmps, int(maxm), float(cutoff))
        return MPS(jl, MBO=self)
    from . import mps
    sites = chargetk.chain_sites(self)
    terms = chargetk.charged_terms(sites, names, MO.to_terms(), dq)
    if self.itensor_version == "python":
        h = self._session.apply_charged_terms(
            terms, wf.cpp_handle, int(maxm), float(cutoff),
            sorted(target.items()))
    else:
        h = self._session.apply_charged_terms(
            terms, wf.cpp_handle, int(maxm), float(cutoff))
    return mps.MPS(self, cpp_handle=h)


def _mps_moments(self, names, target, A, B, dq, wf, emin, emax, scale, n,
                 truncate=False):
    """(mus, bound): the moments <A^dag 0|T_k(H~)|B 0> of one channel on
    an MPS backend and their bound, the product of the norms of A^dag|0>
    and B|0>, with the truncation checks of kpmdmrg. truncate: with the
    energy filter, and the checks of kpmwindow"""
    from . import multioperator
    from .kpmdmrg import (kpm_bond_dimension, check_kpm_truncation,
                          check_kpm_first_moments, _bound)
    m = kpm_bond_dimension(self)
    big = APPLY_BOND_FACTOR*m
    vi = apply_charged(self, names, B, dq, wf, big, APPLY_CUTOFF)
    vj = apply_charged(self, names, A.get_dagger(), dq, wf, big,
                       APPLY_CUTOFF)
    norm = abs(complex(vi.dot(vi)).real)*abs(complex(vj.dot(vj)).real)
    if not norm > 0.0:
        return None  # B|0> or A^dag|0> is zero: the channel is zero
    bound = _bound(vi, vj)
    H = self.hamiltonian
    X = (symbolic(H) - 0.5*(emin + emax)*multioperator.identity())*scale
    if self.itensor_version == "julia_live":
        from .mpsjulialive import dynamics as dynamicsjl
        mus = dynamicsjl.general_kpm_moments(self, X, vi, vj, int(n),
                                             self.kpm_accelerate)
        return mus, bound
    s = self._session
    from .mpsalgebra import push_sweep_params
    push_sweep_params(self)
    if truncate:
        mu0 = complex(vj.dot(vi))
        mu1 = complex(s.overlap_aMb(vj.cpp_handle, X.to_terms(),
                                    vi.cpp_handle))
        # the filter depends on the bonds of the vector it reads, so the
        # recursion starts from vectors at kpmmaxm and kpmcutoff, as in the
        # route of a pair that keeps the charge
        vi = apply_charged(self, names, B, dq, wf, m, self.kpmcutoff)
        vj = apply_charged(self, names, A.get_dagger(), dq, wf, m,
                           self.kpmcutoff)
        mus = _filtered_moments(self, X.to_terms(), vi.cpp_handle,
                                vj.cpp_handle, m, int(n), target)
        from . import kpmwindow
        kpmwindow.check_charged_window(self, vi.cpp_handle, vj.cpp_handle,
                                       X.to_terms(), mus, (mu0, mu1), bound)
        return mus, bound
    if self.itensor_version == "python":
        mus = s.general_kpm(X.to_terms(), vi.cpp_handle, vj.cpp_handle, m,
                            self.kpm_accelerate, int(n), self.kpmcutoff,
                            sector=sorted(target.items()))
    else:
        mus = s.general_kpm(X.to_terms(), vi.cpp_handle, vj.cpp_handle, m,
                            self.kpm_accelerate, int(n), self.kpmcutoff)
    gap = getattr(s, "kpm_doubling_gap", None)
    check_kpm_truncation(self, gap() if callable(gap) else gap)
    mu0 = complex(vj.dot(vi))
    mu1 = complex(s.overlap_aMb(vj.cpp_handle, X.to_terms(), vi.cpp_handle))
    check_kpm_first_moments(self, mus, (mu0, mu1), bound)
    return mus, bound


def _filtered_moments(self, terms, vi, vj, m, n, target):
    """general_kpm with the energy filter on every vector"""
    s = self._session
    if self.itensor_version == 3:
        return s.general_kpm_truncated(
            terms, vi, vj, m, self.kpm_accelerate, n, self.kpmcutoff,
            self.kpm_truncate_dK, self.kpm_truncate_nsweeps,
            self.kpm_truncate_threshold)
    from .kpmdmrg import _sync_kpm_energy_truncation
    _sync_kpm_energy_truncation(self, enabled=True)
    try:
        return s.general_kpm(terms, vi, vj, m, self.kpm_accelerate, n,
                             self.kpmcutoff, sector=sorted(target.items()))
    finally:  # the flag holds for this call only
        _sync_kpm_energy_truncation(self, enabled=False)


# -- ED -------------------------------------------------------------------

LEAK_TOL = 1e-10  # the tolerance of sectorbuild.sector_matrix


def _ed_block(obj, objT, MO):
    """The matrix of MO from the sector of obj to the sector of objT, as
    a sparse (dim T, dim q) array, without the full space: the entries of
    MO from the basis states of obj's sector (sectorbuild._apply_terms),
    those that stay in it when objT is the same sector (the S^z of a sum of
    Sx and Sz) and else those that leave it, placed on the basis states of
    objT's. An entry outside of the target sector is refused only above LEAK_TOL times the
    largest entry of one term, as in sectorbuild.sector_matrix: S+ written
    in Sx and Sy with complex coefficients leaves its S- part at rounding
    and not at zero."""
    from scipy import sparse
    from .edtk import sectorbuild
    terms = sectorbuild._terms(MO, obj)
    if terms is None:
        name, site = sectorbuild.first_without_local(obj, MO)
        raise NotImplementedError(
            "KPM in a sector on ED: the factor %s on site %s has no local "
            "description, so the operator cannot be built between two "
            "sectors" % (name, site))
    cols, colsT = obj._sector_cols, objT._sector_cols
    inside = sectorbuild._Sum((len(cols), len(cols)))
    (src, cur, val), amax = sectorbuild._apply_terms(terms, cols, False,
                                                     inside)
    inside = inside.result()
    same = np.array_equal(cols, colsT)
    p = sectorbuild.positions(colsT, cur)
    outside = np.abs(val[p < 0])
    if not same: outside = np.append(outside, np.abs(inside.data))
    if np.any(outside > LEAK_TOL*amax):
        raise ValueError(
            "KPM in a sector on ED: the operator reaches basis states "
            "outside the target sector, so it does not carry one charge")
    if same: return inside
    ok = p >= 0
    M = sparse.coo_matrix((val[ok], (p[ok], src[ok])),
                          shape=(len(colsT), len(cols)))
    return M.tocsr()


def _ed_moments(self, target, A, B, state, emin, emax, scale, n):
    """(mus, bound), as _mps_moments: the Chebyshev moments
    <A^dag 0|T_k(H~)|B 0> of one channel on ED,
    on H of the target sector, n + 2 of them as the MPS loops return"""
    from scipy import sparse
    obj, v0 = state
    objT = _ed_target(self, target)
    vi = _ed_block(obj, objT, B) @ v0
    vj = _ed_block(obj, objT, A.get_dagger()) @ v0
    if not (np.linalg.norm(vi) > 0.0 and np.linalg.norm(vj) > 0.0):
        return None
    h = sparse.csr_matrix(objT.get_hamiltonian())
    c = 0.5*(emin + emax)
    hs = lambda x: scale*(h @ x - c*x)
    from .algebra.kpm import check_kpm_moment
    bound = float(np.linalg.norm(vi)*np.linalg.norm(vj))
    out = [np.vdot(vj, vi)]
    a0, a1 = vi, hs(vi)
    out.append(np.vdot(vj, a1))
    for _ in range(n):
        a2 = 2.0*hs(a1) - a0
        out.append(np.vdot(vj, a2))
        check_kpm_moment(out[-1], bound)
        a0, a1 = a1, a2
    return out, bound
