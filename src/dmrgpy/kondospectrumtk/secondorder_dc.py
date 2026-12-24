import warnings

import numpy as np

from .stepfunctions import Theta

# T=0 second-order dI/dV via the dynamical correlator, avoiding explicit
# excited-state enumeration -- the natural DMRG-side counterpart of
# second_order_dIdV (conductance.py, which sums explicitly over ED
# eigenstates). At T=0 only the ground state is populated, so
#   sum_f |<f|S_alpha|GS>|^2 Theta0(eV-eps_f0)
# is exactly a Theta0-weighted cumulative integral of the T=0 dynamical
# structure factor S_aa(w) = sum_f |<f|S_alpha|GS>|^2 delta(w-eps_f0),
# which chain.get_dynamical_correlator already computes (as a function of
# w, broadened by its own `delta`/`eta` parameter) without ever
# diagonalizing beyond the ground state -- e.g. via submode="KPM" (a
# Chebyshev moment expansion) or "CVM" (correction-vector method), both
# already implemented for itensor_version=3 and itensor_version="python"
# (pyitensor) alike -- confirmed directly, this function works unmodified
# against a pyitensor chain (no compiled extension needed at all).
#
# Convention note: get_dynamical_correlator(name=(A,B)) computes
# G_AB(w) = <GS|A (w-H+E0+i*delta)^-1 B|GS>. To get the POSITIVE spectral
# weight sum_f |<f|B|GS>|^2 (not some other, possibly complex, bilinear
# combination), A must be B's own dagger: name=(B.get_dagger(), B) -- NOT
# name=(B,B) (confirmed directly: the "ED" submode does not
# auto-conjugate its first operator the way submode="EX" does).
#
# Verified (mode="ED", submode="ED", a small S=1/2 Zeeman-split system)
# against the already-validated excited-state-sum second_order_dIdV: sum
# rule (total spectral weight) matches to ~0.06%, and the swept dI/dV
# matches to within ~0.7% (the residual is the expected effect of the
# finite `delta` broadening the otherwise-sharp Theta0 threshold -- it
# shrinks as delta/es resolution are tightened). With mode="DMRG",
# submode="KPM" on a compiled itensor_version=3 backend (3-site chain,
# delta=2e-5, es of 800 points over +-3 meV) the swept dI/dV matches the
# exact sum to 0.2% of its maximum at every bias point, thresholds
# included. It used to be quoted as "a few tens of percent at the
# thresholds": that was the cumulative sum below, not KPM -- see
# _cumulative_theta0_weight (fixed 2026-09-12).


def _cumulative_theta0_weight(chain, op, eVs, mode, submode, delta, es,
                               **kwargs):
    """sum_f |<f|op|GS>|^2 [Theta0(eV-eps_f0) + Theta0(-eV-eps_f0)] for
    every eV in eVs (both tunneling directions, matching
    second_order_dIdV's convention), via a Theta0-weighted cumulative
    integral of the T=0 dynamical structure factor S(w) for
    A=op.get_dagger(), B=op."""
    x, S = chain.get_dynamical_correlator(
            mode=mode, submode=submode, name=(op.get_dagger(), op),
            delta=delta, es=es, **kwargs)
    # the correlator comes back on es exactly as the caller ordered it, and
    # both cumulative_trapezoid and np.interp need an increasing grid: on a
    # refined block appended after a coarse one, the unsorted grid was
    # 3.04 off a 6.97 peak (2026-09-24b audit, finding 17). A stable sort
    # leaves an increasing grid bit for bit as it was.
    x = np.asarray(x, dtype=float)
    S = np.asarray(S)
    order = np.argsort(x, kind="stable")
    x, S = x[order], S[order]
    S = S.real
    # the coverage of es, checked on what the correlator returned. The
    # cumulative weight starts at 0 on the lowest point and np.interp clamps
    # outside the grid, so a line sitting on or below x[0] is cut (the
    # elastic line at w=0 for es from 0: zero bias came out 0.000 against an
    # exact 1.037), and every transition above x[-1] is dropped. Whether a
    # line sits at the lower edge is read from S itself, not from es alone:
    # with a singlet ground state there is no elastic weight and es from 0
    # is harmless. The top test is only a necessary condition.
    if S.size and S[0] > 1e-2*np.max(S):
        warnings.warn(
            "second_order_dIdV_dc: the correlator is %.2g of its maximum at "
            "the lowest point of es (%.4g), so a line is cut by the lower "
            "edge of the grid and its weight is missing from the result "
            "(the elastic line at w=0 for a ground state with a moment); "
            "start es several delta below 0." % (S[0]/np.max(S), x[0]),
            RuntimeWarning, stacklevel=3)
    if x.size and len(eVs) and x[-1] < np.max(np.abs(eVs)):
        warnings.warn(
            "second_order_dIdV_dc: the largest es (%.4g) is below max|eV| "
            "(%.4g), so the transitions between them are missing from the "
            "result; run es past max|eV| by several delta."
            % (x[-1], np.max(np.abs(eVs))), RuntimeWarning, stacklevel=3)
    # cumulative integral from -inf up to each x point, by the trapezoid
    # rule -- NOT np.cumsum(S)*dw, which counts the whole bin around x_i
    # as lying below x_i and so, exactly at a threshold (where S is a
    # delta-like peak a few bins wide), attributes far more than half of
    # that peak's weight to eV=eps_f0: measured on a 3-site chain with
    # submode="KPM", delta=2e-5, the value at eV=0 came out 1.033
    # against an exact 0.808 while every other point agreed to 1e-4.
    from scipy.integrate import cumulative_trapezoid
    cum = cumulative_trapezoid(S, x, initial=0.)
    return np.interp(eVs, x, cum) + np.interp(-eVs, x, cum)


# How far the grid es has to pass the two ends of the spectrum at T>0, in
# units of kT: past -max|eV| and max|eV| the thermal step Theta(-x) is
# (x-1) e^-x, 7e-4 at x = 10, and below w=0 the weight falls as e^{w/kT}
THERMAL_MARGIN = 10.


def _thermal_theta_weight(chain, op, eVs, mode, submode, delta, es, kT,
                          **kwargs):
    """1/Z sum_if e^{-E_i/kT} |<f|op|i>|^2 [Theta((eV-eps_fi)/kT) +
    Theta((-eV-eps_fi)/kT)], eps_fi = E_f - E_i, for every eV: the integral
    of the two thermal steps of second_order_dIdV over the dynamical
    structure factor at the temperature kT, which has weight at w<0 too."""
    x, S = chain.get_dynamical_correlator(
            mode=mode, submode=submode, name=(op.get_dagger(), op),
            delta=delta, es=es, T=kT, **kwargs)
    x = np.asarray(x, dtype=float)
    order = np.argsort(x, kind="stable")
    x, S = x[order], np.asarray(S)[order].real
    from scipy.integrate import trapezoid
    return np.array([trapezoid(S*(Theta((v-x)/kT) + Theta((-v-x)/kT)), x)
                     for v in eVs])


def _check_thermal_grid(eVs, es, delta, kT):
    """The grid es of the T>0 route, which has no default"""
    lo, hi = np.min(es), np.max(es)
    top = np.max(np.abs(eVs)) if len(eVs) else 0.
    if lo > -THERMAL_MARGIN*kT or hi < top + THERMAL_MARGIN*kT:
        warnings.warn(
            "second_order_dIdV_dc: at T>0 the transitions from the excited "
            "states lie at w<0 and the steps are several kT wide, and es, "
            "from %.4g to %.4g, does not cover -%g kT to max|eV| + %g kT "
            "(%.4g to %.4g), so weight can be missing from the result"
            % (lo, hi, THERMAL_MARGIN, THERMAL_MARGIN, -THERMAL_MARGIN*kT,
               top + THERMAL_MARGIN*kT), RuntimeWarning, stacklevel=3)
    if len(es) > 1:
        x = np.sort(es)
        step = np.max(np.diff(x)[(x[1:] > -THERMAL_MARGIN*kT) &
                (x[:-1] < top + THERMAL_MARGIN*kT)], initial=0.)
        if step > 1.2*delta:
            warnings.warn(
                "second_order_dIdV_dc: the spacing of es (%.3g) is larger "
                "than delta (%.3g), so the integral over the correlator is "
                "not resolved" % (step, delta), RuntimeWarning, stacklevel=3)


def second_order_dIdV_dc(chain, site, eVs, T0=1.0, U=0.0, mode="DMRG",
                          submode="KPM", delta=2e-6, es=None, kT=0.,
                          **kwargs):
    """T=0 second-order dI/dV (eq. "conductance"), computed via the
    dynamical correlator instead of the explicit excited-state sum
    conductance.second_order_dIdV uses -- see module docstring. Matches
    that function's return convention (units of 2*pi*e^2*T0^2/hbar,
    U^2 elastic term added directly since it needs no dynamical
    information).

    delta: broadening of the dynamical correlator; controls how sharply
    the Theta0 threshold is resolved (smaller delta -> sharper, but needs
    a correspondingly fine `es` grid to stay well resolved).
    es: frequency grid passed to get_dynamical_correlator. Required (no
    default): it must cover every eigenstate transition energy from the
    ground state below max|eV|, i.e. run from several delta below w=0
    (the elastic weight sits there, and the cumulative integral starts at
    the lowest point of es) to several delta above max|eV|, at several
    times finer spacing than delta near the lines, and may be non-uniform
    and in any order (it is sorted before integrating, so a refined block
    can simply be appended to a coarse grid) -- the transitions
    are properties of the chain's own spectrum, not of the eVs sweep
    range, so guessing a default from eVs alone is unsafe (confirmed
    directly: doing so silently misses real transitions whenever the eVs
    sweep happens to be narrower than, or offset from, the system's
    actual energy scale). Transitions above max|eV| do not enter this
    term, since Theta0(eV-eps) vanishes for them; the potential-
    interference term (potentialdc.third_order_potential_dIdV_dc) is
    different, it needs every transition up to the top of the S_k
    spectrum, so an es shared with it (as get_kondo_spectrum does) must
    meet that stricter requirement.

    mode/submode: forwarded to chain.get_dynamical_correlator (e.g.
    mode="ED", submode="ED" for an exact small-system check; mode="DMRG",
    submode="KPM"|"CVM" for itensor_version=3).

    kT: the temperature in the units of the Hamiltonian. Above 0 the
    correlator is the thermal one (thermalmps.py on DMRG) and the steps are
    the thermal ones of second_order_dIdV, so electrodes and sample are at
    the same temperature. Then es has to run from about -10 kT to max|eV| +
    10 kT with a spacing below delta, and delta has to be small against kT
    and not against the lines."""
    eVs = np.asarray(eVs, dtype=float)
    if es is None:
        raise ValueError(
            "es must be given explicitly: it needs to cover every "
            "eigenstate transition energy relevant to this system, which "
            "the eVs sweep range alone does not determine")

    Sminus = chain.Sx[site] + (-1j)*chain.Sy[site]
    Splus = chain.Sx[site] + 1j*chain.Sy[site]
    Sz = chain.Sz[site]

    if kT > 0.:
        _check_thermal_grid(eVs, np.asarray(es, dtype=float), delta, kT)

    def weight(op):
        if kT > 0.:
            return _thermal_theta_weight(chain, op, eVs, mode, submode,
                                         delta, es, kT, **kwargs)
        return _cumulative_theta0_weight(chain, op, eVs, mode, submode,
                                          delta, es, **kwargs)

    spin_term = 0.5*weight(Sminus) + 0.5*weight(Splus) + weight(Sz)
    # 4*|U|^2, not the bare |U|^2 of eq. "Matrix1sq" -- see the "SA factor"
    # note in conductance.py's module docstring
    U_term = 4*(U**2)*np.ones_like(eVs)
    return 2*np.pi*T0**2*(spin_term + U_term)
