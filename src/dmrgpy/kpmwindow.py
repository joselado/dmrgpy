"""The check of the energy-filtered KPM route (kpm_energy_truncate=True,
itensor_version=3 and "python").

The route expands the correlator on the window [E0, E0 + Ws] that
kpm_scale sets, and filters every Chebyshev vector from t_2 on by the
local Krylov projection of Holzner et al., PRB 83, 195115 (2011), Sec.
III-B (pyitensor/kpm_energy_truncation.py, Chain::kpm_energy_truncate on
v3). t_0 = B|GS> and t_1 = H' t_0 are never filtered. When the window is
too small for the correlator, the filter removes weight inside the window
as well as outside it, and the moments of the filtered vectors no longer
belong to one spectrum: the curve gets spikes at the window edges and
wrong amplitudes, while every moment stays below its bound. Before this
check only the end where the filter wipes out a whole vector raised
(docs/known_issue_kpm_energy_truncation_window.md).

Three readings of the route, each against the exact one, and none of them
changes the curve:

- The first two moments against the brackets of the vectors applied with
  nothing truncated (kpmdmrg.check_kpm_first_moments). t_0 and t_1 are
  not filtered, so this is the kpmmaxm check of every KPM route, and it
  warns naming kpmmaxm.
- The filter applied to t_0 itself, with the route's own H' and settings:
  the weight it removes, |<t0'|t0> - <t0'|P t0>|, and the change of the
  first moment, |<t0'|H'|t0> - <t0'|H'|P t0>|, both relative to
  ||t0|| ||t0'||, and the squared norm it removes from each of the two
  vectors, relative to its own. For an autocorrelator and a filter that
  is a projector the three are one number, the weight of the correlator
  outside the window; measured, the local filter removes 0.6 to 27 times
  that weight. Measured on 6- and 10-site chains, it is at most 6.4e-4
  where the curve is within 1% of ED on the same window, and 1.9e-3 or
  more on every curve 9% or more off because of the window. It is the
  only reading of the full recursion (kpm_accelerate=False) and of a
  cross pair, and the weaker one: it sees t0 only, so curves up to 4.6%
  off stayed silent there, and so did one 11% off where kpmmaxm cuts the
  later vectors.
- The doubling gap of the accelerated recursion of an autocorrelator
  (kpm_doubling_gap, the same reading as the unfiltered route): the
  largest |<t0|t_k> - mu_k| over the orders both carry, relative to mu_0.
  It reads the error of the local projection, and the weight outside the
  window too, since the doubling formula takes the unfiltered mu_0 and
  mu_1, and it sees a kpmmaxm that cuts the later vectors. Measured, the
  curve error is 0.3 to 5 times the gap, as on the unfiltered route.

The route warns naming kpm_scale when one of the first three numbers is
above KPM_DOUBLING_TOL, or the gap above KPM_WINDOW_GAP_TOL. Measured on
the accelerated route, on both backends, over the 6-site Heisenberg chain
at delta 0.05, 0.1 and 0.2 (30 starts at the edge cases), the 10-site
J1-J2 chain at J2=0.3, the 10-site t-t'-V chain and a cross pair: no
curve within 0.8% of ED on its window warned, every curve 2.9% or more
off did, and in between it goes either way. At the default
kpm_scale=0.7 the 6-site chain never warned at delta 0.1 and 0.2, and
warned at delta=0.05, with the curve 0.9% to 1.3% off, in 26 of 30
starts on v3 and 2 of 30 on "python". The numbers are kept as
chain.kpm_window_certificate.
"""
import warnings

import numpy as np


# The tolerance of the doubling gap of the filtered recursion, relative to
# mu_0. The local projection has an error of its own, so a healthy filtered
# curve has a gap above the 1e-3 of the unfiltered route: on the 6-site
# Heisenberg chain, <Sz_0 Sz_0> at delta=0.1, the gap is 7.7e-3 to 1.6e-2
# over 30 starts on each backend at the default kpm_scale=0.7, with the
# curve 0.4% to 0.7% off ED on the same window, and at 0.65 it is 3.0e-2
# to 4.5e-2 with the curve 2.9% to 3.7% off. The healthy gap grows with
# the number of moments: at kpm_scale=0.7 it is 3.3e-3 at delta=0.2,
# 0.8e-2 to 1.6e-2 at 0.1 and 2.8e-2 to 4.1e-2 at 0.05. Do NOT lower it
# to 1e-3: every healthy 6-site run would warn.
KPM_WINDOW_GAP_TOL = 3e-2


def _filter(self, psi, H):
    """(P psi, ||psi - P psi||^2): psi filtered by the route's own energy
    truncation with the rescaled H of the route, as a new MPS handle, and
    the squared norm it removed (Holzner's Eq. 41); psi is untouched."""
    s = self._session
    if self.itensor_version == "python":
        from .pyitensor.kpm_energy_truncation import energy_truncate
        out = psi.copy()
        _, change = energy_truncate(out, H, dK=self.kpm_truncate_dK,
                                    n_sweeps=self.kpm_truncate_nsweeps,
                                    threshold=self.kpm_truncate_threshold)
        return out, float(change)
    out, _, change = s.kpm_energy_truncate(psi, H, self.kpm_truncate_dK,
                                           self.kpm_truncate_nsweeps,
                                           self.kpm_truncate_threshold)
    return out, float(change)


def _scaled_hamiltonian(self):
    """The rescaled H of the filtered route, the same operator the
    recursion expanded (the band edges are cached on the session)."""
    s = self._session
    if self.itensor_version == "python":
        return s._scaled_hamiltonian_gs_anchored(self.kpm_scale)[0]
    return s.scaled_hamiltonian_gs_anchored(self.kpm_scale, 0.025)[0]


def window_probe(self, mi, mj):
    """What the route's filter P does to t0 = mi|GS> and t0' = mj|GS>:
    a dict with weight_removed = |<t0'|t0> - <t0'|P t0>| and
    first_moment_change = |<t0'|H'|t0> - <t0'|H'|P t0>|, relative to
    ||t0|| ||t0'||, and filter_change, the largest ||t - P t||^2/||t||^2
    of the two vectors. For an autocorrelator and a filter that is a
    projector the three are one number, the weight outside the window. The
    vectors are applied as the route applies them, at kpmmaxm and
    kpmcutoff: the local projection depends on the bond basis of the state
    it filters, and with nothing truncated (cutoff 0) v3 keeps bonds of 12
    where at most 2 carry weight, through which it removed 5e-4 to 1.2e-3
    of t0 on the 6-site chain at kpm_scale=0.7, where "python" and the
    route's own t0 lose 1.4e-5."""
    from . import kpmdmrg
    from .mpsalgebra import truncation_override
    s = self._session
    gs = s.gs_wavefunction()
    same = mi.to_terms() == mj.to_terms()
    with truncation_override(self, kpmdmrg.kpm_bond_dimension(self),
                             self.kpmcutoff):
        v1 = s.apply_operator(mi.to_terms(), gs)
        v2 = v1 if same else s.apply_operator(mj.to_terms(), gs)
    H = _scaled_hamiltonian(self)
    p1, c1 = _filter(self, v1, H)
    n1 = abs(s.overlap(v1, v1).real)
    n2 = n1 if same else abs(s.overlap(v2, v2).real)
    change = c1/n1 if n1 > 0.0 else 0.0
    if not same:
        c2 = _filter(self, v2, H)[1]
        change = max(change, c2/n2 if n2 > 0.0 else 0.0)
    mu0 = complex(s.overlap(v2, v1))
    mu1 = complex(s.overlap_aMb_operator(v2, H, v1))
    w0 = complex(s.overlap(v2, p1))
    w1 = complex(s.overlap_aMb_operator(v2, H, p1))
    bound = float(np.sqrt(n1*n2))
    if not bound > 0.0:
        return dict(weight_removed=0.0, first_moment_change=0.0,
                    filter_change=0.0)
    return dict(weight_removed=abs(mu0 - w0)/bound,
                first_moment_change=abs(mu1 - w1)/bound,
                filter_change=float(change))


def check_energy_window(self, mi, mj, moments, emin, emax, scale):
    """Check the moments of a filtered KPM call (module docstring), keep
    the certificate as self.kpm_window_certificate, and warn naming
    kpm_scale when the filtered moments are not those of one spectrum."""
    from . import kpmdmrg
    # the kpmmaxm check of every KPM route: t_0 and t_1 are not filtered,
    # and the anchored window shifts by -(emin+emax)/2 as the others do
    exact, bound = kpmdmrg.correlator_first_moments(self, mi, mj, emin,
                                                    emax, scale)
    kpmdmrg.check_kpm_first_moments(self, moments, exact, bound)
    probe = window_probe(self, mi, mj)
    outside = probe["weight_removed"]
    first = probe["first_moment_change"]
    # the change of each vector too: for a cross pair the bracket of the
    # first two can miss what the filter removes from one of them
    change = probe["filter_change"]
    gap = getattr(self._session, "kpm_doubling_gap", None)
    gap = gap() if callable(gap) else gap
    if gap is None or not np.isfinite(gap) or gap < 0.0:
        gap = None  # the full recursion and a cross pair have none
    tol = kpmdmrg.KPM_DOUBLING_TOL
    warn = max(outside, first, change) > tol or \
        (gap is not None and gap > KPM_WINDOW_GAP_TOL)
    self.kpm_window_certificate = dict(probe,
        doubling_gap=None if gap is None else float(gap),
        kpm_scale=float(self.kpm_scale), warned=bool(warn))
    if not warn:
        return
    gap_text = "" if gap is None else (
        "the doubling identity of the filtered moments fails by %.2e of "
        "the total weight (tolerance %.0e), " % (gap, KPM_WINDOW_GAP_TOL))
    warnings.warn("KPM energy filter: the filtered moments are not those "
        "of one spectrum: %sthe filter removes %.2e of the weight of "
        "B|GS>, changes its first moment by %.2e and the vector by %.2e "
        "(tolerance %.0e). The window kpm_scale=%.3g is too small for "
        "this correlator, or kpmmaxm=%d truncates the filtered vectors; "
        "raise kpm_scale, then kpmmaxm, or set kpm_energy_truncate=False"
        % (gap_text, outside, first, change, tol, self.kpm_scale,
           kpmdmrg.kpm_bond_dimension(self)),
        RuntimeWarning, stacklevel=5)
