"""The check of the energy-filtered KPM route (kpm_energy_truncate=True,
itensor_version=3 and "python").

The route expands the correlator on the window [E0, E0 + Ws] that
kpm_scale sets, and filters every Chebyshev vector by the local Krylov
projection of Holzner et al., PRB 83, 195115 (2011), Sec. III-B
(pyitensor/kpm_energy_truncation.py, Chain::kpm_energy_truncate on v3):
t_0 = B|GS>, the bra A^dagger|GS> of a cross pair, t_1 = H' t_0 and every
later vector, before it gives a moment or feeds the recursion. When the
window is too small for the correlator, the local filter removes weight
inside the window as well as outside it, and the curve comes back wrong
while every moment stays below its bound. Only the end where the filter
wipes out a whole vector raises (docs/known_issue_kpm_energy_truncation_
window.md).

Three readings of the route, none of which changes the curve:

- The first two moments of the unfiltered t_0 and t_1, applied at
  kpmmaxm as the route applies them, against the brackets of the vectors
  applied with nothing truncated (kpmdmrg.check_kpm_first_moments): the
  kpmmaxm check of every KPM route, which warns naming kpmmaxm.
- What the filter did to the first two moments: the weight it removed,
  |<t0'|t0> - mu_0|, and the change of the first moment,
  |<t0'|H'|t0> - mu_1|, with mu_0 and mu_1 the route's own filtered
  moments and t0, t0' the unfiltered vectors, relative to ||t0|| ||t0'||.
  For a cross pair also the squared norm the filter removes from each
  vector of the pair, relative to its own, since the bracket can miss
  what is removed from one of them; for an autocorrelator that is the
  weight removed. For an exact projector the weight removed is the weight
  of the correlator outside the window.
- The doubling gap of the accelerated recursion of an autocorrelator
  (kpm_doubling_gap, the same reading as the unfiltered route): the
  largest |<t0|t_k> - mu_k| over the orders both carry, relative to mu_0.
  With every vector filtered it is zero for an exact projector, so it
  reads the error of the local projection, and a kpmmaxm that cuts the
  later vectors.

The route warns naming kpm_scale when one of the numbers of the second
reading is above KPM_WINDOW_WEIGHT_TOL, or the gap above
KPM_WINDOW_GAP_TOL. The numbers are kept as chain.kpm_window_certificate.
"""
import warnings

import numpy as np


# The tolerances of the two readings, the author's pick of 2026-12-19
# (docs/known_issue_kpm_energy_truncation_window.md). The gap is relative
# to mu_0. The local projection has an error of its own, so a healthy
# filtered curve has a gap above the 1e-3 of the unfiltered route: 3.7e-3
# to 4.1e-3 at delta=0.2, 8.8e-3 to 1.8e-2 at delta=0.1 and 2.8e-2 to
# 3.6e-2 at delta=0.05 on the 6-site chain at kpm_scale=0.7. Measured on
# 6 to 14 sites, these two values leave no curve 2% or more off silent
# (1.9% at most), and warn on some curves 0.3% to 1% off; at 3e-2 and
# 1e-3, curves 3.5% off on 14 sites stayed silent. Do NOT lower the gap
# tolerance to 1e-3, which warns on every healthy 6-site run, and do NOT
# raise either value to quiet delta=0.05.
KPM_WINDOW_GAP_TOL = 1.5e-2

# The tolerance of the weight the filter removes from the first two
# moments, relative to ||t0|| ||t0'||.
KPM_WINDOW_WEIGHT_TOL = 3e-4


def _scaled_hamiltonian(self):
    """The rescaled H of the filtered route, the same operator the
    recursion expanded (the band edges are cached on the session)."""
    s = self._session
    if self.itensor_version == "python":
        return s._scaled_hamiltonian_gs_anchored(self.kpm_scale)[0]
    return s.scaled_hamiltonian_gs_anchored(self.kpm_scale, 0.025)[0]


def _norm_removed(self, psi, H):
    """||psi - P psi||^2/||psi||^2 for the route's own filter P."""
    s = self._session
    nrm = abs(s.overlap(psi, psi).real)
    if not nrm > 0.0:
        return 0.0
    if self.itensor_version == "python":
        from .pyitensor.kpm_energy_truncation import energy_truncate
        _, change = energy_truncate(psi.copy(), H, dK=self.kpm_truncate_dK,
                                    n_sweeps=self.kpm_truncate_nsweeps,
                                    threshold=self.kpm_truncate_threshold)
    else:
        _, _, change = s.kpm_energy_truncate(psi, H, self.kpm_truncate_dK,
                                             self.kpm_truncate_nsweeps,
                                             self.kpm_truncate_threshold)
    return float(change)/nrm


def window_probe(self, mi, mj, moments):
    """(certificate, (mu_0, mu_1), bound): what the route's filter did to
    its first two moments (module docstring), and the first two moments of
    the unfiltered t0 = mi|GS>, t0' = mj|GS> and t1 = H' t0, applied at
    kpmmaxm and kpmcutoff as the route applies them, with bound =
    ||t0|| ||t0'||. The local projection depends on the bond basis of the
    state it filters, and with nothing truncated (cutoff 0) v3 keeps bonds
    of 12 where at most 2 carry weight, through which it removed 5e-4 to
    1.2e-3 of t0 on the 6-site chain at kpm_scale=0.7, where the route's
    own t0 loses 1.4e-5; so the vectors are those of the route, and the
    filtered moments are the route's own."""
    from . import kpmdmrg
    from .mpsalgebra import truncation_override
    s = self._session
    gs = s.gs_wavefunction()
    same = mi.to_terms() == mj.to_terms()
    H = _scaled_hamiltonian(self)
    with truncation_override(self, kpmdmrg.kpm_bond_dimension(self),
                             self.kpmcutoff):
        v1 = s.apply_operator(mi.to_terms(), gs)
        v2 = v1 if same else s.apply_operator(mj.to_terms(), gs)
        t1 = s.apply_pure_operator(H, v1)
    mu0 = complex(s.overlap(v2, v1))
    mu1 = complex(s.overlap(v2, t1))
    n1 = abs(s.overlap(v1, v1).real)
    n2 = n1 if same else abs(s.overlap(v2, v2).real)
    bound = float(np.sqrt(n1*n2))
    if not bound > 0.0:
        cert = dict(weight_removed=0.0, first_moment_change=0.0,
                    filter_change=0.0)
        return cert, (mu0, mu1), bound
    removed = abs(mu0 - complex(moments[0]))/bound
    first = abs(mu1 - complex(moments[1]))/bound
    if same:
        change = removed
    else:
        change = max(_norm_removed(self, v1, H), _norm_removed(self, v2, H))
    cert = dict(weight_removed=float(removed),
                first_moment_change=float(first), filter_change=float(change))
    return cert, (mu0, mu1), bound


def check_energy_window(self, mi, mj, moments, emin, emax, scale):
    """Check the moments of a filtered KPM call (module docstring), keep
    the certificate as self.kpm_window_certificate, and warn naming
    kpm_scale when the filtered moments are not those of one spectrum."""
    from . import kpmdmrg
    probe, unfiltered, _ = window_probe(self, mi, mj, moments)
    # the kpmmaxm check of every KPM route, on the unfiltered t_0 and t_1;
    # the anchored window shifts by -(emin+emax)/2 as the others do
    exact, bound = kpmdmrg.correlator_first_moments(self, mi, mj, emin,
                                                    emax, scale)
    kpmdmrg.check_kpm_first_moments(self, unfiltered, exact, bound)
    outside = probe["weight_removed"]
    first = probe["first_moment_change"]
    change = probe["filter_change"]
    gap = getattr(self._session, "kpm_doubling_gap", None)
    gap = gap() if callable(gap) else gap
    if gap is None or not np.isfinite(gap) or gap < 0.0:
        gap = None  # the full recursion and a cross pair have none
    tol = KPM_WINDOW_WEIGHT_TOL
    warn = max(outside, first, change) > tol or \
        (gap is not None and gap > KPM_WINDOW_GAP_TOL)
    self.kpm_window_certificate = dict(probe,
        doubling_gap=None if gap is None else float(gap),
        kpm_scale=float(self.kpm_scale), warned=bool(warn))
    if not warn:
        return
    parts = []
    if gap is not None and gap > KPM_WINDOW_GAP_TOL:
        parts.append("the doubling identity of the filtered moments fails "
            "by %.2e of the total weight (tolerance %.0e): the local filter "
            "removes weight inside the window, or kpmmaxm=%d truncates the "
            "filtered vectors" % (gap, KPM_WINDOW_GAP_TOL,
                                  kpmdmrg.kpm_bond_dimension(self)))
    if max(outside, first, change) > tol:
        parts.append("the filter removes %.2e of the weight of B|GS>, "
            "changes its first moment by %.2e and the vectors by %.2e "
            "(tolerance %.0e): the window keeps only part of the spectrum, "
            "so the curve misses the rest above it, or the filter removes "
            "weight inside it" % (outside, first, change, tol))
    warnings.warn("KPM energy filter at kpm_scale=%.3g: %s. Raise kpm_scale, "
        "or set kpm_energy_truncate=False" % (self.kpm_scale,
                                              "; ".join(parts)),
        RuntimeWarning, stacklevel=5)
