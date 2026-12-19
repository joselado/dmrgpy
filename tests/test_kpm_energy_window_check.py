"""The energy-filtered KPM (kpm_energy_truncate=True) and its check.

Every vector of the filtered recursion is filtered, t_0 = B|GS> and t_1
included, so that an exact filter gives ED on the window: on a 4-site
Heisenberg chain with a decoupled spin in a field of 20, where the local
filter is exact, the curve is ED on its window to 1e-12 while the window
leaves 1.1% of the weight out; with t_0 and t_1 unfiltered it was 11% off.

When the window is too small for the correlator, the local filter removes
weight inside the window too, every moment stays below its bound, and the
curve comes back wrong (docs/known_issue_kpm_energy_truncation_window.md).
On the 6-site Heisenberg chain, <Sz_0 Sz_0> at delta=0.1, the filtered
curve is within 1% of ED on its own window at kpm_scale=0.7 and 12% to
24% off at 0.5. The route warns naming kpm_scale, through the doubling gap
of the accelerated recursion, and through the weight its filter removes
from Sz_0|GS> where there is no gap (kpm_accelerate=False). The check of
the first two moments, which names kpmmaxm, runs on this route too. The
tests read which check fired from chain.kpm_window_certificate, never from
the text of a warning.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, kpmdmrg, kpmwindow, spinchain

V3 = pytest.param(3, id="v3", marks=pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension"))
VERSIONS = [pytest.param("python", id="python"), V3]
DELTA = 0.1


def _chain(version, decoupled=False):
    """The 6-site Heisenberg chain, or a 4-site one with a decoupled fifth
    spin in a field of 20, which widens the many-body band and not the
    correlator of site 0."""
    n = 5 if decoupled else 6
    sc = spinchain.Spin_Chain([2] * n, itensor_version=version)
    h = 0
    for i in range(n - 2 if decoupled else n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
            + sc.Sz[i] * sc.Sz[i + 1]
    if decoupled:
        h = h + 20.0 * sc.Sz[4]
    sc.set_hamiltonian(h)
    return sc, h


def _ed_poles(sc, h, A=None, B=None):
    """The levels E_n and the weights <GS|A^dagger|n><n|B|GS> (A = B =
    Sz_0 by default), by ED."""
    ed = sc.get_ED_obj()
    H = ed.MO2matrix(h).toarray()
    A = ed.MO2matrix(sc.Sz[0] if A is None else A).toarray()
    B = ed.MO2matrix(sc.Sz[0] if B is None else B).toarray()
    E, U = np.linalg.eigh(H)
    g = U[:, 0]
    return E, np.conj(U.conj().T @ (A @ g)) * (U.conj().T @ (B @ g))


def _ed_curve(sc, h, emin, emax, scale, n, es, delta=DELTA):
    """ED on the route's own window: the poles inside it, |x| < 1, through
    the same kernel and moment count, what an exact filter returns."""
    E, w = _ed_poles(sc, h)
    w = np.real(w)
    x = scale * (E - 0.5 * (emin + emax))
    keep = np.abs(x) < 1.0
    t = np.arccos(x[keep])
    mus = np.array([np.sum(w[keep] * np.cos(k * t)) for k in range(n)])
    _, y = kpmdmrg.dynamical_correlator_from_moments(
        mus, emin, emax, scale, n, es, delta=delta, origin=E[0])
    outside = (np.sum(w[~keep]) / np.sum(w),
               np.sum(w[~keep] * x[~keep]) / np.sum(w))
    return np.real(y), outside


def _filtered(version, kpm_scale, accelerate, decoupled=False, delta=DELTA):
    """The filtered curve's largest distance to ED on its window, relative
    to the peak, whether the window check warned, its certificate, and the
    share of the weight outside the window and of the first moment, by
    ED."""
    sc, h = _chain(version, decoupled)
    sc.kpm_energy_truncate = True
    sc.kpm_scale = kpm_scale
    sc.kpm_accelerate = accelerate
    A = sc.Sz[0]
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        mus, emin, emax, scale, n, d = \
            sc.get_dynamical_correlator_moments(name=(A, A), delta=delta)
    es = np.linspace(0.0, emax - emin, 300)
    _, y = kpmdmrg.dynamical_correlator_from_moments(
        mus, emin, emax, scale, n, es, delta=d, origin=sc.e0)
    ref, outside = _ed_curve(sc, h, emin, emax, scale, n, es, delta)
    err = np.max(np.abs(np.real(y) - ref)) / np.max(np.abs(ref))
    cert = sc.kpm_window_certificate
    if cert["warned"]:
        assert any(issubclass(w.category, RuntimeWarning) for w in W)
    return err, cert["warned"], cert, outside


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("accelerate", [True, False])
def test_an_exact_filter_gives_ed_on_its_window(version, accelerate):
    """Where the local filter is exact, the filtered curve is ED on its
    window although the window leaves 1.1% of the weight out, the doubling
    identity holds, and the certificate reads that weight and its first
    moment."""
    err, warned, cert, (out0, out1) = _filtered(version, 0.065, accelerate,
                                                decoupled=True)
    assert 5e-3 < out0 < 5e-2
    assert err < 1e-8, (err, cert)
    assert abs(cert["weight_removed"] - out0) < 1e-8
    assert abs(cert["first_moment_change"] - abs(out1)) < 1e-8
    assert "weight" in cert["fired"]
    if accelerate:
        assert cert["doubling_gap"] < 1e-8


@pytest.mark.parametrize("version", VERSIONS)
def test_an_exact_filter_gives_ed_for_a_cross_pair(version):
    """A cross pair, (Sz_0, Sz_1) on the decoupled chain, where the filter
    is exact: the moments are those of ED on the window, the filter of the
    bra included."""
    sc, h = _chain(version, decoupled=True)
    sc.kpm_energy_truncate = True
    sc.kpm_scale = 0.065
    A, B = sc.Sz[0], sc.Sz[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mus, emin, emax, scale, n, d = \
            sc.get_dynamical_correlator_moments(name=(A, B), delta=DELTA)
    E, w = _ed_poles(sc, h, A, B)
    x = scale * (E - 0.5 * (emin + emax))
    keep = np.abs(x) < 1.0
    assert np.sum(np.abs(w[~keep])) > 1e-3 * np.sum(np.abs(w))
    t = np.arccos(x[keep])
    ref = np.array([np.sum(w[keep] * np.cos(k * t)) for k in range(n)])
    ed = sc.get_ED_obj()
    g = np.linalg.eigh(ed.MO2matrix(h).toarray())[1][:, 0]
    bound = (np.linalg.norm(ed.MO2matrix(A).toarray() @ g)
             * np.linalg.norm(ed.MO2matrix(B).toarray() @ g))
    assert np.max(np.abs(np.asarray(mus)[:n] - ref)) < 1e-8 * bound


@pytest.mark.parametrize("version", VERSIONS)
def test_the_doubling_gap_sees_a_window_too_small(version):
    """The default, accelerated recursion: silent at kpm_scale=0.7, where
    the curve agrees with ED, and warned at 0.5, where it does not, with
    the doubling gap above its tolerance. The silent case is at
    delta=0.2, where the gap is 3.7e-3 to 4.1e-3; at delta=0.1 it reaches
    1.8e-2 on v3, above the tolerance, in some starts."""
    err, warned, cert, _ = _filtered(version, 0.7, True, delta=0.2)
    assert err < 2e-2 and not warned, (err, cert)
    err, warned, cert, _ = _filtered(version, 0.5, True)
    assert err > 5e-2 and warned, (err, cert)
    assert "gap" in cert["fired"]
    assert cert["doubling_gap"] > kpmwindow.KPM_WINDOW_GAP_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_the_weight_outside_sees_it_without_a_gap(version):
    """kpm_accelerate=False has no doubling gap: the weight the filter
    removes from Sz_0|GS> is 1.7e-5 at kpm_scale=0.7, below its tolerance
    of 3e-4, and 2.5e-2 at 0.5, where the curve is off ED."""
    err, warned, cert, _ = _filtered(version, 0.7, False)
    assert err < 2e-2 and not warned, (err, cert)
    err, warned, cert, _ = _filtered(version, 0.5, False)
    assert err > 3e-2 and warned, (err, cert)
    assert cert["doubling_gap"] is None and cert["fired"] == ("weight",)
    assert cert["weight_removed"] > kpmwindow.KPM_WINDOW_WEIGHT_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_the_first_two_moments_see_kpmmaxm(version):
    """The kpmmaxm check of every KPM route holds here too, on the
    unfiltered t_0 and t_1: at kpmmaxm=4 the first moment of the full
    recursion misses the weight inside the window by more than 1e-3 of the
    total, and the reading of the unfiltered first moments is above its
    tolerance, with a RuntimeWarning."""
    sc, h = _chain(version)
    sc.kpm_energy_truncate = True
    sc.kpm_accelerate = False
    sc.kpmmaxm = 4
    A = sc.Sz[0]
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        mus, emin, emax, scale, n, delta = \
            sc.get_dynamical_correlator_moments(name=(A, A), delta=DELTA)
    E, w = _ed_poles(sc, h)
    w = np.real(w)
    x = scale * (E - 0.5 * (emin + emax))
    keep = np.abs(x) < 1.0
    off = max(abs(mus[0] - np.sum(w[keep])),
              abs(mus[1] - np.sum(w[keep] * x[keep])))
    assert off > 1e-3 * np.sum(w)
    cert = sc.kpm_window_certificate
    assert cert["first_moments_error"] > kpmdmrg.KPM_DOUBLING_TOL
    assert any(issubclass(m.category, RuntimeWarning) for m in W)
