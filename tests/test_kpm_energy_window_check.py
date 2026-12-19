"""The check of the energy-filtered KPM (kpm_energy_truncate=True).

When the window that kpm_scale sets is too small for the correlator, the
filter keeps every moment below its bound and the curve comes back wrong
and silent (docs/known_issue_kpm_energy_truncation_window.md). On the
6-site Heisenberg chain, <Sz_0 Sz_0> at delta=0.1, the filtered curve is
within 1% of ED on its own window at kpm_scale=0.7 and 9% to 22% off at
0.5 (5% to 8% without the accelerated recursion), over ten starts on each
backend. The route now warns naming kpm_scale, through the doubling gap
of the accelerated recursion, and through the weight its filter removes
from Sz_0|GS> where there is no gap (kpm_accelerate=False). The check of
the first two moments, which names kpmmaxm, runs on this route too.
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


def _chain(version):
    sc = spinchain.Spin_Chain([2] * 6, itensor_version=version)
    h = 0
    for i in range(5):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
            + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    return sc, h


def _ed_poles(sc, h):
    """The levels E_n and the weights |<n|Sz_0|GS>|^2, by ED."""
    ed = sc.get_ED_obj()
    H = ed.MO2matrix(h).toarray()
    B = ed.MO2matrix(sc.Sz[0]).toarray()
    E, U = np.linalg.eigh(H)
    return E, np.abs(U.conj().T @ (B @ U[:, 0]))**2


def _ed_curve(sc, h, emin, emax, scale, n, es):
    """ED on the route's own window: the poles inside it, |x| < 1, through
    the same kernel and moment count, what an exact filter returns."""
    E, w = _ed_poles(sc, h)
    x = scale * (E - 0.5 * (emin + emax))
    keep = np.abs(x) < 1.0
    t = np.arccos(x[keep])
    mus = np.array([np.sum(w[keep] * np.cos(k * t)) for k in range(n)])
    _, y = kpmdmrg.dynamical_correlator_from_moments(
        mus, emin, emax, scale, n, es, delta=DELTA, origin=E[0])
    return np.real(y)


def _filtered(version, kpm_scale, accelerate):
    """The filtered curve's largest distance to ED on its window, relative
    to the peak, whether the window check warned, and its certificate."""
    sc, h = _chain(version)
    sc.kpm_energy_truncate = True
    sc.kpm_scale = kpm_scale
    sc.kpm_accelerate = accelerate
    A = sc.Sz[0]
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        mus, emin, emax, scale, n, delta = \
            sc.get_dynamical_correlator_moments(name=(A, A), delta=DELTA)
    es = np.linspace(0.0, emax - emin, 300)
    _, y = kpmdmrg.dynamical_correlator_from_moments(
        mus, emin, emax, scale, n, es, delta=delta, origin=sc.e0)
    ref = _ed_curve(sc, h, emin, emax, scale, n, es)
    err = np.max(np.abs(np.real(y) - ref)) / np.max(np.abs(ref))
    warned = any(issubclass(w.category, RuntimeWarning)
                 and "energy filter" in str(w.message)
                 and "kpm_scale" in str(w.message) for w in W)
    return err, warned, sc.kpm_window_certificate


@pytest.mark.parametrize("version", VERSIONS)
def test_the_doubling_gap_sees_a_window_too_small(version):
    """The default, accelerated recursion: silent at kpm_scale=0.7, where
    the curve agrees with ED, and warned at 0.5, where it does not, with
    the doubling gap above its tolerance."""
    err, warned, cert = _filtered(version, 0.7, True)
    assert err < 2e-2 and not warned, (err, cert)
    err, warned, cert = _filtered(version, 0.5, True)
    assert err > 5e-2 and warned, (err, cert)
    assert cert["doubling_gap"] > kpmwindow.KPM_WINDOW_GAP_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_the_weight_outside_sees_it_without_a_gap(version):
    """kpm_accelerate=False has no doubling gap: the weight the filter
    removes from Sz_0|GS> is 1.4e-5 at kpm_scale=0.7 and 2.5e-2 at 0.5,
    where the curve is off ED."""
    err, warned, cert = _filtered(version, 0.7, False)
    assert err < 2e-2 and not warned, (err, cert)
    err, warned, cert = _filtered(version, 0.5, False)
    assert err > 3e-2 and warned, (err, cert)
    assert cert["doubling_gap"] is None
    assert cert["weight_removed"] > kpmdmrg.KPM_DOUBLING_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_the_first_two_moments_see_kpmmaxm(version):
    """t_0 and t_1 are not filtered, so the kpmmaxm check of every KPM
    route holds here too: at kpmmaxm=4 the first two moments of the full
    recursion are 2.6e-3 of the weight off ED, and the call warns naming
    kpmmaxm."""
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
    x = scale * (E - 0.5 * (emin + emax))
    off = max(abs(mus[0] - np.sum(w)), abs(mus[1] - np.sum(w * x)))
    assert off > 1e-3 * np.sum(w)
    assert any("first two moments" in str(m.message)
               and "kpmmaxm" in str(m.message) for m in W)

