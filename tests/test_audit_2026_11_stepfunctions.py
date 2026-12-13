"""Kondo step functions (2026-11 hole hunt, cluster
stepfunctions): Theta_prime keeps its digits for small |x|, cached_fbuilder
shares one object, and the numba route of FBuilder equals the spline of scipy."""
import numpy as np
import pytest

from dmrgpy.kondospectrumtk import stepfunctions as sf


def _tp_exact(x):
    # mpmath is not a dependency of dmrgpy: without it only the tests that
    # need a 50-digit reference skip, not the whole file
    mp = pytest.importorskip("mpmath")
    mp.mp.dps = 50
    x = mp.mpf(float(x))
    h = x/2
    return float((x*mp.cosh(h) - 2*mp.sinh(h))/(4*mp.sinh(h)**3))


@pytest.mark.parametrize("x", [1e-4, 0.049, 0.051, 2.])
def test_theta_prime_keeps_digits(x):
    got = float(sf.Theta_prime(np.array([x]))[0])
    assert abs(got - _tp_exact(x)) < 1e-12


def test_theta_prime_unit_normalized():
    u = np.linspace(-60, 60, 120001)
    assert abs(np.trapezoid(sf.Theta_prime(u), u) - 1) < 1e-8


def test_cached_fbuilder_is_shared_and_keyed():
    a = sf.cached_fbuilder(1., omega0=2e-3, npts=401, grid_span=4.)
    b = sf.cached_fbuilder(1, omega0=2e-3, npts=401, grid_span=4.)
    assert a is b
    assert sf.cached_fbuilder(1., omega0=3e-3, npts=401, grid_span=4.) is not a
    assert sf.cached_fbuilder(1., omega0=2e-3, kB=1e-4, npts=401,
                              grid_span=4.) is not a


@pytest.mark.parametrize("T,omega0", [(0.3, 20e-3)])
def test_fbuilder_kernel_equals_scipy(monkeypatch, T, omega0):
    """_spline_or_F0, the numba route of FBuilder.__call__ for large arrays,
    gives scipy's spline to the last bit inside the table (at the knots,
    between them, at both ends) and F0 outside it, NaN for NaN."""
    fb = sf.FBuilder(T, omega0=omega0)
    k = fb._knots
    rng = np.random.default_rng(3)
    x = np.concatenate([k, -k, 0.5*(k[1:] + k[:-1]), np.nextafter(k, -1.),
                        np.nextafter(k, 1.), rng.uniform(k[0], k[-1], 5000),
                        [k[0], k[-1], 2*k[-1], -3*k[-1], 0., -0., 1e3, np.nan]])
    ref = fb._scipy_call(x)
    monkeypatch.setattr(sf, "SPLINE_NUMBA_POINTS", 1)
    got = fb(x)
    inside = (x >= fb._F_min) & (x <= fb._F_max)
    assert np.array_equal(got[inside], ref[inside])
    assert np.array_equal(np.isnan(got), np.isnan(ref))
    out = ~inside & ~np.isnan(x)
    assert np.max(np.abs(got[out] - ref[out])/np.abs(ref[out])) < 1e-15
    assert np.array_equal(fb(x.reshape(-1, 1)).ravel(), got, equal_nan=True)
