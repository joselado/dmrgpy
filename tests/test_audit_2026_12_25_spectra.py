"""Regressions of the night of 2026-12-25: distributions, gaps of a charge
and correlators at the edge of what their windows and time steps hold."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, gap, spinchain

BACKENDS = ["python", 3]


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


def _heisenberg(n, version, J=1.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(J*sum(sc.SS(i, i+1) for i in range(n-1)))
    return sc


def _caught(f, *args, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = f(*args, **kw)
    return out, " ".join(str(x.message) for x in w)


def _width(x, y):
    """The full width at half maximum of one line on a fine grid"""
    on = x[y > np.max(y)/2]
    return on[-1] - on[0]


def test_distribution_in_a_window_given_by_the_caller(version, mode):
    """P(x) of a state polarized along z is one line of weight 1 at the
    value of X, also for an X that is zero or small against delta, and a
    window too small for X is refused"""
    _skip(version)
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=version)
    sc.set_hamiltonian(-1.0*sum(sc.Sz))
    delta = 0.1
    for c, scale in ((0.0, None), (0.1, None), (0.0, 0.05), (2.0, 2.0)):
        x, y = sc.get_distribution(X=c*sc.Sz[0], delta=delta, scale=scale,
                                   mode=mode)
        y = y.real
        assert np.trapezoid(y, x) == pytest.approx(1.0, abs=2e-3)
        assert np.trapezoid(x*y, x) == pytest.approx(c/2, abs=5e-3)
        assert _width(x, y) > delta
    for c, scale in ((1.0, 0.5), (4.0, 2.0)): # the line is on the edge
        with pytest.raises(ValueError):
            sc.get_distribution(X=c*sc.Sz[0], delta=0.01, scale=scale,
                                mode=mode)


def test_distribution_of_a_non_hermitian_operator_is_refused(mode):
    sc = _heisenberg(3, "python")
    with pytest.raises(ValueError):
        sc.get_distribution(X=sc.Sz[0]+0.05j*sc.Sz[1], mode=mode)


def test_energy_filter_of_a_band_narrower_than_the_line(version):
    """kpm_energy_truncate on a narrow band and on one energy level: the
    line has the width delta, as without the filter"""
    _skip(version)
    es, delta = np.linspace(-1, 1, 401), 0.05
    for J in (0.0, 0.01):
        sc = _heisenberg(4, version, J=J)
        kw = dict(name=(sc.Sz[0], sc.Sz[0]), es=es, delta=delta)
        exact = sc.get_dynamical_correlator(mode="ED", submode="KPM", **kw)[1]
        sc.kpm_energy_truncate = True
        (_, y), w = _caught(sc.get_dynamical_correlator, submode="KPM", **kw)
        assert np.max(np.abs(y-exact)) < 0.01*np.max(np.abs(exact))
        assert "without the filter" in w
