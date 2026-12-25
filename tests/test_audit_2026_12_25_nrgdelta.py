"""The Fermi function of the tip at a bias far above T (the 2026-12-25
hunt, nrgdelta): dI/dV of the NRG poles is their broadened density
convolved with -f' of a normal tip, at every bias where the kernel is not
much wider than T. A bias of 60 T was read without the tip whatever the
width b was, so a pole there was 29% high at b = 0.05 and 4% high at
b = 0.15, and dI/dV had a step at 60 T. The references are Gauss-Legendre
quadratures of the log-Gaussian written out."""
import numpy as np
import pytest

from dmrgpy import nrgpairing
from dmrgpy import nrgspectral as ns

X, WX = np.polynomial.legendre.leggauss(2000)


def _tip(x):
    return 1.0/(4.0*np.cosh(np.clip(x/2.0, -300.0, 300.0))**2)


def _log_gaussian(x, p, b):
    return np.exp(-(np.log(x/p)/b - b/4.0)**2)/(b*x*np.sqrt(np.pi))


@pytest.mark.parametrize("b", [0.05, 0.15])
@pytest.mark.parametrize("adaptive", [False, True])
def test_a_pole_above_60_t_is_seen_through_the_fermi_function(b, adaptive):
    """In units of T, one pole at a time from 55 to 800, on a grid that
    crosses 60: dI/dV is the convolution to 3e-3 of the peak, with the
    fixed kernel and with adaptive broadening where the pole follows the
    mesh (r = 1) or more (r = 1.5, a wider kernel)."""
    for w in (55.0, 61.0, 100.0, 250.0, 800.0, -100.0):
        for r in ((1.0, 1.5) if adaptive else (1.0,)):
            bk = b*r
            V = np.sign(w)*np.append(abs(w)*np.exp(
                bk*np.linspace(-2.0, 2.0, 21)), [60.0 - 1e-9, 60.0])
            x = np.abs(V)[:, None] + 45.0*X[None, :]
            K = np.where(x > 0.0, _log_gaussian(np.maximum(x, 1e-9), abs(w),
                                                bk), 0.0)
            ref = 45.0*(K*_tip(45.0*X)) @ WX
            A = ns.thermal_didv(V, np.array([w]), np.ones(1), 1.0, b=b,
                                sens=np.array([r]) if adaptive else None)
            assert np.max(np.abs(A - ref)) < 3e-3*np.max(ref)


@pytest.mark.parametrize("gap", [1.0, 10.0, 100.0])
def test_the_continuum_of_a_gapped_bath_far_above_the_edge(gap):
    """The same on a superconductor, where the kernel lives in
    xi = sqrt(w^2 - Delta^2): a pole of the continuum 62 T and 150 T above
    the edge, at b = 0.1, against the integral over xi."""
    b = 0.1
    for d in (62.0, 150.0):
        xi = np.sqrt((gap + d)**2 - gap**2)
        V = gap + d*np.exp(b*np.linspace(-2.0, 2.0, 21))
        lo = np.sqrt(np.maximum(V - 45.0, gap)**2 - gap**2)[:, None]
        hi = np.sqrt((V + 45.0)**2 - gap**2)[:, None]
        x = 0.5*(hi + lo) + 0.5*(hi - lo)*X[None, :]
        ref = (0.5*(hi - lo)*_log_gaussian(x, xi, b)
               * _tip(np.sqrt(x*x + gap*gap) - V[:, None])) @ WX
        A = nrgpairing._thermal_continuum(V, np.array([xi]), np.ones(1),
                                          np.ones(1), gap, 1.0, b, 0.25)
        assert np.max(np.abs(A - ref)) < 3e-3*np.max(ref)
