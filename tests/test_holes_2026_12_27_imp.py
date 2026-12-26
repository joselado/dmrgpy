"""Combinations of the impurity methods filled on 2026-12-27: the stop of
the Krylov spaces of the Kondo spectrum at third order, the tip of an NRG
shell given by hand, the Kondo and ESR spectra of a spin-boson chain, and
the leading logs of the Kondo spectrum on DMRG, and spins above 1/2 with
an anisotropy in the chains on a metal."""

import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, nrgspectral, nrgsu2, spinchain, ysr
from dmrgpy.ysrtk import metalnrg
from test_holes_2026_12_25_imp import dense_resolvent, resolvent

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

m = 1e-3


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("no v3")


def _dot(c, i, j):
    return c.Sx[i]*c.Sx[j] + c.Sy[i]*c.Sy[j] + c.Sz[i]*c.Sz[j]


def _field(c, i, b):
    return b[0]*c.Sx[i] + b[1]*c.Sy[i] + b[2]*c.Sz[i]


def _dm(c, i, j, d):
    return (d[0]*(c.Sy[i]*c.Sz[j] - c.Sz[i]*c.Sy[j])
            + d[1]*(c.Sz[i]*c.Sx[j] - c.Sx[i]*c.Sz[j])
            + d[2]*(c.Sx[i]*c.Sy[j] - c.Sy[i]*c.Sx[j]))


def _spins(version, spins):
    """An open chain with a DM coupling, a uniaxial and a transverse
    anisotropy on site 0 and a tilted field: H is complex"""
    c = spinchain.Spin_Chain(list(spins), itensor_version=version)
    h = 1.5*m*c.Sz[0]*c.Sz[0] + 0.3*m*(c.Sx[0]*c.Sx[0] - c.Sy[0]*c.Sy[0])
    for i in range(len(spins) - 1):
        h = h + (2 + 0.3*i)*m*_dot(c, i, i+1)
        h = h + _dm(c, i, i+1, (0.4*m, 0.2*m, -0.5*m))
    for i in range(len(spins)):
        h = h + _field(c, i, (0.1*m, 0.05*m, 0.2*m))
    c.set_hamiltonian(h)
    return c


def _spin_boson(version):
    """A spin 1 and a spin 1/2 with an exchange, on one boson mode"""
    c = bosonchain.SpinBoson_Chain(["S=1", "B5", "S=1/2"],
                                   itensor_version=version)
    x = c.A[1] + c.Adag[1]
    h = 3*m*c.N[1] + 0.8*m*c.Sx[0]*x + 0.5*m*c.Sz[2]*x + 2*m*_dot(c, 0, 2)
    h = h + _dm(c, 0, 2, (0.3*m, 0.2*m, 0.4*m)) + m*c.Sz[0]*c.Sz[0]
    for i in (0, 2):
        h = h + _field(c, i, (0.1*m, 0.05*m, 0.3*m))
    c.set_hamiltonian(h)
    return c


def test_krylov_stop_holds_the_kondo_logs():
    """tol= of submode="KRYLOV" at order 3 with a window below the lines:
    the stop waited for the final states only, and the intermediate states
    above the window carried an error above tol"""
    n = 9
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    c.set_hamiltonian(sum(2*m*_dot(c, i, i+1) for i in range(n-1))
                      + sum(_field(c, i, (m, 0, 0.5*m)) for i in range(n)))
    for emax in (0.2*m, 2*m):
        eV = np.linspace(-emax, emax, 15)
        kw = dict(order=3, T=0., Jrho_s=-0.1, U=0.3)
        ref = c.get_kondo_spectrum(eV, **kw)[1]
        for tol in (1e-8, 1e-4):
            y = c.get_kondo_spectrum(eV, submode="KRYLOV", nkry=400, tol=tol,
                                     su2=False, **kw)[1]
            assert np.max(np.abs(y - ref)) < tol*np.max(np.abs(ref))
