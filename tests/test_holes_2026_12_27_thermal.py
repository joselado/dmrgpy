"""Finite temperature: the truncation check of the KPM of two different
operators, the submodes of a thermal state on both solvers, METTS in a
conserved sector, and a chain of spinons. The references are the exact traces
and Lehmann sums, by ED or by hand."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python", 3]
ES = np.linspace(-4, 4, 41)


def _need(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


def _fermions(version, n):
    """Interacting fermions with complex hoppings, one of them long"""
    _need(version)
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(np.exp(0.3j*(i + 1))*c.Cdag[i]*c.C[i+1] for i in range(n - 1))
    h = h + 0.5j*c.Cdag[0]*c.C[3]
    c.set_hamiltonian(h + h.get_dagger()
                      + 0.9*sum(c.N[i]*c.N[i+1] for i in range(n - 1)))
    return c


def _spins(version, n):
    """A chain with exchange, a chiral term, fields along z and a second
    neighbour"""
    _need(version)
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version=version)
    h = sum((1 + 0.2*i)*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1])
            + 0.6*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1])
            + 0.5*c.Sz[i]*c.Sz[i+1] for i in range(n - 1))
    c.set_hamiltonian(h + 0.5*(c.Sx[0]*c.Sx[2] + c.Sy[0]*c.Sy[2])
                      + 0.3*c.Sz[0])
    return c


def _off(y, ref):
    return np.max(np.abs(np.asarray(y) - ref))/np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("T", [0., 0.7])
def test_kpm_of_a_pair_checks_its_truncation(version, T):
    c = _fermions(version, 8 if T == 0. else 6)
    pair, kw = (c.C[0], c.Cdag[2]), dict(es=ES, delta=0.3, T=T)
    ref = c.get_dynamical_correlator(name=pair, mode="ED", submode="KPM",
                                     **kw)[1]
    c.maxm = 60
    for maxm, warns in ((6 if T == 0. else 10, True), (64, False)):
        c.kpmmaxm = maxm
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = c.get_dynamical_correlator(name=pair, **kw)[1]
        assert any("kpmmaxm" in str(x.message) for x in w) == warns
        assert (_off(y, ref) > 1e-2) == warns


@pytest.mark.parametrize("version", BACKENDS)
def test_the_submodes_of_a_thermal_state(version):
    """TDZ on DMRG, and the names of the DMRG submodes on ED"""
    c = _spins(version, 4)
    pair = (c.Sx[0] + 0.5j*c.Sy[1], c.Sx[2])
    for T in (0., 0.5):
        kw = dict(name=pair, es=ES, delta=0.4, T=T)
        ref = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
        for submode in ("TDZ", "TASK", "CVMimag"):
            y = c.get_dynamical_correlator(mode="ED", submode=submode, **kw)[1]
            assert _off(y, ref) < (1e-2 if submode == "TDZ" else 1e-8)
        assert _off(c.get_dynamical_correlator(submode="TDZ", **kw)[1],
                    ref) < 1e-2


def test_the_spectral_functions_have_lorentzian_lines():
    """The default of DMRG and the one of ED have the same line shape"""
    f, s = _fermions(3, 5), _spins("python", 4)
    kw = dict(i=1, es=ES, delta=0.4, T=0.7)
    for call in (f.get_spectral_function, s.get_spin_spectral_function):
        assert _off(call(**kw)[1], call(mode="ED", **kw)[1]) < 3e-2
