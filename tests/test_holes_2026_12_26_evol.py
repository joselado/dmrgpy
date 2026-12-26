"""One-site integrators from a start with closed bonds (2026-12-26): an
electron on an empty chain has to travel along it with every tevol_method.
The reference is the exact evolution of one particle, or ED."""
import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import fermionchain, timedependent


def _empty(version, n, spinful, method):
    """Hopping electrons whose ground state is the empty chain"""
    cls = (fermionchain.Spinful_Fermionic_Chain if spinful
           else fermionchain.Fermionic_Chain)
    c = cls(n, itensor_version=version)
    C, D = (c.Cup, c.Cdagup) if spinful else (c.C, c.Cdag)
    h = sum(-np.exp(.3j)*D[i]*C[i+1] for i in range(n - 1))
    h = h + h.get_dagger() + 3.*sum(c.Ntot if spinful else c.N)
    c.set_hamiltonian(h)
    c.tevol_method = method
    return c, C, D


@pytest.mark.parametrize("version", [3, "python"])
@pytest.mark.parametrize("method,n,spinful,bound", [
    ("TDVP_GSE", 5, True, 1e-3), ("TDVP_CBE", 5, True, 5e-2),
    ("TDVP_GSE", 10, False, 1e-3)])
def test_an_electron_crosses_an_empty_chain(version, method, n, spinful,
                                            bound):
    c, C, D = _empty(version, n, spinful, method)
    sites = [n//2, n - 1]
    dt = .1
    nt = 40 if spinful else 60
    ts, y = timedependent.evolution_ABA(c, A=D[0], nt=nt, dt=dt,
                                        B=[D[i]*C[i] for i in sites])
    h = -np.exp(.3j)*np.eye(n, k=1)
    h = h + h.conj().T
    ref = np.array([np.abs(expm(-1j*h*t)[sites, 0])**2 for t in np.real(ts)])
    assert np.min(np.max(ref, axis=0)) > .1
    assert np.max(np.abs(y - ref)) < bound


@pytest.mark.parametrize("version", [3, "python"])
@pytest.mark.parametrize("submode", ["TD", "TDZ"])
def test_spectrum_between_the_ends_of_an_empty_chain(version, submode):
    es, spectra = np.linspace(0., 6., 40), []
    for mode, sub in (("DMRG", submode), ("ED", "ED")):
        c, C, D = _empty(version, 4, True, "TDVP_GSE")
        spectra.append(c.get_dynamical_correlator(
            name=(C[3], D[0]), es=es, delta=.3, mode=mode, submode=sub)[1])
    assert np.max(np.abs(spectra[0] - spectra[1])) < 1e-2*np.max(
        np.abs(spectra[1]))


@pytest.mark.parametrize("version", [3, "python"])
def test_states_of_zero_weight_do_not_open_a_bond(version):
    """At cutoff=0 the bonds fill up with states of zero weight, and an
    electron stood still on "python"."""
    n = 8
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    h = sum(-fc.Cdagup[i]*fc.Cup[i+1] - fc.Cdagdn[i]*fc.Cdn[i+1]
            for i in range(n-1))
    fc.set_hamiltonian(h + h.get_dagger() + 3.*sum(fc.Ntot))
    fc.gs_energy()
    fc.cutoff = 0.
    ts, y = timedependent.evolution_ABA(fc, A=fc.Cdagup[0], B=fc.Nup[n-1],
                                        nt=50, dt=0.1)
    h1 = -np.eye(n, k=1) - np.eye(n, k=-1)
    exact = [abs(expm(-1j*h1*t)[n-1, 0])**2 for t in np.real(ts)]
    assert max(exact) > 0.3
    assert np.max(np.abs(np.asarray(y) - exact)) < 1e-2
