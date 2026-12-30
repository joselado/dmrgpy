"""Infinite chains: the time step of the window follows the energies of H, and a
quantity is read on every site of the cell that has it."""
import warnings

import numpy as np
import pytest

from dmrgpy import infinitechain
from test_holes_2026_12_25_infnh import VERSIONS

V3 = VERSIONS[1].marks


# -- the time step of the window --------------------------------------------

def _empty_band(s, version, method):
    """One electron on an empty chain, with the hopping in units of s, and its
    band E(k)."""
    ic = infinitechain.Infinite_Many_Body_Chain([0], itensor_version=version)
    ic.maxm, ic.gs_method = 2, method
    g = ic.get_operator
    h = 3.0 * g("N", 0)
    for r, t in ((1, -0.6), (2, 0.25)):
        h = h + t * (g("Cdag", 0) * g("C", 0, r) + g("Cdag", 0, r) * g("C", 0))
    ic.set_hamiltonian(s * h)
    return ic, lambda k: s * (3 - 1.2 * np.cos(k) + 0.5 * np.cos(2 * k))


@pytest.mark.parametrize("version,method", [("python", "vumps")] + [
    pytest.param(3, "idmrg", marks=V3)])
def test_the_spectrum_does_not_depend_on_the_units(version, method):
    """The added electron is one line at E(k), also where E(k) is far above
    pi/0.1, and at the frequencies far above the line."""
    s = 16.0
    ic, E = _empty_band(s, version, method)
    ks, es, delta = np.array([0.4, 2.0]), s * np.linspace(0, 12, 41), 1.5 * s
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        S = ic.td_dynamical_correlator(
            "C", 0, "Cdag", 22, delta=delta, ks=ks, es=es,
            x_values=range(-10, 11), maxdim=6)[2]
    exact = delta / np.pi / ((es[None] - E(ks)[:, None])**2 + delta**2)
    assert np.abs(S.real - exact).max() < 0.02 * exact.max()
    with pytest.warns(RuntimeWarning, match="dt"): # the lines are folded
        ic.td_dynamical_correlator("C", 0, "Cdag", 22, delta=delta, ks=ks,
                                   es=es, x_values=range(-10, 11), maxdim=6,
                                   dt=0.1)


@pytest.mark.parametrize("version,method", [("python", "vumps")] + [
    pytest.param(3, "idmrg", marks=V3)])
def test_narrow_band_at_a_high_energy(version, method):
    """A narrow band above pi/0.1: neither the width of the line nor that of
    the band asks for a short step here, only the energy of the electron."""
    ic = infinitechain.Infinite_Many_Body_Chain([0], itensor_version=version)
    ic.maxm, ic.gs_method, g = 2, method, ic.get_operator
    ic.set_hamiltonian(40.0 * g("N", 0) - 0.4 * (
        g("Cdag", 0) * g("C", 0, 1) + g("Cdag", 0, 1) * g("C", 0)))
    ks, es, delta = np.array([0.4, 2.0]), np.linspace(36, 44, 33), 1.5
    S = ic.td_dynamical_correlator("C", 0, "Cdag", 16, delta=delta, ks=ks,
                                   es=es, maxdim=8)[2]
    E = 40.0 - 0.8 * np.cos(ks)
    exact = delta / np.pi / ((es[None] - E[:, None])**2 + delta**2)
    assert np.abs(S.real - exact).max() < 0.02 * exact.max()


# -- one quantity under two names in a cell ---------------------------------

def _molecule(version, T):
    """A spinless site and a spinful one with a hopping between them and none
    between the cells, and its thermal density matrix of 8 states, with the
    occupations of the two sites."""
    t, t2, eps, U = 0.7, 0.3, (-0.2, -0.9, 0.1), 1.3
    ic = infinitechain.Infinite_Many_Body_Chain([0, 1], itensor_version=version)
    ic.maxm, g = 4, ic.get_operator
    h = (eps[0] * g("N", 0) + eps[1] * g("Nup", 1) + eps[2] * g("Ndn", 1)
         + U * g("Nup", 1) * g("Ndn", 1))
    h = h - t * (g("Cdag", 0) * g("Cup", 1) + g("Cdagup", 1) * g("C", 0))
    h = h + t2 * (g("Cdag", 0) * g("Cdn", 1) + g("Cdagdn", 1) * g("C", 0))
    ic.set_hamiltonian(h)
    a, F, one = np.array([[0, 1.0], [0, 0]]), np.diag([1.0, -1.0]), np.eye(2)
    c = [np.kron(np.kron(*m[:2]), m[2])
         for m in ((a, one, one), (F, a, one), (F, F, a))]
    n = [x.T @ x for x in c]
    H = sum(e * x for e, x in zip(eps, n)) + U * n[1] @ n[2]
    H = H - t * (c[0].T @ c[1] + c[1].T @ c[0]) + t2 * (
        c[0].T @ c[2] + c[2].T @ c[0])
    e, V = np.linalg.eigh(H)
    p = np.exp(-(e - e[0]) / T)
    return ic, (V * p / p.sum()) @ V.T, np.diag(n[0]), np.diag(n[1] + n[2])


@pytest.mark.parametrize("version", VERSIONS)
def test_number_of_particles_on_spinless_and_spinful_sites(version):
    """S(q), the counting statistics and the parity string of the number of
    particles count the electrons of both kinds of site."""
    T = 0.6
    ic, rho, a, b = _molecule(version, T)
    p = np.diag(rho)                         # of the states of one cell
    q = np.array([0.0, 0.8, np.pi])
    S = (p @ a**2 - (p @ a)**2 + p @ b**2 - (p @ b)**2
         + 2 * np.cos(q) * (p @ (a * b) - (p @ a) * (p @ b))) / 2
    for name in ("N", "Ntot"):
        assert ic.get_structure_factor(name, q, T=T) == pytest.approx(
            S, abs=1e-6)
        m, P = ic.get_counting_statistics(name, 2, T=T)
        assert m == pytest.approx(np.arange(4))
        assert P == pytest.approx([p[a + b == k].sum() for k in range(4)],
                                  abs=1e-6)
    string = ic.get_string_correlator("Id", 1, "Id", 4, string="N", T=T)
    assert string == pytest.approx(p @ (-1.0)**(a + b) * (p @ (-1.0)**a),
                                   abs=1e-6)
    with pytest.raises(ValueError): # both spins, and one operator has one
        ic.get_structure_factor("C", q, T=T)


@pytest.mark.parametrize("version,method", [("python", "vumps")] + [
    pytest.param(3, "idmrg", marks=V3)])
def test_spin_of_an_electron_next_to_a_spin(version, method):
    """An electron and a spin in a singlet: the structure factors of the three
    components of the spin are equal, and the total spin is conserved."""
    J, U = 3.0, 4.0
    ic = infinitechain.Infinite_Many_Body_Chain([1, 2], itensor_version=version)
    ic.maxm, ic.gs_method, g = 4, method, ic.get_operator
    ic.set_hamiltonian(
        U * g("Nup", 0) * g("Ndn", 0) - U / 2 * (g("Nup", 0) + g("Ndn", 0))
        + J * (g("Sz", 0) * g("Sz", 1) + 0.5 * (g("S+", 0) * g("S-", 1)
                                                + g("S-", 0) * g("S+", 1))))
    q = np.array([0.0, 0.9, np.pi])
    es, delta = np.array([1.0, 3.0, 5.0]), 1.0
    line = delta / np.pi / ((es - J)**2 + delta**2)
    for name in ("Sx", "Sy", "Sz"):
        assert ic.get_structure_factor(name, q) == pytest.approx(
            (1 - np.cos(q)) / 4, abs=1e-6)
    for p in (0, 1):                         # the triplet at the energy J
        S = ic.td_dynamical_correlator("Sx", p, "Sx", 6, delta=delta, es=es,
                                       ks=[0.0, np.pi], maxdim=8)[2].real
        assert S[0] == pytest.approx(np.zeros(3), abs=1e-4)
        assert S[1] == pytest.approx(line / 2, abs=2e-3)
