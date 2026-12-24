"""Excitations, spectral weights and the iMPS algebra of an infinite chain
whose ground state comes from the sequential solver: a cell of three or four
sites, or a coupling longer than the cell."""
import numpy as np
import pytest

from dmrgpy import cppext, infinitechain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _next(op_c, op_r, i, n):
    """The operator on site i+1, in the next cell for the last site"""
    return op_c[i + 1] if i + 1 < n else op_r[0]


def _tfim(n, version, g=1.6, D=10):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"]*n, itensor_version=version)
    ic.maxm = D
    ic.set_hamiltonian(sum(
        -4*ic.SxC[i]*_next(ic.SxC, ic.SxR, i, n) - 2*g*ic.SzC[i]
        for i in range(n)))
    return ic


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("n", [3, 4])
def test_the_magnon_of_an_ising_chain_folded_in_a_large_cell(n, version):
    """2 sqrt(1 + g^2 - 2 g cos q), whose momenta q = (k + 2 pi j)/n all fold
    to the momentum k of the cell"""
    g = 1.6
    ic = _tfim(n, version, g)
    ic.gs_energy()
    for k in (0.0, 0.9, 1.6):
        q = (k + 2*np.pi*np.arange(n))/n
        band = np.sort(2*np.sqrt(1 + g**2 - 2*g*np.cos(q)))
        # above this energy there are states of two magnons
        below = band[band < 2*2*(g - 1)]
        got = ic.excitation_energies(k, n=len(below))
        assert got == pytest.approx(below, abs=2e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_the_bands_of_a_trimer_chain_of_fermions(version):
    """Three different hoppings, one band of three filled: a particle and a
    hole excitation have the energies of the free bands"""
    t, e = [1.0, 0.8, 0.3], [0.75, 0.6, 0.65]
    ic = infinitechain.Infinite_Many_Body_Chain([0]*3, itensor_version=version)
    ic.maxm = 8

    def op(name, i):
        return ic.get_operator(name, i % 3, group="R" if i == 3 else "C")
    h = sum(e[i]*op("N", i) for i in range(3))
    for i in range(3):
        h = h - t[i]*(op("Cdag", i)*op("C", i + 1) + op("Cdag", i + 1)*op("C", i))
    ic.set_hamiltonian(h)

    def bands(k):
        m = np.diag(e).astype(complex)
        m[0, 1] = m[1, 0] = -t[0]
        m[1, 2] = m[2, 1] = -t[1]
        m[2, 0] += -t[2]*np.exp(1j*k)
        m[0, 2] += -t[2]*np.exp(-1j*k)
        return np.linalg.eigvalsh(m)
    ks = np.linspace(0, 2*np.pi, 400, endpoint=False)
    allb = np.array([bands(k) for k in ks])
    assert ic.gs_energy() == pytest.approx(
        np.sum(allb[allb < 0])/len(ks)/3, abs=1e-5)
    for k in (0.4, 2.0):
        ref = np.sort(np.abs(np.concatenate([bands(k), bands(-k)])))
        got = ic.excitation_energies(k, n=1)
        assert got[0] == pytest.approx(ref[0], abs=5e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_the_weights_of_a_large_cell_add_up_to_those_of_a_small_one(version):
    """S^x on site p of a cell of three has the weight of the one-site chain
    at the folded momenta, |sum_j <q_j|S^x|0>|^2 divided by the cell"""
    one, three = _tfim(1, version), _tfim(3, version)
    k = 0.7
    E3, w3 = three.spectral_weights("Sx", k, p=1, n=1)[:2]
    E1, w1 = one.spectral_weights("Sx", k/3, p=0, n=1)[:2]
    assert E3[0] == pytest.approx(E1[0], abs=1e-3)
    assert w3[0] == pytest.approx(w1[0]/3, abs=1e-3)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("n,reach", [(3, 1), (1, 2)])
def test_algebra_of_the_state_of_the_sequential_solver(n, reach, version):
    """A rotation of every spin by pi around z changes the sign of <Sx> and
    keeps <Sz> and the correlators of an even number of Sx"""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"]*n, itensor_version=version)
    ic.maxm = 8
    h = sum(-1.0*ic.SxC[i]*ic.get_operator("Sx", i, group=1)
            - (0.7 + 0.2*i)*ic.SzC[i] - 0.4*ic.SxC[i] for i in range(n))
    if n > 1:
        h = sum(-1.0*ic.SxC[i]*_next(ic.SxC, ic.SxR, i, n)
                - (0.7 + 0.2*i)*ic.SzC[i] - 0.4*ic.SxC[i] for i in range(n))
    if reach == 2:
        h = h - 0.5*ic.SxC[0]*ic.get_operator("Sx", 0, group=2)
    ic.set_hamiltonian(h)
    ic.gs_energy()
    assert ic.overlap(ic) == pytest.approx(1.0, abs=1e-8)
    out = ic
    for p in range(n):
        out = out.apply_operator(2.0*out.SzC[p])
    for p in range(n):
        assert out.vev("Sx", p) == pytest.approx(-ic.vev("Sx", p), abs=1e-6)
        assert out.vev("Sz", p) == pytest.approx(ic.vev("Sz", p), abs=1e-6)
    assert out.correlator("Sx", 0, "Sx", 2) == pytest.approx(
        ic.correlator("Sx", 0, "Sx", 2), abs=1e-6)
    assert abs(ic.vev("Sx", 0)) > 0.1
    assert ic.overlap(out) < 0.99
