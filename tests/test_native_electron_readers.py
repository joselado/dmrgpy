"""get_gr, the two-particle density matrix and get_dm of the chain of native
electron sites, against the interleaved chain and against ED. H breaks the
spin rotation and time reversal, so that a swap of the spins, a transpose or
a wrong string would show."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
SECTORS = [dict(), dict(Nf=2), dict(Nf=3, Sz=1)]
ES = np.array([-1.7, 0.4, 2.1])


def _chain(native, version, sector):
    """Three Hubbard sites with complex hoppings, a spin-flip hopping unless
    the sector fixes Sz, and a field"""
    cls = (fermionchain.Spinful_Fermionic_Chain_Native if native
           else fermionchain.Spinful_Fermionic_Chain)
    c = cls(3, itensor_version=version)
    up, dn, upd, dnd = c.Cup, c.Cdn, c.Cdagup, c.Cdagdn
    h = 0
    for i in range(2):
        t = -np.exp(0.5j)*upd[i]*up[i+1] - 0.8*np.exp(-0.3j)*dnd[i]*dn[i+1]
        if "Sz" not in sector:
            t = t + (0.3 + 0.2j)*upd[i]*dn[i+1]
        h = h + t + t.get_dagger()
    for i in range(3):
        h = h + 1.5*c.Nup[i]*c.Ndn[i] - (0.8 + 0.1*i)*c.Nup[i] - 0.4*c.Ndn[i]
    c.set_hamiltonian(h)
    c.maxm = c.cvm_maxm = 64
    c.nsweeps = 16
    c.set_conserved_sector(**sector)
    return c


@pytest.mark.parametrize("sector", SECTORS)
def test_native_ed_green_function_is_the_interleaved_one(sector):
    a, b = [_chain(x, "python", sector) for x in (True, False)]
    for i, j in ((0, 2), (0, 3), (1, 4), (1, 0)):
        for T in (0.0, 0.6):
            x, y = [c.get_gr(i=i, j=j, es=ES, delta=0.3, T=T, mode="ED")[1]
                    for c in (a, b)]
            assert np.max(np.abs(y)) > (1e-3 if (i + j) % 2 == 0 else -1)
            assert np.max(np.abs(x - y)) < 1e-9


@pytest.mark.parametrize("sector,T", [(s, 0.0) for s in SECTORS]
                         + [(SECTORS[2], 0.6)])
@pytest.mark.parametrize("version", BACKENDS)
def test_native_green_function_on_dmrg(version, sector, T):
    c = _chain(True, version, sector)
    i, j = (0, 2) if "Sz" in sector else (0, 3)  # up on 0; up or down on 1
    x, y = [c.get_gr(i=i, j=j, es=ES[:2], delta=0.3, T=T, mode=m)[1]
            for m in ("DMRG", "ED")]
    assert np.max(np.abs(y)) > 1e-2
    assert np.max(np.abs(x - y)) < 1e-5


@pytest.mark.parametrize("sector", SECTORS)
@pytest.mark.parametrize("version", BACKENDS)
def test_native_two_particle_density_matrix(version, sector):
    """Against the interleaved chain on ED, and its trace N(N-1)/2"""
    ref = _chain(False, "python", sector)
    d2 = ref.get_two_particle_density_matrix(mode="ED")
    c = _chain(True, version, sector)
    for mode in ("DMRG", "ED"):
        got = c.get_two_particle_density_matrix(mode=mode)
        assert np.max(np.abs(got - d2)) < 1e-5
        if sector:
            N = sector["Nf"]
            assert np.trace(got).real == pytest.approx(N*(N-1)/2, abs=1e-6)


@pytest.mark.parametrize("sector", SECTORS)
@pytest.mark.parametrize("version", BACKENDS)
def test_native_density_matrix_of_modes(version, sector):
    """get_dm of the state 1.3|GS>, not normalized, against the matrix
    elements of the interleaved chain on ED"""
    inds = [4, 0, 3, 1]
    ref = _chain(False, "python", sector)
    dm = np.array([[ref.vev(ref.Cdag[j]*ref.C[i], mode="ED")
                    if (i + j) % 2 == 0 or "Sz" not in sector else 0.0
                    for j in inds] for i in inds])
    assert np.max(np.abs(dm.imag)) > 1e-3
    c = _chain(True, version, sector)
    got = (1.3*c.get_gs()).get_dm(inds=inds)
    assert np.max(np.abs(got - 1.69*dm)) < 1e-5
    if not sector: # the ED state applies C_k, which a sector refuses
        got = (1.3*c.get_gs(mode="ED")).get_dm(inds=inds)
        assert np.max(np.abs(got - 1.69*dm)) < 1e-9
