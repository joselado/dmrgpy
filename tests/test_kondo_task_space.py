"""The tangent space of get_kondo_spectrum(submode="TASK") on a ground state
of small bond dimension (taskdmrg._checked_space). A Hubbard chain polarized
by a field has a product ground state. Its one-site tangent space misses the
spin flip where a site is two MPS sites (Spinful_Fermionic_Chain), and the
exchange 4t^2/U of the flipped spin where it is one (_Native)."""
import numpy as np
import pytest

from dmrgpy import fermionchain, mixedchain, spinchain, taskdmrg

EV = np.array([0., .3e-3, .5e-3, .8e-3, .95e-3, 1.6e-3, 3e-3, 6e-3])
KW = dict(Jrho_s=-0.05, U=0.25, T=0., order=3)


def polarized_hubbard(cls, version, n=4, t=3e-3, U=0.1, B=1e-3, gradient=0.1):
    c = cls(n, itensor_version=version)
    c.maxm, c.nsweeps = 60, 20
    h = 0
    for i in range(n):
        h = h + U*(c.Nup[i] - .5)*(c.Ndn[i] - .5) + B*(1 + gradient*i)*c.Sz[i]
    for i in range(n - 1):
        for a, b in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h + t*(a[i]*b[i+1] + a[i+1]*b[i])
    c.set_hamiltonian(h)
    return c


def error(c, site=0, ref=None):
    y = c.get_kondo_spectrum(EV, site=site, mode="DMRG", **KW)[1]
    if ref is None:
        ref = c.get_kondo_spectrum(EV, site=site, mode="ED", **KW)[1]
    return np.max(np.abs(y - ref))/np.max(ref)


@pytest.mark.parametrize("cls", [fermionchain.Spinful_Fermionic_Chain,
                                 fermionchain.Spinful_Fermionic_Chain_Native])
@pytest.mark.parametrize("version", ["python", 3])
def test_spin_flip_of_a_polarized_hubbard_chain(cls, version):
    # what is left on v3 is the error of its solve, up to 1e-6
    assert error(polarized_hubbard(cls, version)) < 1e-5


@pytest.mark.parametrize("cls", [fermionchain.Spinful_Fermionic_Chain,
                                 fermionchain.Spinful_Fermionic_Chain_Native])
def test_the_rounds_where_the_full_space_is_too_large(cls, monkeypatch):
    """The route of a long chain, on one that ED reaches"""
    monkeypatch.setattr(taskdmrg, "_full_space_fits", lambda *a: False)
    assert error(polarized_hubbard(cls, "python")) < 1e-5


@pytest.mark.parametrize("site", [0, 1])
def test_a_spin_coupled_to_a_polarized_hubbard_dimer(site):
    """The flip of the spin of site 0 moves to the dimer through the
    exchange, and its hopping there is what the space misses"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["1/2", "F", "F"],
                                            itensor_version="python")
    h = 1e-3*(c.Sz[0] + c.Sz[1] + c.Sz[2])
    for i in (1, 2):
        h = h + 0.1*(c.Nup[i] - .5)*(c.Ndn[i] - .5)
    for a, b in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
        h = h + 3e-3*(a[1]*b[2] + a[2]*b[1])
    h = h + 2e-4*(c.Sx[0]*c.Sx[1] + c.Sy[0]*c.Sy[1] + c.Sz[0]*c.Sz[1])
    c.set_hamiltonian(h)
    assert error(c, site=site) < 1e-6


@pytest.mark.parametrize("maxm", [8, 40])
def test_a_spin_chain_keeps_its_plain_space(maxm):
    """An antiferromagnetic chain, cut at maxm or not, is built in the
    one-site tangent space, to the bit"""
    from dmrgpy.kondospectrumtk.taskkondo import TaskKondoSpectrum
    c = spinchain.Spin_Chain(["S=1/2"]*10, itensor_version="python")
    c.maxm = maxm
    c.set_hamiltonian(1e-3*sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                               + c.Sz[i]*c.Sz[i+1] for i in range(9)))
    plain = TaskKondoSpectrum(c, 4, nkry=20)
    c._task_spectrum_cache.clear()
    ks = TaskKondoSpectrum(c, 4, nkry=20, emax=6e-3)
    assert ks.space == "plain"
    for name in ("e", "Sx", "Sy", "Sz"):
        assert np.array_equal(getattr(ks, name), getattr(plain, name))
