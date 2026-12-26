"""Calls that one solver refused or answered in another way than the others
(2026-12-26): negative site indices, the correlator names of electrons with a
spin, vev_MB on a chain pinned to ED. The reference is ED or the same
operator written out."""
import numpy as np
import pytest

from dmrgpy import bosonchain, correlator, fermionchain, spinchain

BACKENDS = ["ED", 3, "python"]


def _on(c, backend):
    if backend == "ED":
        c.mode = "ED"
    c.maxm, c.nsweeps = 40, 10
    return c


def _version(backend):
    return "python" if backend == "ED" else backend


def _spins(backend):
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=_version(backend))
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + .8*c.Sz[i]*c.Sz[i+1]
            for i in range(3))
    c.set_hamiltonian(h + .2*c.Sz[0])
    return _on(c, backend)


def _hubbard(backend):
    """Three orbitals with a complex hopping, no symmetry between the ends."""
    f = fermionchain.Spinful_Fermionic_Chain(3,
                                             itensor_version=_version(backend))
    h = sum(np.exp(.4j)*(f.Cdagup[i]*f.Cup[i+1] + .9*f.Cdagdn[i]*f.Cdn[i+1])
            for i in range(2))
    h = h + h.get_dagger() + .1*f.Ntot[1] - .3*f.Sz[0]
    h = h + sum(3*(f.Nup[i] - .5)*(f.Ndn[i] - .5) for i in range(3))
    f.set_hamiltonian(h)
    return _on(f, backend)


@pytest.mark.parametrize("backend", BACKENDS)
def test_negative_sites_and_vev_mb(backend):
    c = _spins(backend)
    a, b = correlator.get_correlator(c, name="SS", pairs=[(0, -1), (0, 3)])
    ss = sum(c.vev(s[0]*s[3]) for s in (c.Sx, c.Sy, c.Sz))
    assert a == pytest.approx(ss, abs=1e-6)
    assert b == pytest.approx(ss, abs=1e-6)
    assert c.vev_MB(c.Sz[0]) == pytest.approx(c.vev(c.Sz[0]), abs=1e-8)
    assert c.vev_MB(c.Sz[0]) == pytest.approx(
        _spins("ED").vev(c.Sz[0], mode="ED"), abs=1e-6)


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_last_orbital_as_the_impurity(backend):
    f = _hubbard(backend)
    a, b = f.get_kondo_screening(imp=-1), f.get_kondo_screening(imp=2)
    ref = _hubbard("ED").get_kondo_screening(imp=2, bath=[0, 1], mode="ED")
    for k in ("M_imp", "M_env", "M_n"):
        assert np.allclose(a[k], ref[k], atol=1e-5)
        assert np.allclose(b[k], ref[k], atol=1e-5)
    lead = f.get_kondo_cloud(imp=2, lead=[0, 1])["Sigma"]
    assert np.allclose(f.get_kondo_cloud(imp=-1)["Sigma"], lead, atol=1e-6)


@pytest.mark.parametrize("backend", BACKENDS)
def test_correlator_names_of_electrons_with_a_spin(backend):
    f, es = _hubbard(backend), np.linspace(-1., 5., 4)
    sub = "ED" if backend == "ED" else "CVM_explicit"
    ed = _hubbard("ED")
    pair = lambda c, i: c.Delta[i]
    for name, A, B in (("cdcdn", ed.Cdagdn[0], ed.Cdn[1]),
                       ("deltadeltad", pair(ed, 0),
                        pair(ed, 1).get_dagger())):
        y = f.get_dynamical_correlator(name=name, i=0, j=1, es=es, delta=.4,
                                       submode=sub)[1]
        ref = ed.get_dynamical_correlator(name=(A, B), es=es, delta=.4,
                                          mode="ED", submode="ED")[1]
        assert np.max(np.abs(ref)) > 1e-3
        assert np.allclose(y, ref, atol=1e-3*np.max(np.abs(ref)))


@pytest.mark.parametrize("version", [3, "python"])
def test_excited_state_sum_in_a_small_sector(version):
    """EX with its default nex above the size of the sector is the whole
    Lehmann sum, also for a pair that adds an electron."""
    def chain(v):
        f = fermionchain.Fermionic_Chain(5, itensor_version=v)
        h = sum((1 + .1*i)*np.exp(.5j)*f.Cdag[i]*f.C[i+1] for i in range(4))
        h = h + h.get_dagger() + sum(f.N[i]*f.N[i+1] for i in range(4))
        f.set_conserved_sector(Nf=2)
        f.set_hamiltonian(h - .3*f.N[1])
        f.maxm, f.nsweeps = 30, 12
        return f
    f, ed, es = chain(version), chain("python"), np.linspace(-3., 5., 60)
    for name in ((f.N[0], f.N[2]), (f.C[0], f.Cdag[1])):
        y = f.get_dynamical_correlator(name=name, es=es, delta=.2,
                                       submode="EX")[1]
        ref = ed.get_dynamical_correlator(name=name, es=es, delta=.2,
                                          mode="ED", submode="ED")[1]
        assert np.max(np.abs(y - ref)) < 1e-3*np.max(np.abs(ref))


def test_one_number_of_levels_for_every_boson_site():
    """An integer maxnb is the list with that entry at every boson site."""
    def energy(c, h):
        c.set_hamiltonian(h(c))
        return c.gs_energy(mode="ED")

    def hop(b):
        h = b.Adag[0]*b.A[1] + 1.5*b.Adag[1]*b.A[2]
        return h + h.get_dagger() + sum(n*n - 1.5*n for n in b.N)
    es = [energy(bosonchain.Bosonic_Chain(3, maxnb=m), hop)
          for m in (3, [3]*3, 2)]
    assert es[0] == pytest.approx(es[1], abs=1e-10)
    assert abs(es[0] - es[2]) > 1e-3

    def rabi(c):
        return c.N[0] + .7*c.Sx[1]*c.X[0] + .3*c.Sz[1]
    es = [energy(bosonchain.SpinBoson_Chain(["B", "S=1/2"], maxnb=m), rabi)
          for m in (6, [6, None], 3)]
    assert es[0] == pytest.approx(es[1], abs=1e-10)
    assert abs(es[0] - es[2]) > 1e-6


@pytest.mark.parametrize("version", [3, "python"])
def test_one_delta_is_one_resolution_of_a_distribution(version):
    """The distribution of an operator is the same curve on ED and DMRG."""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    c.set_hamiltonian(sum(c.Sz[i]*c.Sz[i+1] for i in range(3))
                      + .4*sum(c.Sx) + .1*c.Sz[0])
    X, xs = sum(c.Sz), np.linspace(-2.5, 2.5, 80)
    y, ref = (c.get_distribution(X=X, xs=xs, delta=.2, scale=4., mode=m)[1]
              for m in ("DMRG", "ED"))
    assert np.allclose(y, ref, atol=2e-3*np.max(np.abs(ref)))


@pytest.mark.parametrize("backend", BACKENDS)
def test_no_chebyshev_moments_of_a_non_hermitian_hamiltonian(backend):
    c = _on(spinchain.Spin_Chain(["S=1/2"]*4,
                                 itensor_version=_version(backend)), backend)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] for i in range(3))
                      + .2j*sum(c.Sz))
    with pytest.raises(NotImplementedError):
        c.get_dynamical_correlator_moments(name=(c.Sx[0], c.Sx[0]), delta=.3)
