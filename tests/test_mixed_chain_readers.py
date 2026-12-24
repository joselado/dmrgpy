"""Densities, moments, Green's functions and tunneling spectra of a chain of
electrons and local moments. The tip sits behind an electron site, where the
number of the location and that of the MPS site differ. References: ED, and
the spin or electron chain that the model becomes when the electrons are
pinned or the moment is free."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, mixedchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
GHZ = 4.135667696e-6  # eV


def _set(c, h, **kw):
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps, c.cutoff = 64, 20, 1e-14
    return c


def _kondo_lattice(version, transverse=True, n=4):
    """Electrons on 0 and 2 that hop across the moment 1, and a spin 1"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F", "1"][:n],
                                            itensor_version=version)
    t = np.exp(0.4j)*c.Cdagup[0]*c.Cup[2] + 0.8*c.Cdagdn[0]*c.Cdn[2]
    h = -1*(t + t.get_dagger()) + 0.7*c.SS(0, 1)
    h = h + 0.4*c.SS(1, 2) + 3.0*c.Nup[0]*c.Ndn[0] + 2.0*c.Nup[2]*c.Ndn[2]
    h = h - 1.1*c.Ntot[0] - 1.3*c.Ntot[2] + 0.2*c.Sz[1]
    if n == 4:
        h = h + 0.5*c.SS(2, 3) - 0.3*c.Sz[3]
    if transverse:
        h = h + 0.3*c.Sx[0] + 0.25*c.Sy[n-1]
    return _set(c, h)


@pytest.mark.parametrize("sector", [{}, {"Nf": 2}, {"Nf": 2, "Sz": 1}])
@pytest.mark.parametrize("version", BACKENDS)
def test_density_and_magnetization(version, sector):
    c = _kondo_lattice(version, transverse="Sz" not in sector)
    c.set_conserved_sector(**sector)
    n, m = c.get_density(mode="ED"), c.get_magnetization(mode="ED")
    assert n[1] == n[3] == 0 and np.min(n[[0, 2]]) > 0.1
    for i in range(4):
        ops = (c.Sz[i],) if "Sz" in sector else (c.Sx[i], c.Sy[i], c.Sz[i])
        ref = [c.vev(o, mode="ED").real for o in ops]
        assert m[i, 3-len(ops):] == pytest.approx(ref, abs=1e-9)
    assert np.max(np.abs(c.get_density() - n)) < 1e-6
    assert np.max(np.abs(c.get_magnetization() - m)) < 1e-6
    if sector:
        assert np.sum(n) == pytest.approx(2, abs=1e-9)
    if "Sz" in sector:
        assert 2*np.sum(m[:, 2]) == pytest.approx(1, abs=1e-9)


ES = np.array([-1.7, 0.4, 2.1])


def _hubbard(cls_or_labels):
    """Two electron sites with a complex hopping, a spin flip and a field, on
    the spinful chain or across a free moment in a field"""
    if cls_or_labels == "spinful":
        c, a, b = fermionchain.Spinful_Fermionic_Chain(2), 0, 1
    else:
        c, a, b = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"]), 0, 2
    t = np.exp(0.4j)*c.Cdagup[a]*c.Cup[b] + 0.8*c.Cdagdn[a]*c.Cdn[b]
    t = t + (0.3 + 0.2j)*c.Cdagup[a]*c.Cdn[b]
    h = -1*(t + t.get_dagger())
    for k, mu in ((a, 1.1), (b, 0.8)):
        h = h + 2.0*c.Nup[k]*c.Ndn[k] - mu*c.Nup[k] - 0.6*c.Ndn[k]
    c.set_hamiltonian(h + 0.7*c.Sz[1] if c.ns == 5 else h)
    return c


@pytest.mark.parametrize("T", [0.0, 0.6])
def test_green_function_across_a_free_moment(T):
    """A moment that is not coupled changes nothing, also between modes on
    its two sides"""
    s, m = _hubbard("spinful"), _hubbard("mixed")
    kw = dict(es=ES, delta=0.3, T=T, mode="ED")
    for i, j in ((0, 2), (0, 3), (2, 1), (3, 3)):
        a = s.get_gr(i=i, j=j, **kw)[1]
        b = m.get_gr(i=i + 2*(i//2), j=j + 2*(j//2), **kw)[1]
        assert np.max(np.abs(a)) > 1e-2
        assert np.max(np.abs(a - b)) < 1e-9


@pytest.mark.parametrize("sector,T", [({}, 0.0), ({"Nf": 2}, 0.0),
                                      ({"Nf": 2, "Sz": 1}, 0.6)])
@pytest.mark.parametrize("version", BACKENDS)
def test_green_function_of_a_kondo_lattice(version, sector, T):
    c = _kondo_lattice(version, transverse="Sz" not in sector,
                       n=3 if T else 4)
    c.cvm_maxm = 64
    c.set_conserved_sector(**sector)
    a, b = [c.get_gr(i=0, j=4, es=ES[:2], delta=0.3, T=T, mode=m)[1]
            for m in ("ED", "DMRG")]
    assert np.max(np.abs(a)) > 1e-2
    assert np.max(np.abs(a - b)) < 1e-5
    with pytest.raises(ValueError):  # a mode of the moment
        c.get_gr(i=2, j=2, es=ES, delta=0.3, mode="ED")


def _pair(unit, U, version="python"):
    """Three spins 1/2, and the same with an electron pinned on site 0"""
    s = spinchain.Spin_Chain(["1/2"]*3, itensor_version=version)
    m = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "1/2"],
                                            itensor_version=version)
    out = []
    for c in (s, m):
        h = 1.5*c.SS(0, 1) + 0.9*c.SS(1, 2) + 0.7*sum(c.Sz) + 0.2*c.Sx[0]
        if c is m:
            h = h + U*(c.Nup[0] - 0.5)*(c.Ndn[0] - 0.5)
        out.append(_set(c, unit*h))
    return out


@pytest.mark.parametrize("site", [0, 1, 2])
@pytest.mark.parametrize("T", [0.0, 0.3])
def test_kondo_spectrum_of_pinned_electrons_is_that_of_spins(site, T):
    eV = np.linspace(-3, 3, 13)
    kw = dict(site=site, Jrho_s=-0.05, U=0.2, T=T, kB=1., omega0=20.,
              Gamma0=1e-2)
    a, b = [c.get_kondo_spectrum(eV, **kw)[1] for c in _pair(1.0, 60.)]
    assert np.max(np.abs(a - b)) < 1e-8*np.max(np.abs(a))


@pytest.mark.parametrize("site", [1, 2])
@pytest.mark.parametrize("version", BACKENDS)
def test_kondo_spectrum_on_dmrg(version, site):
    """At a moment and at an electron site behind it"""
    c = _kondo_lattice(version)
    eV = np.linspace(-1.9, 1.9, 9)
    kw = dict(site=site, Jrho_s=-0.05, U=0.2, T=0., kB=1., omega0=20.,
              Gamma0=1e-2)
    a, b = [c.get_kondo_spectrum(eV, mode=m, **kw)[1] for m in ("ED", "DMRG")]
    assert np.max(np.abs(a - b)) < 1e-6*np.max(np.abs(a))


ESR = dict(tip=[0.5, 0., 0.866], T=0.05, T1=100., T2=2., f_ref=20.,
           rabi=1e-4, vrf_over_vdc=0.1, p_cut=1e-4)
F = np.linspace(10., 50., 201)


@pytest.mark.parametrize("site", [0, 2])
@pytest.mark.parametrize("version", BACKENDS)
def test_esr_spectrum_of_pinned_electrons_is_that_of_spins(version, site):
    s, m = _pair(30*GHZ, 60., version)
    ref = s.get_esr_spectrum(F, site=site, **ESR)[1]
    assert np.max(np.abs(ref)) > 1e-6
    routes = [dict(mode="ED"), dict(mode="DMRG", nstates=8)]
    if site == 2:  # one MPS site
        routes.append(dict(mode="DMRG", submode="KRYLOV", nstates=8))
    for kw in routes:
        got = m.get_esr_spectrum(F, site=site, **kw, **ESR)[1]
        assert np.max(np.abs(got - ref)) < 1e-5*np.max(np.abs(ref))
