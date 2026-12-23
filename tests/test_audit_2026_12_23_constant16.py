"""An expansion of a state next to a large constant in H, and the levels of a
sector without noise."""
import numpy as np
import pytest
from dmrgpy import cppext, fermionchain, spinchain, timedependent

VERSIONS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="no v3 extension")), "python"]


def _electrons(version, constant):
    # the hopping of one spin species skips a site of the interleaved chain
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=version)
    h = constant
    for i in range(2):
        for a, b in ((fc.Cdagup, fc.Cup), (fc.Cdagdn, fc.Cdn)):
            h = h - (a[i] * b[i + 1] + a[i + 1] * b[i])
    for i in range(3):
        h = h + 2 * fc.Nup[i] * fc.Ndn[i] - (0.8 + 0.3 * i) * (
            fc.Nup[i] + fc.Ndn[i])
        h = h - 0.3 * (fc.Nup[i] - fc.Ndn[i])  # a unique ground state
    fc.set_hamiltonian(h)
    fc.maxm = 40
    return fc


@pytest.mark.parametrize("version", VERSIONS)
def test_expanded_evolution_next_to_a_constant(version):
    """A constant changes a global phase only, and the density not at all."""
    out = []
    for mode in ("ED", "DMRG"):
        fc = _electrons(version, 1e3)
        fc.tevol_method = "TDVP_GSE"
        start = fc.get_gs(mode=mode)
        kick = fc.Cdagup[0] + fc.Cup[0]
        out.append(timedependent.evolve_and_measure(
            fc, operator=fc.Nup[2], h=fc.hamiltonian, wf=kick * start, nt=8,
            dt=0.1, mode=mode)[1])
    assert np.allclose(out[0], out[1], atol=2e-3)


@pytest.mark.parametrize("version", VERSIONS)
def test_resolvent_next_to_a_constant(version):
    es = np.linspace(-1.0, 4.0, 6)
    curves = []
    for mode in ("ED", "DMRG"):
        fc = _electrons(version, 1e5)
        curves.append(fc.get_dynamical_correlator(
            name=(fc.Cup[0], fc.Cdagup[0]), es=es, delta=0.4, mode=mode,
            submode="CVM_explicit" if mode == "DMRG" else "INV")[1])
    assert np.allclose(curves[0], curves[1], atol=1e-3 * np.max(np.abs(curves[0])))


@pytest.mark.parametrize("version", VERSIONS)
def test_levels_of_a_sector_without_noise(version):
    """The J2 term skips a site, and nothing but the start opens its bonds."""
    sc = spinchain.Spin_Chain(["S=1/2"] * 6, itensor_version=version)
    h = 0
    for i in range(6):
        for r, J in ((2, 1.0), (3, 0.4)):
            if i + r < 6:
                for S in (sc.Sx, sc.Sy, sc.Sz):
                    h = h + J * (1 + 0.1 * i) * S[i] * S[i + r]
    sc.set_hamiltonian(h)
    sc.noise, sc.maxm, sc.nsweeps = 0.0, 20, 30
    sc.set_conserved_sector(Sz=0)
    exact = sc.get_excited(n=4, mode="ED")
    assert np.sort(np.real(sc.get_excited(n=4, mode="DMRG"))) == pytest.approx(
        np.sort(np.real(exact)), abs=1e-5)


@pytest.mark.parametrize("transverse", [1.0, 0.0])
def test_thermal_spin_profile_of_a_non_hermitian_chain(transverse):
    """e^{-H/T} is not Hermitian, so <cdag_dn c_up> is not the conjugate of
    <cdag_up c_dn>, and one of them is zero when H flips the spin one way.
    Against the averages of Sx, Sy and Sz."""
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    h = transverse * (0.5 * fc.Sx[0] - 0.7 * fc.Sy[1])
    h = h + 0.2 * fc.Sz[0] + fc.Nup[0] * fc.Ndn[0]
    h = h + (0.4 + 0.3j) * fc.Cdagup[0] * fc.Cdn[1]
    for a, b in ((fc.Cdagup, fc.Cup), (fc.Cdagdn, fc.Cdn)):
        h = h - (a[0] * b[1] + 0.5 * a[1] * b[0])
    fc.set_hamiltonian(h)
    m = fc.get_magnetization(mode="ED", T=0.4)
    exact = [[np.real(fc.vev(S[i], mode="ED", T=0.4))
              for S in (fc.Sx, fc.Sy, fc.Sz)] for i in range(2)]
    assert np.allclose(m, exact, atol=1e-10)


def _ising(version=3):
    sc = spinchain.Spin_Chain(["S=1/2"] * 4, itensor_version=version)
    h = 0
    for i in range(3):
        h = h + sc.Sz[i] * sc.Sz[i + 1]
    for i in range(4):
        h = h - 0.5 * (-1)**i * sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    sc.tevol_method = "TDVP_GSE"
    return sc


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not built")
def test_expansion_of_an_eigenstate_of_a_sector():
    """H - <H> annihilates the Neel state of an Ising chain, which has then
    nothing to expand: the averages stay constant, and the spectrum of Sz is
    a line at zero."""
    sc = _ising()
    y = timedependent.evolve_and_measure(sc, operator=sc.Sz[1],
                                         h=sc.hamiltonian, wf=sc.get_gs(),
                                         nt=4, dt=0.1, mode="DMRG")[1]
    assert np.allclose(y, -0.5, atol=1e-10)
    es = np.linspace(-1.0, 1.0, 41)
    curves = []
    for mode in ("ED", "DMRG"):
        sc = _ising()
        curves.append(sc.get_dynamical_correlator(
            name=(sc.Sz[0], sc.Sz[0]), es=es, delta=0.3, mode=mode,
            submode="TD")[1])
    assert np.max(np.abs(curves[0] - curves[1])) < 1e-3 * np.max(
        np.abs(curves[0]))


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not built")
def test_expansion_of_a_hopping_that_goes_one_way():
    """H^2 = 0 on one particle: the density of site 1 is t^2/(1+t^2)."""
    fc = fermionchain.Fermionic_Chain(4, itensor_version=3)
    fc.maxm = 8
    fc.set_conserved_sector(Nf=1)
    fc.set_hamiltonian(sum((1.0 if i else -1.0) * fc.N[i] for i in range(4)))
    fc.tevol_method = "TDVP_GSE"
    ts, y = timedependent.evolve_and_measure(
        fc, operator=fc.N[1], h=1.0 * fc.Cdag[1] * fc.C[0], wf=fc.get_gs(),
        nt=6, dt=0.1, mode="DMRG")
    t2 = np.real(ts)**2
    assert np.allclose(y, t2 / (1 + t2), atol=1e-3)
