"""A Spinon_Chain at T>0 against the spin chain it stands for, and the
distribution of an operator with one value in the space."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, timedependent

BACKENDS = ["python", 3]


def _h(c, n=3):
    return (sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
                for i in range(n-1)) + 0.5*c.Sz[0] + 0.4*c.Sx[2])


def _chains(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")
    s = spinchain.Spin_Chain(["1/2"]*3, itensor_version="python")
    c = fermionchain.Spinon_Chain(3, itensor_version=version)
    for x in (s, c):
        x.set_hamiltonian(_h(x))
    return s, c


@pytest.mark.parametrize("version", BACKENDS)
def test_averages_are_those_of_the_spin_chain(version):
    s, c = _chains(version)
    for T in (0.3, 2.0):
        ref = s.vev(s.Sz[0]*s.Sz[1], T=T, mode="ED").real
        for mode in ("ED", "DMRG"):
            assert c.vev(c.Sz[0]*c.Sz[1], T=T, mode=mode).real == (
                pytest.approx(ref, abs=1e-5))
    assert c.gs_energy_fluctuation(T=0.5, mode="ED") == pytest.approx(
        s.gs_energy_fluctuation(T=0.5, mode="ED"), abs=1e-8)
    up = np.sort(np.diag(c.get_rdm(i=4, T=0.5, mode="ED")).real)
    sz = s.vev(s.Sz[2], T=0.5, mode="ED").real
    assert up == pytest.approx(np.sort([0.5 + sz, 0.5 - sz]), abs=1e-8)
    ref = [[s.vev(S[i], T=0.5, mode="ED").real for S in (s.Sx, s.Sy, s.Sz)]
           for i in range(3)]
    for mode in ("ED", "DMRG"): # every component, not Sz alone
        assert c.get_magnetization(T=0.5, mode=mode) == pytest.approx(
            np.array(ref), abs=1e-5)
    out = [np.array(timedependent.evolve_and_measure(
        x, operator=x.Sz[0], T=0.5, h=_h(x) + x.Sx[1], nt=4, dt=0.1,
        mode=mode)[1]) for x, mode in ((s, "ED"), (c, "ED"), (c, "DMRG"))]
    assert np.max(np.abs(out[1] - out[0])) < 1e-8
    assert np.max(np.abs(out[2] - out[0])) < 1e-5


def test_spectra_are_those_of_the_spin_chain():
    s, c = _chains("python")
    es = np.linspace(-3, 3, 31)
    a, b = [x.get_dynamical_correlator(name=(x.Sz[0], x.Sx[2]), T=0.5, es=es,
                                       delta=0.3, mode="ED")[1]
            for x in (s, c)]
    assert np.max(np.abs(a - b)) < 1e-8
    a, b = [x.get_kondo_spectrum(es, site=0, T=2e3, order=2)[1]
            for x in (s, c)]
    assert np.max(np.abs(a - b)) < 1e-8*np.max(np.abs(a))
    with pytest.raises(NotImplementedError):
        c.get_gr(T=0.5)


@pytest.mark.parametrize("version", BACKENDS)
def test_distribution_of_a_constant(version):
    s, _ = _chains(version)
    s = s if version == "python" else s.clone()
    s.setup_python() if version == "python" else s.setup_cpp(version=3)
    for T in (0.0, 0.5):
        x, y = s.get_distribution(X=s.Sx[0]*s.Sx[0], delta=0.05, T=T)
        assert np.trapezoid(y.real, x) == pytest.approx(1, abs=1e-2)
        assert np.trapezoid(x*y.real, x) == pytest.approx(0.25, abs=1e-2)
