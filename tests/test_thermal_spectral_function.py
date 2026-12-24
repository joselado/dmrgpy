"""The spectral functions and the retarded Green's function at T>0 on DMRG,
against ED, a sum rule and free fermions."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _fermions(version, v=1.0, n=4, phase=0.0):
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        t = -np.exp(1j*phase)*c.Cdag[i]*c.C[i+1]
        h = h + t + t.get_dagger() + v*c.N[i]*c.N[i+1]
    c.set_hamiltonian(h + 0.3*c.N[0] - 0.4*sum(c.N))
    c.maxm = 64
    return c


@pytest.mark.parametrize("sector", [{}, {"Nf": 2}])
@pytest.mark.parametrize("version", BACKENDS)
def test_spectral_functions_against_ed(version, sector):
    c = _fermions(version, phase=0.4)
    c.set_conserved_sector(**sector)
    es = np.array([-1.5, -0.3, 0.6, 1.9])
    kw = dict(i=0, j=1, T=0.6, es=es, delta=0.3)
    exact = c.get_gr(mode="ED", **kw)[1]
    assert np.max(np.abs(c.get_gr(**kw)[1] - exact)) < 1e-5
    a = c.get_spectral_function(submode="CVM_explicit", **kw)[1]
    ref = c.get_spectral_function(mode="ED", **kw)[1]
    assert np.max(np.abs(a - ref)) < 1e-5
    kw["j"] = 0  # A = -Im G/pi on one site
    assert c.get_spectral_function(mode="ED", **kw)[1] == pytest.approx(
        -c.get_gr(mode="ED", **kw)[1].imag/np.pi, abs=1e-9)


def test_green_function_of_free_fermions_does_not_depend_on_temperature():
    c = _fermions("python", v=0.0)
    es = np.array([-1.0, 0.2, 1.1])
    T = -(np.eye(4, k=1) + np.eye(4, k=-1)) + np.diag([-0.1, -.4, -.4, -.4])
    exact = [np.linalg.inv((w + 0.2j)*np.eye(4) - T)[0, 2] for w in es]
    for mode in ("ED", "DMRG"):
        got = c.get_gr(i=0, j=2, T=0.8, es=es, delta=0.2, mode=mode)[1]
        assert np.max(np.abs(got - exact)) < 1e-5


def test_spin_spectral_function_at_a_temperature():
    c = spinchain.Spin_Chain(["1/2"]*4, itensor_version="python")
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)) + 0.4*c.Sz[1])
    kw = dict(i=1, T=0.5, delta=0.3, es=np.array([-1.0, 0.1, 1.2]))
    got = c.get_spin_spectral_function(submode="CVM_explicit", **kw)[1]
    ref = sum(c.get_dynamical_correlator(name=(s[1], s[1]), mode="ED",
              submode="ED", **{k: v for k, v in kw.items() if k != "i"})[1]
              for s in (c.Sx, c.Sy, c.Sz))
    assert np.max(np.abs(got - ref)) < 1e-5


@pytest.mark.parametrize("sector", [{}, {"Nf": 2}])
@pytest.mark.parametrize("version", BACKENDS)
def test_counting_statistics_of_a_thermal_state(version, sector):
    """The moments of the distribution of the charge of half of the chain
    are those of the exact density matrix"""
    c = _fermions(version, phase=0.4)
    c.set_conserved_sector(**sector)
    X = c.N[0] + c.N[1]
    kw = dict(X=X, T=0.7, delta=0.05, xs=np.linspace(-2, 4, 1201))
    x, p = c.get_distribution(**kw)
    q = c.get_distribution(mode="ED", **kw)[1]
    for y in (p, q):
        m = [np.trapezoid(np.real(y)*x**k, x) for k in (0, 1)]
        assert m[0] == pytest.approx(1.0, abs=5e-3)
        assert m[1] == pytest.approx(c.vev(X, mode="ED", T=0.7).real, abs=5e-3)


def test_ed_needs_no_submode_at_a_temperature():
    c = _fermions("python")
    kw = dict(name=(c.C[0], c.Cdag[1]), T=0.5, delta=0.2, mode="ED",
              es=np.array([-0.5, 0.7]))
    assert np.allclose(c.get_dynamical_correlator(**kw)[1],
                       c.get_dynamical_correlator(submode="ED", **kw)[1])


@pytest.mark.parametrize("version", BACKENDS)
def test_spectral_function_of_a_superconductor(version):
    """No charge is conserved, so there is no sum over sectors. The weight
    of particles and holes is one, and the curve is the one of BdG."""
    n, D = 6, 0.7
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        t = -c.Cdag[i]*c.C[i+1] + D*c.C[i]*c.C[i+1]
        h = h + t + t.get_dagger()
    c.set_hamiltonian(h - 0.6*sum(c.N))
    c.maxm = 32
    es = np.array([-1.3, 0.4, 2.1])
    A = -(np.eye(n, k=1) + np.eye(n, k=-1)) - 0.6*np.eye(n)
    B = D*(np.eye(n, k=-1) - np.eye(n, k=1))  # C_i C_j D + h.c.
    H = np.block([[A, B], [B.T, -A]])
    exact = [-np.linalg.inv((w + 0.3j)*np.eye(2*n) - H)[2, 2].imag/np.pi
             for w in es]
    with pytest.warns(RuntimeWarning, match="conserves no charge"):
        got = c.get_spectral_function(i=2, es=es, delta=0.3, mode="ED")[1]
    assert np.max(np.abs(got - exact)) < 1e-6
    got = c.get_spectral_function(i=2, es=es, delta=0.3,
                                  submode="CVM_explicit")[1]
    assert np.max(np.abs(got - exact)) < 1e-5
