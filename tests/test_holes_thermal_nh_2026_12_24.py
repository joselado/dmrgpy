"""Combinations that raised until 2026-12-24: the thermal second-order
dI/dV by correlators, the Green's function of a non-Hermitian chain, the
one-body density matrix of bosons and mixed chains, and the thermal
two-particle density matrix. The references are ED and dense matrices."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, mixedchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


@pytest.mark.parametrize("version", BACKENDS)
def test_second_order_didv_of_an_excited_sample(version):
    """dI/dV of a sample whose excited states are occupied, against the sum
    over eigenstates, with a field that splits the two steps"""
    c = spinchain.Spin_Chain(["S=1", "S=1/2", "S=1/2"], itensor_version=version)
    c.maxm = c.cvm_maxm = 40
    h = sum(c.SS(i, i+1) for i in range(2))
    c.set_hamiltonian(h + 0.5*c.Sz[0]*c.Sz[0] + 0.3*c.Sz[0] + 0.1*c.Sx[2])
    T, eV = 0.4, np.linspace(-2.5, 2.5, 7)
    kw = dict(site=0, T=T, kB=1.0, U=0.1, order=2)
    exact = c.get_kondo_spectrum(eV, **kw)[1]
    es = np.arange(-4.8, 7.3, 0.04)
    got = c.get_kondo_spectrum(eV, mode="DMRG", submode="KPM", es=es, **kw)[1]
    assert np.max(np.abs(got - exact)) < 1e-2*np.max(exact)
    assert np.ptp(exact) > 0.2*np.max(exact)


def _lossy(version, U, n=5):
    """Complex hoppings that are not reciprocal, and loss; H^T is not H"""
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    T = np.diag(np.linspace(-0.8, 0.5, n) - 0.25j*np.array(
        [0.1, 0.9, 0.4, 0.7, 0.2]))
    for i in range(n-1):
        T[i, i+1], T[i+1, i] = -1.3*np.exp(0.2j), -0.7
    T[0, 3], T[3, 0] = 0.3, 0.1j
    h = sum(T[a, b]*c.Cdag[a]*c.C[b] for a in range(n) for b in range(n)
            if T[a, b] != 0)
    c.set_hamiltonian(h + U*sum(c.N[i]*c.N[i+1] for i in range(n-1)))
    c.maxm = c.cvm_maxm = 40
    return c, T


ES, DELTA = np.array([-2.0, -0.7, 0.1, 0.9, 2.3]), 0.4


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_green_function_of_free_fermions_with_loss(version, mode):
    """[(w + i delta - T)^-1]_ij"""
    c, T = _lossy(version, 0.0)
    exact = [np.linalg.inv((w + 1j*DELTA)*np.eye(len(T)) - T)[1, 3]
             for w in ES]
    got = c.get_gr(es=ES, delta=DELTA, i=1, j=3, mode=mode)[1]
    assert np.max(np.abs(got - exact)) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("j", [1, 3])
def test_green_function_with_loss_and_interactions(version, j):
    """Against the dense resolvents between the left and the right state"""
    c, _ = _lossy(version, 1.1)
    ed = c.get_ED_obj()
    H = ed.get_hamiltonian().toarray()
    A, B = (ed.get_operator(x).toarray() for x in (c.C[1], c.Cdag[j]))
    w, R = np.linalg.eig(H)
    L = np.linalg.inv(R) # the rows are the left states, <L_n|R_n> = 1
    k = np.argmin(w.real)
    E, r, l, one = w[k], R[:, k], L[k], np.eye(len(H))
    exact = np.array([l@A@np.linalg.solve((z + E)*one - H, B@r)
                      + l@B@np.linalg.solve((z - E)*one + H, A@r)
                      for z in ES + 1j*DELTA])
    for mode in ("ED", "DMRG"):
        got = c.get_gr(es=ES, delta=DELTA, i=1, j=j, mode=mode)[1]
        assert np.max(np.abs(got - exact)) < 1e-5
    # the bra <R| in place of <L| is another number
    r = r/np.linalg.norm(r)
    wrong = np.array([r.conj()@A@np.linalg.solve((z + E)*one - H, B@r)
                      + r.conj()@B@np.linalg.solve((z - E)*one + H, A@r)
                      for z in ES + 1j*DELTA])
    assert np.max(np.abs(wrong - exact)) > 1e-2
