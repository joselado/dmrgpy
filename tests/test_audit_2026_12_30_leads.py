"""The leads left open by the night of 2026-12-30: the tails of the spectral
function of a superconductor, ground states at a loose cutoff, and imaginary
time from a start far from the ground state. The references are dense matrices
and free fermions."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, mpsinterop, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 is not compiled"))]


@pytest.mark.parametrize("v", BACKENDS)
@pytest.mark.parametrize("T", [0., .4])
def test_spectral_function_of_a_superconductor(v, T):
    """A_ij(w) of four sites with random hopping and pairing against the
    resolvent of the Bogoliubov-de Gennes matrix, on frequencies that go out of
    the band. The tails were cut there: 5 and 11 percent of the peak at T=0"""
    rng, n, d, es = np.random.default_rng(7), 4, .3, np.linspace(-3, 3, 31)
    h, D = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
            for _ in range(2))
    h, D = (h + h.conj().T)/3, (D - D.T)/4
    c = fermionchain.Fermionic_Chain(n, itensor_version=v)
    H = 0
    for i in range(n):
        for j in range(n):
            pair = .5*complex(D[i, j])*c.Cdag[i]*c.Cdag[j]
            H = H + complex(h[i, j])*c.Cdag[i]*c.C[j]
            if i != j: H = H + pair + pair.get_dagger()
    c.set_hamiltonian(H)
    c.kpm_n_scale = 2
    e, u = np.linalg.eigh(np.block([[h, D], [D.conj().T, -h.T]]))
    lines = d/np.pi/((es[:, None] - e)**2 + d*d)
    for i, j in ((0, 0), (1, 2)):
        ref = lines @ (u[i]*u[j].conj())
        kw = dict(T=T) if T else {}
        y = c.get_spectral_function(i=i, j=j, es=es, delta=d, **kw)[1]
        assert np.max(np.abs(y - ref)) < 3e-3*np.max(np.abs(ref))


def _heisenberg(v, n, bonds):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    H = sum(J*(c.Sx[i]*c.Sx[j] + c.Sy[i]*c.Sy[j] + c.Sz[i]*c.Sz[j])
            for i, j, J in bonds)
    c.set_hamiltonian(H)
    return c


def _solve(c):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = c.gs_energy()
    return e, [x for x in w if issubclass(x.category, RuntimeWarning)]


@pytest.mark.parametrize("method", ["TWO_SITE", "CBE"])
@pytest.mark.parametrize("v", BACKENDS)
def test_wrong_ground_state_at_a_loose_cutoff_warns(v, method):
    """Ten spins in strong pairs around the centre of the chain, (0,9), (1,8)
    and so on. At cutoff=1e-5 most starts end 0.3 to 1.1 above the ground state
    of ED, and each of them warns. About half of them were silent"""
    bonds = [(i, 9 - i, 1. + .1*i) for i in range(5)]
    bonds += [(i, i + 1, .05) for i in range(9)]
    wrong = 0
    for _ in range(6):
        c = _heisenberg(v, 10, bonds)
        c.cutoff, c.dmrg_method = 1e-5, method
        e, w = _solve(c)
        if e - c.gs_energy(mode="ED") > 0.05:
            wrong += 1
            assert w
    assert wrong


@pytest.mark.parametrize("v", BACKENDS)
def test_right_ground_state_at_a_loose_cutoff_is_silent(v):
    """A chain and a ring of 12 spins at cutoff=1e-6 end at the ground state,
    and the check of the variance says nothing"""
    for ring in (False, True):
        c = _heisenberg(v, 12, [(i, (i + 1) % 12, 1.)
                                for i in range(12 if ring else 11)])
        c.cutoff = 1e-6
        e, w = _solve(c)
        assert e == pytest.approx(c.gs_energy(mode="ED"), abs=1e-4)
        assert not w


@pytest.mark.parametrize("v", BACKENDS)
def test_imaginary_time_from_a_start_far_from_the_ground_state(v):
    """<H>(tau) of 9 spins from a product state whose overlap with the ground
    state is 2e-8, against dense matrices. The truncation was 7e-2 of it at the
    times where <H> falls"""
    n, x = 9, np.array([.15, 1.])
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    H = sum(.25*c.Sz[i]*c.Sz[i+1] + .15*c.Sx[i]*c.Sx[i+1]
            for i in range(n - 1))
    c.set_hamiltonian(H - sum(c.Sz) - .2*sum(c.Sx))
    wf = mpsinterop.from_arrays(c, [x.reshape(1, 2, 1) + 0j]*n)
    e, u = np.linalg.eigh(np.asarray(
        c.toMPO(c.hamiltonian, mode="ED").SO.todense()))
    psi = np.ones(1)
    for _ in range(n): psi = np.kron(psi, x[::-1])
    p = np.abs(u.conj().T @ psi)**2
    assert np.sqrt(p[0]/p.sum()) < 1e-7
    taus, y = c.evolve_imaginary_time_and_measure(c.hamiltonian, wf, 12.)[:2]
    q = np.exp(-2*np.outer(taus, e - e[0]))*p
    assert np.max(np.abs(np.real(np.ravel(y)) - q @ e/q.sum(1))) < 3e-3
