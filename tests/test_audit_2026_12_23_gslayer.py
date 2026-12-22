"""The ground-state layer: the smallest generalized eigenvalue whatever
the chain solved before, the ED object after a promotion out of a sector,
get_gs(best=True) on a solved chain, the excited-state expectation values
at a small maxm, and the spectral functions with an empty target sector.
References: dense matrices built here, the one-particle problem, ED."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, groundstate, spinchain

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]


def _site(op, i, n):
    return np.kron(np.kron(np.eye(2**i), op), np.eye(2**(n-1-i)))


def dense_heisenberg(n):
    """(H, total Sz) of the open Heisenberg chain."""
    sz = np.diag([0.5, -0.5])
    sp = np.array([[0., 1.], [0., 0.]])
    H = 0
    for i in range(n-1):
        f = _site(sp, i, n) @ _site(sp.T, i+1, n)
        H = H + _site(sz, i, n) @ _site(sz, i+1, n) + 0.5*(f + f.T)
    return H, sum(_site(sz, i, n) for i in range(n))


def heisenberg(n, version, maxm=40, nsweeps=12):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, nsweeps, 1e-12
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
    return sc


def lowest_lambda(H, Q, a, charge=None):
    """The smallest lambda of H x = lambda (1 + a Q) x, in the whole space
    or in one block of Q."""
    A = np.eye(len(H)) + a*Q
    s = np.arange(len(H)) if charge is None else \
        np.where(np.abs(np.diag(Q)-charge) < 1e-9)[0]
    return sla.eigh(H[np.ix_(s, s)], A[np.ix_(s, s)], eigvals_only=True)[0]


# ------------------------------------------------ gs_energy_generalized

@pytest.mark.parametrize("version", VERSIONS)
def test_generalized_eigenvalue_of_a_solved_chain(version):
    """H and A = 1 + 0.3 Sz conserve Sz. The ground state of H has Sz = 0,
    where the lowest lambda is -2.494, and the smallest one, -2.860, is at
    Sz = -1."""
    n, a = 6, 0.3
    H, Q = dense_heisenberg(n)
    exact = lowest_lambda(H, Q, a)
    assert lowest_lambda(H, Q, a, charge=0) > exact + 0.3
    for _ in range(3):  # the starts are random
        sc = heisenberg(n, version)
        sc.gs_energy()
        lam = sc.gs_energy_generalized(1 + a*sum(sc.Sz))
        assert lam == pytest.approx(exact, abs=1e-7)
        assert sc.generalized_certificate["converged"]
        # the state the chain is left with is the one of lambda, and the
        # session still holds H
        assert np.real(sc.vev(sum(sc.Sz))) == pytest.approx(-1., abs=1e-6)
        assert groundstate.hamiltonian_on_session(sc)
        assert sc.gs_energy() == pytest.approx(
            np.real(sc.vev(sc.hamiltonian)), abs=1e-8)
    # and once more with the opposite metric, whose state has Sz = +1
    lam = sc.gs_energy_generalized(1 - a*sum(sc.Sz))
    assert lam == pytest.approx(exact, abs=1e-7)
    assert np.real(sc.vev(sum(sc.Sz))) == pytest.approx(1., abs=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
def test_generalized_certificate_leaves_a_wrong_sector(version, monkeypatch):
    """The first solve is started from the ground state of H, which holds
    it in Sz = 0. The lowest eigenvalue of H - lambda A is then negative,
    and the solve goes on to the smallest lambda."""
    n, a = 6, 0.3
    H, Q = dense_heisenberg(n)
    exact, trapped = lowest_lambda(H, Q, a), lowest_lambda(H, Q, a, charge=0)
    sc = heisenberg(n, version)
    A = 1 + a*sum(sc.Sz)
    gs = sc.get_gs().copy()
    mu, phi = groundstate._shifted_ground_state(sc, A, trapped, 1e-9)
    assert mu == pytest.approx(np.linalg.eigvalsh(
        H - trapped*(np.eye(2**n) + a*Q))[0], abs=1e-7)
    assert mu < -0.1
    solve, first = groundstate._generalized_solve, []

    def trap(self, A, lam0=None, start=None):
        if first:
            return solve(self, A, lam0=lam0, start=start)
        first.append(solve(self, A, start=gs))
        return first[0]
    monkeypatch.setattr(groundstate, "_generalized_solve", trap)
    lam = sc.gs_energy_generalized(A)
    assert lam == pytest.approx(exact, abs=1e-7)
    if first[0][0] > exact + 0.1:  # v3 can leave the sector by its noise
        assert sc.generalized_certificate["restarts"] >= 1


# --------------------------------------------------- promote_to_dense

@pytest.mark.parametrize("version", VERSIONS)
def test_ed_leaves_the_sector_with_promote_to_dense(version):
    n = 6
    H, _ = dense_heisenberg(n)
    sc = heisenberg(n, version, maxm=20)
    sc.set_conserved_sector(Sz=2)  # in units of 2 Sz
    e = sc.gs_energy()
    assert sc.gs_energy(mode="ED") == pytest.approx(e, abs=1e-6)
    sc.promote_to_dense()
    es = np.real(sc.get_excited(n=4, mode="ED"))
    assert es == pytest.approx(np.linalg.eigvalsh(H)[:4], abs=1e-8)
    assert sc.gs_energy() == pytest.approx(e, abs=1e-8)  # the DMRG state


@pytest.mark.parametrize("version", VERSIONS)
def test_a_refused_sector_leaves_the_session_usable(version):
    """A sector that holds no state is refused, and what reads the session
    afterwards still answers in the sector the chain was in."""
    n = 6
    H, Q = dense_heisenberg(n)
    s = np.where(np.abs(np.diag(Q)-1.) < 1e-9)[0]
    sc = heisenberg(n, version, maxm=20)
    sc.set_conserved_sector(Sz=2)
    sc.gs_energy()
    with pytest.raises(ValueError):
        sc.set_conserved_sector(Sz=20)
    assert np.real(sc.vev(sum(sc.Sz))) == pytest.approx(1., abs=1e-8)
    es = np.sort(np.real(sc.get_excited(n=2)))
    assert es == pytest.approx(
        np.linalg.eigvalsh(H[np.ix_(s, s)])[:2], abs=1e-5)


# --------------------------------------------------- get_gs(best=True)

@pytest.mark.parametrize("how", ["taken", "pending"])
@pytest.mark.parametrize("version", VERSIONS)
def test_best_of_n_solves_replaces_a_stored_state(version, how):
    """The chain holds the polarized state, an eigenstate of H at the top
    of the spectrum, taken by a read or only set."""
    n = 6
    H, _ = dense_heisenberg(n)
    sc = heisenberg(n, version, maxm=20)
    h = sc.hamiltonian
    sc.set_hamiltonian(h - 10.*sum(sc.Sz))
    up = sc.get_gs().copy()
    sc.set_hamiltonian(h)
    sc.set_gs(up)
    if how == "taken":
        assert sc.gs_energy() == pytest.approx((n-1)/4., abs=1e-6)
    sc.get_gs(best=True, n=1)
    assert sc.gs_energy() == pytest.approx(np.linalg.eigvalsh(H)[0], abs=1e-6)


# -------------------------------------------------------- excited_vev

@pytest.mark.parametrize("version", VERSIONS)
def test_excited_vev_is_the_exact_sandwich(version, monkeypatch):
    """The staggered structure factor of the states of a chain whose maxm
    truncates them, against vev() on the same states."""
    n = 8
    sc = heisenberg(n, version, maxm=6)
    MO = sum((-1)**(i-j)*sc.SS(i, j) for i in range(n) for j in range(n))
    kept, solve = [], sc.get_excited_states

    def spy(**kw):
        kept.append(solve(**kw))
        return kept[-1]
    monkeypatch.setattr(sc, "get_excited_states", spy)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the states are not converged
        got = np.real(sc.excited_vev(MO, n=2))
    ref = [np.real(sc.vev(MO, wf=w)) for w in kept[0][1]]
    assert got == pytest.approx(ref, abs=1e-9)


# ------------------------------------------------- empty target sectors

def _lorentzians(es, e, w, delta):
    return ((w*delta/np.pi)/((es[:, None]-e)**2+delta**2)).sum(axis=1)


@pytest.mark.parametrize("version", VERSIONS)
def test_magnon_spectrum_of_the_polarized_chain(version):
    """Above saturation S^+ has no state to reach, and the spectrum is the
    elastic line of Sz and the one-magnon band of S^-."""
    n, site, B, delta = 5, 2, 3.0, 0.1
    sc = heisenberg(n, version, maxm=16)
    sc.set_hamiltonian(sc.hamiltonian - B*sum(sc.Sz))
    bonds = np.array([1]+[2]*(n-2)+[1])
    hop = np.diag(np.ones(n-1), 1) + np.diag(np.ones(n-1), -1)
    e, v = np.linalg.eigh(np.diag(B-0.5*bonds) + 0.5*hop)
    assert e[0] > 0  # saturated
    es = np.linspace(-1., 5., 61)
    minus = _lorentzians(es, e, v[site]**2, delta)
    exact = _lorentzians(es, np.zeros(1), np.array([0.25]), delta) + 0.5*minus
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # nex is cut to the sector
        _, S = sc.get_spin_spectral_function(i=site, nex=n, es=es,
                                             delta=delta)
        # Sx = (S+ + S-)/2, whose S+ part has no state to reach either
        _, X = sc.get_dynamical_correlator(
            submode="SECTOR", name=(sc.Sx[site], sc.Sx[site]), nex=n, es=es,
            delta=delta)
    assert np.max(np.abs(S-exact)) < 1e-3
    assert np.max(np.abs(X-0.25*minus)) < 1e-3


@pytest.mark.parametrize("filling", ["empty", "full"])
def test_spectral_function_of_an_empty_and_a_full_band(filling):
    """One particle on the vacuum, or one hole in the full band. mu needs
    both N+1 and N-1, so the shifted axis is refused."""
    n, site, delta = 5, 1, 0.1
    mu0 = 3.0 if filling == "empty" else -3.0
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    fc.maxm, fc.nsweeps = 16, 10
    hop = sum(fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
    fc.set_hamiltonian(hop + hop.get_dagger() + mu0*sum(fc.N))
    e, v = np.linalg.eigh(np.diag(np.ones(n-1), 1) + np.diag(np.ones(n-1), -1)
                          + mu0*np.eye(n))
    es = np.linspace(-6., 6., 121)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, A, info = fc.get_spectral_function(
            i=site, nex=n, es=es, delta=delta, shift=None, return_poles=True)
        assert np.max(np.abs(A-_lorentzians(es, e, v[site]**2, delta))) < 1e-3
        assert info["mu"] is None
        with pytest.raises(ValueError):
            fc.get_spectral_function(i=site, nex=n, es=es, delta=delta)
