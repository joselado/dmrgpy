"""The local solves of the v3 DMRG where the local spectrum is wide: bosons with
many levels, a strong charge penalty and a large U. ITensor's own solver takes a
few steps with no preconditioner there, and the sweeps ended up to a full gap
above the ground state."""
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, groundstate, spinchain, ysr

pytestmark = pytest.mark.skipif(not cppext.available(3),
                                reason="needs the v3 extension")


def bosons():
    c = bosonchain.Bosonic_Chain(3, maxnb=[8]*3, itensor_version=3)
    h = sum(c.Adag[i]*c.A[i+1] + c.Adag[i+1]*c.A[i] for i in range(2))
    c.set_hamiltonian(0.3*h + sum(n*n - n for n in c.N))
    return c


def penalty(P=1e3, n=8):
    """random spin couplings of order 1 under P (Sz_total - m)^2"""
    r = np.random.default_rng(4)
    J, b, c = r.normal(size=(n-1, 2)), r.normal(size=n)/2, spinchain.Spin_Chain(
        ["S=1/2"]*n, itensor_version=3)
    sz = sum(c.Sz) - int(r.integers(-1, 2))
    c.set_hamiltonian(
        sum(J[i, 0]*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1])
            + J[i, 1]*c.Sz[i]*c.Sz[i+1] for i in range(n-1))
        + sum(b[i]*c.Sz[i] for i in range(n)) + P*sz*sz)
    return c


def hubbard(seed, U=None, **sector):
    """four sites, random onsite energies, and random hoppings and U unless U
    is given"""
    r = np.random.default_rng(seed)
    t, u, m = r.normal(size=3), 4*r.random(4), r.normal(size=(4, 2))
    if U is not None:
        t, u, m = np.ones(3), np.full(4, U), m/10
    c = fermionchain.Spinful_Fermionic_Chain(4, itensor_version=3)
    h = sum(t[i]*(c.Cdagup[i]*c.Cup[i+1] + c.Cdagdn[i]*c.Cdn[i+1])
            for i in range(3))
    c.set_hamiltonian(h + h.get_dagger() + sum(
        u[i]*c.Nup[i]*c.Ndn[i] + m[i, 0]*c.Nup[i] + m[i, 1]*c.Ndn[i]
        for i in range(4)))
    if sector:
        c.set_conserved_sector(**sector)
    return c


@pytest.mark.parametrize("build", [bosons, penalty], ids=["bosons", "penalty"])
def test_ground_state_with_a_wide_local_spectrum(build):
    """gs_energy at the default settings against ED, over random starts"""
    exact = np.real(build().gs_energy(mode="ED"))
    for _ in range(4):
        assert build().gs_energy() == pytest.approx(exact, abs=1e-8)


@pytest.mark.parametrize("build,n", [
    (lambda: hubbard(3), 5), (lambda: hubbard(1, U=50., Nf=3, Sz=1), 4)],
    ids=["dense", "sector"])
def test_levels_of_hubbard_chains(build, n):
    """the n lowest levels against ED: random couplings of order 1, where the
    upper ones came out too high, and a large U in a sector"""
    exact = np.sort(np.real(build().get_excited(n=n, mode="ED")))
    for _ in range(3):
        e = np.sort(np.real(build().get_excited(n=n, purify=False)))
        assert e == pytest.approx(exact, abs=1e-7)


def test_a_converged_start_in_the_wrong_block_is_left():
    """A warm start with the impurity spin emptied is in another value of a
    charge that H conserves. The solve itself has to leave it: no product of H
    does, only the random vector that a converged local solve takes."""
    c = ysr.kondo_chain(3, J=0.5, itensor_version=3)
    exact = c.gs_energy(mode="ED")
    c.maxm, c.nsweeps = 32, 10
    c.gs_energy()
    c.set_initial_wf_guess(c.applyoperator(c.Cup[0], c.get_gs()))
    with warnings.catch_warnings():
        warnings.simplefilter("error", groundstate.FrozenChargeWarning)
        assert c.gs_energy() == pytest.approx(exact, abs=1e-8)
