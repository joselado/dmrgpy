"""Imaginary time and open systems, 2026-12-25, second look: a start that
mixes two particle numbers, a long chain of free spins that goes to its
ground state, and the steady state when a part of the system has no decay."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.algebra import algebra
from dmrgpy.lindblad import Lindblad_Chain
from dmrgpy.mps import MPS

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the itensor_version=3 extension")),
    "python"]


def _product_mps(c, states):
    """The product state with the given basis state on every site"""
    arrays = [np.eye(2, dtype=complex)[s].reshape(1, 2, 1) for s in states]
    return MPS(c, cpp_handle=c._session.mps_from_site_arrays(arrays)).copy()


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("mix", ["product", "entangled", None])
def test_a_start_of_two_sectors_is_right_or_warns(backend, mix):
    """Six free fermions with the ground state at N=2, from N=4 with a part
    of 1e-3 at N=3. The exact evolution ends in the lowest level of N=3, and
    the truncation of the mixed state brings N=2 in, which a term in H keeps
    out. Without the part at N=3 the start has one charge"""
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=backend)
    fc.maxm = 20
    h = sum(fc.N) - sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                        for i in range(n-1))
    fc.set_hamiltonian(h)
    wf = _product_mps(fc, [1, 1, 1, 0, 1, 0])
    if mix == "entangled":
        # N=4 and N=3 states with the bonds open, cut at the default cutoff
        wf = fc.evolve_imaginary_time(wf, 1.)
        part = _product_mps(fc, [0, 1, 1, 0, 1, 0])
        wf = wf + 1e-3*fc.evolve_imaginary_time(part, 1.)
    elif mix: wf = wf + 1e-3*_product_mps(fc, [0, 1, 1, 0, 1, 0])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, e = fc.evolve_imaginary_time_and_measure(h, wf, 100., nsteps=4)
    levels = np.sort(1. - 2.*np.cos(np.pi*np.arange(1, n+1)/(n+1)))
    exact = np.sum(levels[:3 if mix else 4])
    warned = any("in sectors of" in str(x.message) for x in w)
    right = abs(e[-1].real - exact) < 1e-4
    # the truncated start has weights of 1e-15 at N=2, which can be its own
    assert right and (not warned or mix == "entangled")


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_small_tilt_is_right_or_warns(backend):
    """Six XX spins in a field, all tilted by 1e-4: the state of n turned spins
    has a weight of 1e-8n, and the last one wins at long times. Its weight is
    below the cutoff, and the run that holds two sectors dropped it silently"""
    c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=backend)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] for i in range(5))
    c.set_hamiltonian(h + 1.5*sum(c.Sz))
    site = np.array([np.cos(1e-4), np.sin(1e-4)], dtype=complex)
    wf = MPS(c, cpp_handle=c._session.mps_from_site_arrays(
        [site.reshape(1, 2, 1)]*6)).copy()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, m = c.evolve_imaginary_time_and_measure(sum(c.Sz), wf, 20., nsteps=4)
    assert (abs(m[-1].real + 3.) < 1e-4
            or any("in sectors of" in str(x.message) for x in w))


@pytest.mark.parametrize("backend", BACKENDS)
def test_many_free_spins_reach_their_ground_state(backend):
    """25 spins S=2 that turn into their field: the start has an overlap of
    2^-50 with the ground state, and still goes there, with no warning"""
    n = 25
    sc = spinchain.Spin_Chain(["S=2"]*n, itensor_version=backend)
    sc.maxm = 8
    h = -1.*sum(sc.Sx)
    sc.set_hamiltonian(h)
    top = np.eye(5, dtype=complex)[0].reshape(1, 5, 1)
    wf = MPS(sc, cpp_handle=sc._session.mps_from_site_arrays([top]*n)).copy()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        taus, e = sc.evolve_imaginary_time_and_measure(h, wf, 10.)
    assert e[-1].real/n == pytest.approx(-2.*np.tanh(taus[-1]), abs=1e-5)
    assert not any("no weight" in str(x.message) for x in w)


@pytest.mark.parametrize("nk", [2, 5])
def test_steady_state_next_to_spins_without_decay(monkeypatch, nk):
    """A spin that decays, and three coupled spins that no jump reaches,
    whose coherences never decay. The steady state is among the modes that
    the sparse route returns, however few"""
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(0.3*sc.Sz[0] + 0.3*sc.Sx[2] + sum(
        sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.4*sc.Sz[i]*sc.Sz[i+1]
        for i in (1, 2)) + 0.21*sc.Sz[1] + 0.13*sc.Sz[3])
    monkeypatch.setattr(algebra, "maxsize", 10)
    sc.get_ED_obj()
    lc = Lindblad_Chain(sc, [0.6*(sc.Sx[0] - 1j*sc.Sy[0])])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # the steady state is not unique
        lam, _, obs = lc.get_spectrum(mode="ED", nk=nk)
    assert abs(lam[0]) < 1e-8
    assert obs(sc.Sz[0], 0) == pytest.approx(-0.5, abs=1e-8)
