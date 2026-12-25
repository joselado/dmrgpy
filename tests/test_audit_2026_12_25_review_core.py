"""Regressions of the review of the fixes merged on 2026-12-25: the ground
state, its session and the gaps."""
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, gap, mpsinterop, spinchain

BACKENDS = ["python", 3]


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


def _spins(version, n=6, bx=0.):
    _skip(version)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1))
                       + 0.3*sc.Sz[0] + bx*sum(sc.Sx))
    return sc


class _Failing:
    """A session whose ground-state solve sweeps its state and then fails,
    after `n` solves that do not"""
    def __init__(self, session, n=0, error=KeyboardInterrupt):
        self.session, self.n, self.error = session, n, error

    def __getattr__(self, name):
        if name != "gs_energy": return getattr(self.session, name)

        def solve(*args, **kwargs):
            out = self.session.gs_energy(*args, **kwargs)
            self.n -= 1
            if self.n < 0: raise self.error
            return out
        return solve


def _fail(sc, n=0, **kwargs):
    """gs_energy(**kwargs) that stops in its solve number n+1"""
    session, sent = sc._session, sc._session_ham_cache
    sc._session = _Failing(session, n)
    if sent is not None: sc._session_ham_cache = (sc._session, sent[1])
    with pytest.raises(KeyboardInterrupt): sc.gs_energy(**kwargs)
    sent = sc._session_ham_cache
    sc._session, sc._session_ham_cache = session, (session, sent[1])


@pytest.mark.parametrize("version", BACKENDS)
def test_a_stopped_solve_leaves_the_state_of_the_chain(version):
    """A state set by hand, then a sweep from it that fails: the correlators
    were those of the state that the sweep left on the session, and vev()
    that of the state set"""
    sc = _spins(version)
    sc.set_gs(_spins(version, bx=2.).get_gs())
    k = dict(name=(sc.Sx[0], sc.Sx[0]), es=np.linspace(-6., 6., 61), delta=.3)
    y = sc.get_dynamical_correlator(**k)[1]
    _fail(sc, reconverge=True)
    z = sc.get_dynamical_correlator(**k)[1]
    assert np.abs(z-y).max() < 1e-6*np.abs(y).max()


@pytest.mark.parametrize("version", BACKENDS)
def test_a_stopped_refinement_puts_the_settings_back(version):
    """gs_energy(maxde=) works at twice the bond dimension and in two sweeps;
    stopped there it left both on the chain"""
    sc = _spins(version, n=8)
    sc.maxm, sc.nsweeps = 2, 4
    keys = ("maxm", "nsweeps", "noise", "bond_ramp")
    old = [getattr(sc, k) for k in keys]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _fail(sc, n=1, maxde=1e-9)
    assert [getattr(sc, k) for k in keys] == old


def test_the_solve_stays_when_the_one_of_the_product_bound_fails():
    """A solve that stays in a higher product state of the sector is solved
    again from the lowest one. When that second solve fails the call failed
    too, and the energy of the first one was lost"""
    _skip(3)
    sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=3)
    sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] for i in range(5))
                       + 0.3*sc.Sz[0])
    sc.noise = 0.
    sc.set_conserved_sector(Sz=0)
    up = [1, -1, 1, -1, 1, -1] # the lowest one has all of them turned
    e = 0.25*sum(a*b for a, b in zip(up, up[1:])) + 0.15*up[0]
    arrays = [np.reshape([1.*(a == 1), 1.*(a == -1)], (1, 2, 1)) for a in up]
    sc.set_initial_wf_guess(mpsinterop.from_arrays(sc, arrays))
    sc._session = _Failing(sc._session, 1, RuntimeError("on purpose"))
    with pytest.warns(RuntimeWarning, match="product state"):
        assert sc.gs_energy() == pytest.approx(e, abs=1e-8)
    assert sc.vev(sc.hamiltonian).real == pytest.approx(e, abs=1e-8)


@pytest.mark.parametrize("d", [1, 3])
def test_sector_gap_of_bosons_of_many_levels(d):
    """Three sites of five levels, where particle numbers 0.035 apart lie at
    the bottom of a spectrum of width 18: 15 sweeps of v3 left a mixture of
    them, and the gap was off by 1e-4 or not found"""
    _skip(3)
    bc = bosonchain.Bosonic_Chain(3, maxnb=[5]*3, itensor_version=3)
    hop = sum(bc.Adag[i]*bc.A[i+1] for i in range(2))
    bc.set_hamiltonian(0.3*(hop + hop.get_dagger())
                       + 0.5*sum(x*x-x for x in bc.N))
    N = sum(bc.N)
    ref = gap.sector_gap(bc, N, d=d, mode="ED")
    for _ in range(4):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            assert gap.sector_gap(bc, N, d=d) == pytest.approx(ref, abs=1e-6)
