"""Regressions of the second review of the fixes merged on 2026-12-25: what
the average over a degenerate ground level, a state set by hand and the
copies of a chain do to one another."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, gap, spinchain, timedependent
from dmrgpy.atomtk import iets


def _spins(n=6, mode="ED"):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.mode = mode
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)) + 0.4*sc.Sz[0])
    return sc


@pytest.mark.parametrize("mode,submode", [("ED", "INV"), ("DMRG", "TASK")])
def test_spin_flips_averaged_over_a_doublet(mode, submode):
    """Three electrons on three orbitals, a spin 1/2. The curves were
    averaged over the doublet, and the elastic line that is taken out was
    that of one member: 33% of the peak against the Lehmann sum"""
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
    hop = sum((1 + 0.2*i)*(fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
              for i in range(2))
    fc.set_hamiltonian(-1.*(hop + hop.get_dagger()) + sum(
        3.*fc.Nup[i]*fc.Ndn[i] - 1.5*(fc.Nup[i] + fc.Ndn[i])
        for i in range(3)))
    k = dict(es=np.linspace(0.02, 3., 40), delta=0.05)
    ref = iets.get_spinflip(fc, mode="ED", submode="ED", **k)[1]
    y = iets.get_spinflip(fc, mode=mode, submode=submode, manifold=True, **k)[1]
    assert np.abs(y - ref).max() < 1e-5*np.abs(ref).max()


@pytest.mark.parametrize("d", [1, -1])
def test_sector_gap_on_ed_after_a_set_state(d):
    """The gap starts from the ground state, on ED too, where it took E0 from
    the ground state and the charge from the state set by hand (Sz = 1)"""
    sc = _spins()
    N = sum(sc.Sz)
    ref = gap.sector_gap(sc, N, d=d, mode="ED")
    ws = sc.get_excited_states(n=12)[1]
    sc.set_gs([w for w in ws if abs(sc.vev(N, wf=w) - 1.) < 1e-6][0])
    assert gap.sector_gap(sc, N, d=d, mode="ED") == pytest.approx(ref,
                                                                  abs=1e-8)


def test_the_ground_level_of_a_non_hermitian_chain_after_a_set_state():
    """manifold=True measured the state set by hand on ED"""
    sc = _spins(n=4)
    sc.set_hamiltonian(sc.hamiltonian + 0.2j*sc.Sz[1] + 0.1*sc.Sx[0])
    k = dict(name=(sc.Sz[0], sc.Sz[1]), es=np.linspace(-1., 4., 26), delta=0.2,
             submode="INV")
    y = sc.get_dynamical_correlator(**k)[1]
    x = _spins(n=4)
    x.set_hamiltonian(x.hamiltonian + 1.7*sum(x.Sx))
    sc.set_gs(x.get_gs())
    z = sc.get_dynamical_correlator(manifold=True, **k)[1]
    assert np.abs(z - y).max() < 1e-8*np.abs(y).max()
    with pytest.raises(ValueError): # and there is no one state to average
        sc.get_dynamical_correlator(manifold=True, wf0=x.get_gs(), **k)


BACKENDS = ["python", 3]


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


@pytest.mark.parametrize("mode,version", [("ED", "python"), ("DMRG", "python"),
                                          ("DMRG", 3)])
def test_a_quench_out_of_the_sector_keeps_the_norm_of_its_start(mode, version):
    """<wf|A e^{iht} B e^{-iht} A|wf> of wf = 2|GS> is four times that of
    |GS>. A pair that leaves the sector gave that of |GS>"""
    _skip(version)
    sc = _spins(n=5, mode=None)
    if version == 3: sc.setup_cpp(version=3)
    sc.set_conserved_sector(Sz=1)
    k = dict(B=sc.Sz[1], nt=3, dt=0.2, mode=mode)
    for A in (sc.Sz[0], sc.Sx[0]):
        y = timedependent.evolution_ABA(sc, A=A, **k)[1]
        z = timedependent.evolution_ABA(sc, A=A, wf=2.*sc.get_gs(mode=mode),
                                        **k)[1]
        assert np.abs(z - 4.*y).max() < 1e-7*np.abs(y).max()


@pytest.mark.parametrize("version", BACKENDS)
def test_a_long_chain_that_a_field_polarizes_does_not_warn(version):
    """28 spins in a field, from the purification of the thermal average: the
    polarized sector has a weight of 2^-28 in it, below this cutoff, and 1 at
    the end. The average is exact, and warned that sectors were mixed"""
    _skip(version)
    sc = spinchain.Spin_Chain(["S=1/2"]*28, itensor_version=version)
    sc.maxm, sc.cutoff = 6, 1e-8
    sc.set_hamiltonian(1.*sum(sc.Sz))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = sc.vev(sc.Sz[3], T=0.05).real
    assert m == pytest.approx(-0.5*np.tanh(10.), abs=1e-6)


def _spinons(version, hop=1., bz=0.):
    """Three spins 1/2 of spinons, with a hopping that leaves their space"""
    _skip(version)
    n = 3
    c = fermionchain.Spinon_Chain(n, itensor_version=version)
    t = sum(c.Cdagup[i]*c.Cup[i+1] + c.Cdagdn[i]*c.Cdn[i+1]
            for i in range(n-1))
    c.set_hamiltonian(sum(A[i]*A[i+1] for A in (c.Sx, c.Sy, c.Sz)
                          for i in range(n-1)) + bz*(2.*c.Sz[0] + c.Sx[2])
                      - hop*(t + t.get_dagger()))
    return c


@pytest.mark.parametrize("mode,submode,version",
                         [("ED", "INV", "python"), ("DMRG", "CVM", "python"),
                          ("DMRG", "CVM", 3)])
def test_the_ground_level_of_spinons_is_the_projected_one(mode, submode,
                                                          version):
    """The doublet of P H P. manifold=True averaged over the ground level of
    H, which has empty and double sites, and submode="ED" over this one"""
    c = _spinons(version)
    k = dict(name=(c.Sz[0], c.Sz[0]), es=np.linspace(-3., 5., 21), delta=0.2)
    ref = c.get_dynamical_correlator(mode="ED", submode="ED", **k)[1]
    y = c.get_dynamical_correlator(mode=mode, submode=submode, manifold=True,
                                   **k)[1]
    assert np.abs(y - ref).max() < 1e-5*np.abs(ref).max()


class _Failing:
    """A session whose ground-state solve sweeps its state and then fails"""
    def __init__(self, session): self.session = session

    def __getattr__(self, name):
        if name != "gs_energy": return getattr(self.session, name)

        def solve(*args, **kwargs):
            self.session.gs_energy(*args, **kwargs)
            raise KeyboardInterrupt
        return solve


@pytest.mark.parametrize("version", BACKENDS)
def test_a_stopped_solve_of_spinons_leaves_the_state_set(version):
    """The solve puts P H P on the session. When it stopped there, the next
    correlator took the state set by hand for one of another H, and was that
    of a new ground state"""
    c = _spinons(version)
    c.set_gs(_spinons(version, hop=0., bz=1.).get_gs())
    k = dict(name=(c.Sx[0], c.Sx[0]), es=np.linspace(-3., 5., 21), delta=0.2,
             submode="CVM")
    y = c.get_dynamical_correlator(**k)[1]
    session, sent = c._session, c._session_ham_cache
    c._session = _Failing(session)
    c._session_ham_cache = (c._session, sent[1])
    with pytest.raises(KeyboardInterrupt): c.gs_energy(reconverge=True)
    sent = c._session_ham_cache
    c._session, c._session_ham_cache = session, (session, sent[1])
    z = c.get_dynamical_correlator(**k)[1]
    assert np.abs(z - y).max() < 1e-6*np.abs(y).max()
