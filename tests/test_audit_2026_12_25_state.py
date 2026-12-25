"""Regressions of findings 18, 20 and 21 of docs/audit_2026_12_24b_hole_hunt.md:
the state that a chain, its copy and its pickle measure."""
import copy
import pickle

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python", 3]


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


def _spins(version, n=5, bz=0.4, bx=0., mode=None):
    """A Heisenberg chain with a field on its first site and a uniform one"""
    _skip(version)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.mode = mode
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1))
                       + bz*sc.Sz[0] + bx*sum(sc.Sx))
    return sc


@pytest.mark.parametrize("version,n", [("python", 4), (3, 4), (3, 2)])
def test_a_state_of_the_other_solver_is_refused(version, n):
    """An MPS set on a chain that answers by ED, also by the fallback of v3 at
    2 sites, was dropped and the ground state was measured"""
    mps = _spins("python", n=n, bx=2.).get_gs()
    sc = _spins(version, n=n, mode="ED" if n > 2 else None)
    for give in (sc.set_gs, sc.set_initial_wf, sc.set_initial_wf_guess):
        with pytest.raises(TypeError):
            give(mps)
    if n > 2: # and an ED state is no start of a DMRG solve
        x = sc.get_gs()
        sc = _spins(version, n=n)
        for give in (sc.set_initial_wf, sc.set_initial_wf_guess,
                     lambda wf: sc.gs_energy(wf0=wf)):
            with pytest.raises(TypeError):
                give(x)


def _pickled(chain):
    return pickle.loads(pickle.dumps(chain))


def _copied(chain):
    return chain.copy()


# a "python" chain pickles with its session, state included
COPIES = [("python", _copied), (3, _copied), (3, _pickled)]


@pytest.mark.parametrize("route", ["set_gs", "doublet"])
@pytest.mark.parametrize("version,take", COPIES)
def test_a_copy_measures_the_state_of_its_chain(version, route, take):
    """A state that a new solve does not find: one set by hand, or a member
    of a degenerate level. The copy solved again and lost it"""
    if route == "set_gs":
        sc = _spins(version)
        x = _spins(version, bx=2.).get_gs()
        sc.set_gs(x)
    else:
        sc = _spins(version, bz=0.)
    e = sc.gs_energy()
    c = take(sc)
    for A in (sc.Sz[0], sc.Sx[1], sc.Sy[2]):
        assert c.vev(A).real == pytest.approx(sc.vev(A).real, abs=1e-7)
    assert c.gs_energy() == pytest.approx(e, abs=1e-8)
    if route == "set_gs": # another setting asks for a solve, as on sc
        c = take(sc)
        c.maxm = 40
        assert c.gs_energy() == pytest.approx(sc.gs_energy(mode="ED"),
                                              abs=1e-6)


@pytest.mark.parametrize("version,take", COPIES)
def test_a_copy_keeps_the_state_promoted_out_of_a_sector(version, take):
    """Two fermions, where the ground state of the whole space has four; the
    copy had four, and its spectrum was that of four"""
    _skip(version)
    n = 5
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
    fc.set_hamiltonian(h + h.get_dagger()
                       - 1.2*sum((1 + 0.2*i)*fc.N[i] for i in range(n)))
    fc.set_conserved_sector(Nf=2)
    e = fc.gs_energy()
    fc.promote_to_dense()
    fc.gs_energy()
    c = take(fc)
    assert c.gs_energy() == pytest.approx(e, abs=1e-8)
    assert c.vev(sum(c.N)).real == pytest.approx(2., abs=1e-8)
    y = [x.get_dynamical_correlator(name=(x.C[1], x.Cdag[1]), delta=0.2,
                                    es=np.linspace(-6., 3., 31),
                                    submode="SECTOR")[1] for x in (fc, c)]
    assert np.abs(y[0]).max() > 0.1
    assert np.abs(y[0] - y[1]).max() < 1e-6*np.abs(y[0]).max()


@pytest.mark.parametrize("version", BACKENDS)
def test_a_sweep_asked_for_starts_from_a_state_not_read_yet(version):
    """gs_energy(reconverge=True) right after set_gs(x), and on a copy, is
    the ground state energy, as after a read of x"""
    sc = _spins(version)
    sc.set_gs(_spins(version, bx=2.).get_gs())
    e = sc.gs_energy(mode="ED")
    c = sc.copy()
    assert sc.gs_energy(reconverge=True) == pytest.approx(e, abs=1e-6)
    assert c.gs_energy(reconverge=True) == pytest.approx(e, abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_a_shallow_copy_does_not_change_its_chain(version):
    """copy.copy(chain) shared the session, so the correlators and the levels
    of the chain were those of what the copy solved"""
    sc = _spins(version)
    k = dict(name=(sc.Sz[0], sc.Sz[0]), es=np.linspace(-1., 6., 71), delta=0.2)
    y = sc.get_dynamical_correlator(**k)[1]
    c = copy.copy(sc)
    c.set_hamiltonian(_spins(version, bx=2.).hamiltonian)
    c.gs_energy()
    z = sc.get_dynamical_correlator(**k)[1]
    assert np.abs(z - y).max() < 1e-6*np.abs(y).max()
    assert np.array(sc.get_excited(n=2)) == pytest.approx(
        np.array(sc.get_excited(n=2, mode="ED")), abs=1e-5)
