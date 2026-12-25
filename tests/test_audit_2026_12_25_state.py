"""Regressions of findings 18, 20 and 21 of docs/audit_2026_12_24b_hole_hunt.md:
the state that a chain, its copy and its pickle measure."""
import copy
import pickle

import numpy as np
import pytest

from dmrgpy import (cppext, fermionchain, groundstate, spinchain,
                    timedependent)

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


@pytest.mark.parametrize("route", ["copy", "reconverge", "restart=False"])
def test_a_set_state_in_a_wrong_block_is_left_by_the_next_solve(route):
    """Two decoupled legs in the sector of two fermions, where the sector
    does not fix the number on each leg. The solve that follows a set state
    with both fermions on the wrong leg looks at the other blocks, on a copy
    (another maxm), and before a read for reconverge=True and for
    set_hamiltonian(H, restart=False) too"""
    n = 6

    def legs(e0=-1.):
        fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
        h = sum(fc.Cdag[i]*fc.C[i+2] for i in range(n-2))
        fc.set_hamiltonian(h + h.get_dagger() + 0.13*fc.N[1]
                           + e0*sum(fc.N[i] for i in range(0, n, 2)))
        fc.set_conserved_sector(Nf=2)
        return fc
    fc = legs()
    e = fc.gs_energy(mode="ED")
    fc.set_gs(legs(e0=9.).get_gs())
    if route == "copy":
        fc.gs_energy()
        fc = fc.copy()
        fc.maxm = 40
        assert fc.gs_energy() == pytest.approx(e, abs=1e-6)
    elif route == "restart=False":
        fc.set_hamiltonian(1.*fc.hamiltonian, restart=False)
        assert fc.gs_energy() == pytest.approx(e, abs=1e-6)
    else:
        assert fc.gs_energy(reconverge=True) == pytest.approx(e, abs=1e-6)


@pytest.mark.parametrize("version,step", [("python", "reconverge"),
                                          (3, "switch"), (3, "maxm")])
def test_sector_measures_the_state_that_the_chain_kept(version, step,
                                                       monkeypatch):
    """A chain solved at Nf=2 and promoted, where the ground state has three
    fermions, and swept once more: the spectrum of SECTOR was that of three
    fermions, also where the chain still held two"""
    _skip(version)
    monkeypatch.setattr(groundstate, "BLOCK_PROBES", 0) # keep it at Nf=2
    n = 5
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
    fc.set_hamiltonian(h + h.get_dagger()
                       + 0.7*sum(fc.N[i]*fc.N[i+1] for i in range(n-1))
                       - 1.2*sum((1 + 0.2*i)*fc.N[i] for i in range(n)))
    fc.set_conserved_sector(Nf=2)
    fc.gs_energy()
    fc.promote_to_dense()
    fc.gs_energy()
    if step == "reconverge":
        fc.gs_energy(reconverge=True)
    elif step == "maxm":
        fc.maxm = 40
    else:
        fc.setup_python()
    y = [fc.get_dynamical_correlator(name=(fc.C[1], fc.Cdag[1]), delta=0.2,
                                     es=np.linspace(-6., 6., 61),
                                     submode=s)[1] for s in ("SECTOR", "CVM")]
    assert np.abs(y[0] - y[1]).max() < 1e-3*np.abs(y[1]).max()


def test_sector_refuses_a_set_state_on_an_ed_chain():
    """The highest level of the Sz=0 sector set on an ED chain: the spin
    spectral function was that of the lowest one"""
    sc = _spins("python", n=4, mode="ED")
    w = [x for x in sc.get_excited_states(n=16)[1]
         if abs(sc.vev(sum(sc.Sz), wf=x)) < 1e-6][-1]
    sc.set_gs(w)
    with pytest.raises(NotImplementedError):
        sc.get_spin_spectral_function(i=1)


@pytest.mark.parametrize("version", BACKENDS)
def test_a_set_state_survives_a_convergence_check(version):
    """The evolution of a set state at maxm 32 and 64, and maxm back: the next
    correlator is that of the set state, not of the ground state"""
    n, es, delta = 5, np.linspace(-6., 6., 61), 0.3
    sc = _spins(version, n=n)
    sc.maxm = 32
    x = _spins(version, n=n, bx=2.).get_gs()
    sc.set_gs(x)
    e, m = sc.gs_energy(), sc.vev(sc.Sx[2]).real
    ed = _spins(version, n=n, mode="ED", bx=2.).get_gs()
    ref = _spins(version, n=n, mode="ED")
    ref.set_gs(ed)
    for m0 in (32, 64):
        sc.maxm = m0
        timedependent.evolve_and_measure(sc, operator=sc.Sz[0], wf=x, nt=2)
    sc.maxm = 32
    y, z = [c.get_dynamical_correlator(name=(c.Sz[2], c.Sz[2]), es=es,
                                       delta=delta, submode="CVM")[1]
            for c in (sc, ref)]
    assert np.abs(y - z).max() < 1e-4*np.abs(z).max()
    assert sc.gs_energy() == pytest.approx(e, abs=1e-10)
    assert sc.vev(sc.Sx[2]).real == pytest.approx(m, abs=1e-10)


@pytest.mark.parametrize("version", BACKENDS)
def test_a_solve_leaves_the_block_of_the_state_kept(version):
    """A field sweep with restart=False down from the polarized state, and a
    state promoted out of Sz=3/2 with maxm raised after it. The sweeps stayed
    in the old Sz, with no warning"""
    sc = _spins(version, bz=0.4)
    h = sc.hamiltonian
    for b in (4., 1.2, 0.):
        sc.set_hamiltonian(h + b*sum(sc.Sz), restart=False)
        assert sc.gs_energy() == pytest.approx(sc.gs_energy(mode="ED"),
                                               abs=1e-6)
    sc.set_conserved_sector(Sz=3)
    sc.gs_energy()
    sc.promote_to_dense()
    assert sc.gs_energy() > sc.gs_energy(mode="ED") + 0.5 # still kept
    sc.maxm = 40
    assert sc.gs_energy() == pytest.approx(sc.gs_energy(mode="ED"), abs=1e-6)


def test_kpm_window_after_a_solve_that_kept_the_block_of_its_start():
    """gs_energy(wf0=w) from the polarized state stays there on "python", and
    its energy was the lower band edge of KPM: the moments of S^x, which goes
    below it, diverged"""
    sc = _spins("python", n=6, bz=0.2)
    sc.set_conserved_sector(Sz=6)
    w = sc.promote_mps(sc.get_gs())
    sc.set_conserved_sector()
    k = dict(name=(sc.Sx[2], sc.Sx[2]), es=np.linspace(-5., 5., 101),
             delta=0.2, submode="KPM")
    e = sc.gs_energy(wf0=w)
    assert e == pytest.approx(1.25 + 0.1, abs=1e-6)
    y = sc.get_dynamical_correlator(**k)[1]
    sc.set_gs(w) # the same state, with the edge of a solve of its own
    z = sc.get_dynamical_correlator(**k)[1]
    assert np.abs(y - z).max() < 1e-4*np.abs(z).max()
