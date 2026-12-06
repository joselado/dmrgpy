"""evolution_ABC evolves A|wf> once when C is A (evolve_and_measure and
evolution_ABA); the old construction evolved A|wf> and C|wf> as two
states. Both are held to give the same numbers."""
import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain, multioperator
from dmrgpy.edtk import timedependent as tded


def _chain():
    sc = spinchain.Spin_Chain(["S=1/2"] * 6, mode="ED")
    h = sum(sc.SS(i, i + 1) for i in range(5)) + 0.3 * sc.Sz[0] + 0.2 * sc.Sy[2]
    sc.set_hamiltonian(h)
    return sc


def test_evolve_and_measure_matches_two_evolved_states():
    sc = _chain()
    ed = sc.get_ED_obj()
    wf = (sc.Sx[0] * sc.get_gs(mode="ED")).v
    ts, new = tded.evolve_and_measure(ed, sc.hamiltonian, operator=sc.Sz[1],
                                      wf=wf, nt=30, dt=0.1)
    # the old construction: two identity objects, so two evolved states
    one, other = multioperator.identity(), multioperator.identity()
    ts0, old = tded.evolution_ABC(ed, sc.hamiltonian, A=one, B=sc.Sz[1],
                                  C=other, wf=wf, nt=30, dt=0.1)
    assert np.array_equal(ts, ts0)
    assert np.max(np.abs(new - old)) < 1e-13


def test_evolution_aba_matches_two_evolved_states():
    fc = fermionchain.Fermionic_Chain(5, mode="ED")
    h = 0
    for i in range(4): h = h + fc.Cdag[i] * fc.C[i + 1] + 0.5 * fc.N[i] * fc.N[i + 1]
    h = h + h.get_dagger()
    fc.set_hamiltonian(h)
    ed = fc.get_ED_obj()
    A = fc.Cdag[0]
    _, new = tded.evolution_ABA(ed, h=h, A=A, B=fc.N[2], nt=25, dt=0.1)
    _, old = tded.evolution_ABC(ed, h, A=A, B=fc.N[2], C=A.copy(),
                                nt=25, dt=0.1)
    assert np.max(np.abs(new - old)) < 1e-13
