"""Check that the MultiOperator algebra builds the Hamiltonian it is asked
for, on a case with an exact answer.

The spinful hopping chain is built with the "H = H + term" idiom and
H.get_dagger(), and solved by ED. At U=0 its ground state is the free Fermi
sea, so the correlator <Cdag_0up C_iup> is the single-particle one, computed
here from the hopping matrix.
"""
import numpy as np
import pytest

from dmrgpy import fermionchain

ED_TOL = 1e-8


def test_spinful_fermion_correlator_matches_free_fermions():
    """Spinful fermion chain with nearest-neighbor hopping at U=0; the
    <Cdag_0up C_iup> ED correlator must be the one of the free Fermi sea,
    sum over the occupied orbitals of phi_k(0) phi_k(i)."""
    L = 6
    fc = fermionchain.Spinful_Fermionic_Chain(L)
    H = 0
    for i in range(L - 1):
        H = H + fc.Cdagup[i] * fc.Cup[i + 1]
        H = H + fc.Cdagdn[i] * fc.Cdn[i + 1]
    H = H + H.get_dagger()
    fc.set_hamiltonian(H)
    wf0 = fc.get_gs(mode="ED")
    correlator = [wf0.dot((fc.Cdagup[0] * fc.Cup[i]) * wf0).real for i in range(L)]
    # free fermions: the many-body ground state fills every orbital of
    # negative energy (none is at zero for an even L, so it is unique)
    t = np.diag(np.ones(L - 1), 1)
    eps, phi = np.linalg.eigh(t + t.T)
    occ = phi[:, eps < 0]
    expected = occ @ occ.T
    assert correlator == pytest.approx(list(expected[0]), abs=ED_TOL)
