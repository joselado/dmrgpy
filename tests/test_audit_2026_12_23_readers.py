"""Readers of a state (hunt of 2026-12-23): the default correlation matrix
goes through one sweep of the state for any one- and two-site operators, and
agrees with ED on complex spin and spinful fermion chains."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain


@pytest.mark.parametrize("version", ["python", 3])
def test_correlation_matrix_of_given_operators_is_the_ed_one(version):
    n = 5
    sc = spinchain.Spin_Chain(["S=1/2", "S=1"]*2 + ["S=1/2"],
                              itensor_version=version)
    sc.maxm, sc.nsweeps = 40, 12
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.7*sc.Sz[i]*sc.Sz[i+1]
        h = h + 0.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        h = h + 0.1*(i+1)*sc.Sz[i] + 0.2*sc.Sx[i]
    sc.set_hamiltonian(h)
    ops = [sc.Sx[0] + 1j*sc.Sy[0], sc.Sy[3], sc.Sz[3], sc.Sz[1]*sc.Sx[2]]
    ed = sc.get_correlation_matrix(operators=ops, wf=sc.get_gs(mode="ED"))
    assert np.max(np.abs(ed - ed.T)) > 1e-3  # complex, so an order shows
    assert sc.get_correlation_matrix(operators=ops) == pytest.approx(
        ed, abs=1e-6)


@pytest.mark.parametrize("version", ["python", 3])
def test_spinful_correlation_matrix_is_the_ed_one(version):
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 14
    h = 0
    for i in range(2):
        h = h + np.exp(0.4j*(i+1))*fc.Cdagup[i]*fc.Cup[i+1]
        h = h + fc.Cdagdn[i]*fc.Cdn[i+1] + 0.5*fc.Cup[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(3):
        h = h + 3*fc.Nup[i]*fc.Ndn[i] - 1.1*(fc.Nup[i] + fc.Ndn[i])
        h = h + 0.2*(i+1)*fc.Nup[i]
    fc.set_hamiltonian(h)
    for basis in ("electron", "Nambu"):
        ed = fc.get_correlation_matrix(basis=basis, wf=fc.get_gs(mode="ED"))
        assert fc.get_correlation_matrix(basis=basis) == pytest.approx(
            ed, abs=1e-6)
