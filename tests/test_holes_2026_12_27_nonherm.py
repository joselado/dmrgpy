"""Non-Hermitian Hamiltonians and open systems against dense matrices"""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import fermionchain


def dense(c, *ops):
    ed = c.get_ED_obj()
    return [np.asarray(ed.MO2matrix(o).todense(), dtype=complex) for o in ops]


@pytest.mark.parametrize("version", ["python", 3])
def test_lowest_level_with_a_metric_that_does_not_commute(version):
    """The iteration over lambda rests at the second level, 4e-4 higher"""
    n, rng = 4, np.random.RandomState(4)
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h, a = 0, 1
    for i in range(n - 1):
        t1, t2 = rng.randn(2)
        h = h + t1*c.Cdag[i]*c.C[i+1] + t2*c.Cdag[i+1]*c.C[i]
        h = h + rng.randn()*c.N[i]*c.N[i+1]
    for i in range(n):
        h = h + (rng.randn() + 0.5j*rng.randn())*c.N[i]
    for i in range(n):
        a = a + 3*rng.rand()*c.N[i]
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 30, 20
    levels = sla.eig(*dense(c, h, a), right=False)
    assert complex(c.gs_energy_generalized(a)).real == pytest.approx(
        np.min(levels.real), abs=1e-6)
