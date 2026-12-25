"""The v3 session on inputs at the edge: the evolution of a state of
very small norm and an index outside the chain."""
import os
import subprocess
import sys

import numpy as np
import pytest

from dmrgpy import cppext, spinchain, timedependent

pytestmark = pytest.mark.skipif(not cppext.available(3),
                                reason="needs the v3 extension")


@pytest.mark.parametrize("method", ["TDVP", "TDVP_CBE"])
def test_evolution_of_a_state_of_small_norm(method):
    """C(t) of eps*A is eps^2 that of A, also where the norm of A|GS> is below
    the 1e-20 at which ITensor gave up"""
    c = spinchain.Spin_Chain(["1/2"]*6, itensor_version=3)
    c.maxm, c.nsweeps, c.tevol_method = 30, 8, method
    c.set_hamiltonian(sum((1 + 0.2*i)*c.SS(i, i+1) for i in range(5))
                      + 0.3*c.Sz[0])
    A, B = c.Sx[0], c.Sz[1]*c.Sz[2]
    kw = dict(B=B, nt=12, dt=0.1)
    exact = timedependent.evolution_ABA(c, A=A, mode="ED", **kw)[1]
    for eps in (1e-8, 1e-22):
        got = timedependent.evolution_ABA(c, A=eps*A, **kw)[1]/eps/eps
        assert np.max(np.abs(got - exact)) < 1e-6*np.max(np.abs(exact))


def test_bad_bond_leaves_the_session_alive():
    """a cut outside the chain is an error of the call; it ended the process
    in ITensor, so the state and the chain were lost"""
    code = """
import numpy as np
from dmrgpy import spinchain
c = spinchain.Spin_Chain(["1/2"]*4, itensor_version=3)
c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)))
e = c.gs_energy()
wf = c.get_gs()
for b in (0, 4):
    try: c._session.bond_entropy(wf.cpp_handle, b)
    except (RuntimeError, ValueError): pass
    else: raise SystemExit(3)
assert abs(np.real(wf.dot(c.hamiltonian*wf)) - e) < 1e-8
"""
    r = subprocess.run([sys.executable, "-c", code], capture_output=True,
                       env=dict(os.environ, PYTHONPATH=os.path.dirname(
                           os.path.dirname(cppext.__file__))))
    assert r.returncode == 0, r.stderr.decode()[-500:]
