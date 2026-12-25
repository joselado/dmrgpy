"""The v3 session on inputs at the edge: levels of a sector where H conserves
one more charge, the evolution of a state of very small norm and an index
outside the chain."""
import os
import subprocess
import sys

import numpy as np
import pytest

from dmrgpy import cppext, mixedchain, spinchain, timedependent

pytestmark = pytest.mark.skipif(not cppext.available(3),
                                reason="needs the v3 extension")


@pytest.mark.parametrize("seed,n", [(0, 3), (1, 3), (2, 3), (3, 3), (5, 2), (13, 2)])
def test_levels_of_a_sector_with_one_more_charge(seed, n):
    """H conserves the electron number too, which the S^z sector does not fix,
    and a solve could end in the wrong one: a level was missing"""
    r = np.random.RandomState(seed)
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "3/2", "1"],
                                            itensor_version=3)
    c.maxm, c.nsweeps = 40, 12
    h = 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        h = h + r.normal()*c.SS(i, j) + r.normal()*c.Sz[i]*c.Sz[j]
    for i in range(3):
        h = h + r.normal()*c.Sz[i]
    h = h + r.normal()*c.Ntot[0] + r.normal()*c.Nup[0]*c.Ndn[0]
    c.set_hamiltonian(h)
    c.set_conserved_sector(Sz=1)
    exact = np.sort(np.real(c.get_excited(n=n, mode="ED")))
    for _ in range(6):
        c.restart()
        e = np.sort(np.real(c.get_excited(n=n, purify=False)))
        assert e == pytest.approx(exact, abs=1e-6)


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


def test_kpm_does_not_depend_on_a_constant_in_the_hamiltonian():
    """The shift of the scaled H cancels a constant of H. It was 3e-3 of the
    weight off at 1e4 times the couplings."""
    def curve(c):
        sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=3)
        rng = np.random.default_rng(1)
        h = c
        for i in range(5):
            for S in (sc.Sx, sc.Sy, sc.Sz):
                h = h + rng.normal()*S[i]*S[i+1]
        for i in range(6): h = h + rng.normal()/2*sc.Sz[i] + 0.2*sc.Sx[i]
        sc.set_hamiltonian(h)
        return sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]),
                                           es=np.linspace(-0.5, 5., 80),
                                           delta=0.1, submode="KPM")[1]
    ref = curve(0.)
    assert np.max(np.abs(curve(1e5) - ref)) < 1e-4*np.max(np.abs(ref))
