"""A default TASK call with room for one converged round only cuts the
Lanczos of that round short, and so makes two rounds inside the same limit
(pyitensor/task.py, QUICK_STEPS)."""
import warnings

import numpy as np
import pytest
import scipy.sparse.linalg as sla

from dmrgpy import cppext, fermionchain
from dmrgpy.pyitensor import task

ES, DELTA = np.linspace(-1, 8, 181), 0.1
_REF = {}


def _hubbard(version, n=8, U=4.0):
    c = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    hop = sum(c.Cdagup[i]*c.Cup[i+1] + c.Cdagdn[i]*c.Cdn[i+1]
              for i in range(n-1))
    c.set_hamiltonian(-1.0*(hop + hop.get_dagger())
                      + sum(U*c.Nup[i]*c.Ndn[i] - U/2*(c.Nup[i] + c.Ndn[i])
                            for i in range(n)))
    return c


def _exact(c, B, m=250):
    """The Lehmann sum of ED by the Lanczos tridiagonal matrix of B|GS>"""
    ed = c.get_ED_obj()
    H = ed.get_operator(c.hamiltonian).tocsr()
    e, v = sla.eigsh(H, k=1, which="SA", tol=1e-13)
    q = ed.get_operator(B).tocsr() @ v[:, 0]
    norm = np.linalg.norm(q)
    q, old, al, be = q/norm, 0*q, [], [0.0]
    for _ in range(m):
        w = H @ q - be[-1]*old
        al.append(np.vdot(q, w).real)
        w = w - al[-1]*q
        be.append(np.linalg.norm(w))
        old, q = q, w/be[-1]
    ws, U = np.linalg.eigh(np.diag(al) + np.diag(be[1:-1], 1)
                           + np.diag(be[1:-1], -1))
    return (DELTA/np.pi/((ES[:, None] - ws + e[0])**2 + DELTA**2)
            ) @ (norm*U[0])**2


@pytest.mark.parametrize("version", [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not built")), "python"])
def test_two_rounds_fit_where_one_converged_round_did(version, monkeypatch):
    """Hubbard chain of 8 sites at maxm 24: one round left 5e-2 to 6e-2 of the
    peak against ED inside this limit of work, two leave 7e-3 to 8e-3"""
    monkeypatch.setattr(task, "AUTO_WORK", 0.0)
    monkeypatch.setattr(task, "AUTO_FACTOR", 9.0)
    c = _hubbard(version)
    c.maxm = 24
    A, B = c.Cup[4], c.Cdagup[4]
    if not _REF:
        _REF[0] = _exact(c, B)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        y = c.get_dynamical_correlator(name=(A, B), es=ES, delta=DELTA,
                                       submode="TASK")[1]
    assert np.max(np.abs(y - _REF[0])) < 0.02*np.max(_REF[0])
