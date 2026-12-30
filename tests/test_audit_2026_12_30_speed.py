"""Correlators of itensor_version=3 whose local solves take the products of
mpscpp3/fastlocal.h, against ED: the resolvent sweeps of submode="CVM" and
the real-time evolution, for a real and for a complex Hamiltonian, on spins
and on electrons.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

pytestmark = pytest.mark.skipif(not cppext.available(3),
    reason="needs the compiled itensor_version=3 extension")


def spins(n=6):
    """A frustrated chain with a Dzyaloshinskii-Moriya term, a complex H"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
    h = 0
    for d, J in ((1, 1.0), (2, 0.4)):
        for i in range(n - d):
            h = h + J*(sc.Sx[i]*sc.Sx[i+d] + sc.Sy[i]*sc.Sy[i+d]
                       + sc.Sz[i]*sc.Sz[i+d])
    for i in range(n - 1):
        h = h + 0.3*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        h = h + 0.1*(i + 1)*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc, (sc.Sx[0], sc.Sx[0])


def electrons(n=3):
    """A Hubbard chain in a field, a real H"""
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=3)
    h = 0
    for i in range(n - 1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h + cd[i]*c[i+1] + cd[i+1]*c[i]
    for i in range(n):
        h = h + 3.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5) + 0.2*fc.Nup[i]
    fc.set_hamiltonian(h)
    return fc, (fc.Cdagup[0], fc.Cup[0])


@pytest.mark.parametrize("model", [spins, electrons])
@pytest.mark.parametrize("submode, tol", [("CVM", 1e-4), ("TD", 1e-3)])
def test_correlator_matches_ed(model, submode, tol):
    c, name = model()
    es = np.linspace(0.0, 5.0, 11)
    kw = dict(name=name, es=es, delta=0.3)
    y = c.get_dynamical_correlator(submode=submode, **kw)[1]
    exact = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
    assert np.max(np.abs(exact)) > 1e-2
    assert np.max(np.abs(y - exact)) < tol*np.max(np.abs(exact))
