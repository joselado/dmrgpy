"""applyinverse on ED above algebra.DIRECT_MAX_DIM is GMRES, since the
sparse LU of a Hamiltonian with long-range terms fills in (about 40
minutes at 65536 states). The reference is the Lehmann sum of the
resolvent over the full spectrum."""
import numpy as np
import pytest

from dmrgpy import fermionchain
from dmrgpy.algebra import algebra


def test_gmres_route_matches_the_lehmann_sum(monkeypatch):
    monkeypatch.setattr(algebra, "DIRECT_MAX_DIM", 64)
    n = 10
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0.1*sum(fc.N)
    for i in range(n):
        for j in range(i+1, n):
            h = h + (j-i)**-1.5*(fc.Cdag[i]*fc.C[j] + fc.Cdag[j]*fc.C[i])
        if i < n-1:
            h = h + 0.8*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h)
    e0 = fc.gs_energy(mode="ED")
    gs = fc.get_gs(mode="ED")
    b = fc.Cdag[3]*gs
    ed = fc.get_ED_obj()
    H = np.asarray(ed.get_operator(h).todense())
    w, U = np.linalg.eigh(H)
    v = U.conj().T @ np.asarray(b.v)
    for z in (e0 - 0.5, e0 + 1.0 + 0.3j, e0 + 0.7 + 0.01j):
        x = fc.applyinverse(h - z, b, mode="ED")
        ref = np.sum(np.abs(v)**2/(w - z))
        assert abs(b.dot(x) - ref) < 1e-9*abs(ref)
