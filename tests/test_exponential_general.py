"""exp(h)|wf> on DMRG of an h that is neither Hermitian nor anti-Hermitian,
against the dense exponential (mode="ED")."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.timeevolution import evolve_WF

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _spins(version, n=6):
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version=version)
    h = sum((1.0 + 0.2*i)*c.SS(i, i+1) for i in range(n - 1))
    h = h + 0.4j*c.Sz[0] - 0.3j*c.Sz[n-1] + 0.5*c.Sx[2]
    return c, h, [c.Sz[0], c.Sx[3], c.Sz[1]*c.Sz[4]]


def _fermions(version, n=6):
    """The Hatano-Nelson chain, whose H is not normal"""
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(-1.4*c.Cdag[i]*c.C[i+1] - 0.6*c.Cdag[i+1]*c.C[i]
            + 0.8*c.N[i]*c.N[i+1] for i in range(n - 1)) + 0.3*c.N[0]
    return c, h, [c.N[0], c.N[4], c.Cdag[1]*c.C[3] + c.Cdag[3]*c.C[1]]


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_spins, _fermions])
def test_exponential_of_a_non_hermitian_operator(model, version):
    c, h, ops = model(version)
    c.set_hamiltonian(0.5*(h + h.get_dagger()) + 0.7*ops[0])
    c.maxm, c.nsweeps = 32, 12
    wf, ref = c.get_gs(), c.get_gs(mode="ED")
    for z in (-1.3j, -0.6, 0.4 + 0.5j):
        a, b = c.exponential(z*h, wf), c.exponential(z*h, ref)
        assert a.dot(a) == pytest.approx(b.dot(b), rel=1e-6)
        for o in ops:
            assert a.dot(o*a) == pytest.approx(b.dot(o*b), abs=2e-6)
    ts = [0.5, 1.2]
    for a, b in zip(evolve_WF(h, wf, ts=ts), evolve_WF(h, ref, ts=ts)):
        assert a.dot(ops[0]*a) == pytest.approx(b.dot(ops[0]*b), abs=2e-6)
