"""The random sketch of the sums of MPO-MPS products in a conserved sector,
against the dense vectors of the states and ED."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.pyitensor.autompo import AutoMPO
from dmrgpy.pyitensor.mpobuilder import to_mpo

from test_sketched_sum import _matrix, _vector


def _chain(kind, version="python", sector=True, n=8, maxm=40):
    """(chain, a diagonal operator, one that changes the charge, the total
    charge), with hoppings up to the third neighbor"""
    if version == 3 and not cppext.available(3):
        pytest.skip("requires the v3 extension")
    if kind == "spin":
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        D, up, q = sc.Sz, [(1.0, [("S+", 4)])], dict(Sz=2)

        def pair(i, j):
            return (sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j]
                    + 0.6*sc.Sz[i]*sc.Sz[j])
    else:
        sc = fermionchain.Fermionic_Chain(n, itensor_version=version)
        D, up, q = sc.N, sc.Cdag[3].to_terms(), dict(Nf=3)

        def pair(i, j):
            return (sc.Cdag[i]*sc.C[j] + sc.Cdag[j]*sc.C[i]
                    + 0.7*sc.N[i]*sc.N[j])
    h = sum(0.1*np.cos(i)*D[i] for i in range(n))
    for i in range(n):
        for j in range(i + 1, min(n, i + 4)):
            h = h + (j - i)**-1.5*pair(i, j)
    sc.maxm, sc.nsweeps = maxm, 12
    sc.set_hamiltonian(h)
    if sector:
        sc.set_conserved_sector(**q)
    return sc, D[3], up, sum(D)


@pytest.mark.parametrize("kind", ["spin", "fermion"])
def test_applies_and_sums_in_a_sector(kind):
    """H|x>, a charged operator on |x>, and a sum of six states, against the
    dense ones, all of one charge"""
    sc, D, up, Q = _chain(kind)
    x = [sc.get_gs()]
    for _ in range(5):
        x.append((D*(sc.hamiltonian*x[-1])).normalize())
    s = sc._session
    s.set_compress_method("sketch")
    s.set_sweep_params(64, 10, 1e-13, 0.0)
    H = sc.toMPO(sc.hamiltonian).cpp_handle
    P = to_mpo(AutoMPO.from_terms(s.sites, up))
    h, p, q = _matrix(H), _matrix(P), _matrix(s._mpo(Q.to_terms()))
    raised = [(k, t + dict(Sz=2, Nf=1)[k]) for k, t in s.sector]
    hs = [a.cpp_handle for a in x]
    v = [_vector(a) for a in hs]
    a = np.arange(1., 7.)
    c = np.exp(0.3j)
    for out, ref in ((s._apply_mpo(H, hs[1]), h @ v[1]),
                     (s.apply_charged_terms(up, hs[0], 64, 1e-13,
                                            raised), p @ v[0]),
                     (s.sum_mps_weighted(hs, a*c),
                      c*sum(z*w for z, w in zip(a, v)))):
        out = _vector(out)
        assert np.linalg.norm(out - ref) < 1e-6*np.linalg.norm(ref)
        n = np.vdot(out, q @ out)/np.vdot(out, out)
        assert np.linalg.norm(q @ out - n*out) < 1e-12*np.linalg.norm(out)


@pytest.mark.parametrize("kind", ["spin", "fermion"])
def test_resolvents_in_a_sector_match_ed(kind):
    """BiCGSTAB and the Lanczos basis of ROOTN"""
    sc, D, _, _ = _chain(kind)
    sc.inverse_solver, sc.compress_method = "bicgstab", "sketch"
    sc.cvm_tol, sc.cvm_nit = 1e-6, 200
    kw = dict(name=(D, D), es=np.array([0.4, 1.2]), delta=0.3)
    ref = sc.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
    y = sc.get_dynamical_correlator(submode="ROOTN", nkry=25, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-3*np.max(np.abs(ref))
    b = D*sc.get_gs()
    x = sc.applyinverse(sc.hamiltonian - sc.gs_energy() + 0.7, b)
    r = sc.hamiltonian*x + (0.7 - sc.gs_energy())*x - b
    assert np.sqrt(abs(r.dot(r)/b.dot(b))) < 1e-4
