"""The random sketch of the sums of MPO-MPS products in a conserved sector,
on real states, and in the sums (a_k H + b_k)|x_k> of a Lanczos step or of a
Chebyshev recursion. The references are the dense vectors of the states, and
ED."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.mps import MPS
from dmrgpy.mpsalgebra import exponential_dmrg
from dmrgpy.pyitensor.autompo import AutoMPO
from dmrgpy.pyitensor.mpobuilder import to_mpo
from dmrgpy.timeevolution import evolve_WF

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
    """H|x>, a charged operator on |x>, a sum of six states and one of
    H|x_k> and |x_k>, against the dense ones, all of one charge"""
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
    a, b = np.arange(1., 7.), np.array([1., -2., .5, 0., 3., 1.])
    c = np.exp(0.3j)
    for out, ref in ((s._apply_mpo(H, hs[1]), h @ v[1]),
                     (s.apply_charged_terms(up, hs[0], 64, 1e-13,
                                            raised), p @ v[0]),
                     (s.sum_mps_weighted(hs, a*c),
                      c*sum(z*w for z, w in zip(a, v))),
                     (s.combination(H, hs, a, 1j*b),
                      sum(z*h @ w + 1j*y*w for z, y, w in zip(a, b, v)))):
        out = _vector(out)
        assert np.linalg.norm(out - ref) < 1e-6*np.linalg.norm(ref)
        n = np.vdot(out, q @ out)/np.vdot(out, out)
        assert np.linalg.norm(q @ out - n*out) < 1e-12*np.linalg.norm(out)


@pytest.mark.parametrize("kind,real", [("spin", True), ("fermion", False)])
def test_sum_in_the_charge_blocks_of_v3(kind, real):
    """sum_k (a_k H + b_k)|x_k> on the QN indices of v3, by its overlaps and
    its norm, which <x_i|H^p|x_k> give with no truncation"""
    sc, D, _, _ = _chain(kind, version=3, n=6)
    x = [sc.get_gs()]
    for _ in range(3):
        x.append((D*(sc.hamiltonian*x[-1])).normalize())
    s, h = sc._session, sc.hamiltonian
    H = sc.toMPO(h)
    s.set_compress_method("sketch")
    s.set_sweep_params(64, 10, 1e-13, 0.0)
    a, b = np.array([1., -2., .5, 0.]), np.array([1., .5, 0., 3.])
    if not real:
        a, b = a*np.exp(0.3j), 1j*b
    y = MPS(sc, cpp_handle=s.combination(
        H.cpp_handle, [w.cpp_handle for w in x], a, b))
    G, M, Q = [np.array([[u.dot(w) if o is None else u.aMb(o, w) for w in x]
                         for u in x]) for o in (None, h, h*h)]
    ref = M @ a + G @ b
    n2 = np.vdot(a, Q @ a + M @ b) + np.vdot(b, ref)
    assert np.max(np.abs([u.dot(y) for u in x] - ref)) < 1e-7
    assert y.dot(y) == pytest.approx(n2, rel=1e-7)
    z = sc.vev(sum(sc.Sz if kind == "spin" else sc.N), wf=y.normalize())
    assert abs(z - (1. if kind == "spin" else 3.)) < 1e-10


@pytest.mark.parametrize("kind,version", [("spin", "python"),
                                          ("fermion", "python"),
                                          ("fermion", 3)])
def test_resolvents_in_a_sector_match_ed(kind, version):
    """BiCGSTAB and the Lanczos basis of ROOTN"""
    sc, D, _, _ = _chain(kind, version=version)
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


@pytest.mark.parametrize("version", ["python", 3])
def test_combination_is_the_sum_of_its_terms(version):
    """sum_k (a_k H + b_k)|x_k>, complex coefficients, one zero and one
    list that sums to zero"""
    sc, D, _, _ = _chain("spin", version=version, sector=False)
    x = [sc.get_gs()]
    x += [D*x[0], sc.Sx[3]*x[0]]
    s = sc._session
    sc.toMPO(sc.hamiltonian)
    s.set_sweep_params(64, 10, 1e-13, 0.0)
    H = sc.toMPO(sc.hamiltonian)
    hx = [H*w for w in x]
    from dmrgpy.mps import MPS
    a, b = [1.0, 0.5j, 0.0], [-0.3, 0.0, 2.0 - 1.0j]
    s.set_sweep_params(64, 10, 1e-13, 0.0)
    out = MPS(sc, cpp_handle=s.combination(
        H.cpp_handle, [w.cpp_handle for w in x], a, b))
    for w in x + hx:
        ref = sum(p*w.dot(y) + q*w.dot(z) for p, q, y, z in zip(a, b, hx, x))
        assert abs(w.dot(out) - ref) < 1e-7
    zero = s.combination(H.cpp_handle, [x[0].cpp_handle]*2, [1.0, -1.0],
                         [0.0, 0.0])
    assert abs(MPS(sc, cpp_handle=zero).norm()) < 1e-10


@pytest.mark.parametrize("kind,version", [("spin", "python"),
                                          ("fermion", "python"),
                                          ("spin", 3), ("fermion", 3)])
def test_exponential_matches_the_dense_one(kind, version):
    """exp(tau H)|x>, in a sector: by the Chebyshev expansion for
    an imaginary tau, whose truncations a growing exponential of a low state
    would amplify"""
    sc, D, _, _ = _chain(kind, version=version, sector=(kind, version) != ("spin", 3))
    x = D*sc.get_gs()
    ed = sc.get_ED_obj()
    h, d = [np.asarray(ed.get_operator(o).todense())
            for o in (sc.hamiltonian, D)]
    e, v = np.linalg.eigh(h)
    w = v.conj().T @ d @ v[:, 0]    # D|gs> in the eigenbasis
    for tau in (-0.8, 1.2, 2.5j, 0.3 - 1.0j):
        y = exponential_dmrg(sc, sc.hamiltonian, x, dt=tau)
        ref = np.vdot(w, np.exp(tau*e)*w)
        assert abs(x.dot(y) - ref) < 1e-6*abs(ref)
        ref = np.linalg.norm(np.exp(tau*e)*w)**2
        assert y.dot(y).real == pytest.approx(ref, rel=1e-6)


@pytest.mark.parametrize("version", ["python", 3])
def test_evolve_a_state_of_a_sector_on_the_free_chain(version):
    """evolve_WF at several times, 0 among them, of a state solved in a
    sector that the chain has left since"""
    sc, D, _, _ = _chain("fermion", version=version)
    ed = sc.get_ED_obj()
    h, d = [np.asarray(ed.get_operator(o).todense())
            for o in (sc.hamiltonian, D)]
    e, v = np.linalg.eigh(h)
    w = v.conj().T @ d @ v[:, 0]
    x = D*sc.get_gs()
    sc.set_conserved_sector()
    for ts in ([0.0], [0.0, 2.0, -1.0]):
        for t, y in zip(ts, evolve_WF(sc.hamiltonian, x, ts=ts)):
            ref = np.vdot(w, np.exp(1j*t*e)*w)
            assert abs(x.dot(y) - ref) < 1e-6
            assert y.dot(y).real == pytest.approx(np.vdot(w, w).real, rel=1e-6)
