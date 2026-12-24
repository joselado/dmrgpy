"""Sums of MPO-MPS products by a random sketch (pyitensor/sketch.py,
arXiv:2504.06475), in KPM, the non-Hermitian KPM and BiCGSTAB. The
references are the dense vector of the sum, and ED for the curves."""
from copy import deepcopy

import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.pyitensor import sketch


def _random_terms(rng, n=8, d=2, chi=6, w=3, complex_=False):
    """Two products K|x> and one |y>, as site arrays"""
    def tensor(*shape):
        t = rng.standard_normal(shape)
        return t + 1j*rng.standard_normal(shape) if complex_ else t
    def bonds(b):
        return [1] + [b]*(n-1) + [1]
    def mps(b):
        b = bonds(b)
        return [tensor(b[j], d, b[j+1]) for j in range(n)]
    def mpo(b):
        b = bonds(b)
        return [tensor(b[j], d, d, b[j+1]) for j in range(n)]
    return [(0.7, mpo(w), mps(chi)), (-1.3, mpo(w), mps(chi)),
            (0.4, None, mps(chi))]


def _dense(x):
    v = np.ones((1, 1))
    for t in x:
        v = np.tensordot(v, t, 1).reshape(-1, t.shape[2])
    return v[:, 0]


def _dense_sum(terms):
    out = 0
    for c, w, x in terms:
        if w is not None:
            x = [np.einsum("kosr,asb->akobr", a, b).reshape(
                a.shape[0]*b.shape[0], a.shape[1], -1) for a, b in zip(w, x)]
        out = out + c*_dense(x)
    return out


@pytest.mark.parametrize("complex_", [False, True])
def test_sum_is_exact_when_no_bond_is_cut(complex_):
    """Theorem 3 of the paper, for a sum, also where it cancels: H|x> + |y>
    - H|x> is |y> to rounding of its terms."""
    rng = np.random.default_rng(3)
    terms = _random_terms(rng, complex_=complex_)
    out = sketch.compress_sum(terms, 64, 0.0, rng)
    ref = _dense_sum(terms)
    assert np.linalg.norm(_dense(out) - ref) < 1e-12*np.linalg.norm(ref)
    c, w, x = terms[0]
    y = terms[2][2]
    out = sketch.compress_sum([(c, w, x), (1.0, None, y), (-c, w, x)], 64,
                              0.0, rng)
    assert (np.linalg.norm(_dense(out) - _dense(y))
            < 1e-12*np.linalg.norm(_dense_sum(terms[:1])))


def test_truncated_sum_is_close_to_the_best_one():
    """At half the bond dimension the error is at most 1.5 times that of
    the successive SVDs of the dense vector, over ten draws."""
    n, m = 10, 10
    terms = _random_terms(np.random.default_rng(5), n=n, chi=4, w=2)
    # a decaying spectrum: the random tensors weighted bond by bond
    for _, w, x in terms:
        for j in range(n-1):
            x[j] = x[j]*0.35**np.arange(x[j].shape[2])
    ref = _dense_sum(terms)
    best, rest = [], ref.reshape(1, -1)
    for j in range(n-1):
        u, s, v = np.linalg.svd(rest.reshape(rest.shape[0]*2, -1),
                                full_matrices=False)
        best.append(u[:, :m].reshape(-1, 2, min(m, len(s))))
        rest = s[:m, None]*v[:m]
    best.append(rest.reshape(-1, 2, 1))
    floor = np.linalg.norm(_dense(best) - ref)
    assert floor > 1e-8*np.linalg.norm(ref)   # the case does cut
    for seed in range(10):
        out = sketch.compress_sum(terms, m, 0.0, np.random.default_rng(seed))
        assert max(t.shape[2] for t in out) <= m
        assert np.linalg.norm(_dense(out) - ref) < 1.5*floor


def _long_range(n=8, version="python"):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n):
        for j in range(i+1, n):
            h = h + (j-i)**-1.5*(sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j]
                                 + 0.6*sc.Sz[i]*sc.Sz[j])
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.kpmmaxm = 40, 12, 40
    return sc


def _backend(version):
    if version == 3:
        from dmrgpy import cppext
        if not cppext.available(3):
            pytest.skip("requires the v3 extension")
    return version


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("pair", ["same", "cross"])
def test_kpm_of_a_long_range_chain_matches_ed(version, pair):
    """The full and the accelerated recursion through the sketch"""
    sc = _long_range(version=_backend(version))
    sc.compress_method = "sketch"
    name = (sc.Sz[3], sc.Sz[3] if pair == "same" else sc.Sz[5])
    kw = dict(name=name, es=np.linspace(-0.5, 4.0, 60), delta=0.15,
              submode="KPM")
    _, ref = sc.get_dynamical_correlator(mode="ED", **kw)
    _, y = sc.get_dynamical_correlator(**kw)
    assert np.max(np.abs(y - ref)) < 2e-3*np.max(np.abs(ref))


def test_kpm_in_a_sector_is_projected_at_every_step():
    """t-V chain at Nf=5 with mu=12, which puts the other sectors outside
    the window, where a leak of the sketch grows as T_k does"""
    from dmrgpy import fermionchain
    n = 12
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 12.0*sum(fc.N)
    for i in range(n - 1):
        h = h + fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i] \
            + fc.N[i]*fc.N[i + 1]
    fc.maxm = 60
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=5)
    fc.kpmmaxm = 24
    kw = dict(name=(fc.N[6], fc.N[6]), es=np.linspace(-0.5, 6.0, 80),
              delta=0.2, submode="KPM")
    _, ref = fc.get_dynamical_correlator(mode="ED", **kw)
    _, y = fc.get_dynamical_correlator(**kw)
    assert fc._session._sketch_rng is not None
    assert fc._session.kpm_sector_loss > 1e-9  # a cut bond leaks
    assert np.max(np.abs(y - ref)) < 2e-3*np.max(np.abs(ref))


def test_the_setting_reaches_every_session():
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python",
                              compress_method="deterministic")
    assert sc._session.compress_method == "deterministic"
    assert deepcopy(sc)._session.compress_method == "deterministic"
    sc.compress_method = "sketch"
    assert sc._session.compress_method == "sketch"
    with pytest.raises(ValueError):
        sc.compress_method = "random"


@pytest.mark.parametrize("version", ["python", 3])
def test_nonhermitian_kpm_matches_ed(version):
    """The bound is that of the ground-state pair the recursion starts
    from, not of the sketch: over 180 calls on v3 the error is about 1e-11
    with and without the sketch, and one draw in 30 to 50 is an outlier on
    both routes (up to 2.9e-6), a pair that passed its certificate with a
    backward error of 1.9e-6, five times the worst good draw (measured on
    2026-12-18)."""
    from test_julia_live_nhkpm import KW, chain, ed_reference, pairs
    from dmrgpy.nonhermitian import kpm as nhkpm
    ref = ed_reference(1)
    c = chain(_backend(version))
    c.compress_method = "sketch"
    _, y = nhkpm.dynamical_correlator_nhkpm(c, name=pairs(c)[1], **KW)
    assert np.max(np.abs(np.asarray(y) - ref)) < 1e-5*np.max(np.abs(ref))


@pytest.mark.parametrize("version", ["python", 3])
def test_inverse_matches_the_dense_solve(version):
    """BiCGSTAB for (h - z)|x> = Sz|gs> below and off the band, against the
    matrix element of the ED resolvent"""
    sc = _long_range(version=_backend(version))
    sc.inverse_solver, sc.compress_method = "bicgstab", "sketch"
    sc.cvm_tol, sc.cvm_nit = 1e-7, 200
    e0 = sc.gs_energy()
    b = sc.Sz[3]*sc.get_gs()
    ed = sc.get_ED_obj()
    H = np.asarray(ed.get_operator(sc.hamiltonian).todense())
    S = np.asarray(ed.get_operator(sc.Sz[3]).todense())
    v = S @ np.linalg.eigh(H)[1][:, 0]
    for z in (e0 - 0.5, e0 + 1.0 + 0.3j):
        x = sc.applyinverse(sc.hamiltonian - z, b)
        ref = np.vdot(v, np.linalg.solve(H - z*np.eye(len(H)), v))
        assert abs(b.dot(x) - ref) < 1e-5*abs(ref)


@pytest.fixture
def jax_kpm():
    """The KPM recursions on JAX, back to NumPy at the end"""
    pytest.importorskip("jax")
    from dmrgpy.pyitensor import backend as bk
    before = bk.kpm_backend(), bk.kpm_precision()
    bk.set_kpm_backend("jax")
    yield bk
    bk.set_kpm_backend(before[0])
    bk.set_kpm_precision(before[1])


@pytest.mark.parametrize("precision,tol", [("double", 2e-3), ("single", 3e-3)])
def test_kpm_on_a_device_matches_ed(jax_kpm, precision, tol):
    jax_kpm.set_kpm_precision(precision)
    sc = _long_range()
    sc.compress_method = "sketch"
    kw = dict(name=(sc.Sz[3], sc.Sz[5]), es=np.linspace(-0.5, 4.0, 60),
              delta=0.15, submode="KPM")
    _, ref = sc.get_dynamical_correlator(mode="ED", **kw)
    _, y = sc.get_dynamical_correlator(**kw)
    assert np.max(np.abs(y - ref)) < tol*np.max(np.abs(ref))


def test_nonhermitian_kpm_on_a_device_matches_ed(jax_kpm):
    """Complex tensors, where a conjugation left out would show"""
    from test_julia_live_nhkpm import KW, chain, ed_reference, pairs
    from dmrgpy.nonhermitian import kpm as nhkpm
    ref = ed_reference(1)
    c = chain("python")
    c.compress_method = "sketch"
    _, y = nhkpm.dynamical_correlator_nhkpm(c, name=pairs(c)[1], **KW)
    assert np.max(np.abs(np.asarray(y) - ref)) < 1e-6*np.max(np.abs(ref))


def _session(n=8, reach=7, seed=2):
    """A "python" session, a long-range H of bond dimension above
    SKETCH_APPLY_BOND, and two random states"""
    from dmrgpy.pyitensor.mpsalgebra import mpo_bond, randomMPS
    sc = _long_range(n)
    sc.gs_energy()
    s = sc._session
    H = s._mpo(sc.hamiltonian.to_terms())
    assert mpo_bond(H) >= 8
    rng = np.random.default_rng(seed)
    return sc, s, H, [randomMPS(s.sites, 6, rng=rng) for _ in range(6)]


def _vector(x):
    from dmrgpy.pyitensor.mpsalgebra import _mps_arrays_lpr_device
    return _dense([np.asarray(t) for t in _mps_arrays_lpr_device(x)])


def _matrix(K):
    """An MPO as a matrix, output first"""
    from dmrgpy.pyitensor.mpsalgebra import _mpo_layout
    m = np.ones((1, 1, 1))
    for w in _mpo_layout(K)[0]:
        m = np.einsum("abk,kosr->aobsr", m, w)
        m = m.reshape(m.shape[0]*m.shape[1], -1, m.shape[-1])
    return m[:, :, 0]


def test_session_operations_match_the_dense_ones():
    """One apply, an MPO product of two different MPOs, which do not
    commute, and a sum of six states that cancels to 1e-8, on "python" """
    sc, s, H, x = _session()
    s.set_sweep_params(64, 10, 1e-13, 0.0)
    s.set_mpomaxm(5000)
    h = _matrix(H)
    ref = h @ _vector(x[0])
    assert np.linalg.norm(_vector(s._apply_mpo(H, x[0])) - ref) \
        < 1e-9*np.linalg.norm(ref)
    op = 0
    for i in range(sc.ns):
        for j in range(i):
            op = op + (i + j)**-0.5*1j*sc.Sx[i]*sc.Sy[j]
    A = s._mpo((op + sc.Sx[2]).to_terms())
    a = _matrix(A)
    assert np.linalg.norm(a @ h - h @ a) > 1e-2*np.linalg.norm(a @ h)
    out = _matrix(s.multiply_operators(A, H))
    assert np.linalg.norm(out - a @ h) < 1e-6*np.linalg.norm(a @ h)
    eps = 1e-8
    b = s.sum_mps_weighted([x[0], x[1]], [1.0, eps], method="exact")
    c = s.sum_mps_weighted([b, x[0]], [1/eps, -1/eps], method="exact")
    ref = (_vector(b) - _vector(x[0]))/eps
    assert np.linalg.norm(_vector(c) - ref) < 1e-5
    z = [0.3, -1j, 0.5, 2.0, -0.7, 1 + 1j]
    out = _vector(s.sum_mps_weighted(x, z))
    ref = sum(p*_vector(q) for p, q in zip(z, x))
    assert np.linalg.norm(out - ref) < 1e-9*np.linalg.norm(ref)


def test_real_states_with_phases_match_the_dense_sum():
    """Real states and a real H, each times a phase, are summed in float64;
    with a complex state among them the sum stays complex"""
    from dmrgpy.pyitensor import mpsalgebra as ma
    sc, s, H, x = _session()
    real = [ma.sketched_sum([(1.0, H, sc.get_gs().cpp_handle)], maxdim=64)]
    real.append(ma.sketched_sum([(1.0, H, real[0])], maxdim=64))
    f = np.exp(0.7j)
    for xs, taken in (([real[0]*f, real[1]*1j], True), (x[:2], False)):
        cs = [2.0/f, -3.0] if taken else [2.0, 1j]
        terms = [(cs[0], H, xs[0]), (cs[1]*(-1j if taken else 1), None, xs[1])]
        assert (ma._real_terms(ma._sketch_arrays(terms)[0])
                is not None) == taken
        out = _vector(ma.sketched_sum(terms, cutoff=1e-14, maxdim=64))
        ref = (terms[0][0]*_matrix(H) @ _vector(xs[0])
               + terms[1][0]*_vector(xs[1]))
        assert np.linalg.norm(out - ref) < 1e-6*np.linalg.norm(ref)


def test_exact_sum_of_real_states_with_phases_matches_the_dense_one():
    """The exact sum of BiCGSTAB: real states times one phase and signs run
    in float64, two phases or a complex state do not"""
    from dmrgpy.pyitensor import mpsalgebra as ma
    sc, s, H, x = _session()
    real = [ma.sketched_sum([(1.0, H, sc.get_gs().cpp_handle)], maxdim=64)]
    real.append(ma.sketched_sum([(1.0, H, real[0])], maxdim=64))
    f = np.exp(0.7j)
    for xs in ([real[0]*f, real[1]*(-2.0*f), real[0]*(0.3*f)],
               [real[0]*f, real[1]*1j], [real[0], x[1]]):
        out = ma.sum_many_real(xs, cutoff=1e-14, maxdim=64, method="exact")
        ref = sum(_vector(y) for y in xs)
        assert np.linalg.norm(_vector(out) - ref) < 1e-6*np.linalg.norm(ref)


def test_session_operations_agree_between_array_backends():
    """One apply, one sum and one MPO product under set_backend("jax")
    against NumPy, nothing cut by the bond dimension"""
    pytest.importorskip("jax")
    from dmrgpy.pyitensor import backend as bk
    out = []
    try:
        for name in ("numpy", "jax"):
            bk.set_backend(name)
            sc, s, H, xs = _session()
            s.set_sweep_params(64, 5, 1e-14, 0.0)
            s.set_compress_method("sketch")
            out.append((_vector(s.apply_pure_operator(H, xs[0])),
                        _vector(s.sum_mps_weighted(xs, np.arange(1., 7.))),
                        _vector(s.apply_pure_operator(
                            s.multiply_operators(H, H), xs[1]))))
    finally:
        bk.set_backend("numpy")
    for a, b in zip(*out):
        assert np.linalg.norm(a - b) < 1e-6*np.linalg.norm(a)


@pytest.mark.parametrize("version", ["python", 3])
def test_the_residual_of_a_solve_is_the_exact_one(version):
    """||A x - b|| at a shift of 1e-6 from a level, with ||x|| 1e5 times
    ||b||, where a density matrix stops at its floor"""
    sc = _long_range(version=_backend(version))
    e = sc.gs_energy()
    A = sc.hamiltonian - e + 1e-6
    b = (sc.Sz[3] + 0.3)*sc.get_gs()
    x = b + 1e5*sc.get_gs()
    out = []
    for method in ("deterministic", "auto"):
        sc.compress_method = method
        out.append(sc._session.residual_norm(A.to_terms(), x.cpp_handle,
                                             b.cpp_handle))
    assert out[1] == pytest.approx(out[0], rel=2e-2)
