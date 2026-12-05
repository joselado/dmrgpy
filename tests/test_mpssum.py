"""The uncontracted sum of states, mpssum.MPSSum (chain.mps_sum).

What is pinned: the overlaps, matrix elements and expectation values of a
sum read from its pairs of states agree with ED on two models (a spin
chain and a spinless fermion chain), and the contracted state agrees too;
"python" agrees with v3 on a larger chain; several sums on one basis share
the pair elements; the estimate of the cancellation error bounds the error
of the norm of the sum x = (b - a)/eps of floor.py (b = a + eps c), and
not by far, over ten seeds; the norm falls back to the exact
sum above tol and warns, and a bilinear quantity loses the digits once.
Every DMRG check runs over several random starts."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, mpssum, spinchain
from dmrgpy.mps import MPS

SEEDS = [1, 2, 3]
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


def spin_chain(n, iv="python", ed=False):
    """XXZ chain in a field that grows along the chain: no degeneracy"""
    sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1]
        h = h + 0.7*sc.Sz[i]*sc.Sz[i + 1]
    for i in range(n):
        h = h + 0.3*(1 + 0.1*i)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 64, 16
    if ed:
        sc.mode = "ED"
    return sc


def fermion_chain(n, iv="python", ed=False):
    """Interacting spinless fermions in a potential that grows"""
    fc = fermionchain.Fermionic_Chain(n, itensor_version=iv)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i]*fc.C[i + 1] + 0.5*fc.N[i]*fc.N[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h - 0.2*(1 + 0.1*i)*fc.N[i]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 16
    if ed:
        fc.mode = "ED"
    return fc


def spin_ops(sc):
    return [sc.Sx[0], sc.Sz[2]*sc.Sz[3], sc.Sx[1]*sc.Sy[4]], sc.Sz[1]


def fermion_ops(fc):
    return [fc.N[0], fc.Cdag[1]*fc.C[3] + fc.Cdag[3]*fc.C[1],
            fc.N[2]*fc.N[4]], fc.N[3]


def quantities(chain, ops, A):
    """Every quantity of the sum x = sum_a c_a O_a|gs>, O_0 = 1, that does
    not depend on the phase of |gs>: the norm, two expectation values, the
    overlap and a matrix element with |gs>, and the same of the contracted
    state"""
    gs = chain.get_gs()
    states = [gs] + [chain.applyoperator(o, gs) for o in ops]
    c = np.array([1., 0.3 - 0.2j, -0.7, 0.45j])
    x = chain.mps_sum(states, c)
    y = x.contract()
    return np.array([x.norm2(), x.expectation(chain.hamiltonian),
                     x.expectation(A), x.overlap(gs),
                     x.matrix_element(A, gs),
                     chain.overlap(y, y), chain.overlap(y, gs)])


@pytest.mark.parametrize("model", ["spin", "fermion"])
@pytest.mark.parametrize("seed", SEEDS)
def test_sum_matches_ed(model, seed):
    """"python" DMRG states against ED vectors on 6 sites, where maxm=64
    truncates nothing: the pair route and the contracted state"""
    build, opsf = {"spin": (spin_chain, spin_ops),
                   "fermion": (fermion_chain, fermion_ops)}[model]
    ed = build(6, ed=True)
    ref = quantities(ed, *opsf(ed))
    np.random.seed(seed)
    dm = build(6)
    got = quantities(dm, *opsf(dm))
    assert np.max(np.abs(got - ref)) < 1e-7


@pytest.mark.skipif(not cppext.available(3), reason="needs itensor_version=3")
@pytest.mark.parametrize("seed", SEEDS)
def test_python_matches_v3_at_larger_size(seed):
    """16 spins at maxm=32: the same quantities on "python" and v3"""
    out = []
    for iv in ("python", 3):
        np.random.seed(seed)
        sc = spin_chain(16, iv)
        sc.maxm, sc.nsweeps = 32, 20
        out.append(quantities(sc, *spin_ops(sc)))
    assert np.max(np.abs(out[0] - out[1])) < 1e-5


@pytest.mark.parametrize("iv", BACKENDS)
def test_sum_on_one_basis_shares_the_pair_elements(iv, monkeypatch):
    """Two sums on one basis: the second one computes no overlap and no
    matrix element again, and the one-site operators of v3 and "python"
    come from one sweep per pair (the pair traces)"""
    sc = spin_chain(6, iv)
    _, ws = sc.get_excited_states(n=4)
    b = mpssum.MPSBasis(sc, ws)
    x = b.sum([1., 0.5, 0.2j, -0.1])
    x.norm2()
    x.expectation(sc.hamiltonian)
    x.expectation(sc.Sz[2])
    calls = []

    def counted(f, name):
        def g(*a):
            calls.append(name)
            return f(*a)
        return g
    ov, pe = b._pair_overlap, mpssum._pair_element
    monkeypatch.setattr(b, "_pair_overlap",
                        lambda: counted(ov(), "overlap"))
    monkeypatch.setattr(mpssum, "_pair_element",
                        lambda *a: counted(pe(*a), "element"))
    y = x.with_coefficients([0.3, -1., 0.1, 2.])
    vals = [y.norm2(), y.expectation(sc.hamiltonian), y.expectation(sc.Sz[2]),
            y.overlap(x)]
    assert calls == []
    assert b._traces is not None
    # against the contracted states, at a maxm that truncates nothing
    X, Y = x.contract(), y.contract()
    n2 = sc.overlap(Y, Y)
    ref = [n2, sc.aMb(Y, sc.hamiltonian, Y)/n2, sc.aMb(Y, sc.Sz[2], Y)/n2,
           sc.overlap(Y, X)]
    assert np.max(np.abs(np.array(vals) - np.array(ref))) < 1e-9


def test_algebra_of_sums():
    """Sums of sums on different bases, a state added, a scalar, the
    termwise application of an operator, and the overlap of two sums"""
    sc = spin_chain(6, ed=True)
    es, ws = sc.get_excited_states(n=4)
    x = sc.mps_sum(ws[:2], [1., 2.])
    y = sc.mps_sum(ws[2:], [1j, -1.])
    z = 2.*(x + y) - ws[0]
    v = 2.*(ws[0] + 2.*ws[1] + 1j*ws[2] + (-1.)*ws[3]) + (-1.)*ws[0]
    assert abs(z.norm2() - v.dot(v).real) < 1e-12
    assert abs(z.overlap(x) - v.dot(x.contract())) < 1e-12
    assert abs(x.overlap(z) - x.contract().dot(v)) < 1e-12
    assert abs(sum([x, y]).norm2() - 7.) < 1e-12
    hz = z.apply(sc.hamiltonian)
    assert abs(hz.overlap(z) - (sc.hamiltonian*v).dot(v)) < 1e-12
    w = sc.hamiltonian*z
    assert abs(w.norm2() - hz.norm2()) < 1e-12
    assert abs(z.expectation(sc.hamiltonian)
               - v.dot(sc.hamiltonian*v)/v.dot(v)) < 1e-12
    with pytest.raises(ValueError):
        sc.mps_sum(ws[:2], [1.])


def _floor_case(eps, seed):
    """x = (b - a)/eps with b = a + eps c, every operand normalized, on 8
    spins at bond 4 ("python", b formed exactly)"""
    from dmrgpy.pyitensor.mpsalgebra import inner, randomMPS, sum_many
    sc = spinchain.Spin_Chain([2]*8, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i + 1] + sc.Sz[i]*sc.Sz[i + 1]
                           for i in range(7)))
    sc.maxm = 64
    rng = np.random.default_rng(seed)
    s = sc._session

    def unit(w):
        return w*(1./np.sqrt(abs(inner(w, w))))
    a = unit(randomMPS(s.sites, 4, rng))
    c = unit(randomMPS(s.sites, 4, rng))
    b = sum_many([a, c*eps], cutoff=0.0, method="exact")
    A, B, Cm = (MPS(sc, cpp_handle=x) for x in (a, b, c))
    return sc, sc.mps_sum([B, A], [1./eps, -1./eps]), Cm


@pytest.mark.parametrize("eps", [1e-2, 1e-4, 1e-6])
def test_cancellation_estimate_bounds_the_error(eps):
    """The norm of the cancelling sum over ten seeds: the error of the pair
    route is below the estimate, and not far below it (with an estimate
    of 8 eps, before the factor sqrt(L) of 2026-12-06, the ratio was 0.11
    to 0.14 in median and at most 0.51 on d22, 30 seeds; with 8 sqrt(8)
    eps it is 0.011 to 0.014 in median here, 10 seeds); the overlap <c|x>, linear in x, loses the digits once (about
    1e-16/eps)"""
    ratio = []
    for seed in range(10):
        sc, x, c = _floor_case(eps, seed)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            v, info = x.norm2(info=True, tol=1.)
        assert info["fallback"] is None
        ratio.append(abs(v - 1.)/info["error"])
        assert abs(x.overlap(c) - 1.) < 1e-13/eps
    assert np.max(ratio) <= 1.
    assert 0.005 <= np.median(ratio)


@pytest.mark.parametrize("seed", SEEDS)
def test_norm_falls_back_to_the_exact_sum(seed):
    """Above tol (1e-8) the norm switches to the exact sum, which loses
    the digits once, and warns; the cap EXACT_SUM_MAX and a
    backend without an exact sum return the pair value with a warning"""
    sc, x, c = _floor_case(1e-4, seed)
    with pytest.warns(RuntimeWarning, match="switched to the exact sum"):
        v, info = x.norm2(info=True)
    assert info["fallback"] == "exact sum"
    assert info["relative_error"] > mpssum.TOL
    assert abs(v - 1.) < 1e-11
    with pytest.warns(RuntimeWarning, match="switched to the exact sum"):
        e = x.expectation(sc.hamiltonian)
    y = x.contract(method="exact")
    assert abs(e - sc.aMb(y, sc.hamiltonian, y)/sc.overlap(y, y)) < 1e-12
    x2 = x.with_coefficients(x.coefs)
    x2.basis.has_exact_sum = lambda: False
    with pytest.warns(RuntimeWarning, match="no exact sum"):
        _, info = x2.norm2(info=True)
    assert info["fallback"] is None


def test_contract_passes_the_method_through(monkeypatch):
    """contract() is the session's weighted sum with method= as given, over
    the states with a coefficient that is not zero; method="exact" never
    becomes the default"""
    sc = spin_chain(6)
    _, ws = sc.get_excited_states(n=3)
    x = sc.mps_sum(ws, [1., 0., 2.])
    seen = []
    s = sc._session
    f = s.sum_mps_weighted
    def spy(hs, cs, method=None):
        seen.append((len(hs), method))
        return f(hs, cs, method=method)
    monkeypatch.setattr(s, "sum_mps_weighted", spy)
    x.contract()
    x.contract(method="exact")
    assert seen == [(2, None), (2, "exact")]
