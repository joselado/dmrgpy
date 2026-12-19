"""The non-Hermitian ground state by the Chebyshev filter on an ellipse,
nh_gs_method="filter" (nhfilter.py): ED at 8 sites on two chains with
neither PT symmetry nor H^T = H, over several random starts, "python"
against v3 at a larger size, the lowest level of chains with random
complex couplings, where a higher level converges first, the PT chain in
a field, where levels of one real part split by the field (5e-3 and 5e-5)
and a block of three vectors does not separate them, and the
ill-conditioned level of the Hatano-Nelson chain, which is certified or
warned and never silently off."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.multioperator import MO2matrix
from dmrgpy.multioperatortk import canonical


def _phase(n, version):
    """XXZ chain with a hopping phase on first and second neighbors (a
    flux no gauge removes), an imaginary onsite potential with a gradient
    and real fields: no PT symmetry, H^T != H, complex levels off the real
    axis."""
    ch = spinchain.Spin_Chain([2] * n, itensor_version=version)
    Sp = [ch.Sx[i] + 1j * ch.Sy[i] for i in range(n)]
    Sm = [ch.Sx[i] - 1j * ch.Sy[i] for i in range(n)]
    ph = np.exp(0.4j)
    h = 0
    for i in range(n - 1):
        h = h + 0.5 * (ph * Sp[i] * Sm[i + 1] + np.conj(ph) * Sm[i] * Sp[i + 1])
        h = h + 0.5 * ch.Sz[i] * ch.Sz[i + 1]
    for i in range(n - 2):
        h = h + 0.15 * (ph * Sp[i] * Sm[i + 2] + np.conj(ph) * Sm[i] * Sp[i + 2])
    for i in range(n):
        h = h + 0.3j * (1 + 0.5 * i / n) * (ch.Sz[i] + 0.5)
        h = h + 0.15 * (1 + i % 2) * ch.Sx[i] + 0.1 * (1 + i % 3) * ch.Sz[i]
    ch.set_hamiltonian(h)
    return ch


def _nonreciprocal(n, version, tr=1.2, tl=0.8):
    """Interacting spinless fermions with non-reciprocal hopping, the
    Hatano-Nelson chain at t_r/t_l = 0.05 for tr=0.05, tl=1"""
    ch = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + tr * ch.Cdag[i] * ch.C[i + 1] + tl * ch.Cdag[i + 1] * ch.C[i]
        h = h + 0.5 * (ch.N[i] - 0.5) * (ch.N[i + 1] - 0.5)
    ch.set_hamiltonian(h)
    return ch


def _random(n, version, rs=7):
    """XXZ-like chain whose every coupling and field is complex and drawn
    at random (the generator seeded with rs): no symmetry at all, and a
    level of larger |Im| just above the lowest one"""
    ch = spinchain.Spin_Chain([2] * n, itensor_version=version)
    rng = np.random.default_rng(rs)
    cz = lambda s: s * (rng.normal() + 1j * rng.normal())
    Sp = [ch.Sx[i] + 1j * ch.Sy[i] for i in range(n)]
    Sm = [ch.Sx[i] - 1j * ch.Sy[i] for i in range(n)]
    h = 0
    for i in range(n - 1):
        h = h + cz(0.5) * Sp[i] * Sm[i + 1] + cz(0.5) * Sm[i] * Sp[i + 1]
        h = h + cz(0.5) * ch.Sz[i] * ch.Sz[i + 1]
    for i in range(n):
        h = h + cz(0.3) * ch.Sz[i] + cz(0.2) * ch.Sx[i]
    ch.set_hamiltonian(h)
    return ch


def _exact(ch):
    """(E0, kappa) of the level of smallest real part, from the dense
    matrix: kappa = ||l|| ||r|| / |<l|r>|"""
    M = MO2matrix(ch.hamiltonian, ch.get_ED_obj())
    M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
    w, vl, vr = sla.eig(M, left=True, right=True)
    k = int(np.argmin(w.real))
    l, r = vl[:, k], vr[:, k]
    return w[k], np.linalg.norm(l) * np.linalg.norm(r) / abs(np.vdot(l, r))


def _solve(ch, maxm=32):
    ch.maxm = maxm
    ch.nh_gs_method = "filter"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return complex(ch.gs_energy())


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("build", [_phase, _nonreciprocal])
def test_filter_matches_ed(build, seed):
    """The level of smallest real part and both of its eigenvectors: the
    exact two-sided residual below its tolerance, and the condition number
    of the stored pair that of the exact left and right eigenvectors, so
    the left state is the left eigenvector and pairs with the right one."""
    ch = build(8, "python")
    assert not canonical.is_complex_symmetric(ch.hamiltonian)
    e0, kappa0 = _exact(ch)
    np.random.seed(seed)
    e = _solve(ch)
    resid, tol = ch._nh_last_residual
    assert resid < tol
    assert abs(e - e0) < 1e-6
    b, kappa = ch._nh_last_backward
    assert kappa == pytest.approx(kappa0, rel=1e-3)


@pytest.mark.skipif(not cppext.available(3),
                    reason="the v3 extension is not compiled")
def test_python_matches_v3_at_larger_size():
    """12 sites, where maxm=32 truncates: both backends certify the same
    level, with three random starts on v3 and one on "python"."""
    es = []
    for version, seeds in (("python", [0]), (3, [0, 1, 2])):
        for seed in seeds:
            np.random.seed(seed)
            ch = _phase(12, version)
            es.append(_solve(ch))
            resid, tol = ch._nh_last_residual
            assert resid < tol
    assert max(abs(e - es[0]) for e in es) < 1e-6


@pytest.mark.skipif(not cppext.available(3),
                    reason="the v3 extension is not compiled")
@pytest.mark.parametrize("seed", [1, 0, 2])
def test_the_lowest_level_of_a_random_chain(seed):
    """Random complex couplings at 12 sites on v3, where a filter that
    kept the pass of smallest residual once returned, from one start, a
    level 0.57 higher with a residual that passed: the pair
    returned is the lowest level, against the sparse ED of its 4096
    states. Seeds 0 and 2 are in the full suite."""
    import scipy.sparse.linalg as ssla
    ref = _random(12, 3)
    M = MO2matrix(ref.hamiltonian, ref.get_ED_obj())
    w = ssla.eigs(M, k=8, which="SR", return_eigenvectors=False)
    e0 = w[np.argmin(w.real)]
    np.random.seed(seed)
    ch = _random(12, 3)
    e = _solve(ch)
    assert abs(e - e0) < 1e-5


def test_ill_conditioned_level_is_certified_or_warned():
    """The open Hatano-Nelson chain at t_r/t_l = 0.05, kappa about 1e4 at
    8 sites: a small residual fixes the level only to about kappa times
    it, so the pair kept is either certified and on the level, or warned
    and marked unconverged; never silently off."""
    ch = _nonreciprocal(8, "python", tr=0.05, tl=1.0)
    e0, kappa0 = _exact(ch)
    assert kappa0 > 1e3
    np.random.seed(0)
    ch.maxm = 32
    ch.nh_gs_method = "filter"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        e = complex(ch.gs_energy())
    warned = any(issubclass(w.category, RuntimeWarning) for w in caught)
    resid, tol = ch._nh_last_residual
    if warned:
        assert ch._gs_unconverged is not None
        assert abs(e - e0) < 0.05
    else:
        assert resid < tol
        assert abs(e - e0) < 1e-4


def _warned_solve(ch, maxm=32):
    """gs_energy() by the filter, and whether a RuntimeWarning (a warning
    about the pair returned) was raised"""
    ch.maxm = maxm
    ch.nh_gs_method = "filter"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        e = complex(ch.gs_energy())
    return e, any(issubclass(w.category, RuntimeWarning) for w in caught)


@pytest.mark.parametrize("version,seed", [
    pytest.param(v, s, id="%s-%d" % (v, s), marks=pytest.mark.skipif(
        v == 3 and not cppext.available(3),
        reason="the v3 extension is not compiled"))
    for v, s in (("python", 0), ("python", 1), ("python", 3), (3, 0), (3, 1))])
def test_pt_chain_in_a_weak_field_is_the_lowest_level(version, seed):
    """The 6-site PT chain of test_audit_2026_11_21_nh in a field 5e-5,
    where four levels lie within 1e-4 in real part: E0 - eps (Sz_total =
    -1), E0 +- i gamma and E0 + eps. The pair returned is the level of
    smallest real part, with its <Sz_total>, the three assertions of the
    imaginary-time route there. Before the fix the filter returned E0 -+ i
    gamma, certified and silent, in 13 of 16 starts. The levels lie
    closer than the tolerance of the certificate, so a pair may also be
    warned: the level, its <Sz_total>, or both, are then not asserted.
    On v3 the start of the imaginary-time route, which the filter asks
    here, comes from the session's own generator, not from np.random.
    python-0 and python-1 are in the full suite."""
    from test_audit_2026_11_21_nh import _pt_chain, _dense, _exact_lowest
    np.random.seed(seed)
    sc, obs = _pt_chain(6, 5e-5, version)
    sc.nh_gs_method = "filter"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        e = complex(sc.gs_energy())
        o = float(np.real(sc.vev(obs)))
    warned = any(issubclass(w.category, RuntimeWarning) for w in caught)
    ev, k, o_true = _exact_lowest(_dense(sc), _dense(sc, obs))
    assert warned or int(np.argmin(np.abs(ev - e))) == k
    assert warned or abs(e - ev[k]) < 1e-5
    assert warned or o == pytest.approx(o_true, abs=1e-3)
    assert sc._nh_last_residual[0] < 1e-4


def _pt_field(n, field, version):
    """The PT-symmetric XX chain, i 0.3 (-1)^i Sz_i, in a uniform field"""
    ch = spinchain.Spin_Chain([2] * n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + ch.Sx[i] * ch.Sx[i + 1] + ch.Sy[i] * ch.Sy[i + 1]
    for i in range(n):
        h = h + 0.3j * (-1) ** i * ch.Sz[i] + field * ch.Sz[i]
    ch.set_hamiltonian(h)
    return ch


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_pt_chain_in_a_field_is_the_lowest_level_or_warned(seed):
    """The 10-site PT chain in a field 5e-3: the lowest level is real,
    -2.571782, and the pair E0 +- 0.264i lies 5e-3 above it. The filter
    returned the pair, certified and silent, in 6 of 8 starts on "python"
    and 6 of 8 on v3, while the lowest level sat at a Ritz residual of
    1e-3 to 6e-3. The level returned is the lowest one, or a
    RuntimeWarning says it may not be; never a higher level in silence.
    Seeds 1 and 2 are in the full suite."""
    ch = _pt_field(10, 5e-3, "python")
    e0, _ = _exact(ch)
    np.random.seed(seed)
    e, warned = _warned_solve(ch)
    assert warned or abs(e - e0) < 1e-6


@pytest.mark.parametrize("seed", [1, 9, 0])
def test_the_lowest_level_of_a_small_random_chain(seed):
    """Random complex couplings (generator seed 37) at 8 sites, where the
    lowest level, -1.366973 + 0.482799i, lies 0.013 below one of Im
    -0.636 that converges first: the filter returned that one, certified
    and silent, from starts 1 and 9. The level returned is the lowest one,
    or a RuntimeWarning says it may not be. The test is in the full
    suite."""
    ch = _random(8, "python", rs=37)
    e0, _ = _exact(ch)
    np.random.seed(seed)
    e, warned = _warned_solve(ch)
    assert warned or abs(e - e0) < 1e-6
