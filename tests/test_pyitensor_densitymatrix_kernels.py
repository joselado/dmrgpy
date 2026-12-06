"""The array kernels of pyitensor's density-matrix apply and sum
(mpsalgebra._apply_densitymatrix_arrays, _sum_densitymatrix_arrays, the
default since 2026-12-06) against the ITensor kernels they replaced
(_apply_densitymatrix_itensor, _sum_densitymatrix_itensor), which are kept
as the reference and selected by DENSITYMATRIX_KERNEL and
SUM_DENSITYMATRIX_KERNEL.

The two kernels form the same environments and density matrices in
another order, so the states agree to rounding. The random states below
have no degenerate Schmidt values, so a cut never falls inside a
multiplet and 1e-12 is a fair tolerance. The KPM moments of a 6-site
chain are compared through the whole recursion, old path against new.
"""
import importlib

import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.pyitensor import backend as bk

from test_pyitensor_apply_densitymatrix import _case, _vec, _rel, _exact_product

ma = importlib.import_module("dmrgpy.pyitensor.mpsalgebra")
pch = importlib.import_module("dmrgpy.pyitensor.chain")


def _apply(kernel, K, x, cutoff, maxdim, monkeypatch):
    monkeypatch.setattr(ma, "DENSITYMATRIX_KERNEL", kernel)
    return ma._apply_densitymatrix(K, x, cutoff=cutoff, maxdim=maxdim)


def _right_orthogonal_defect(m):
    """max over sites 2..n of |A A^dag - 1|, A a site tensor as a matrix
    from its left link to the rest"""
    out = 0.0
    for i in range(2, m.length() + 1):
        A = m.A(i)
        left = ma._link_at(m, i, i - 1)
        rest = [ind for ind in A.inds if ind != left]
        M = np.asarray(A.transpose_to([left] + rest)).reshape(left.dim, -1)
        out = max(out, np.abs(M @ M.conj().T - np.eye(left.dim)).max())
    return out


def _sum(kernel, chains, cutoff, maxdim, monkeypatch, **kw):
    monkeypatch.setattr(ma, "SUM_DENSITYMATRIX_KERNEL", kernel)
    return ma._sum_densitymatrix(chains, cutoff=cutoff, maxdim=maxdim, **kw)


@pytest.mark.parametrize("model", ["heisenberg", "long_range"])
@pytest.mark.parametrize("maxdim", [None, 6])
def test_apply_kernel_equals_the_itensor_kernel(model, maxdim, monkeypatch):
    """A real Heisenberg MPO and a complex non-Hermitian long-range one on
    a complex random MPS, with and without a cut: the same state, the same
    site legs, the gauge of center 1, with sites 2..n right-orthogonal as
    in the reference. The Chebyshev step and _chebyshev_norm2 read this
    gauge, and the exact sum is accurate in a cancellation only when the
    norm of every input sits where its center says."""
    sites, _ampo, K, x = _case(model, 9, 16)
    new = _apply("arrays", K, x, 0.0, maxdim, monkeypatch)
    old = _apply("itensor", K, x, 0.0, maxdim, monkeypatch)
    assert _rel(_vec(new, sites), _vec(old, sites)) < 1e-12
    assert new.center == old.center == 1
    assert _right_orthogonal_defect(new) < 1e-12
    assert _right_orthogonal_defect(old) < 1e-12
    for i in range(1, 10):
        site_new = [ind for ind in new.A(i).inds if ind.hastags("Site")]
        site_old = [ind for ind in old.A(i).inds if ind.hastags("Site")]
        assert site_new == site_old and site_new[0].plev == 1
    if maxdim is None:
        assert _rel(_vec(new, sites), _exact_product(K, x, sites)) < 1e-10


@pytest.mark.parametrize("maxdim", [None, 7])
def test_sum_kernel_equals_the_itensor_kernel(maxdim, monkeypatch):
    """Two and three complex inputs of different bond dimensions, with and
    without a cut."""
    sites, _ampo, _K, x = _case("long_range", 9, 16)
    y = ma.randomMPS(sites, 8, rng=np.random.default_rng(11))
    z = ma.randomMPS(sites, 5, rng=np.random.default_rng(12))
    for chains in ([x * 2.0, y * (-1.0)], [x, y * 0.5, z * (1 + 0.5j)]):
        new = _sum("arrays", chains, 0.0, maxdim, monkeypatch)
        old = _sum("itensor", chains, 0.0, maxdim, monkeypatch)
        assert _rel(_vec(new, sites), _vec(old, sites)) < 1e-12
        assert new.center == 9


def test_sum_of_a_right_orthogonal_input_skips_its_environment(monkeypatch):
    """The Chebyshev step: the apply output (center 1) declared
    right-orthogonal, and a sum output (center n) not. The same state as
    the reference, which builds every environment; and a wrong declaration
    is not silently harmless, which is why the flag is the caller's."""
    sites, _ampo, K, x = _case("heisenberg", 9, 16)
    y = ma.randomMPS(sites, 8, rng=np.random.default_rng(11))
    ap = ma.applyMPO(K, x, cutoff=1e-12, maxdim=6)
    ap.noPrime("Site")
    am = _sum("itensor", [x, y], 1e-12, 6, monkeypatch)
    old = _sum("itensor", [ap * 2.0, am * (-1.0)], 1e-12, 6, monkeypatch)
    new = _sum("arrays", [ap * 2.0, am * (-1.0)], 1e-12, 6, monkeypatch,
               right_orthogonal=(True, False))
    assert _rel(_vec(new, sites), _vec(old, sites)) < 1e-12
    wrong = _sum("arrays", [am * 2.0, ap * (-1.0)], 1e-12, 6, monkeypatch,
                 right_orthogonal=(True, False))
    ref = _sum("itensor", [am * 2.0, ap * (-1.0)], 1e-12, 6, monkeypatch)
    assert _rel(_vec(wrong, sites), _vec(ref, sites)) > 1e-6


def test_real_inputs_stay_float64(monkeypatch):
    """Inside real_arithmetic a real MPO on a real state, and a sum of real
    states, come out float64 and equal to the reference."""
    sites, _ampo, K, _x = _case("heisenberg", 8, 8)
    with bk.real_arithmetic():
        Kr = pch._real_mpo(K)
        x = ma.randomMPS(sites, 12, rng=np.random.default_rng(3), real=True)
        y = ma.randomMPS(sites, 6, rng=np.random.default_rng(4), real=True)
        a_new = _apply("arrays", Kr, x, 1e-12, 6, monkeypatch)
        a_old = _apply("itensor", Kr, x, 1e-12, 6, monkeypatch)
        s_new = _sum("arrays", [x, y * (-1.0)], 1e-12, 6, monkeypatch)
        s_old = _sum("itensor", [x, y * (-1.0)], 1e-12, 6, monkeypatch)
    for m in (a_new, s_new):
        assert {m.A(i).array.dtype for i in range(1, 9)} == {np.dtype(np.float64)}
    assert _rel(_vec(a_new, sites), _vec(a_old, sites)) < 1e-12
    assert _rel(_vec(s_new, sites), _vec(s_old, sites)) < 1e-12


def _moments(old, accelerate, monkeypatch):
    monkeypatch.setattr(ma, "DENSITYMATRIX_KERNEL", "itensor" if old else "arrays")
    monkeypatch.setattr(ma, "SUM_DENSITYMATRIX_KERNEL", "itensor" if old else "arrays")
    monkeypatch.setattr(pch, "KPM_FAST", not old)
    np.random.seed(5)
    sc = spinchain.Spin_Chain(["S=1/2"] * 6, itensor_version="python")
    h = 0
    for i in range(5):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.kpmmaxm, sc.nsweeps = 30, 40, 8
    sc.kpm_accelerate = accelerate
    seen = []
    orig = pch.Chain._kpm_moments

    def spy(self, *args, **kwargs):
        out = orig(self, *args, **kwargs)
        seen.append(np.array(out))
        return out
    monkeypatch.setattr(pch.Chain, "_kpm_moments", spy)
    sc.get_dynamical_correlator(mode="DMRG", submode="KPM", name=(sc.Sz[2], sc.Sz[2]),
                                es=np.linspace(-1, 5, 50), delta=0.1)
    monkeypatch.setattr(pch.Chain, "_kpm_moments", orig)
    return seen[-1]


@pytest.mark.parametrize("accelerate", [True, False])
def test_kpm_moments_equal_the_old_path(accelerate, monkeypatch):
    """The whole recursion of a 6-site Heisenberg chain, the old kernels
    and the plain sum against the new ones, from the same seeded ground
    state: equal to rounding, over every moment."""
    old = _moments(True, accelerate, monkeypatch)
    new = _moments(False, accelerate, monkeypatch)
    assert len(old) == len(new) > 50
    assert np.max(np.abs(new - old)) < 1e-10 * abs(old[0])


def test_unknown_kernel_names_raise(monkeypatch):
    sites, _ampo, K, x = _case("heisenberg", 4, 4)
    monkeypatch.setattr(ma, "DENSITYMATRIX_KERNEL", "fused")
    with pytest.raises(ValueError):
        ma._apply_densitymatrix(K, x, maxdim=4)
    monkeypatch.setattr(ma, "SUM_DENSITYMATRIX_KERNEL", "fused")
    with pytest.raises(ValueError):
        ma._sum_densitymatrix([x, x], maxdim=4)


def test_autocorrelator_applies_its_operator_once(monkeypatch):
    """An equal pair is built and applied once and needs no MPS sum to be
    recognized as equal; a cross pair still takes the check. The moments
    are those of the old path (test_kpm_moments_equal_the_old_path)."""
    calls = []
    orig = pch.Chain._same_mps

    def spy(self, *args, **kwargs):
        calls.append(1)
        return orig(self, *args, **kwargs)
    monkeypatch.setattr(pch.Chain, "_same_mps", spy)
    sc = spinchain.Spin_Chain(["S=1/2"] * 5, itensor_version="python")
    h = 0
    for i in range(4):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    es = np.linspace(-1, 4, 30)
    sc.get_dynamical_correlator(mode="DMRG", submode="KPM", name=(sc.Sz[2], sc.Sz[2]),
                                es=es, delta=0.2)
    assert calls == []
    sc.get_dynamical_correlator(mode="DMRG", submode="KPM", name=(sc.Sz[1], sc.Sz[2]),
                                es=es, delta=0.2)
    assert calls == [1]
