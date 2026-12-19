"""The sketched sums (pyitensor/sketch.py), the overlap matrices of the
filter route (mpsalgebra.overlap_matrix) and the filter route itself on a
device (JAX) against NumPy. The device runs the same sweeps as jitted
kernels on padded bonds, with the same draws and the same truncation, so
the results agree to rounding. JAX on the CPU runs the same kernels when
there is no card."""
import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.pyitensor import sketch

from test_sketched_sum import _dense, _random_terms


@pytest.fixture
def jax_backend():
    pytest.importorskip("jax")
    from dmrgpy.pyitensor import backend as bk
    yield bk
    bk.set_backend("numpy")


def _on_both(bk, f):
    """f(xp) under NumPy and under JAX"""
    out = []
    try:
        for name in ("numpy", "jax"):
            bk.set_backend(name)
            out.append(f(bk.xp()))
    finally:
        bk.set_backend("numpy")
    return out


def _host(a):
    return np.asarray(a)


@pytest.mark.parametrize("complex_,factor", [(False, "host"),
                                             (True, "host"),
                                             (True, "device")])
def test_sums_on_a_device_are_the_numpy_ones(jax_backend, complex_, factor):
    """A sum of two MPO-MPS products and a state, cut by maxdim, cut by
    the cutoff (kept bonds that the padding rounds up), exact from a
    sketch too small at first (the retry at twice the size), and the norms
    of compress_sum_norms, with the QR and the eigh on the host and on the
    device"""
    from dmrgpy.pyitensor import backend
    old = backend.sketch_factor()
    backend.set_sketch_factor(factor)
    try:
        _sums_on_both(jax_backend, complex_)
    finally:
        backend.set_sketch_factor(old)


def _sums_on_both(jax_backend, complex_):
    terms = _random_terms(np.random.default_rng(1), complex_=complex_)

    def f(xp):
        t = [(c, None if w is None else [xp.asarray(a) for a in w],
              [xp.asarray(a) for a in x]) for c, w, x in terms]
        res = []
        for maxdim, cutoff, guess in ((5, 0.0, None), (None, 1e-3, None),
                                      (None, 0.0, 2)):
            out = sketch.compress_sum(t, maxdim, cutoff,
                                      np.random.default_rng(3), guess=guess,
                                      xp=xp)
            res.append(_dense([_host(a) for a in out]))
        res.append(sketch.compress_sum_norms(
            t, [[1.0, 2.0, -0.5], [0.3j, 1.0, 1.0]], 5, 0.0, seed=4, xp=xp))
        return res
    a, b = _on_both(jax_backend, f)
    for u, v in zip(a, b):
        assert np.max(np.abs(u - v)) < 1e-12 * np.max(np.abs(u))


def test_products_on_a_device_are_the_numpy_ones(jax_backend):
    """compress_product, whose state has a pair leg the MPO does not touch"""
    rng = np.random.default_rng(5)
    n, d = 6, 2

    def mpo(b):
        b = [1] + [b] * (n - 1) + [1]
        return [rng.standard_normal((b[j], d, d, b[j + 1]))
                for j in range(n)]
    w1, w2 = mpo(3), mpo(2)

    def f(xp):
        out = sketch.compress_product([xp.asarray(a) for a in w2],
                                      [xp.asarray(a) for a in w1], 5, 0.0,
                                      np.random.default_rng(7), xp=xp)
        return _dense([_host(t).reshape(t.shape[0], -1, t.shape[3])
                       for t in out])
    a, b = _on_both(jax_backend, f)
    assert np.max(np.abs(a - b)) < 1e-12 * np.max(np.abs(a))


def _heisenberg(n, gamma=0.3):
    """The Heisenberg chain with an imaginary field gamma on site 0"""
    ch = spinchain.Spin_Chain([2] * n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + ch.Sx[i] * ch.Sx[i + 1] + ch.Sy[i] * ch.Sy[i + 1] \
            + ch.Sz[i] * ch.Sz[i + 1]
    h = h + 1j * gamma * ch.Sz[0]
    ch.set_hamiltonian(h)
    return ch, h


@pytest.mark.parametrize("scan", [True, False])
def test_overlap_matrices_on_a_device_are_the_numpy_ones(jax_backend,
                                                         monkeypatch, scan):
    """<b|k>, <b|H|k> and <H b|H k> of states of different bond dimension,
    which the device stacks on padded bonds, by the scan over the sites and
    by the kernel per site"""
    from dmrgpy.pyitensor import mpsalgebra
    from dmrgpy.pyitensor.mpsalgebra import (overlap_matrix,
                                             overlap_mpo_arrays, randomMPS)
    monkeypatch.setattr(mpsalgebra, "OVERLAP_SCAN", scan)

    def f(xp):
        ch, h = _heisenberg(6, gamma=0.0)
        ch.gs_energy()          # builds the session
        s = ch._session
        H = s._mpo(h.to_terms())
        xs = [randomMPS(s.sites, 3 + i, rng=np.random.default_rng(i))
              for i in range(3)]
        W = overlap_mpo_arrays(H, xs[0])
        return [overlap_matrix(xs, xs), overlap_matrix(xs[:2], xs),
                overlap_matrix(xs, xs, W),
                overlap_matrix(xs, xs, W, square=True),
                overlap_matrix(xs[1:], xs, W, square=True)]
    a, b = _on_both(jax_backend, f)
    for u, v in zip(a, b):
        assert np.max(np.abs(u - v)) < 1e-12 * np.max(np.abs(u))


def test_the_filter_on_a_device_gives_the_numpy_level(jax_backend):
    """The whole filter route, gs_energy() with nh_gs_method="filter", on
    8 sites: the same passes and the same level"""
    def f(xp):
        np.random.seed(0)
        ch, _ = _heisenberg(8)
        ch.maxm = 12
        ch.nh_gs_method = "filter"
        e = complex(ch.gs_energy())
        return e, ch._nh_filter_info.get("right_passes")
    (ea, pa), (eb, pb) = _on_both(jax_backend, f)
    assert pa == pb
    assert abs(ea - eb) < 1e-10 * max(1.0, abs(ea))
