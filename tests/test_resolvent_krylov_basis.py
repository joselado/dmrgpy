"""The local Lanczos solve of submode="CVM_explicit" (implicit.lanczos_fom
on "python", Chain::lanczos_fom on v3) keeps its Krylov basis below a byte
cap and sums the update from it, and past the cap falls back to a second
pass of the recurrence. The two routes do the same operations in the same
order, so they must give the same vector to the bit; these tests force the
fallback and compare.
"""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import implicit


def _problem(n=200, seed=3):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    H = (X + X.conj().T) / 2
    rhs = rng.normal(size=n) + 1j * rng.normal(size=n)
    x0 = 0.1 * (rng.normal(size=n) + 1j * rng.normal(size=n))
    return H, rhs, x0, 0.3 + 1.0j


def _solve(H, rhs, x0, z, cap, monkeypatch):
    monkeypatch.setattr(implicit, "FOM_BASIS_BYTES", cap)
    xp = bk.xp()
    Hd = xp.asarray(H)
    x, res, nmv = implicit.lanczos_fom(lambda v: Hd @ v, z, xp.asarray(rhs),
                                       xp.asarray(x0), tol=1e-10,
                                       maxiter=400)
    return np.asarray(bk.to_host(x)), res, nmv


def _check_routes(monkeypatch):
    H, rhs, x0, z = _problem()
    per = rhs.size * 16
    default = implicit.FOM_BASIS_BYTES
    out = {cap: _solve(H, rhs, x0, z, cap, monkeypatch)
           for cap in (default, 0, 3 * per)}
    xs, res, nmv = out[default]
    for cap in (0, 3 * per):  # no basis at all, and a cap hit mid-run
        assert np.array_equal(out[cap][0], xs)
        assert out[cap][1] == res
    # the stored route saves the second pass: k+1 products against 2k
    k = nmv - 1
    assert out[0][2] == 2 * k
    assert out[3 * per][2] == 2 * k
    assert res <= 1e-10
    assert np.linalg.norm((z * np.eye(len(H)) - H) @ xs - rhs) <= \
        1e-9 * np.linalg.norm(rhs)


def test_stored_basis_and_second_pass_are_bit_identical(monkeypatch):
    _check_routes(monkeypatch)


def test_stored_basis_on_jax(monkeypatch):
    jax = pytest.importorskip("jax", reason="the JAX backend needs jax")
    try:
        (jax.numpy.zeros(4) + 1.0).block_until_ready()
    except Exception as err:  # a device held by another process
        pytest.skip("JAX could not use its device: %s" % str(err)[:200])
    bk.set_backend("jax")
    try:
        _check_routes(monkeypatch)
    finally:
        bk.set_backend("numpy")


def _heisenberg(n, version):
    sc = spinchain.Spin_Chain(["1/2"] * n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + \
            sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    sc.maxm = 20
    sc.gs_energy()
    sc.cvm_maxm = 12
    return sc


def _cvm(sc, A, B):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return sc.get_dynamical_correlator(
            submode="CVM_explicit", name=(A, B),
            es=np.array([0.6, 1.4]), delta=0.2, info=True)


@pytest.mark.parametrize("version", [
    "python",
    pytest.param(3, marks=pytest.mark.skipif(
        not cppext.available(3), reason="needs the compiled v3 extension"))])
def test_cvm_explicit_is_bit_identical_without_the_basis(version, monkeypatch):
    """the whole correlator, an adjoint pair (one solve) and a general one
    (two solves), with the default cap and with no basis at all"""
    sc = _heisenberg(8, version)
    pairs = ((sc.Sz[3], sc.Sz[3]), (sc.Sx[2], sc.Sy[4]))
    ref = [_cvm(sc, A, B) for A, B in pairs]
    if version == 3:
        ext = cppext.get_backend(3)
        old = ext.get_fom_basis_bytes()
        ext.set_fom_basis_bytes(0)
    else:
        monkeypatch.setattr(implicit, "FOM_BASIS_BYTES", 0)
    try:
        new = [_cvm(sc, A, B) for A, B in pairs]
    finally:
        if version == 3:
            ext.set_fom_basis_bytes(old)
    for (_, y0, r0), (_, y1, r1) in zip(ref, new):
        assert np.array_equal(y0, y1)
        assert r0["sweeps"] == r1["sweeps"]
        # the second pass costs about twice the products
        assert sum(r1["matvecs"]) > 1.5 * sum(r0["matvecs"])
