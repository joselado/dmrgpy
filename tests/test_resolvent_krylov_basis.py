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


# The warm start of resolvent_correlator: the solve at z starts from the
# solution at the z before it when Im z has the same sign,
# |z - z_prev| <= |Im z| (resolvent.warm_neighbour) and that solution is
# certified (resolvent.certified), else from b; a warm solve that ends
# uncertified is redone from b.

def _set_warm(version, on):
    if version == 3:
        cppext.get_backend(3).set_resolvent_warm_start(on)
    else:
        from dmrgpy.pyitensor import resolvent
        resolvent.WARM_START = on


def _records(sc, A, B, zs, version, warm, maxdim=16):
    from dmrgpy.multioperatortk import canonical
    adjoint = bool(canonical.is_dagger_pair(A, B))
    _set_warm(version, warm)
    try:
        recs = sc._session.resolvent_correlator(
            sc.hamiltonian.to_terms(), B.to_terms(),
            None if adjoint else A.get_dagger().to_terms(),
            sc.get_gs().cpp_handle, [complex(z) for z in zs], maxdim, 10, 1e-2,
            True, "imag" if adjoint else "complex")
    finally:
        _set_warm(version, True)
    return [dict(r) for r in recs]


VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the compiled v3 extension"))]


@pytest.mark.parametrize("version", VERSIONS)
def test_warm_start_only_between_neighbours(version):
    """z far apart, and the first z of the other sign, start cold: their
    records are those of cold starts to the bit. At cvm_maxm=16, exact on
    8 sites, every solve is certified, so the neighbours start warm."""
    sc = _heisenberg(8, version)
    e0 = sc.gs_energy()
    A, B = sc.Sz[2], sc.Sz[4]  # not an adjoint pair: z+ and z- solves
    zs = [e0 + 0.5 + 0.2j, e0 + 0.6 + 0.2j, e0 + 1.5 + 0.2j,
          e0 + 0.5 - 0.2j, e0 + 0.6 - 0.2j]
    cold = _records(sc, A, B, zs, version, False)
    warm = _records(sc, A, B, zs, version, True)
    for k in (0, 2, 3):  # first, a jump of 0.9 > 0.2, the first z-
        assert warm[k]["G"] == cold[k]["G"]
        assert warm[k]["G_sweeps"] == cold[k]["G_sweeps"]
    for k in (1, 4):  # neighbours: a warm start, the same G within tol
        assert warm[k]["G_sweeps"] != cold[k]["G_sweeps"]
        assert abs(warm[k]["G"] - cold[k]["G"]) <= 1e-3 * abs(cold[k]["G"])


@pytest.mark.parametrize("version", VERSIONS)
def test_uncertified_solves_are_those_of_cold_starts(version):
    """at a bond dimension far too small no solve passes its certificate,
    so no number moves: every record is that of a cold start, to the bit"""
    from dmrgpy.pyitensor import resolvent
    sc = _heisenberg(8, version)
    e0 = sc.gs_energy()
    zs = [e0 + w + 0.2j for w in np.linspace(0.4, 1.2, 9)]
    cold = _records(sc, sc.Sz[3], sc.Sz[3], zs, version, False, maxdim=2)
    warm = _records(sc, sc.Sz[3], sc.Sz[3], zs, version, True, maxdim=2)
    assert not any(resolvent.certified(r, 1e-2) for r in cold)
    for rc, rw in zip(cold, warm):
        assert rw["G_sweeps"] == rc["G_sweeps"]
        assert rw["discarded"] == rc["discarded"]


@pytest.mark.parametrize("version", VERSIONS)
def test_warm_start_on_a_dense_grid_matches_cold_and_ed(version):
    """a grid of spacing delta/5 across the low poles: warm and cold
    agree to a tenth of cvm_weight_tol, and both are the ED curve"""
    sc = _heisenberg(8, version)
    sc.cvm_maxm = 16  # the exact bond dimension of 8 sites
    A = B = sc.Sz[3]
    es = np.linspace(0.2, 1.4, 31)
    _set_warm(version, False)
    try:
        _, cold, rc = _cvm_grid(sc, A, B, es)
    finally:
        _set_warm(version, True)
    _, warm, rw = _cvm_grid(sc, A, B, es)
    _, ref = sc.get_dynamical_correlator(mode="ED", submode="INV",
                                         name=(A, B), es=es, delta=0.2)
    assert np.max(np.abs(warm - cold) / np.abs(cold)) <= 1e-3
    assert np.max(np.abs(warm - ref)) <= 1e-3 * np.max(np.abs(ref))
    assert rw["converged"] == rc["converged"]


def _cvm_grid(sc, A, B, es):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return sc.get_dynamical_correlator(
            submode="CVM_explicit", name=(A, B), es=es, delta=0.2, info=True)


# The residual of the local Lanczos solves is 1e-6 cvm_weight_tol within
# [1e-10, 1e-8] (resolvent.local_tolerance); GMRES keeps 1e-10.

def test_local_tolerance_follows_the_sweep_tolerance():
    from dmrgpy.pyitensor import resolvent
    assert resolvent.local_tolerance(1e-2, True) == 1e-8
    assert resolvent.local_tolerance(1e-7, True) == 1e-10
    assert resolvent.local_tolerance(1e-3, True) == pytest.approx(1e-9)
    assert resolvent.local_tolerance(1e-2, False) == 1e-10


@pytest.mark.parametrize("version", VERSIONS)
def test_local_tolerance_moves_the_weight_below_the_sweep_stop(version,
                                                               monkeypatch):
    """the weights at the default local residual (1e-8 here) and at the
    old 1e-10 differ by far less than the sweep stop of 1e-3"""
    from dmrgpy.pyitensor import resolvent
    sc = _heisenberg(10, version)
    sc.cvm_maxm = 16
    A = B = sc.Sz[4]
    es = np.linspace(0.3, 1.5, 4)
    _, new, rn = _cvm_grid(sc, A, B, es)
    if version == 3:
        ext = cppext.get_backend(3)
        ext.set_resolvent_local_tol(1e-10)
    else:
        monkeypatch.setattr(resolvent, "LOCAL_TOL", 1e-10)
    try:
        _, old, ro = _cvm_grid(sc, A, B, es)
    finally:
        if version == 3:
            ext.set_resolvent_local_tol(1e-8)
    assert np.max(np.abs(new - old) / np.abs(old)) <= 1e-5
    assert sum(rn["matvecs"]) < sum(ro["matvecs"])
