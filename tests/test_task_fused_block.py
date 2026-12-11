"""The fused application of P H P and the block projection of the TASK
Krylov basis (pyitensor/task.py, FUSED_APPLY and BLOCK_ORTHOGONALIZATION,
2026-12-11). Both change only the order of the sums, so they must give
the numbers of the routes they replace, which stay in the code as the
reference: the unfused apply to rounding, and the Krylov space to
rounding where it is not yet sensitive to it. Once Ritz pairs converge,
the next Krylov vectors are set by what rounding leaves of the residual
(kondo.md, TASK speedups rule 3), so on a real head the comparison is on
an exhausted space, where every pole is exact, or on the low moments of
the spectrum, which the first blocks fix."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps
from dmrgpy.pyitensor import backend, task

from test_impurity_cluster_nrg import CLUSTERS, resolvent
from test_nrgclustermps import TD, hcluster, wilson
from test_task_batched_spectrum import _one_site_mpo, _tensors

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled"))]


@pytest.fixture
def routes(monkeypatch):
    """run(f) -> (f() on the old routes, f() on the new ones)."""
    def run(f):
        monkeypatch.setattr(task, "FUSED_APPLY", False)
        monkeypatch.setattr(task, "BLOCK_ORTHOGONALIZATION", False)
        old = f()
        monkeypatch.setattr(task, "FUSED_APPLY", True)
        monkeypatch.setattr(task, "BLOCK_ORTHOGONALIZATION", True)
        new = f()
        return old, new
    return run


def _rel(a, b):
    return np.max(np.abs(a - b)) / np.max(np.abs(b))


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("n", [1, 5])
def test_the_fused_apply_is_the_unfused_one(real, n):
    rand, Ms, Ws = _tensors(30, real=real)
    ts = task.TangentSpace(Ms, Ws)
    op = ts.operator(_one_site_mpo(rand(3, 3), 2))
    V = np.array([ts.flat(ts.gauge(ts.unflat(rand(ts.flat_size()))))
                  for _ in range(n)])
    for o in (op, (ts.Ws, ts.LH, ts.RH), op):  # the fixed part follows o
        old = ts.flat_many(ts._apply_many_unfused(o, ts.unflat_many(V)))
        new = ts.flat_many(ts._apply_many_fused(o, ts.unflat_many(V)))
        assert _rel(new, old) < 1e-13


def test_the_fixed_part_is_rebuilt_after_an_expansion():
    """expand() replaces the isometries and the environments of H, so the
    LE A W kept for H before it must not serve after it."""
    rand, Ms, Ws = _tensors(31, real=True)
    ts = task.TangentSpace(Ms, Ws)
    V = np.array([ts.flat(ts.gauge(ts.unflat(rand(ts.flat_size()))))
                  for _ in range(2)])
    ts.apply_h_many(ts.unflat_many(V))  # fills the fixed part of H
    added = ts.expand(2, [_one_site_mpo(rand(3, 3), 3)])
    assert sum(added) > 0
    V = np.array([ts.flat(ts.gauge(ts.unflat(rand(ts.flat_size()))))
                  for _ in range(2)])
    op = (ts.Ws, ts.LH, ts.RH)
    old = ts.flat_many(ts._apply_many_unfused(op, ts.unflat_many(V)))
    new = ts.flat_many(ts._apply_many_fused(op, ts.unflat_many(V)))
    assert _rel(new, old) < 1e-13


@pytest.mark.parametrize("store_complex", [False, True])
@pytest.mark.parametrize("w_complex", [False, True])
@pytest.mark.parametrize("count", [0, 3, 7])
def test_project_rows_many_is_project_rows_row_by_row(store_complex,
                                                      w_complex, count):
    rng = np.random.default_rng(32)

    def rand(*shape, cplx):
        x = rng.normal(size=shape)
        return x + 1j * rng.normal(size=shape) if cplx else x

    Q, _ = np.linalg.qr(rand(50, 9, cplx=store_complex))
    store = np.ascontiguousarray(Q.T)  # 9 orthonormal rows
    W = rand(4, 50, cplx=w_complex)
    C, R = backend.project_rows_many(store, W, count)
    assert C.shape == (4, count)
    for k in range(4):
        c, r = backend.project_rows(store, W[k], count)
        assert np.max(np.abs(C[k] - c[:count]), initial=0.0) < 1e-13
        assert np.max(np.abs(R[k] - r)) < 1e-13 * np.max(np.abs(W[k]))


def _starts(seed, real, k=3):
    rand, Ms, Ws = _tensors(seed, real=real)
    ts = task.TangentSpace(Ms, Ws)
    return ts, [ts.gauge(ts.unflat(rand(ts.flat_size()))) for _ in range(k)]


@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("nkry", [1, 4, 40])
@pytest.mark.parametrize("residual", [True, False])
def test_the_block_krylov_space_is_the_old_one(routes, real, nkry, residual):
    """Random tensors, a space of dimension 566, three starts: the same
    number of vectors, the same projected H to rounding, and the same
    residual Gram matrix."""
    ts, starts = _starts(33, real)
    old, new = routes(lambda: task.block_krylov(ts, starts, nkry,
                                                residual=residual))
    assert new[1] == old[1]
    scale = np.max(np.abs(old[2]))
    assert np.allclose(np.linalg.eigvalsh(new[2]), np.linalg.eigvalsh(old[2]),
                       rtol=0, atol=1e-12 * scale)
    if nkry < 40:
        assert np.max(np.abs(new[2] - old[2])) < 1e-12 * scale
    if residual:
        assert new[3][0] == old[3][0]
        R0, R1 = old[3][1], new[3][1]
        assert R0.shape == R1.shape
        if R0.size:
            assert np.max(np.abs(R1 - R0)) < 1e-10 * np.max(np.abs(R0))


def test_a_candidate_that_cancels_in_its_block_keeps_the_basis_orthonormal(
        monkeypatch):
    """Starts v, v + 1e-6 u and v: the second loses all but 1e-6 of its
    norm to the first inside the block, so it takes the two full passes
    again (INTRA_BLOCK_REDO) and is kept; the third is the first again
    and is dropped. The basis stays orthonormal and in the gauge."""
    rand, Ms, Ws = _tensors(34, real=True)
    ts = task.TangentSpace(Ms, Ws)
    v, u = (ts.gauge(ts.unflat(rand(ts.flat_size()))) for _ in range(2))
    nv = ts.norm(v)
    starts = [v, [x + 1e-6 * nv / ts.norm(u) * y for x, y in zip(v, u)], v]
    calls = []
    project_rows = backend.project_rows

    def spy(*a):
        calls.append(a[2])
        return project_rows(*a)

    monkeypatch.setattr(backend, "project_rows", spy)
    store, n, Hq = task.block_krylov(ts, starts, 3)
    assert calls  # the redo ran
    Q = store[:n]
    assert np.max(np.abs(Q @ Q.conj().T - np.eye(n))) < 1e-12
    assert np.max(np.abs(ts.gauge_many(Q) - Q)) < 1e-12
    # two independent starts: blocks of two
    assert n == 2 * 4


def _head(version, nh, maxm, nf, mu, nsweeps=None):
    eps, t = wilson(nh)
    kw = {} if nsweeps is None else dict(nsweeps=nsweeps)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=mu,
                                          itensor_version=version, maxm=maxm,
                                          **kw)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        c, _ = nrgclustermps.sector_state(fc, nf)
    return c


@pytest.mark.parametrize("version", VERSIONS)
def test_the_poles_of_an_exact_head_are_the_old_ones(routes, version):
    """The exact head of test_task_on_an_exact_head_is_the_exact_route
    (the dimer on 3 Wilson sites at maxm 64): its Krylov space is
    exhausted at nkry 60, so every pole is a pole of the chain and the
    two routes agree to rounding, through nrgmps.task_poles as
    tip_task_poles calls it (one spin per space)."""
    c = _head(version, 3, 64, 5, 0.12)
    s = c.orbital_pos[0]
    for op in (c.Cdagup[s], c.Cdagdn[s]):
        old, new = routes(lambda: nrgmps.task_poles(c, [op], nkry=60))
        ref = resolvent(old["omega"], old["weight"])
        got = resolvent(new["omega"], new["weight"])
        assert np.max(np.abs(got - ref)) < 1e-10 * np.max(np.abs(ref))
        assert np.sum(new["weight"]) == pytest.approx(np.sum(old["weight"]),
                                                      abs=1e-12)
        assert new["e0"] == pytest.approx(old["e0"], abs=1e-13)


@pytest.mark.parametrize("version", VERSIONS)
def test_the_moments_of_a_truncated_head_are_the_old_ones(routes, version):
    """The truncated head of test_basis_change_of_a_truncated_head_warns_
    naming_maxm (the dimer on 5 Wilson sites at maxm 24, mu = 0.3, Nf = 7,
    whose exact state needs 64) at nkry 20, far from exhausted: the
    moments sum_a w_a omega_a^k for k up to 5 come from the first three
    blocks, which rounding does not move, and they agree to 1e-10 of
    sum_a |w_a| |omega_a|^k."""
    np.random.seed(0)
    c = _head(version, 5, 24, 7, 0.3, nsweeps=10)
    s = c.orbital_pos[0]
    old, new = routes(lambda: nrgmps.task_poles(c, [c.Cdagup[s]], nkry=20))
    assert new["dimension"] == old["dimension"]
    for k in range(6):
        mo = np.sum(old["weight"] * old["omega"] ** k)
        mn = np.sum(new["weight"] * new["omega"] ** k)
        scale = np.sum(np.abs(old["weight"]) * np.abs(old["omega"]) ** k)
        assert abs(mn - mo) < 1e-10 * scale, k
