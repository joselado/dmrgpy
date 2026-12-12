"""Two speedups of TASK (2026-12-13).

(1) The fused apply of P H P (TangentSpace._apply_many_fused) runs every
product as a matmul on views, with the environments laid out once per
operator (TangentSpace._fixed_left), instead of tensordot calls that
copied a transposed operand at every site. Only the memory traffic
changes: the apply is the unfused one and the tensordot form of before
(kept here verbatim) to rounding, and a block Krylov space has the same
Ritz values.

(2) nrgmps.task_inputs hands TASK the state of a "python" head in a real
gauge (nrgmps._task_state, the rule of Export), so the Krylov run of a
real H is in float64; the dense sector solve of "python" returns its
state in a complex gauge. The curve is that of the complex-gauge state,
and a v3 head, real already, is handed over as it is, to the bit."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps
from dmrgpy.pyitensor import backend, task

from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson
from test_task_batched_spectrum import _one_site_mpo, _tensors

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def _rel(a, b):
    return np.max(np.abs(a - b)) / np.max(np.abs(b))


# ------------------------------------------------- (1) the fused apply

def _old_fused(ts, op, T):
    """_apply_many_fused and the operands of _fixed_left as they were
    before the matmul layouts (HEAD 11de86a7), verbatim but for the cache."""
    Ws, LE, RE = op
    L, As, Bs = ts.L, ts.As, ts.Bs
    xp = np
    layout = np.ascontiguousarray
    FX = []
    for l in range(L - 1):
        X = xp.tensordot(LE[l], As[l], axes=(2, 0))  # a w s z
        X = xp.tensordot(X, Ws[l], axes=([1, 2], [0, 2]))  # a z t y
        FX.append(layout(X.transpose(0, 2, 1, 3)))  # a t z y
    RE1 = [None, None] + [layout(R.transpose(2, 0, 1)) for R in RE[2:]]  # z x y
    Rc = [None] * (L + 1)
    for l in range(L - 1, 0, -1):
        X = xp.tensordot(T[l], RE1[l + 1], axes=(3, 0))  # n b s x y
        if l < L - 1:
            X = X + xp.tensordot(As[l], Rc[l + 1],
                                 axes=(2, 3)).transpose(2, 0, 1, 3, 4)
        X = xp.tensordot(X, Ws[l], axes=([2, 4], [2, 3]))  # n b x w t
        X = xp.tensordot(Bs[l].conj(), X, axes=([1, 2], [4, 2]))  # a n b w
        Rc[l] = X.transpose(1, 0, 3, 2)  # n a w b
    out, Lc = [], None
    for l in range(L):
        X = xp.tensordot(LE[l], T[l], axes=(2, 1))  # a w n s z
        if l > 0:
            X = X + xp.tensordot(Lc, Bs[l],
                                 axes=(3, 0)).transpose(1, 2, 0, 3, 4)
        Z = xp.tensordot(X, Ws[l], axes=([1, 3], [0, 2]))  # a n z t y
        del X
        y = xp.tensordot(Z, RE[l + 1],
                         axes=([2, 4], [2, 1])).transpose(1, 0, 2, 3)  # n a t x
        if l < L - 1:
            y = y + xp.tensordot(FX[l], Rc[l + 1],
                                 axes=([2, 3], [3, 2])).transpose(2, 0, 1, 3)
            Lc = xp.tensordot(As[l].conj(), Z,
                              axes=([0, 1], [0, 3])).transpose(1, 0, 3, 2)  # n x y z
        del Z
        Rc[l + 1] = None
        out.append(task._proj_left_many(y, As[l]))
    return out


def _vectors(ts, rand, n, cplx=False):
    V = []
    for _ in range(n):
        v = rand(ts.flat_size())
        if cplx:
            v = v + 1j * rand(ts.flat_size())
        V.append(ts.flat(ts.gauge(ts.unflat(v))))
    return np.array(V)


@pytest.mark.parametrize("kind", ["real", "complex", "real space, complex vectors"])
@pytest.mark.parametrize("n", [1, 3])
def test_the_matmul_apply_is_the_unfused_and_the_old_one(kind, n):
    """Random tensors: the new fused apply against the unfused route and
    the tensordot form of before, to 1e-12, for an operator, for H and
    for the operator again (the layouts follow the operator). The third
    case is complex vectors on a real tangent space."""
    rand, Ms, Ws = _tensors(60, real=kind != "complex")
    ts = task.TangentSpace(Ms, Ws)
    op = ts.operator(_one_site_mpo(rand(3, 3), 2))
    V = _vectors(ts, rand, n, cplx=kind == "real space, complex vectors")
    for o in (op, (ts.Ws, ts.LH, ts.RH), op):
        T = ts.unflat_many(V)
        new = ts.flat_many(ts._apply_many_fused(o, T))
        unf = ts.flat_many(ts._apply_many_unfused(o, T))
        old = ts.flat_many(_old_fused(ts, o, T))
        assert new.shape == unf.shape == old.shape
        assert _rel(new, unf) < 1e-12
        assert _rel(new, old) < 1e-12
        # the input stack is not written into
        assert np.array_equal(ts.flat_many(T), V)


def test_a_block_krylov_space_has_the_ritz_values_of_the_old_apply(
        monkeypatch):
    """Three starts, ten blocks, before the Ritz pairs converge: the same
    number of vectors and the same Ritz values to 1e-12 with the new apply
    and with the tensordot form of before patched in."""
    rand, Ms, Ws = _tensors(61, real=True)
    ts = task.TangentSpace(Ms, Ws)
    starts = [ts.gauge(ts.unflat(rand(ts.flat_size()))) for _ in range(3)]
    _, n_new, Hq_new = task.block_krylov(ts, starts, 10)
    monkeypatch.setattr(task.TangentSpace, "_apply_many_fused",
                        lambda self, op, T: _old_fused(self, op, T))
    _, n_old, Hq_old = task.block_krylov(ts, starts, 10)
    assert n_new == n_old
    w_new, w_old = np.linalg.eigvalsh(Hq_new), np.linalg.eigvalsh(Hq_old)
    assert np.max(np.abs(w_new - w_old)) < 1e-12 * np.max(np.abs(w_old))


@pytest.mark.parametrize("real", [True, False])
def test_the_matmul_apply_on_jax_is_the_unfused_one(real):
    """Under JAX (immutable arrays, no in-place sums) the fused apply is
    the unfused one on the same tangent space, to 1e-12. The comparison
    stays inside one backend, since two QR implementations give two
    gauges of the tangent space."""
    jax = pytest.importorskip("jax", reason="needs jax")
    try:
        jax.devices()
        (jax.numpy.zeros(4) + 1.0).block_until_ready()
    except Exception as err:  # a device held by another process
        pytest.skip("JAX could not use its device: %s" % err)
    try:
        backend.set_backend("jax")
        rand, Ms, Ws = _tensors(62, real=real)
        ts = task.TangentSpace(Ms, Ws)
        V = backend.xp().asarray(_vectors(ts, rand, 2))
        op = (ts.Ws, ts.LH, ts.RH)
        new = ts.flat_many(ts._apply_many_fused(op, ts.unflat_many(V)))
        unf = ts.flat_many(ts._apply_many_unfused(op, ts.unflat_many(V)))
        new, unf = np.asarray(backend.to_host(new)), np.asarray(
            backend.to_host(unf))
    finally:
        backend.set_backend("numpy")
    assert _rel(new, unf) < 1e-12


# ------------------------------------------------- (2) the real gauge

def _head(version, maxm=32, nh=3, nf=5, mu=0.12):
    """The dimer of test_impurity_cluster_nrg on nh Wilson sites, both
    orbitals coupled, solved in the sector Nf = nf (at maxm 32 not
    truncated: the largest bond is 16)."""
    eps, t = wilson(nh)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [0.6, 0.8], TD, eps, t, mu=mu,
                                          itensor_version=version, maxm=maxm)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        c, _ = nrgclustermps.sector_state(fc, nf)
    return c


def _curve(p, b=0.05):
    es = np.linspace(-1.5, 1.5, 601)
    z = es[:, None] + 1j * b
    return -np.imag(np.sum(p["weight"][None, :]
                           / (z - p["omega"][None, :]), axis=1))


def test_a_python_head_runs_task_in_reals_with_the_same_curve():
    """The state of the "python" sector solve is complex (its gauge), the
    inputs of TASK are real, the tangent space is float64, and the curve
    is that of the complex-gauge state to 1e-5 of its peak. The Krylov
    space is exhausted, so both curves are exact for their state."""
    from dmrgpy.pyitensor.chain import _mps_arrays_lpr
    c = _head("python")
    ops = [c.Cdagup[c.orbital_pos[0]]]
    x = nrgmps.task_inputs(c, ops, compress_h=True)
    raw = [np.asarray(M) for M in _mps_arrays_lpr(c._session.wf0)]
    assert max(float(np.max(np.abs(M.imag))) for M in raw) > 1e-6
    assert all(M.dtype == np.float64 for M in x["Ms"])
    assert [M.shape[1] for M in x["Ms"]] == [M.shape[1] for M in raw]
    ts = task.TangentSpace(x["Ms"], x["Ws"])
    assert ts.As[0].dtype == np.float64
    assert all(W.dtype == np.float64 for W in ts.Ws)
    real = nrgmps.task_poles_from_inputs(x, nkry=60)
    cplx = nrgmps.task_poles_from_inputs(dict(x, Ms=raw), nkry=60)
    assert real["e0"] == pytest.approx(cplx["e0"], abs=1e-10)
    a, b = _curve(real), _curve(cplx)
    assert np.max(np.abs(a - b)) < 1e-5 * np.max(np.abs(b))


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not compiled")
def test_a_v3_head_is_handed_to_task_as_it_is():
    """v3 sweeps in reals: the state goes to TASK unchanged, to the bit
    and in type."""
    c = _head(3)
    ops = [c.Cdagup[c.orbital_pos[0]]]
    x = nrgmps.task_inputs(c, ops, compress_h=True)
    s = c._session
    raw = [np.asarray(backend.to_host(M))
           for M in s.mps_site_arrays(s.gs_wavefunction())]
    assert len(x["Ms"]) == len(raw)
    for M, R in zip(x["Ms"], raw):
        assert M.dtype == R.dtype and np.array_equal(M, R)


def test_a_state_that_is_not_real_up_to_a_phase_is_kept_complex():
    """real_export refuses a state that is not real up to a phase, and
    _task_state then keeps the complex arrays as they are."""
    rng = np.random.default_rng(63)
    dims = [1, 2, 4, 2, 1]
    Ms = [rng.normal(size=(dims[l], 2, dims[l + 1]))
          + 1j * rng.normal(size=(dims[l], 2, dims[l + 1])) for l in range(4)]

    class NoRecord:  # no sweep record: truncation_weight is 0
        pass

    Ws = _tensors(5, real=True)[2]
    out = nrgmps._task_state(NoRecord(), Ms, Ws)
    assert all(o is M for o, M in zip(out, Ms))


def _real_state_in_a_phase(seed):
    rng = np.random.default_rng(seed)
    dims = [1, 2, 4, 2, 1]
    Ms = [rng.normal(size=(dims[l], 2, dims[l + 1])) for l in range(4)]
    Ms[1] = Ms[1] * np.exp(0.7j)  # real up to a global phase
    return rng, Ms


def test_a_complex_h_keeps_its_complex_state(monkeypatch):
    """The ground state of a complex H is not real: with an MPO that is
    not real, the arrays go to TASK as they are, even when their real
    gauge would drop nothing."""
    rng, Ms = _real_state_in_a_phase(64)
    Ws = _tensors(5, real=True)[2]
    out = nrgmps._task_state(None, Ms, Ws)
    assert all(not np.iscomplexobj(np.asarray(o)) for o in out)
    monkeypatch.setattr(task, "real_mpo", lambda W, tol=1e-12: None)
    out = nrgmps._task_state(None, Ms, Ws)
    assert all(o is M for o, M in zip(out, Ms))


def test_a_real_gauge_that_drops_weight_is_not_taken():
    """A state whose real part drops more than TASK_REAL_DROP of the
    weight (a truncated "python" head) keeps its complex arrays, since
    the e0 guard of TASK reads the energy of the state at 1e-7 and the
    real part moves it by about the dropped weight times the bandwidth."""
    rng, Ms = _real_state_in_a_phase(65)
    Ms[2] = Ms[2] + 1e-2j * rng.normal(size=Ms[2].shape)  # residual above REAL_TOL
    Ws = _tensors(5, real=True)[2]
    out = nrgmps._task_state(None, Ms, Ws)
    assert all(o is M for o, M in zip(out, Ms))
