"""The stop of the TASK Krylov space defined by its caller
(task.block_krylov(stop=), nrgmps.task_poles(stop=)), the compressed H
of task_poles (compress_h=True), the operands of the fused apply laid out
once per operator (TangentSpace._fixed_left) and the batch size counted
at the size of the type of the run (2026-12-12).

The Krylov bases are nested, so the poles of every smaller number of
blocks are those of the leading block of the projected matrix, and the
residual of a Ritz vector of the leading m vectors is read off the rows
of the next block. A stop is then the run with nkry equal to the blocks
built, to the bit, and no stop is the run of before, to the bit."""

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


def _starts(seed, real, k=3):
    rand, Ms, Ws = _tensors(seed, real=real)
    ts = task.TangentSpace(Ms, Ws)
    return ts, [ts.gauge(ts.unflat(rand(ts.flat_size()))) for _ in range(k)]


def _same(a, b):
    """Equal to the bit, entry by entry and in shape."""
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and np.array_equal(a, b)


def _same_krylov(r, s):
    assert r[1] == s[1]
    assert _same(r[0][:r[1]], s[0][:s[1]])
    assert _same(r[2], s[2])
    if len(r) == 4:
        assert r[3][0] == s[3][0] and _same(r[3][1], s[3][1])


def _head(version, nh=3, nf=5, mu=0.12, maxm=64):
    """The dimer of test_impurity_cluster_nrg on nh Wilson sites, both
    orbitals coupled, solved in the sector Nf = nf."""
    eps, t = wilson(nh)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [0.6, 0.8], TD, eps, t, mu=mu,
                                          itensor_version=version, maxm=maxm)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        c, _ = nrgclustermps.sector_state(fc, nf)
    return c


def _old_task_poles(c, creators, nkry):
    """nrgmps.task_poles as it was before the stop (2026-12-11): a run
    with residual=False, the poles read off the whole Hq."""
    Xd = list(creators)
    X = [x.get_dagger() for x in Xd]
    Ms, Ws, Wo = nrgmps._session_arrays(c, Xd + X)
    ts = task.TangentSpace(Ms, Ws)
    starts = [ts.project_operator(task.compress_mpo(W)) for W in Wo]
    store, n, Hq = task.block_krylov(ts, starts, int(nkry))
    ws, V = np.linalg.eigh(Hq)
    Vh = V.conj().T
    om, wt = [], []
    for k, b in enumerate(starts):
        amp = Vh @ backend.to_host(backend.row_overlaps(store, ts.flat(b),
                                                        n))[:n]
        sign = 1.0 if k < len(Xd) else -1.0
        om.append(sign*ws)
        wt.append(np.abs(amp)**2)
    return np.concatenate(om), np.concatenate(wt), n, float(ts.e0)


# ---------------------------------------------------------------- (a) no stop

@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("residual", [True, False])
def test_a_stop_that_never_fires_is_the_run_without_a_stop(real, residual):
    """A check reads the columns of its block and hands them over, and
    add() writes them again from its projection pass: the run with checks
    at every block is the run without them, to the bit."""
    ts, starts = _starts(41, real)
    seen = []

    def never(count, Hq, bounds):
        seen.append(count)
        return False
    ref = task.block_krylov(ts, starts, 9, residual=residual)
    got = task.block_krylov(ts, starts, 9, residual=residual, stop=never,
                            every=1)
    _same_krylov(ref, got)
    assert len(seen) == 8  # the blocks 1 to nkry - 1


@pytest.mark.parametrize("version", VERSIONS)
def test_task_poles_without_a_stop_are_the_old_ones(version):
    """task_poles(stop=None) reads its residual off the residual passes of
    the last block, which give the same columns of Hq as the products of
    the run without a residual when the block is applied in one stack
    (the case here; in stacks of one vector the two products differ by
    rounding, 3e-15 measured): the poles of before, to the bit."""
    c = _head(version)
    s = c.orbital_pos[1]
    ops = [c.Cdagup[s]]
    om, wt, n, e0 = _old_task_poles(c, ops, 20)
    p = nrgmps.task_poles(c, ops, nkry=20)
    assert _same(p["omega"], om) and _same(p["weight"], wt)
    assert p["dimension"] == n and p["e0"] == e0
    assert p["blocks"] == 20 and p["stopped"] is False
    assert p["residual"].shape == p["omega"].shape


# ------------------------------------------------------- (b) a stop is a run

@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("residual", [True, False])
def test_a_stop_is_the_run_with_that_many_blocks(real, residual):
    ts, starts = _starts(42, real)
    calls = []

    def first(count, Hq, bounds):
        calls.append((count, Hq.copy(), list(bounds)))
        return True
    ref = task.block_krylov(ts, starts, 3, residual=residual)
    ends = []
    got = task.block_krylov(ts, starts, 40, residual=residual, stop=first,
                            every=3, bounds=ends)
    _same_krylov(ref, got)
    count, Hq, bounds = calls[0]
    assert len(calls) == 1 and count == ref[1] and bounds == ends
    assert len(bounds) == 4 and bounds[-1] == count
    if not residual:  # with it, ref reads its last columns from the passes
        assert _same(Hq, ref[2])


@pytest.mark.parametrize("version", VERSIONS)
def test_task_poles_stopped_at_the_first_check(version):
    """A stop that returns True at the first check (block 5) ends the run
    there: the dict is that of nkry = 5 to the bit, and the p the stop
    saw is that of nkry = 4, the poles to rounding (the overlaps of the
    starts are read on more rows) and the residuals to the drop of the
    breakdown."""
    c = _head(version)
    s = c.orbital_pos[1]
    ops = [c.Cdagup[s]]
    seen = []

    def first(p):
        seen.append(p)
        return True
    p = nrgmps.task_poles(c, ops, nkry=40, stop=first)
    five = nrgmps.task_poles(c, ops, nkry=5)
    four = nrgmps.task_poles(c, ops, nkry=4)
    assert len(seen) == 1 and p["stopped"] is True and five["stopped"] is False
    for key in ("omega", "weight", "residual"):
        assert _same(p[key], five[key])
    assert p["blocks"] == five["blocks"] == 5
    assert p["dimension"] == five["dimension"]
    q = seen[0]
    assert q["blocks"] == 4 and q["dimension"] == four["dimension"]
    assert q["stopped"] is False and q["sum_rule"] == four["sum_rule"]
    assert np.max(np.abs(q["omega"] - four["omega"])) < 1e-14
    assert np.max(np.abs(q["weight"] - four["weight"])) < 1e-14
    assert np.max(np.abs(q["residual"] - four["residual"])) < 1e-10
    assert np.max(four["residual"]) > 1e-3  # not exhausted


def test_every_check_sees_a_larger_space():
    """With every=2 the stop sees blocks 1, 3, 5, ... and the dimension
    grows; a stop that never returns True gives the run without one."""
    c = _head("python")
    ops = [c.Cdagup[c.orbital_pos[0]]]
    seen = []
    p = nrgmps.task_poles(c, ops, nkry=9, every=2,
                          stop=lambda q: seen.append(q) and False)
    ref = nrgmps.task_poles(c, ops, nkry=9)
    assert [q["blocks"] for q in seen] == [1, 3, 5, 7]
    assert all(a["dimension"] < b["dimension"] for a, b in zip(seen, seen[1:]))
    for key in ("omega", "weight", "residual", "dimension", "blocks"):
        assert _same(p[key], ref[key])
    assert p["stopped"] is False
    with pytest.raises(ValueError, match="every"):
        nrgmps.task_poles(c, ops, nkry=9, every=0, stop=lambda q: False)


# ------------------------------------------------------------ (c) residuals

def _direct_residuals(ts, store, m, Hq):
    """||(P(H-E0)P - w)|u>|| of every Ritz vector of Hq[:m, :m], built as
    a tangent vector and applied."""
    ws, V = np.linalg.eigh(Hq[:m, :m])
    out = []
    for k in range(m):
        u = task.ritz_vector((ts, store, m), V[:, k])
        r = [a - ws[k]*b for a, b in zip(ts.apply_h(u), u)]
        out.append(ts.norm(r))
    return np.array(out)


@pytest.mark.parametrize("version", VERSIONS)
def test_the_residuals_of_a_check_are_those_of_the_ritz_vectors(
        version, monkeypatch):
    """The residuals a check hands to stop() (from the rows of the next
    block of Hq) and those of the end of a run (from the remainders of
    its last block) are the norms of P(H-E0)P - w on the Ritz vectors,
    built and applied, to 1e-10."""
    c = _head(version)
    ops = [c.Cdagup[c.orbital_pos[1]]]
    kept = {}
    block_krylov, tangent = task.block_krylov, task.TangentSpace

    def spy_space(*a, **kw):
        kept["ts"] = tangent(*a, **kw)
        return kept["ts"]

    def spy_krylov(*a, **kw):
        kept["run"] = block_krylov(*a, **kw)
        return kept["run"]
    monkeypatch.setattr(task, "TangentSpace", spy_space)
    monkeypatch.setattr(task, "block_krylov", spy_krylov)
    seen = []
    p = nrgmps.task_poles(c, ops, nkry=40, every=4,
                          stop=lambda q: seen.append(q) or True)
    ts, (store, n, Hq, _) = kept["ts"], kept["run"]
    q = seen[0]
    m = q["dimension"]
    direct = _direct_residuals(ts, store, m, Hq)
    assert np.max(np.abs(q["residual"][:m] - direct)) < 1e-10
    assert np.max(direct) > 1e-3
    direct = _direct_residuals(ts, store, n, Hq)
    assert np.max(np.abs(p["residual"][:n] - direct)) < 1e-10
    # one entry per pole, the same for the electron and the hole pole
    assert _same(p["residual"][:n], p["residual"][n:])


# ---------------------------------------------------------- (d) compress_h

@pytest.mark.skipif(not cppext.available(3), reason="needs the v3 extension")
def test_compress_h_gives_the_same_poles_with_smaller_bonds(monkeypatch):
    """The v3 svdMPO of the spinful head keeps a channel more than the
    operator needs on every inner bond (12, 7, 7, 6 where 11, 6, 6, 5 is
    exact); compressed, the arrays stay real and the poles are the same.
    nkry = 6 is far from exhausted and before the Ritz pairs converge, so
    the two Krylov spaces agree to rounding."""
    c = _head(3)
    ops = [c.Cdagup[c.orbital_pos[1]]]
    _, Ws, _ = nrgmps._session_arrays(c, ops)
    Wc = task.compress_mpo(task.real_if_exact(Ws))
    raw = [W.shape[3] for W in Ws[:-1]]
    small = [W.shape[3] for W in Wc[:-1]]
    assert all(a <= b for a, b in zip(small, raw)) and sum(small) < sum(raw)
    spaces = []
    tangent = task.TangentSpace

    def spy(*a, **kw):
        spaces.append(tangent(*a, **kw))
        return spaces[-1]
    monkeypatch.setattr(task, "TangentSpace", spy)
    ref = nrgmps.task_poles(c, ops, nkry=6)
    got = nrgmps.task_poles(c, ops, nkry=6, compress_h=True)
    assert all(not np.iscomplexobj(W) for W in spaces[-1].Ws)
    assert [W.shape[3] for W in spaces[-1].Ws[:-1]] == small
    assert got["dimension"] == ref["dimension"]
    a = resolvent(ref["omega"], ref["weight"])
    b = resolvent(got["omega"], got["weight"])
    assert np.max(np.abs(a - b)) < 1e-10*np.max(np.abs(a))
    assert np.max(np.abs(np.sort(ref["omega"]) - np.sort(got["omega"]))) < 1e-10
    assert got["e0"] == pytest.approx(ref["e0"], abs=1e-12)


def test_compress_h_leaves_an_exact_python_mpo_as_it_is():
    """The "python" MPO of the same head is at its exact rank already."""
    c = _head("python")
    ops = [c.Cdagup[c.orbital_pos[1]]]
    _, Ws, _ = nrgmps._session_arrays(c, ops)
    Wc = task.compress_mpo(task.real_if_exact(Ws))
    assert [W.shape for W in Wc] == [W.shape for W in Ws]
    ref = nrgmps.task_poles(c, ops, nkry=6)
    got = nrgmps.task_poles(c, ops, nkry=6, compress_h=True)
    a = resolvent(ref["omega"], ref["weight"])
    b = resolvent(got["omega"], got["weight"])
    assert np.max(np.abs(a - b)) < 1e-10*np.max(np.abs(a))


# ------------------------------------------------- (e) the kernel, the batch

def _old_fused(ts, op, T):
    """_apply_many_fused as it was before its operands were laid out once
    (2026-12-11)."""
    Ws, LE, RE = op
    L, As, Bs = ts.L, ts.As, ts.Bs
    fixed = []
    for l in range(L - 1):
        X = np.tensordot(LE[l], As[l], axes=(2, 0))
        fixed.append(np.tensordot(X, Ws[l], axes=([1, 2], [0, 2])))
    Rc = [None] * (L + 1)
    for l in range(L - 1, 0, -1):
        X = np.tensordot(T[l], RE[l + 1], axes=(3, 2))
        if l < L - 1:
            X = X + np.tensordot(As[l], Rc[l + 1],
                                 axes=(2, 3)).transpose(2, 0, 1, 3, 4)
        X = np.tensordot(X, Ws[l], axes=([2, 4], [2, 3]))
        X = np.tensordot(Bs[l].conj(), X, axes=([1, 2], [4, 2]))
        Rc[l] = X.transpose(1, 0, 3, 2)
    out, Lc = [], None
    for l in range(L):
        X = np.tensordot(LE[l], T[l], axes=(2, 1))
        if l > 0:
            X = X + np.tensordot(Lc, Bs[l], axes=(3, 0)).transpose(1, 2, 0, 3, 4)
        Z = np.tensordot(X, Ws[l], axes=([1, 3], [0, 2]))
        y = np.tensordot(Z, RE[l + 1], axes=([2, 4], [2, 1])).transpose(1, 0, 2, 3)
        if l < L - 1:
            y = y + np.tensordot(fixed[l], Rc[l + 1],
                                 axes=([1, 3], [3, 2])).transpose(2, 0, 1, 3)
            Lc = np.tensordot(As[l].conj(), Z,
                              axes=([0, 1], [0, 3])).transpose(1, 0, 3, 2)
        out.append(task._proj_left_many(y, As[l]))
    return out


@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("n", [1, 4])
def test_the_laid_out_operands_give_the_old_apply(real, n):
    """Equal to the bit until 2026-12-13; the matmul layout of that night
    (test_audit_2026_12_13_task.py) blocks the GEMMs differently, so the
    two agree to rounding."""
    rand, Ms, Ws = _tensors(43, real=real)
    ts = task.TangentSpace(Ms, Ws)
    op = ts.operator(_one_site_mpo(rand(3, 3), 2))
    V = np.array([ts.flat(ts.gauge(ts.unflat(rand(ts.flat_size()))))
                  for _ in range(n)])
    for o in (op, (ts.Ws, ts.LH, ts.RH), op):  # the layout follows o
        old = ts.flat_many(_old_fused(ts, o, ts.unflat_many(V)))
        new = ts.flat_many(ts._apply_many_fused(o, ts.unflat_many(V)))
        assert np.max(np.abs(new - old)) <= 1e-12*np.max(np.abs(old))


def test_the_batch_counts_a_real_run_at_eight_bytes():
    _, Ms, Ws = _tensors(44, real=True)
    real = task.TangentSpace(Ms, Ws)
    _, Ms, Ws = _tensors(44, real=False)
    cplx = task.TangentSpace(Ms, Ws)
    assert real.Ws[0].dtype == np.float64
    nr, nc = real.batch_size(), cplx.batch_size()
    assert nr == real.batch_size(dtype=np.float64)
    # complex vectors on a real space count at the complex size
    assert real.batch_size(dtype=np.complex128) == nc
    assert nr in (2 * nc, 2 * nc + 1)


# --------------------------------------------------------------------- JAX

def test_a_stop_on_jax_is_the_numpy_one():
    jax = pytest.importorskip("jax", reason="needs jax")
    try:
        jax.devices()
        (jax.numpy.zeros(4) + 1.0).block_until_ready()
    except Exception as err:  # a device held by another process
        pytest.skip("JAX could not use its device: %s" % err)
    out = {}
    try:
        for name in ("numpy", "jax"):
            backend.set_backend(name)
            ts, starts = _starts(45, True)
            seen = []

            def at_six(count, Hq, bounds, C):
                seen.append((count, C))
                return len(bounds) == 7
            r = task.block_krylov(ts, starts, 30, residual=True, stop=at_six,
                                  every=2, overlaps=[ts.flat(b) for b in starts])
            out[name] = (r[1], np.linalg.eigvalsh(r[2]), seen)
    finally:
        backend.set_backend("numpy")
    (n0, e0, s0), (n1, e1, s1) = out["numpy"], out["jax"]
    assert n0 == n1 and len(s0) == len(s1) == 3
    assert np.max(np.abs(e0 - e1)) < 1e-12 * np.max(np.abs(e0))
    assert np.max(np.abs(np.abs(s0[-1][1]) - np.abs(s1[-1][1]))) < 1e-12
