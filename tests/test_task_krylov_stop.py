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
from test_task_batched_spectrum import _tensors

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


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


# ---------------------------------------------------------------- (a) no stop

@pytest.mark.parametrize("real", [True])
@pytest.mark.parametrize("residual", [False])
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


# ------------------------------------------------------- (b) a stop is a run

@pytest.mark.parametrize("real", [True])
@pytest.mark.parametrize("residual", [False])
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


@pytest.mark.parametrize("version", ["python"])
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


@pytest.mark.parametrize("version", ["python"])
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
