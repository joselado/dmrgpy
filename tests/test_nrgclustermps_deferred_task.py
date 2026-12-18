"""Tests of the deferred route of TASK on a cluster head (section 16 of
docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md):
head_tail_poles(task="defer") and cluster_poles(task="defer") do all but
the TASK runs and return a PendingTask, and finish_task(pending), in
another process and on any pyitensor backend, returns what the inline
call returns.

The tail of the hand-over is not the same to the bit from call to call on
one solved head: two inline calls differ by about 1e-15 (one np.random
seed before each call makes them equal on "python", not on v3). The comparisons of
the two routes on one head therefore read each tail once
(same_tails), so that every number that is left, TASK and the join and
the certificates, can be compared to the bit. The comparison of
cluster_poles solves the head twice, on "python" with one seed, where
the solves are the same to the bit.

The heads are those of test_nrgclustermps_task_stop.py: the dimer on six
Wilson sites at maxm 32."""

import copy
import pickle
import warnings

import numpy as np
import pytest

from dmrgpy import nrgclustermps, nrgmps, nrgspectral
from test_nrgclustermps_task_stop import VERSIONS, head

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

TIPS = {"o0": 0, "o1": 1}
KW = dict(keep=None, Lambda=2.0, nkry=30)


@pytest.fixture
def same_tails(monkeypatch):
    """tail_poles read once per head, hand-over site, T and states, and
    copied after that, so that both routes join the same tail."""
    real, memo = nrgclustermps.tail_poles, {}

    def once(c, k0, tips, states=None, export=None, **kw):
        key = (id(c), k0, tuple(tips.items()),
               tuple(id(s) for s in states or ()), id(export),
               repr(sorted(kw.items())))
        if key not in memo:
            memo[key] = real(c, k0, tips, states=states, export=export, **kw)
        return copy.deepcopy(memo[key])
    monkeypatch.setattr(nrgclustermps, "tail_poles", once)


def kernel_calls(monkeypatch):
    """Count the TASK runs (nrgmps.task_poles_from_inputs)."""
    real, calls = nrgmps.task_poles_from_inputs, []

    def counted(*a, **kw):
        calls.append(1)
        return real(*a, **kw)
    monkeypatch.setattr(nrgmps, "task_poles_from_inputs", counted)
    return calls


def fresh(c):
    """Drop the TASK results kept on the head and on its half heads."""
    c.__dict__.pop("_tip_task_cache", None)
    for ch in c.__dict__.get("head_half", {}).values():
        ch.__dict__.pop("_tip_task_cache", None)


def differences(a, b, path="r"):
    """The paths where a and b differ, to the bit (NaN equal to NaN), the
    wall times of info["cost"] left out."""
    if isinstance(a, dict):
        if set(a) != set(b):
            return [path + ": keys"]
        return [d for k in a if k != "cost"
                for d in differences(a[k], b[k], "%s[%r]" % (path, k))]
    if isinstance(a, (list, tuple)):
        if len(a) != len(b):
            return [path + ": length"]
        return [d for i, (x, y) in enumerate(zip(a, b))
                for d in differences(x, y, "%s[%d]" % (path, i))]
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a, b = np.asarray(a), np.asarray(b)
        same = a.shape == b.shape and a.dtype == b.dtype and np.array_equal(
            a, b, equal_nan=a.dtype.kind in "fc")
        return [] if same else [path]
    if hasattr(a, "__dict__"):
        if type(a) is not type(b):
            return [path + ": type"]
        return differences(a.__dict__, b.__dict__, path)
    if isinstance(a, float) and isinstance(b, float) and np.isnan(a) \
            and np.isnan(b):
        return []
    return [] if a == b else [path]


def recorded(f):
    """f() and the messages of the RuntimeWarnings of head_tail_poles it
    gave, in order."""
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = f()
    return out, [str(w.message) for w in wl
                 if str(w.message).startswith("head_tail_poles:")]


# T > 0 on "python" in the default suite, T = 0 on v3 in the full suite
FINISH_CASES = [pytest.param("python", 2e-4, True, 30,
                             id="0.0002-True-30-python")]
if 3 in VERSIONS:
    FINISH_CASES.append(pytest.param(3, 0.0, True, 30, id="0.0-True-30-3"))


@pytest.mark.parametrize("version,T,info,nkry", FINISH_CASES)
def test_the_finish_is_the_inline_route_to_the_bit(version, T, info, nkry,
                                                   same_tails, monkeypatch):
    """On NumPy, finish_task of head_tail_poles(task="defer") returns the
    result of the inline call to the bit on one solved head: the joined
    poles, the TASK dicts with their Krylov certificates and, with
    info=True, every certificate (the head at maxm//2 included, whose TASK
    is deferred too), with the same warnings in the same order (nkry = 3
    warns naming nkry). The first stage runs no TASK, the finish runs it
    and keeps nothing on the head, and the costs carry task."""
    c, _ = head(version)
    fresh(c)
    kw = dict(KW, T=T, nkry=nkry, info=info)
    inline, w_inline = recorded(
        lambda: nrgclustermps.head_tail_poles(c, 1, TIPS, **kw))
    fresh(c)
    calls = kernel_calls(monkeypatch)
    pending, w1 = recorded(
        lambda: nrgclustermps.head_tail_poles(c, 1, TIPS, task="defer", **kw))
    assert isinstance(pending, nrgclustermps.PendingTask) and not calls
    assert "_tip_task_cache" not in c.__dict__
    done, w2 = recorded(lambda: nrgclustermps.finish_task(pending))
    assert len(calls) == (2 if info else 1)*2*len(TIPS)
    assert "_tip_task_cache" not in c.__dict__
    assert differences(inline, done) == []
    assert w_inline == w1 + w2
    if nkry == 3:
        assert any("raise nkry (nkry=3)" in m for m in w2)
    if info:
        cost = done[1]["cost"]
        assert cost["task"] > 0.0 and cost["total"] >= cost["result"]
        assert inline[1]["cost"]["task"] > 0.0


@pytest.mark.filterwarnings("ignore::RuntimeWarning")
@pytest.mark.parametrize("version", ["python"])
def test_the_pending_object_pickles_and_holds_host_data(version):
    """The PendingTask goes through pickle.dumps and loads, holds host
    NumPy arrays and plain values only, keeps the state and H once per
    head (not per spin or per tip), and the finish after the round trip
    is the finish before it, to the bit; a finish does not change the
    pending object, so it can be finished twice."""
    c, _ = head(version)
    pending = nrgclustermps.head_tail_poles(c, 1, TIPS, task="defer",
                                            info=True, **KW)
    nrgclustermps._check_host(pending)
    for which in ("head", "half"):
        inp = pending.inputs[which]
        assert all(isinstance(a, np.ndarray) for a in inp["Ms"] + inp["Ws"])
        assert sorted(inp["spins"]) == [0, 1]
        for spins in inp["spins"].values():
            assert len(spins) == 2 and all("Ms" not in s for s in spins)
    before = nrgclustermps.finish_task(pending)
    again = nrgclustermps.finish_task(pickle.loads(pickle.dumps(pending)))
    assert differences(before, again) == []
    assert differences(before, nrgclustermps.finish_task(pending)) == []


_PENDING = {}


def pending_with_half():
    """head_tail_poles(task="defer", info=True) on the "python" head, kept
    for the tests that change a copy of it."""
    if "p" not in _PENDING:
        c, _ = head("python")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _PENDING["p"] = nrgclustermps.head_tail_poles(
                c, 1, {"o0": 0}, task="defer", info=True, **KW)
    return copy.deepcopy(_PENDING["p"])


def _change_head(which, energy=0.0, maxm=0):
    def change(p):
        h = p.phase if which == "head" else p.phase["half"]
        h["head"] = (h["head"][0] + energy, h["head"][1] + maxm)
    return change


@pytest.mark.parametrize("change", [
    lambda p: p.phase.update(nkry=40), _change_head("head", energy=1e-3)],
    ids=["nkry", "energy"])
def test_a_key_that_does_not_match_is_refused(change):
    """The saved TASK inputs carry the key of the TASK cache, and the
    finish refuses inputs saved for another cap, tolerance, join, window
    or T, since their poles stopped for another curve, and inputs of
    another head: a head energy or maxm other than the one phase A
    recorded, for the head and for the half head of basis_change alone."""
    p = pending_with_half()
    change(p)
    with pytest.raises(ValueError, match="TASK inputs of orbital 0"):
        nrgclustermps.finish_task(p)


def test_swapped_heads_a_version_or_constants_are_refused(monkeypatch):
    """The inputs of the half head in place of those of the head are
    refused by their key; so are an unknown version, an object that is not
    a PendingTask, and a module constant that the finish reads with
    another value than in the first stage, named in the error."""
    p = pending_with_half()
    p.inputs["head"], p.inputs["half"] = p.inputs["half"], p.inputs["head"]
    with pytest.raises(ValueError, match="saved for"):
        nrgclustermps.finish_task(p)
    p = pending_with_half()
    p.version = nrgclustermps.PENDING_VERSION + 1
    with pytest.raises(ValueError, match="version"):
        nrgclustermps.finish_task(p)
    with pytest.raises(ValueError, match="PendingTask"):
        nrgclustermps.finish_task({"phase": p.phase})
    p = pending_with_half()
    assert set(p.constants) == set(nrgclustermps._FINISH_CONSTANTS)
    p.constants["TASK_RESIDUAL"] = 2.0
    with pytest.raises(ValueError, match="TASK_RESIDUAL"):
        nrgclustermps.finish_task(p)
    monkeypatch.setattr(nrgclustermps, "BASIS_CHANGE_TOL", 0.1)
    with pytest.raises(ValueError, match="BASIS_CHANGE_TOL"):
        nrgclustermps.finish_task(pending_with_half())


@pytest.mark.parametrize("version", ["python"])
def test_tip_task_poles_is_the_average_of_two_task_poles(version):
    """A pin outside the code the two routes share: tip_task_poles with no
    stop is the average of nrgmps.task_poles of a^dag_{u up} and of
    a^dag_{u dn}, each run on its own (poles side by side, weights times
    1/2, the residuals, the dimensions and e0), to rounding; its sum rule
    is the mean of <{a, a^dag}> of the two spins read off the chain, and
    the stop reads hmax = max|t| of the Wilson chain."""
    c, _ = head(version)
    fresh(c)
    u = 1
    s = c.orbital_pos[u]
    p = nrgclustermps.tip_task_poles(c, u, nkry=20, tol=None)
    ref = [nrgmps.task_poles(c, [op], nkry=20, compress_h=True)
           for op in (c.Cdagup[s], c.Cdagdn[s])]
    om = np.concatenate([x["omega"] for x in ref])
    wt = 0.5*np.concatenate([x["weight"] for x in ref])
    scale = np.max(np.abs(om))
    assert np.max(np.abs(p["omega"] - om)) < 1e-12*scale
    assert np.max(np.abs(p["weight"] - wt)) < 1e-12
    assert np.max(np.abs(p["residual"] - np.concatenate(
        [x["residual"] for x in ref]))) < 1e-12*scale
    assert p["dimension"] == [x["dimension"] for x in ref]
    assert p["e0"] == pytest.approx(ref[0]["e0"], abs=1e-12)
    sums = [float(np.real(c.vev(x*x.get_dagger() + x.get_dagger()*x)))
            for x in (c.Cdagup[s], c.Cdagdn[s])]
    assert p["sum_rule"] == pytest.approx(0.5*sum(sums), abs=1e-12)
    assert p["sum_rule"] == pytest.approx(1.0, abs=1e-8)
    assert p["missing_weight"] == pytest.approx(
        p["sum_rule"] - np.sum(wt), abs=1e-12)
    assert nrgclustermps._wilson_hmax(c) == float(
        np.max(np.abs(c.wilson_chain[1])))


def test_cluster_poles_deferred_is_cluster_poles():
    """cluster_poles(task="defer") then finish_task is cluster_poles, to
    the bit, with info=True: the head is solved twice from one seed on
    "python", where the solves, the scan and the tails are the same to
    the bit. The half head is left out here (check_basis=False) for time;
    the test above defers it on one head. The fields that cluster_poles sets (Gamma, wilson, head_scan,
    the cost of the scan) are carried by the pending object."""
    from test_nrgclustermps import hcluster
    from test_nrgclustermps_api import GAMMA, KW as API, MODEL, TIPS as T1, \
        V, Z
    kw = dict(API, z=Z, itensor_version="python", info=True, nkry=20,
              maxm=32, keep=200, check_basis=False)
    out = []
    for task in (True, "defer"):
        np.random.seed(0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            x = nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, T1,
                                            task=task, **kw)
            if task == "defer":
                assert isinstance(x, nrgclustermps.PendingTask)
                x = nrgclustermps.finish_task(pickle.loads(pickle.dumps(x)))
        out.append(x)
    (r, info), (r2, info2) = out
    assert differences((r, info), (r2, info2)) == []
    assert r2.Gamma == GAMMA and r2.head_scan["lowest"] == \
        r.head_scan["lowest"]
    assert info2["cost"]["scan"] > 0.0 and info2["cost"]["task"] > 0.0


# ---------------------------------------------------------------------------
# The finish on JAX
# ---------------------------------------------------------------------------

@pytest.fixture
def jax_backend():
    """The JAX backend of pyitensor on its default device, the NumPy one
    restored after the test; skipped without jax or a usable device, as in
    test_task_gpu_backend.py."""
    jax = pytest.importorskip("jax", reason="the JAX backend needs jax")
    from dmrgpy.pyitensor import backend
    try:
        (jax.numpy.zeros(16).reshape(4, 4) + 1.0).block_until_ready()
    except Exception as err: # a device held by another process
        pytest.skip("JAX could not use its device: %s" % str(err)[:200])
    yield jax
    backend.set_backend("numpy")


def test_a_call_in_double_after_one_in_single_runs_task_again(
        jax_backend, same_tails, monkeypatch):
    """The inline TASK of a head is kept on the head under the backend and
    the precision of its run too (_run_setting). With a constant C = -3e4
    added to H in the TASK inputs, which moves E0 and not the spectrum,
    the run with single products on JAX moves the curve above the bound
    of its check, and info carries that check. A call in double on the
    same head after it gives the poles of a call in double on a head with
    no cache, to the bit. Before the hole hunt of 2026-12-18 it returned
    the single poles (8.4e-4 of the peak off on a 7-site head) with no
    warning, also after the warning of the single run had named
    set_task_precision("double")."""
    from dmrgpy.pyitensor import backend
    c, _ = head("python")
    real, C = nrgclustermps._head_task_inputs, -3e4

    def shifted(ch, orbitals):
        out = real(ch, orbitals)
        out["Ws"] = _with_constant(out["Ws"], C)
        out["head_energy"] = out["head_energy"] + C # the e0 guard
        return out
    monkeypatch.setattr(nrgclustermps, "_head_task_inputs", shifted)
    kw = dict(KW, info=True, check_basis=False)
    tip, k = {"o0": 0}, "o0_up"

    def call():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return nrgclustermps.head_tail_poles(c, 1, tip, **kw)
    c.__dict__.pop("_tip_task_cache", None)
    try:
        backend.set_backend("jax")
        backend.set_task_precision("single")
        r1, i1 = call()
        backend.set_task_precision("double")
        r2, i2 = call()
        c.__dict__.pop("_tip_task_cache", None)
        r3, i3 = call()
    finally:
        backend.set_task_precision("double")
        backend.set_backend("numpy")
        c.__dict__.pop("_tip_task_cache", None)
    check = i1["task_precision"][k]
    assert check["error"] > check["bound"]
    assert i2["task_precision"][k] is None
    for x in ("omega", "weight"):
        assert np.array_equal(r2.task[k][x], r3.task[k][x])
    assert not np.array_equal(r1.task[k]["weight"], r3.task[k]["weight"])


@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("version", ["python"])
def test_the_finish_on_jax_gives_the_numpy_curves(version, precision,
                                                  jax_backend, monkeypatch):
    """The first stage on NumPy, the finish on JAX: TASK runs the kernel of
    task_poles with stop= and the compressed H (compress_h=True) with its
    Krylov basis on the device, and the curve of every tip, broadened at
    CHECK_B on the grid of the certificates, is within TASK_TOL/10 of the
    peak of the finish on NumPy. With info=True the half head of
    basis_change runs on JAX too, and basis_change agrees within
    TASK_TOL/10 as well. The Krylov entries of the two backends
    differ far above rounding once Ritz pairs converge, so a run may stop
    at another check: the curves are compared, not the poles. With
    set_task_precision("single") the applications of H run in float32,
    and every run checks itself (nrgmps._single_precision_check) below its
    bound."""
    from dmrgpy.pyitensor import backend, task
    monkeypatch.setattr(backend, "_TASK_PRECISION", precision)
    real_check, checks = nrgmps._single_precision_check, []

    def check(*a, **kw):
        checks.append(real_check(*a, **kw))
        return checks[-1]
    monkeypatch.setattr(nrgmps, "_single_precision_check", check)
    c, _ = head(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pending = nrgclustermps.head_tail_poles(c, 1, TIPS, keep=None,
                                                Lambda=2.0, task="defer",
                                                info=True)
        ref, iref = nrgclustermps.finish_task(pending)
    real, stores = task.block_krylov, []

    def spy(*a, **kw):
        out = real(*a, **kw)
        stores.append(type(out[0]))
        return out
    monkeypatch.setattr(task, "block_krylov", spy)
    backend.set_backend("jax")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, info = nrgclustermps.finish_task(pending)
    backend.set_backend("numpy")
    assert len(stores) == 8 # two spins, two tips, two heads
    assert all(issubclass(s, jax_backend.Array) for s in stores)
    tol = nrgclustermps.TASK_TOL/10
    assert len(checks) == (8 if precision == "single" else 0)
    assert all(x["error"] <= x["bound"] for x in checks)
    for k in ref.by_operator:
        assert abs(info["basis_change"][k] - iref["basis_change"][k]) < tol
    assert all(p["krylov"]["converged"] for p in r.task.values())
    es = nrgclustermps._check_grid(c, ref.tail)
    b = nrgclustermps.CHECK_B
    for k in ref.by_operator:
        A = nrgspectral.curve(es, *ref.by_operator[k], b=b)
        B = nrgspectral.curve(es, *r.by_operator[k], b=b)
        err = np.max(np.abs(A - B))/np.max(np.abs(A))
        print(version, k, r.task[k]["krylov"]["blocks"],
              ref.task[k]["krylov"]["blocks"], err)
        assert err < nrgclustermps.TASK_TOL/10


def _with_constant(Ws, C):
    """The MPO arrays of H + C from those of H: one more channel on every
    bond, which carries the identity, with C on the first site."""
    out, L = [], len(Ws)
    for l, W in enumerate(Ws):
        W = np.asarray(W)
        wl, d, _, wr = W.shape
        X = np.zeros((1 if l == 0 else wl + 1, d, d,
                      1 if l == L - 1 else wr + 1), dtype=W.dtype)
        X[:wl, :, :, :wr] = W
        X[-1, :, :, -1] += (C if l == 0 else 1.0)*np.eye(d)
        out.append(X)
    return out


def test_the_single_precision_check_follows_the_curve(jax_backend):
    """A constant C added to H moves E0 and not the spectrum, while single
    products lose about eps32 |E0| to rounding in every application. On
    the dimer head (tip o0, spin up), the TASK run with single products on
    JAX against the double run on NumPy: at C = 0 the curve moves by about
    1e-6 of its peak and the check of the run is silent, at C = -3e4 it
    moves by more than TASK_TOL/10 and the check warns, naming
    set_task_precision. In both the estimate of the check is at least half
    the change it estimates: it was 1.2 to 7.5 times the change on two
    heads and two devices (4.7 and 4.4 here on the RTX A2000, 3.2 with JAX
    on the CPU)."""
    from dmrgpy.pyitensor import backend
    c, _ = head("python")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pending = nrgclustermps.head_tail_poles(c, 1, TIPS, keep=None,
                                                Lambda=2.0, task="defer")
    inp, a = pending.inputs["head"], nrgclustermps._task_args(pending.phase)

    def stop():
        return nrgclustermps._TaskStop(inp["hmax"], nrgclustermps.TASK_TOL,
                                       a["w_join"], a["window"], a["join"],
                                       a["T"], a["b"])
    kw = dict(nkry=90, every=nrgclustermps.TASK_EVERY)
    for C, warns in [(0.0, False), (-3e4, True)]:
        x = dict(inp["spins"][0][0], Ms=inp["Ms"],
                 Ws=_with_constant(inp["Ws"], C))
        backend.set_backend("numpy")
        ref = nrgmps.task_poles_from_inputs(x, stop=stop(), **kw)
        backend.set_backend("jax")
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            p = nrgmps.task_poles_from_inputs(x, stop=stop(),
                                              precision="single", **kw)
        backend.set_backend("numpy")
        st = stop()
        st.measure(ref)
        change = st.measure(p)[0]
        check = p["precision"]
        warned = [w for w in wl if "set_task_precision" in str(w.message)]
        assert abs(p["e0"] - ref["e0"]) < 1e-12*abs(ref["e0"])
        assert (change > check["bound"]) == warns
        assert bool(warned) == warns
        assert check["error"] >= 0.5*change
