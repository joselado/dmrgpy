"""Tests of the changes of 2026-12-12 to the cluster route of
nrgclustermps: the Krylov stop of TASK on the curve it feeds
(tip_task_poles, TASK_TOL), the check of the charge scan when the
truncation gain hides a solve stopped in an excited state (recheck), the
symmetric block Hamiltonian of a union basis, the sweep record of every
sector solve, and the cost of the charge scan in the info of
cluster_poles.

The heads are the dimer of test_impurity_cluster_nrg.py on a few Wilson
sites, as in test_nrgclustermps.py; the scan is tested on scripted
solves, as in test_nrgclustermps_scan.py."""

import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])


# ---------------------------------------------------------------------------
# The charge scan
# ---------------------------------------------------------------------------

def scripted(monkeypatch, script, maxm=256):
    """A head of four orbitals on 14 Wilson sites and a sector_state that
    hands out the energies of script, {Nf: {maxm: [energy of each solve,
    in order]}}; the last energy of a list is repeated when it runs out.
    Returns (fc, calls), calls the (Nf, maxm) of every solve."""
    fc = types.SimpleNamespace(impurity=[0, 1, 2, 3],
                               wilson=list(range(4, 18)), maxm=maxm,
                               nsweeps=30)
    left = {nf: {m: list(x) for m, x in d.items()} for nf, d in
            script.items()}
    calls = []

    def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        m = chain.maxm if maxm is None else maxm
        calls.append((Nf, m))
        x = left[Nf][m]
        e = x.pop(0) if len(x) > 1 else x[0]
        c = types.SimpleNamespace(
            maxm=m, nsweeps=chain.nsweeps if nsweeps is None else nsweeps,
            head_sector=dict(Nf=Nf, Sz=Nf % 2 if Sz is None else Sz),
            head_energy=e, head_source=chain,
            head_sweeps=[dict(energy=e, truncerr=1e-8, maxdim=m)])
        return c, e

    monkeypatch.setattr(nrgclustermps, "sector_state", fake)
    return fc, calls


# The blind case of the review of 2026-12-12: the scan of Nf = 17 at maxm
# 32 and its first solve at maxm 256 both stop 5e-3 above its lowest state,
# while the truncation gains 1.5e-2 from 32 to 256 in every sector. The
# solve at 256 then ends below its scan and is not a miss, the spread of
# the starts of every sector is 0, and Nf = 16 wins by 2e-3 without a word.
BLIND = {15: {32: [-1.80], 256: [-1.81]},
         16: {32: [-1.862], 256: [-1.877]},
         17: {32: [-1.860], 256: [-1.875, -1.880]},
         18: {32: [-1.850], 256: [-1.865]},
         19: {32: [-1.80], 256: [-1.81]}}


def test_the_scan_rechecks_an_order_its_gains_hide(monkeypatch):
    """The gap between the two lowest sectors at maxm (2e-3) is below the
    largest gain from the scan (1.5e-2), so both are solved once more at
    maxm: Nf = 17 finds its lowest state, -1.880, and wins. The route
    before this check returned Nf = 16 on these solves, with every spread
    0 and no warning (run on the code of bbf33136). Its two
    solves at equal maxm differ by 5e-3, more than half the gap of 3e-3
    that is left, so the warning on the spread names starts. The gains,
    the gap read and the sectors solved again are recorded, and every
    solve keeps the sweep record of its chain."""
    fc, calls = scripted(monkeypatch, BLIND)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
    msgs = [str(w.message) for w in wl
            if str(w.message).startswith("charge_scan: ")]
    assert c.head_sector == dict(Nf=17, Sz=1) and e0 == -1.880
    assert calls == [(16, 32), (17, 32), (18, 32), (16, 256), (17, 256),
                     (18, 256), (16, 256), (17, 256)]
    scan = c.head_scan
    assert scan["recheck"] == [(16, 0), (17, 1)]
    assert scan["gap"] == pytest.approx(2e-3)
    assert scan["gains"][(16, 0)] == pytest.approx(1.5e-2)
    assert scan["gains"][(17, 1)] == pytest.approx(2e-2)
    assert scan["spread"][(17, 1)] == pytest.approx(5e-3)
    (msg,) = msgs
    assert "spread of the solves" in msg and "starts=2" in msg
    for runs in scan["solves"].values():
        for x in runs:
            assert x["sweeps"] == [dict(energy=x["energy"], truncerr=1e-8,
                                        maxdim=x["maxm"])]


def test_a_gap_above_every_gain_is_not_solved_again(monkeypatch):
    """When the two lowest sectors at maxm are further apart than any
    sector gained from its scan, the scan has checked their order and
    nothing is solved again: the six solves of starts=2, recheck empty,
    and the gap that was read recorded. The head is then one solve at
    maxm, so the one warning is that its spread is unknown, naming
    starts."""
    script = {16: {32: [-1.862], 256: [-1.863]},
              17: {32: [-1.870], 256: [-1.871]},
              18: {32: [-1.850], 256: [-1.851]}}
    fc, calls = scripted(monkeypatch, script)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
    (msg,) = [str(w.message) for w in wl
              if str(w.message).startswith("charge_scan")]
    assert "Nf = 17 rests on a single solve at maxm = 256" in msg
    assert "starts=3 gives two solves" in msg
    assert c.head_scan["spread"] == {(16, 0): None, (17, 1): None,
                                     (18, 0): None}
    assert c.head_sector == dict(Nf=17, Sz=1) and e0 == -1.871
    assert len(calls) == 6 and c.head_scan["recheck"] == []
    assert c.head_scan["gap"] == pytest.approx(8e-3)
    assert max(c.head_scan["gains"].values()) == pytest.approx(1e-3)


# ---------------------------------------------------------------------------
# The heads
# ---------------------------------------------------------------------------

_HEADS = {}


def head(version, nh=6, maxm=32):
    """The dimer coupled through orbital 0 on nh Wilson sites, mu = 0.3,
    solved in Nf = nh + 2 at maxm, seeded, cached per backend: a head
    whose Krylov space of TASK is not exhausted at 90 blocks."""
    key = (version, nh, maxm)
    if key not in _HEADS:
        np.random.seed(0)
        eps, t = wilson(nh)
        fc = nrgclustermps.cluster_head_chain(
            hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD, eps, t, mu=0.3,
            itensor_version=version, maxm=maxm, nsweeps=10)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _HEADS[key] = nrgclustermps.sector_state(fc, nh + 2)
    return _HEADS[key]


@pytest.mark.parametrize("version", VERSIONS)
def test_a_sector_solve_keeps_its_sweep_record(version):
    """sector_state reads the sweep record of the session before the
    promotion, one dict per sweep, and its last energy is the energy of
    the solve to 1e-5 (they differ by 6.5e-7 on "python" here at maxm
    32)."""
    c, e0 = head(version)
    rec = c.head_sweeps
    assert isinstance(rec, list) and len(rec) >= 1
    assert set(rec[-1]) >= {"energy", "truncerr", "maxdim"}
    assert rec[-1]["energy"] == pytest.approx(e0, abs=1e-5)
    assert all(r["maxdim"] <= 32 for r in rec)


@pytest.mark.parametrize("version", VERSIONS)
def test_the_symmetric_block_hamiltonian_of_a_union(version):
    """handover_shell builds the block Hamiltonian of a union with
    symmetric=True, the blocks j >= i only: the same matrix as all n^2
    blocks, symmetrized as handover_shell takes it, to rounding. The
    rounding of a union is that of its Gram cut, whose inverse square
    roots reach 1/ENRICH_TOL, so an error of rounding of the blocks
    grows by up to 1/ENRICH_TOL^2 = 1e6: the two forms differ by 8e-12 to
    2.4e-11 of the largest entry over the solves measured, on both
    backends, and the n^2 blocks are themselves asymmetric by 2e-12 to
    1.3e-11."""
    c, _ = head(version)
    p = len(c.impurity) + 1
    ex = nrgmps.Export(c)
    bm, labels, n = nrgclustermps._union_basis(
        c, [nrgclustermps._with_cached_mpo(ex)], p, {"o0": 0}, flip=True,
        enrich=True, tol=nrgclustermps.ENRICH_TOL)
    hb = nrgmps.block_hamiltonian(c, p)
    full = bm(hb)
    asym = np.max(np.abs(full - full.T))
    full = 0.5*(full + full.T)
    sym = bm(hb, symmetric=True)
    sym = 0.5*(sym + sym.T)
    diff = np.max(np.abs(sym - full))
    print(version, n, len(labels), asym, diff)
    assert len(labels) > 0
    assert diff < 1e-9*np.max(np.abs(full))
    assert np.max(np.abs(np.linalg.eigvalsh(sym) - np.linalg.eigvalsh(full))
                  ) < 1e-9*np.max(np.abs(full))


@pytest.mark.parametrize("version", VERSIONS)
def test_handover_shell_asks_the_union_for_the_symmetric_h(version,
                                                           monkeypatch):
    """handover_shell itself asks the union basis for the block
    Hamiltonian with symmetric=True, its first block matrix, and for every
    other operator (f and the tips, which are not symmetric) without it."""
    c, _ = head(version)
    real, asked = nrgclustermps._union_basis, []

    def spy(*a, **kw):
        bm, labels, n = real(*a, **kw)

        def bm2(op, symmetric=False):
            asked.append(symmetric)
            return bm(op, symmetric)
        return bm2, labels, n
    monkeypatch.setattr(nrgclustermps, "_union_basis", spy)
    nrgclustermps.handover_shell(c, 1, {"o0": 0}, basis="enriched")
    assert asked[0] is True and not any(asked[1:]) and len(asked) == 4


# ---------------------------------------------------------------------------
# The Krylov stop of TASK
# ---------------------------------------------------------------------------

def join_of(c, k0=1, window=2.0):
    eps, t = c.wilson_chain
    hops = np.concatenate([[c.tD], t])
    return dict(w_join=abs(hops[k0]), window=window, join="fade")


@pytest.mark.parametrize("version", VERSIONS)
def test_the_task_stop_ends_before_the_cap(version):
    """With the stop at TASK_TOL, TASK on the head ends before nkry = 90
    in both spins, and the curve it feeds (the share of the fade above
    w_join/window, broadened at b = 0.5) agrees with that of 90 blocks
    with no stop, read on the grid of the stop, to TASK_TOL. Measured on
    both backends: both spins stop at 25 blocks, with a change of 5e-6
    from the last check to the poles returned and a residual ratio of
    0.6, and the distance to 90 blocks is 3e-6 of the peak. Two changes below the bound do not bound
    the distance to 90 blocks, which is why the distance is checked here.
    The run with no stop builds 90 blocks and carries no certificate."""
    c, _ = head(version)
    jw = join_of(c)
    tol = nrgclustermps.TASK_TOL
    ps = nrgclustermps.tip_task_poles(c, 0, nkry=90, tol=tol, **jw)
    pf = nrgclustermps.tip_task_poles(c, 0, nkry=90, tol=None, **jw)
    ks, kf = ps["krylov"], pf["krylov"]
    assert ks["converged"] is True and all(ks["stopped"])
    assert max(ks["blocks"]) < 90
    assert ks["change"] <= tol
    assert ks["residual"] <= nrgclustermps.TASK_RESIDUAL
    assert kf["converged"] is None and kf["blocks"] == [90, 90]
    assert ps["missing_weight"] == pytest.approx(pf["missing_weight"],
                                                 abs=1e-10)
    st = nrgclustermps._TaskStop(nrgclustermps._wilson_hmax(c), tol, T=0.0,
                                 b=nrgclustermps.CHECK_B, **jw)
    st.measure(pf)
    dist = st.measure(ps)[0]
    print(version, ks["blocks"], ks["change"], ks["residual"], dist)
    assert dist < tol


@pytest.mark.parametrize("version", VERSIONS)
def test_a_small_cap_warns_naming_nkry(version):
    """nkry = 3 is below what the stop needs: the result is returned,
    one RuntimeWarning names nkry and the change found, and the
    certificate says the TASK run did not converge. The warning on
    task_missing names maxm, not nkry."""
    c, _ = head(version)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.head_tail_poles(
            c, 1, {"o0": 0}, keep=None, Lambda=2.0, nkry=3, info=True,
            check_basis=False)
    msgs = [str(w.message) for w in wl if "Krylov space of TASK" in
            str(w.message)]
    assert len(msgs) == 1 and "raise nkry (nkry=3)" in msgs[0]
    kr = info["task_krylov"]["o0_up"]
    assert kr["converged"] is False and kr["blocks"] == [3, 3]
    assert info["converged"] is False and info["cost"]["scan"] is None
    assert info["bounds"]["task_krylov"] == dict(
        change=nrgclustermps.TASK_TOL, residual=nrgclustermps.TASK_RESIDUAL)
    assert not [w for w in wl if "task_missing" in str(w.message)
                and "nkry" in str(w.message)]


@pytest.mark.parametrize("version", VERSIONS)
def test_a_tolerance_out_of_reach_warns_at_the_cap(version):
    """A tolerance that cannot be met (task_tol = 1e-30) with nkry = 20:
    the stop is asked inside block_krylov after 5, 10 and 15 blocks and
    never ends the run, the poles of 20 blocks are measured once more,
    the curve holds the stop back, and the call warns naming nkry."""
    c, _ = head(version)
    c.__dict__.pop("_tip_task_cache", None)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.head_tail_poles(
            c, 1, {"o0": 0}, keep=None, Lambda=2.0, nkry=20, task_tol=1e-30,
            info=True, check_basis=False)
    kr = info["task_krylov"]["o0_up"]
    assert kr["blocks"] == [20, 20] and kr["stopped"] == [False, False]
    assert kr["checks"] == [4, 4] and kr["held"] == ["change", "change"]
    assert kr["converged"] is False and info["converged"] is False
    msgs = [str(w.message) for w in wl if "Krylov space of TASK" in
            str(w.message)]
    assert len(msgs) == 1 and "raise nkry (nkry=20)" in msgs[0]


@pytest.mark.parametrize("version", VERSIONS)
def test_the_task_cache_keys_on_the_stop(version, monkeypatch):
    """The TASK result kept on the head is read again only with the same
    tolerance, cap and join: another tolerance or cap runs TASK again."""
    c, _ = head(version)
    jw = join_of(c)
    calls = []
    task = nrgmps.task_poles_from_inputs

    def counted(*a, **kw):
        calls.append(kw.get("stop") is not None)
        return task(*a, **kw)
    monkeypatch.setattr(nrgmps, "task_poles_from_inputs", counted)
    c.__dict__.pop("_tip_task_cache", None)
    nrgclustermps.tip_task_poles(c, 0, nkry=40, tol=1e-2, **jw)
    nrgclustermps.tip_task_poles(c, 0, nkry=40, tol=1e-2, **jw)
    assert calls == [True, True]
    nrgclustermps.tip_task_poles(c, 0, nkry=40, tol=2e-2, **jw)
    nrgclustermps.tip_task_poles(c, 0, nkry=41, tol=1e-2, **jw)
    assert len(calls) == 6
    nrgclustermps.tip_task_poles(c, 0, nkry=40, tol=1e-2,
                                 **dict(jw, join="cut"))
    nrgclustermps.tip_task_poles(c, 0, nkry=40, tol=1e-2, T=1e-3, **jw)
    assert len(calls) == 10


def test_cluster_poles_times_the_charge_scan():
    """cost["scan"] of the info of cluster_poles is the wall time of the
    charge scan, and total includes it; head_tail_poles alone has None
    there (test_a_small_cap_warns_naming_nkry). The result carries the
    record of the scan without its chains, with the sweep record of every
    solve."""
    from test_nrgclustermps_api import GAMMA, KW, MODEL, TIPS, V, Z
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, info = nrgclustermps.cluster_poles(
            hcluster(MODEL), V, GAMMA, TIPS, z=Z, itensor_version="python",
            info=True, check_basis=False, **KW)
    cost = info["cost"]
    assert cost["scan"] > 0.0 and cost["total"] >= cost["scan"]
    assert set(info) >= {"task_krylov"}
    scan = r.head_scan
    assert "source" not in scan and "solved" not in scan
    for runs in scan["solves"].values():
        for x in runs:
            assert x["sweeps"] and "truncerr" in x["sweeps"][-1]


def test_block_krylov_refuses_a_zero_every():
    """block_krylov with a stop and every = 0 raises ValueError before any
    work, instead of a ZeroDivisionError inside its loop."""
    from dmrgpy.pyitensor import task
    c, _ = head("python")
    op = c.Cdagup[c.orbital_pos[0]]
    Ms, Ws, Wo = nrgmps._session_arrays(c, [op])
    ts = task.TangentSpace(Ms, Ws)
    starts = [ts.project_operator(task.compress_mpo(Wo[0]))]
    for every in (0, -5, True):
        with pytest.raises(ValueError, match="every must be a positive"):
            task.block_krylov(ts, starts, 10, stop=lambda *a: False,
                              every=every)
