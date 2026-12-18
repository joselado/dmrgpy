"""Tests of sector= of nrgclustermps.charge_scan, cluster_poles and
cluster_didv (2026-12-12): the caller fixes the charge and spin sector of
the head, instead of letting each call pick it from its own charge scan.

On a large head the lowest sectors can be closer than the noise of a
sector solve from start to start, so two solves of one twist can land in
two sectors, and the twists of one average then mix sectors. With
sector= nothing decides the sector: the scan holds the head and its two
charge neighbours, each with every protection of a free scan (the
starts, the retries, the lowest solve kept), since the neighbours join
the hand-over basis at T > 0.

The logic is tested on scripted solves, as in test_nrgclustermps_scan.py:
sector_state is replaced by a function that hands out the energies of a
script. The real runs use the dimer of test_nrgclustermps_api.py at the
cheap settings of test_nrgclustermps_deferred_task.py."""

import types
import warnings

import numpy as np
import pytest

from dmrgpy import nrgclustermps
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import ES, GAMMA, KW as API, MODEL, TIPS, V, Z
from test_nrgclustermps_scan import scan_warnings

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

# the energies of the scripted head (four orbitals on 14 Wilson sites,
# 18 sites), {(Nf, 2Sz): {maxm: energy}}: (17, 1) is the lowest sector,
# 3.4e-3 below (16, 0)
SCRIPT = {(15, 1): {32: -1.8700, 64: -1.8701},
          (16, 0): {32: -1.8839674, 64: -1.88399},
          (17, 1): {32: -1.887085, 64: -1.8874025},
          (17, 3): {32: -1.8750, 64: -1.8751},
          (17, 5): {32: -1.8600, 64: -1.8601},
          (18, 0): {32: -1.8832578, 64: -1.88326}}


def scripted(monkeypatch, script=SCRIPT):
    """A head of 18 sites and a sector_state that hands out the energies of
    script, {(Nf, 2Sz): {maxm: energy or [energy of each solve, in order,
    the last one repeated]}}. Returns (fc, calls), calls the (Nf, 2Sz,
    maxm) of every solve."""
    fc = types.SimpleNamespace(impurity=[0, 1, 2, 3],
                               wilson=list(range(4, 18)), maxm=64,
                               nsweeps=30)
    left = {k: {m: (list(x) if isinstance(x, list) else [x])
                for m, x in d.items()} for k, d in script.items()}
    calls = []

    def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        Sz = Nf % 2 if Sz is None else Sz
        m = chain.maxm if maxm is None else maxm
        calls.append((Nf, Sz, m))
        x = left[(Nf, Sz)][m]
        e = x.pop(0) if len(x) > 1 else x[0]
        c = types.SimpleNamespace(
            maxm=m, nsweeps=chain.nsweeps if nsweeps is None else nsweeps,
            head_sector=dict(Nf=Nf, Sz=Sz), head_energy=e,
            head_source=chain)
        return c, e

    monkeypatch.setattr(nrgclustermps, "sector_state", fake)
    return fc, calls


def scan(fc, **kw):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        if "sector" not in kw: # sector= refuses ne
            kw["ne"] = 3
        c, e0, en = nrgclustermps.charge_scan(fc, **kw)
    return c, e0, scan_warnings(wl)


SINGLE = "rests on a single solve" # the head is one draw at maxm (default
# starts=2 with scan_maxm below maxm, test_audit_2026_12_13_scanspread.py)


def split(msgs):
    """(the warnings of a head that rests on a single solve at maxm, the
    others)."""
    return ([m for m in msgs if SINGLE in m],
            [m for m in msgs if SINGLE not in m])


def test_a_fixed_neighbour_is_solved_as_asked(monkeypatch):
    """sector=16 on a head whose lowest sector is (17, 1): the head is
    (16, 0) at maxm 64, the scan holds 15, 16 and 17 with their starts and
    nothing else (no recheck, no scan past the edge), and one warning says
    that (17, 1) is 3.4e-3 below the sector asked for, with the spread
    not measured (one solve of every sector at maxm 64); another says
    that the head rests on that single solve. The neighbours at
    maxm 64 serve the hand-over at T > 0 with no new solve. A free scan
    of the same script gives (17, 1) with fixed None, and the warning on
    its single solve only."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=16)
    assert c.head_sector == dict(Nf=16, Sz=0) and c.maxm == 64
    assert e0 == SCRIPT[(16, 0)][64]
    assert calls == [(15, 1, 32), (16, 0, 32), (17, 1, 32), (15, 1, 64),
                     (16, 0, 64), (17, 1, 64)]
    s = c.head_scan
    assert s["fixed"] == (16, 0)
    assert s["extended"] == 0 and s["recheck"] == [] and s["gap"] is None
    assert s["span"] == (15, 17)
    assert sorted(s["solves"]) == [(15, 1), (16, 0), (17, 1)]
    single, (msg,) = split(msgs)
    assert len(single) == 1 and "(16, 0) of sector=" in single[0]
    assert "(Nf, 2Sz) = (16, 0) of sector= is not the lowest" in msg
    assert "(17, 1) is 0.00341 below" in msg and "as asked" in msg
    assert "not measured" in msg
    st = nrgclustermps.scan_states(c)
    assert [x.head_sector for x in st] == [dict(Nf=15, Sz=1),
                                           dict(Nf=17, Sz=1)]
    assert [x.maxm for x in st] == [64, 64] and len(calls) == 6

    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc)
    assert c.head_sector == dict(Nf=17, Sz=1)
    single, rest = split(msgs)
    assert c.head_scan["fixed"] is None and len(single) == 1 and not rest


def test_a_fixed_sector_keeps_its_retries(monkeypatch):
    """Every solve of the fixed sector at maxm 64 stops above its scan:
    it is solved SCAN_RETRIES more times, the head is the state of the
    scan, and the warning of a sector whose solves all stopped above
    their scan names the sector of sector=."""
    n = 1 + nrgclustermps.SCAN_RETRIES
    script = dict(SCRIPT)
    script[(17, 1)] = {32: -1.887085, 64: -1.8801}
    fc, calls = scripted(monkeypatch, script)
    c, e0, msgs = scan(fc, sector=17)
    assert calls.count((17, 1, 64)) == n
    assert c.head_sector == dict(Nf=17, Sz=1) and c.maxm == 32
    assert e0 == -1.887085
    (msg,) = msgs
    assert ("the %d solves of the sector (Nf, 2Sz) = (17, 1) of sector="
            % n) in msg and "starts=2" in msg


def test_a_head_of_larger_spin_has_the_neighbours_of_its_charge(
        monkeypatch):
    """sector=(17, 3), 2Sz other than Nf mod 2: the scan holds the two
    charge neighbours (16, 0) and (18, 0) and the next lower spin (17, 1)
    of the head's charge, which is the lowest of them, so the warning
    names it. scan_states gives the two charge neighbours only and
    spin_states the head's charge at 2S + 2 = 5, S = 3/2 read from the
    head (scripted here)."""
    fc, calls = scripted(monkeypatch)
    monkeypatch.setattr(nrgclustermps, "_head_multiplet",
                        lambda c, src=None: dict(info=dict(S=1.5),
                                                 members=[], warnings=[]))
    c, e0, msgs = scan(fc, sector=(17, 3))
    assert sorted({k[:2] for k in calls}) == [(16, 0), (17, 1), (17, 3),
                                              (18, 0)]
    assert c.head_sector == dict(Nf=17, Sz=3) and e0 == SCRIPT[(17, 3)][64]
    single, (msg,) = split(msgs)
    assert len(single) == 1 and "(17, 1) is" in msg
    st = nrgclustermps.scan_states(c) + nrgclustermps.spin_states(c)
    assert [x.head_sector for x in st] == [dict(Nf=16, Sz=0),
                                           dict(Nf=18, Sz=0),
                                           dict(Nf=17, Sz=5)]
    assert calls[-1] == (17, 5, 64)


@pytest.mark.parametrize("sector,match", [
    ((16, 1), "same parity"), ((17, -1), "must be >= 0")])
def test_charge_scan_refuses_a_bad_sector_before_any_solve(monkeypatch,
                                                           sector, match):
    fc, calls = scripted(monkeypatch)
    with pytest.raises(ValueError, match=match):
        nrgclustermps.charge_scan(fc, sector=sector)
    assert not calls


# ---------------------------------------------------------------------------
# Real heads: the dimer of test_nrgclustermps_api.py
# ---------------------------------------------------------------------------

KW = dict(API, z=Z, nkry=20, maxm=32, keep=200)


def test_cluster_didv_solves_every_twist_in_the_sector():
    """cluster_didv(sector=...) passes it to cluster_poles: every twist
    has its head in (9, 1), which is not the lowest sector, and records it
    as fixed."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        es, A, info = nrgclustermps.cluster_didv(
            ES, hcluster(MODEL), V, GAMMA, TIPS, 0.0, nz=2, info=True,
            itensor_version="python", sector=9,
            **{k: x for k, x in KW.items() if k != "z"})
    assert info["sectors"] == [(9, 1), (9, 1)]
    assert [r.head_scan["fixed"] for r in info["results"]] == [(9, 1)]*2
    assert np.all(np.isfinite(A["o0_up"]))


@pytest.mark.parametrize("version", ["python", 3])
def test_task_finds_a_lower_charge_below_a_head_chosen_by_hand(version):
    """A head of sector_state in a charge that is not the lowest of the
    head chain went through TASK and the route with converged True (hole
    hunt of 2026-12-18, finding 10). TASK sees it: the lowest Ritz energy
    of P(H - E0)P is a Rayleigh quotient of a state of charge Nf -+ 1, so
    on such a head it sits at minus the gap to the lower charge. The
    trimer of test_nrgclustermps_backends on 6 Wilson sites at maxm 24,
    where Nf = 8 is the lowest sector and Nf = 9 lies 4.0e-2 above it:
    on the Nf = 9 head the Ritz energy is E(8) - E(9) and TASK warns, on
    the Nf = 8 head it is positive and TASK is silent."""
    from dmrgpy import wilsonchain
    from test_impurity_cluster_nrg import CLUSTERS
    from test_nrgclustermps import TD
    eps, t = wilsonchain.wilson_chain(30, Lambda=2.0, band=(-0.5, 0.5),
                                      z=0.0, mesh="zp")
    fc = nrgclustermps.cluster_head_chain(
        hcluster(CLUSTERS["trimer"]), [0.6, 0.0, 0.8], TD, eps[:6], t[:5],
        mu=0.1, itensor_version=version, maxm=24, nsweeps=20)
    out = {}
    for nf in (8, 9):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c, e = nrgclustermps.sector_state(fc, nf)
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            p = nrgclustermps.tip_task_poles(c, 0, nkry=40)
        found = [w for w in wl if "TASK finds a state of charge" in
                 str(w.message)]
        out[nf] = (e, p["lowest_ritz"], len(found))
    (e8, r8, n8), (e9, r9, n9) = out[8], out[9]
    assert e8 < e9 - 3e-2
    assert r9 == pytest.approx(e8 - e9, abs=2e-3) and n9 == 1
    assert r8 > 3e-2 and n8 == 0
