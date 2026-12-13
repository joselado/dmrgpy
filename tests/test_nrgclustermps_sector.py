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

import pickle
import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgspectral
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import (ES, GAMMA, KW as API, MODEL, TIPS, V, Z,
                                    _never)
from test_nrgclustermps_scan import scan_warnings

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])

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


def test_the_fixed_lowest_sector_is_silent(monkeypatch):
    """sector=(17, 1), the lowest sector: the same head as the free scan,
    from the three sectors only, and no warning on the order. With the
    default starts the head is one solve at maxm 64, which warns; with
    starts=3 (two solves at maxm 64 that agree) nothing warns."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=(17, 1))
    assert c.head_sector == dict(Nf=17, Sz=1)
    single, rest = split(msgs)
    assert e0 == SCRIPT[(17, 1)][64] and len(single) == 1 and not rest
    assert sorted({k[:2] for k in calls}) == [(16, 0), (17, 1), (18, 0)]
    assert c.head_scan["fixed"] == (17, 1)
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=(17, 1), starts=3)
    assert e0 == SCRIPT[(17, 1)][64] and not msgs
    assert c.head_scan["spread"][(17, 1)] == 0.0


def test_a_neighbour_below_within_the_spread_is_silent(monkeypatch):
    """Two solves of (16, 0) at maxm 64 that differ by 4e-3 make the error
    of the order 4e-3, and (17, 1) is 3.4e-3 below the lower one, within
    twice that error: nothing warns. Without the spread it warns."""
    script = dict(SCRIPT)
    script[(16, 0)] = {32: -1.8839674, 64: [-1.88399, -1.88399 + 4e-3]}
    fc, calls = scripted(monkeypatch, script)
    c, e0, msgs = scan(fc, sector=16, starts=3)
    assert e0 == -1.88399 and not msgs
    assert c.head_scan["spread"][(16, 0)] == pytest.approx(4e-3)
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=16, starts=3)
    assert e0 == -1.88399 and len(msgs) == 1 and "(17, 1) is" in msgs[0]


def test_starts_one_with_a_fixed_sector(monkeypatch):
    """starts=1: the three sectors are scanned once at maxm 32, and only
    the head is solved at maxm 64. The neighbour (17, 1) is known at maxm
    32 only, which can only put it higher, and it is still 3.1e-3 below
    the head: the warning fires. The head is one solve at maxm 64, which
    warns too. scan_states solves the two neighbours at
    maxm 64."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=16, starts=1)
    assert calls == [(15, 1, 32), (16, 0, 32), (17, 1, 32), (16, 0, 64)]
    assert c.head_sector == dict(Nf=16, Sz=0) and e0 == SCRIPT[(16, 0)][64]
    assert c.head_scan["solved"] == {} and c.head_scan["gains"] is None
    single, (msg,) = split(msgs)
    assert len(single) == 1 and "starts=1" in single[0]
    assert "(17, 1) is 0.00309 below" in msg
    nrgclustermps.scan_states(c)
    assert calls[4:] == [(15, 1, 64), (17, 1, 64)]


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


def test_a_fixed_sector_at_the_end_of_the_charges(monkeypatch):
    """Nf = 0 and Nf = 36, the empty and the full head, have one
    neighbour."""
    script = {(0, 0): {32: 1.0, 64: 1.0}, (1, 1): {32: 0.5, 64: 0.5},
              (35, 1): {32: 0.5, 64: 0.5}, (36, 0): {32: 1.0, 64: 1.0}}
    for nf, keys in ((0, [(0, 0), (1, 1)]), (36, [(35, 1), (36, 0)])):
        fc, calls = scripted(monkeypatch, script)
        c, e0, msgs = scan(fc, sector=nf)
        assert sorted(c.head_scan["solves"]) == keys
        assert c.head_sector == dict(Nf=nf, Sz=0)
        assert c.head_scan["fixed"] == (nf, 0)
        assert c.head_scan["span"] == (keys[0][0], keys[1][0])
        single, rest = split(msgs)
        # the neighbour is 0.5 below, and the head is one solve at maxm 64
        assert len(rest) == 1 and len(single) == 1


@pytest.mark.parametrize("sector,match", [
    (True, "integer Nf or a pair"), (17.0, "integer Nf or a pair"),
    ("17", "integer Nf or a pair"), ((17,), "integer Nf or a pair"),
    ((17, 1, 0), "integer Nf or a pair"), ((17, True), "integer Nf or a pair"),
    ((17, 1.0), "integer Nf or a pair"), (np.array([17, 1]),
                                          "integer Nf or a pair"),
    (-1, "Nf must be 0..36"), (37, "Nf must be 0..36"),
    ((16, 1), "same parity"), ((16, 18), "2Sz is at most"),
    ((17, -1), "must be >= 0"), ((34, -4), "must be >= 0")])
def test_charge_scan_refuses_a_bad_sector_before_any_solve(monkeypatch,
                                                           sector, match):
    fc, calls = scripted(monkeypatch)
    with pytest.raises(ValueError, match=match):
        nrgclustermps.charge_scan(fc, sector=sector)
    assert not calls


@pytest.mark.parametrize("kw", [dict(ne=3), dict(span=2)])
def test_charge_scan_refuses_ne_or_span_with_a_sector(monkeypatch, kw):
    """sector= fixes the head, so an ne or a span, which only a free scan
    reads, is refused before any solve."""
    fc, calls = scripted(monkeypatch)
    with pytest.raises(ValueError, match="ne and span are not read"):
        nrgclustermps.charge_scan(fc, sector=17, **kw)
    assert not calls


def test_cluster_poles_refuses_ne_with_a_sector():
    """In cluster_poles and cluster_didv too, before the head chain is
    built."""
    kw = dict(API, itensor_version="python")
    with pytest.raises(ValueError, match="ne is not read"):
        nrgclustermps.cluster_poles(_never, V, GAMMA, TIPS, sector=8, ne=2,
                                    **kw)
    with pytest.raises(ValueError, match="ne is not read"):
        nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, nz=2,
                                   sector=8, ne=2, **kw)


def test_integer_types_are_taken():
    """NumPy integers and a list are a sector too; the result is a pair of
    Python ints."""
    f = nrgclustermps._check_sector
    assert f(np.int64(17), 18) == (17, 1)
    assert f([np.int32(16), 2], 18) == (16, 2)
    assert f((17, 3), 18) == (17, 3)
    assert f(None, 18) is None
    assert all(type(x) is int for x in f((np.int64(16), np.int64(0)), 18))


@pytest.mark.parametrize("sector,match", [
    (17, "Nf must be 0..16"), ((8, 1), "same parity"),
    ((8, 10), "2Sz is at most"), ((8, -2), "must be >= 0"),
    (True, "integer Nf"), ("8", "integer Nf")])
def test_cluster_poles_refuses_a_bad_sector_before_any_solve(sector, match):
    """The head of the dimer on NH = 6 Wilson sites has 8 sites, so Nf is
    0..16. Each refusal comes before the head chain is built (hcluster is
    never called), in cluster_poles and in cluster_didv."""
    kw = dict(API, itensor_version="python")
    with pytest.raises(ValueError, match=match):
        nrgclustermps.cluster_poles(_never, V, GAMMA, TIPS, sector=sector,
                                    **kw)
    with pytest.raises(ValueError, match=match):
        nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, nz=2,
                                   sector=sector, **kw)


def test_the_twist_scatter_names_sector():
    s = {"a_up": 0.2}
    with pytest.warns(RuntimeWarning, match="give sector= to solve every "
                      "twist in one sector"):
        nrgclustermps._warn_twist_scatter(s, [(7, 1), (8, 0)])
    with pytest.warns(RuntimeWarning) as wl:
        nrgclustermps._warn_twist_scatter(s, [(7, 1), (7, 1)])
    assert all("sector=" not in str(w.message) for w in wl)


# ---------------------------------------------------------------------------
# Real heads: the dimer of test_nrgclustermps_api.py
# ---------------------------------------------------------------------------

KW = dict(API, z=Z, nkry=20, maxm=32, keep=200)
# Measured on 2026-12-12 over unseeded repeats of cluster_poles at KW in
# one process, free and with sector=(8, 0) together (10 runs on "python",
# 8 on v3). The head energy spread over 5.0e-6 on "python" and 6.7e-15 on
# v3. The largest difference of two curves was 3.6e-2 of the peak on
# "python" (median 2.6e-2) and 3.55e-2 on v3. On v3 the head energy was
# the same to 1e-14 in every run, and the difference came from the first
# run of the process alone, free, against all the others, free and fixed,
# which agreed to 4e-11 (its tail had 2200 poles against 2199). That was
# the plain basis of a 2Sz = 0 head handing over its up or its down
# spectrum (audit_2026_12_13, finding 1). With the basis closed under the
# flip, measured again on 2026-12-13 (6 runs on "python", 4 on v3, free
# and fixed alternating): v3 1.2e-4 of the peak, energies to 1.3e-15;
# "python" 8.9e-2 at w = -0.077, energies over 4.2e-6, with 39 to 44
# states in the basis, since the flipped directions it joins follow the
# truncation of "python". The bounds are about twice the largest value.
# Those 4 v3 runs sat at one position of the static seed counter of v3;
# over 8 positions (the counter moved by 0 to 7 solves before the test,
# 2026-12-13) the fixed head agreed with the free one to 1.2e-4 of the
# peak in 7 and ended 9.2e-8 higher in energy with a curve 8.5e-2 away in
# 1, which the full suite on a cluster hit. So a v3 head that the energy
# barely tells apart moves this curve by 8% (a lead of the record), and
# v3 takes the bound of "python".
TOL_ENERGY = 2e-5
TOL_CURVE = {3: 0.18, "python": 0.18}
_FREE = {}


def free_route(version):
    """cluster_poles of the dimer with the free scan, unseeded, cached per
    backend."""
    if version not in _FREE:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _FREE[version] = nrgclustermps.cluster_poles(
                hcluster(MODEL), V, GAMMA, TIPS, itensor_version=version,
                **KW)
    return _FREE[version]


def curve(r, floor):
    return nrgspectral.curve(ES, *r.by_operator["o0_up"], T=0.0,
                             omega_N=r.tail.omega_n[-1], b=0.6, floor=floor)


def head_chain(version):
    """The head chain that cluster_poles builds for the dimer at the twist
    Z, unsolved."""
    from dmrgpy import wilsonchain
    eps, t = wilsonchain.wilson_chain(API["n"], Lambda=API["Lambda"],
                                      band=(-API["D"], API["D"]), z=Z,
                                      mesh=API["mesh"])
    tD = nrgspectral.bath_hopping(GAMMA, D=API["D"], Lambda=API["Lambda"],
                                  mesh=API["mesh"])
    return nrgclustermps.cluster_head_chain(
        hcluster(MODEL), V, tD, eps[:API["nh"]], t[:API["nh"] - 1],
        mu=API["mu"], itensor_version=version, maxm=KW["maxm"])


@pytest.mark.parametrize("version", VERSIONS)
def test_the_free_sector_given_is_the_free_head(version):
    """sector= set to the sector the free scan picks, (8, 0) for this
    dimer: the same head sector, the same head energy within the noise of
    a solve, and the same curve within the noise of the starts. Measured
    over unseeded repeats (TOL_* above), free and fixed alike."""
    r0 = free_route(version)
    sec = (r0.sector["Nf"], r0.sector["Sz"])
    assert sec == (8, 0) and r0.head_scan["fixed"] is None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r1 = nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                                         itensor_version=version,
                                         sector=sec, **KW)
    assert r1.sector == r0.sector and r1.head_scan["fixed"] == sec
    assert r1.head_scan["extended"] == 0 and r1.head_scan["recheck"] == []
    assert abs(r1.head_energy - r0.head_energy) < TOL_ENERGY
    floor = nrgspectral.FLOOR*max(r0.tail.omega_n[-1], r1.tail.omega_n[-1])
    A0, A1 = curve(r0, floor), curve(r1, floor)
    assert np.max(np.abs(A1 - A0)) < TOL_CURVE[version]*np.max(A0)


@pytest.mark.parametrize("version", VERSIONS)
def test_a_neighbour_given_on_a_real_head(version):
    """sector=9 on the dimer, whose lowest sector is (8, 0), about 0.09
    lower: the head is (9, 1), nothing is decided (fixed set, no scan
    past the edge, no recheck), and the warning names (8, 0)."""
    fc = head_chain(version)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, sector=9)
    msgs = scan_warnings(wl)
    assert c.head_sector == dict(Nf=9, Sz=1)
    s = c.head_scan
    assert s["fixed"] == (9, 1)
    assert s["extended"] == 0 and s["recheck"] == [] and s["gap"] is None
    assert sorted(s["solves"]) == [(8, 0), (9, 1), (10, 0)]
    single, (msg,) = split(msgs)
    # the head warns when it is one solve at maxm (a retry can add one)
    nfull = sum(1 for x in s["solves"][(9, 1)] if x["maxm"] == s["maxm"])
    assert len(single) == (nfull == 1)
    assert "(Nf, 2Sz) = (9, 1) of sector= is not the lowest" in msg
    assert "(8, 0) is" in msg


@pytest.mark.parametrize("version", VERSIONS)
def test_the_states_at_finite_temperature_follow_the_fixed_head(version):
    """At T > 0 with sector=(8, 2), a head of 2Sz other than Nf mod 2, the
    states that join the basis are the charge neighbours (7, 1) and
    (9, 1) and the spin state (8, 4) of the head's charge."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                                        itensor_version=version, T=0.03,
                                        sector=(8, 2), **KW)
    assert r.sector == dict(Nf=8, Sz=2) and r.head_scan["fixed"] == (8, 2)
    assert r.states == [dict(Nf=7, Sz=1), dict(Nf=9, Sz=1),
                        dict(Nf=8, Sz=4)]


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


def test_the_deferred_route_carries_the_fixed_sector():
    """cluster_poles(task="defer", sector=...) keeps fixed in the
    head_scan it saves, and finish_task returns it."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pending = nrgclustermps.cluster_poles(
            hcluster(MODEL), V, GAMMA, TIPS, itensor_version="python",
            task="defer", sector=(8, 0), info=True, check_basis=False, **KW)
        assert isinstance(pending, nrgclustermps.PendingTask)
        assert pending.cluster["fields"]["head_scan"]["fixed"] == (8, 0)
        r, info = nrgclustermps.finish_task(pickle.loads(pickle.dumps(
            pending)))
    assert r.head_scan["fixed"] == (8, 0) and r.sector == dict(Nf=8, Sz=0)
