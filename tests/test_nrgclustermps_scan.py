"""Tests of the several starts of nrgclustermps.charge_scan (2026-12-11).

A sector solve of a cluster head can stop in an excited state of its
sector. On the cluster M2 of
docs/new_methods/impurity_cluster_nrg/calibrate_certificates.py (four
Hubbard orbitals on 14 Wilson sites, 3 electrons in the cluster) the scan
at maxm 32 gave, on "python" in three repeats with the same seed and on
v3 in one repeat of two,

    (16, 0) -1.8839674, (17, 1) -1.8801279, (18, 0) -1.8832578,

and picked Nf = 16, while the sector Nf = 17 has -1.887085 at maxm 32 (v3,
the other repeat) and -1.8874025 at maxm 64: the scan solve of Nf = 17
stopped 7e-3 above its lowest state (Triton job 22230298). Over 8 new
starts of that sector at maxm 32, 3 stopped there on v3 and 1 on
"python", with <S^2> = 1.71, a state of mixed spin that the truncation
holds; at maxm 64 none of 8 did on either backend, and a sweep at maxm
64 from a state that had stopped high came down to the lowest state.

The selection logic is tested here on scripted solves with those
energies, since one M2 solve takes about a minute: sector_state is
replaced by a function that hands out the energies of a script. The
energies at maxm 64 of Nf = 16 and 18 are set next to their maxm 32
values, and the higher state of Nf = 17 at maxm 64 was never seen: it is
there to script a solve at maxm 64 that misses. One test runs a real
small head, and one, off by default, the cluster M2 itself."""

import os
import sys
import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])

# the two states of the sector Nf = 17 of M2, and its neighbours
LOW32, LOW64 = -1.887085, -1.8874025 # measured
HIGH32 = -1.8801279 # measured
HIGH64 = -1.88015 # never seen: no start at maxm 64 stopped high
E16 = {32: -1.8839674, 64: -1.88399} # 32 measured, 64 set
E18 = {32: -1.8832578, 64: -1.88326} # 32 measured, 64 set
# the next charges, set well above: a scan whose lowest sector is at its
# edge goes on to them (SCAN_EXTEND) and stops there
E15 = {32: -1.8700, 64: -1.8701} # set
E19 = {32: -1.8700, 64: -1.8701} # set


def scripted(monkeypatch, e17):
    """A head of the shape of M2 and a sector_state that hands out the
    scripted energies: e17 is {maxm: [the energy of each solve of Nf = 17
    at that maxm, in order]}. Returns (fc, calls), calls the list of
    (Nf, maxm) of every solve."""
    fc = types.SimpleNamespace(impurity=[0, 1, 2, 3],
                               wilson=list(range(4, 18)), maxm=64,
                               nsweeps=30)
    left = {m: list(x) for m, x in e17.items()}
    calls = []

    def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        m = chain.maxm if maxm is None else maxm
        calls.append((Nf, m))
        e = ({15: E15, 16: E16, 18: E18, 19: E19}[Nf][m] if Nf != 17
             else left[m].pop(0))
        c = types.SimpleNamespace(
            maxm=m, nsweeps=chain.nsweeps if nsweeps is None else nsweeps,
            head_sector=dict(Nf=Nf, Sz=Nf % 2 if Sz is None else Sz),
            head_energy=e, head_source=chain)
        return c, e

    monkeypatch.setattr(nrgclustermps, "sector_state", fake)
    return fc, calls


def scan_warnings(wl):
    """The messages of charge_scan itself (they start with its name and a
    colon), without the ExperimentalWarning of its capability."""
    return [str(w.message) for w in wl
            if str(w.message).startswith("charge_scan: ")]


def not_edge(msgs):
    """msgs without the warning of a lowest sector at the edge of the
    scan, which is right for a head whose lowest sector is n0 - 1 and is
    not what these tests are about (test_nrgclustermps_review.py has
    it)."""
    return [m for m in msgs if "at the edge of the scan" not in m]


def test_start_spread_counts_only_what_the_truncation_cannot_explain():
    """The spread of the solves of a sector over their starts: a solve
    above another one of the same or of a smaller bond dimension counts,
    a solve below one of a smaller bond dimension does not, since the
    truncation explains it. With no two solves at one bond dimension the
    spread is unknown, None, never 0 (test_audit_2026_12_13_scanspread.py):
    one solve at maxm 32 and one at maxm 64 is one draw at maxm 64."""
    f = nrgclustermps._start_spread
    assert f([dict(maxm=32, energy=HIGH32), dict(maxm=64, energy=LOW64)]) \
        is None
    assert f([dict(maxm=32, energy=LOW32), dict(maxm=64, energy=HIGH64)]) \
        is None
    assert f([dict(maxm=32, energy=LOW32), dict(maxm=64, energy=HIGH64),
              dict(maxm=64, energy=HIGH64)]) == pytest.approx(HIGH64 - LOW32)
    assert f([dict(maxm=32, energy=HIGH32), dict(maxm=64, energy=LOW64),
              dict(maxm=64, energy=LOW64)]) == 0
    assert f([dict(maxm=64, energy=LOW64), dict(maxm=64, energy=HIGH64)]) \
        == pytest.approx(HIGH64 - LOW64)
    assert f([dict(maxm=32, energy=LOW32)]) is None


def test_a_scan_solve_that_stops_high_no_longer_decides(monkeypatch):
    """The scan of Nf = 17 stops in the higher state and the solve at
    maxm 64 finds the lower one: the head is Nf = 17 with the energy at
    maxm 64, with no warning, since nothing shows a start that stopped
    high (the scan can be the truncation). The energies of the scan are
    returned as they were, every solve is recorded, and the states of the
    other sectors at maxm 64 serve the hand-over at T > 0 without a new
    solve. The scan of Nf = 17 gained 7.3e-3 on its way to maxm 64, more
    than the 3.4e-3 between Nf = 17 and 16 there, so the scan cannot have
    checked their order and both are solved once more at maxm 64
    (recheck, 2026-12-12); here they find the same states. With starts=1,
    the route before 2026-12-11, the same solves give Nf = 16."""
    fc, calls = scripted(monkeypatch, {32: [HIGH32], 64: [LOW64, LOW64]})
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
    assert not scan_warnings(wl)
    assert c.head_sector == dict(Nf=17, Sz=1) and c.maxm == 64
    assert e0 == LOW64 and c.head_energy == LOW64
    assert en == {(16, 0): E16[32], (17, 1): HIGH32, (18, 0): E18[32]}
    assert calls == [(16, 32), (17, 32), (18, 32), (16, 64), (17, 64),
                     (18, 64), (17, 64), (16, 64)]
    scan = c.head_scan
    assert scan["energies"] == en and scan["starts"] == 2
    assert scan["scan_maxm"] == 32 and scan["maxm"] == 64
    assert scan["solves"][(17, 1)] == [dict(maxm=32, energy=HIGH32),
                                       dict(maxm=64, energy=LOW64),
                                       dict(maxm=64, energy=LOW64)]
    assert scan["recheck"] == [(17, 1), (16, 0)]
    assert scan["gap"] == pytest.approx(E16[64] - LOW64)
    assert scan["gains"][(17, 1)] == pytest.approx(HIGH32 - LOW64)
    assert scan["lowest"] == {(16, 0): E16[64], (17, 1): LOW64,
                              (18, 0): E18[64]}
    # (18, 0), not rechecked, has one solve at maxm 64: unknown
    assert scan["spread"] == {(16, 0): 0.0, (17, 1): 0.0, (18, 0): None}
    assert scan["states"] is None
    st = nrgclustermps.scan_states(c)
    assert len(calls) == 8 # nothing solved again
    assert [s.head_sector["Nf"] for s in st] == [16, 18]
    assert [s.maxm for s in st] == [64, 64]
    assert nrgclustermps.scan_states(c)[0] is st[0]

    fc, calls = scripted(monkeypatch, {32: [HIGH32], 64: [LOW64]})
    c, e0, en = nrgclustermps.charge_scan(fc, ne=3, starts=1)
    # Nf = 16 is at the edge, so the scan goes on to Nf = 15, which is
    # higher, and stops
    assert c.head_sector == dict(Nf=16, Sz=0) and e0 == E16[64]
    assert calls == [(16, 32), (17, 32), (18, 32), (15, 32), (16, 64)]
    assert c.head_scan["span"] == (15, 18) and c.head_scan["extended"] == 1
    assert c.head_scan["solved"] == {}
    nrgclustermps.scan_states(c) # solves the two neighbours of Nf = 16
    assert calls[5:] == [(15, 64), (17, 64)]


def test_a_head_solve_above_its_scan_is_solved_again(monkeypatch):
    """The scan of Nf = 17 finds the lower state and the solve at maxm 64
    stops in the higher one, above the scan: a larger bond dimension
    cannot raise the energy, so that solve missed, and the sector is
    solved once more. The head is the lower state at maxm 64, and the
    spread of the starts (7.25e-3, above half the 3.4e-3 to Nf = 16) goes
    into the warning on the order of the sectors, which names starts.
    With starts=1 the head had this hole too: its solve at maxm 64 is
    checked against the scan in the same way."""
    for starts, ncalls in ((2, 7), (1, 5)):
        fc, calls = scripted(monkeypatch, {32: [LOW32], 64: [HIGH64, LOW64]})
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            c, e0, en = nrgclustermps.charge_scan(fc, ne=3, starts=starts)
        assert c.head_sector == dict(Nf=17, Sz=1) and c.maxm == 64
        assert e0 == LOW64
        assert len(calls) == ncalls and calls[-1] == (17, 64)
        assert c.head_scan["spread"][(17, 1)] == pytest.approx(
            HIGH64 - LOW64)
        (msg,) = scan_warnings(wl)
        assert "spread of the solves" in msg and "starts=%d" % starts in msg
        assert "3 solves of Nf = 17" in msg


def test_a_sector_that_never_reaches_its_scan_returns_the_scan(monkeypatch):
    """Every solve of Nf = 17 at maxm 64, the first and the SCAN_RETRIES
    more, stops above the scan: the head returned is the state of the
    scan, at maxm 32, the lowest state known, with a warning that says so
    and names starts."""
    n = 1 + nrgclustermps.SCAN_RETRIES
    fc, calls = scripted(monkeypatch, {32: [LOW32], 64: [HIGH64]*n})
    with pytest.warns(RuntimeWarning, match="all stopped above the energy "
                      "of its scan") as wl:
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
    assert c.head_sector == dict(Nf=17, Sz=1)
    assert c.maxm == 32 and e0 == LOW32 and c.head_energy == LOW32
    assert calls.count((17, 64)) == n
    assert any("the %d solves of the lowest sector Nf = 17" % n in m
               and "starts=2" in m for m in scan_warnings(wl))
    assert c.head_scan["lowest"][(17, 1)] == LOW32


def test_starts_that_all_stop_high_are_not_seen(monkeypatch):
    """The limit of several starts, stated in charge_scan: when both
    solves of Nf = 17 stop in the higher state, no warning on the spread
    shows it, and the head is Nf = 16. Nf = 16 is n0 - 1, at the edge of
    the scan, so the scan goes on to Nf = 15 and finds it higher. With a
    share p of the starts that stop high this happens with p^starts. The
    head rests on one solve at maxm 64, so its spread is unknown (None,
    not the 0 reported before 2026-12-13) and the one warning says so and
    names starts. A third start that finds the lower state gives Nf = 17,
    and the two solves at maxm 64 that differ go into the warning."""
    fc, calls = scripted(monkeypatch, {32: [HIGH32], 64: [HIGH64]})
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
    msgs = scan_warnings(wl)
    assert c.head_sector == dict(Nf=16, Sz=0)
    (msg,) = msgs
    assert "Nf = 16 rests on a single solve at maxm = 64" in msg
    assert "starts=2" in msg and "starts=3 gives two solves" in msg
    assert c.head_scan["span"] == (15, 18)
    assert c.head_scan["spread"][(17, 1)] is None
    assert c.head_scan["spread"][(16, 0)] is None

    # the gain of Nf = 17 from its scan (7.3e-3) is above its gap to
    # Nf = 16 (3.4e-3), so both are solved once more (recheck)
    fc, calls = scripted(monkeypatch, {32: [HIGH32],
                                       64: [HIGH64, LOW64, LOW64]})
    with pytest.warns(RuntimeWarning, match="spread of the solves"):
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3, starts=3)
    assert c.head_sector == dict(Nf=17, Sz=1) and e0 == LOW64
    assert len(calls) == 11 and c.head_scan["recheck"] == [(17, 1), (16, 0)]


def test_solver_noise_is_not_a_miss(monkeypatch):
    """A solve at maxm 64 that ends above the scan by less than START_TOL
    is the same state: it is kept, nothing is solved again and nothing
    warns about a miss. The head is one solve at maxm 64, so the one
    warning is the one of a head with an unknown spread."""
    fc, calls = scripted(monkeypatch, {32: [LOW32], 64: [LOW32 + 1e-9]})
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
    assert c.maxm == 64 and e0 == LOW32 + 1e-9
    (msg,) = scan_warnings(wl)
    assert len(calls) == 6 and "rests on a single solve" in msg
    assert c.head_scan["spread"][(17, 1)] is None


@pytest.mark.parametrize("starts", [0, -1, True, 1.5, "2"])
def test_starts_is_checked_before_any_solve(monkeypatch, starts):
    fc, calls = scripted(monkeypatch, {32: [LOW32], 64: [LOW64]})
    with pytest.raises(ValueError, match="starts must be an integer"):
        nrgclustermps.charge_scan(fc, ne=3, starts=starts)
    assert not calls


@pytest.mark.parametrize("version", VERSIONS)
def test_two_starts_on_a_real_head(version, monkeypatch):
    """A dimer on 4 Wilson sites (the head of test_nrgclustermps.py,
    which converges to one state whatever the start): every sector has
    one solve at maxm 32 and one at maxm 64, the head is the solve at
    maxm 64 of Nf = 5, the spread of every sector is unknown (None, one
    solve at maxm 64 each), the one warning is that the head rests on a
    single solve at maxm 64 and names starts, and the tail at T > 0
    takes the two other states
    at maxm 64 without a new solve (6 solves in all, where the route
    before solved 3 + 1 + 2)."""
    from test_nrgclustermps import TD, hcluster, wilson
    from test_impurity_cluster_nrg import CLUSTERS
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(
        hcluster(CLUSTERS["dimer"]), [0.6, 0.8], TD, eps, t,
        itensor_version=version, maxm=64)
    real, calls = nrgclustermps.sector_state, []

    def spy(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        calls.append((Nf, chain.maxm if maxm is None else maxm))
        return real(chain, Nf, Sz, maxm=maxm, nsweeps=nsweeps)

    monkeypatch.setattr(nrgclustermps, "sector_state", spy)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc)
    msgs = scan_warnings(wl)
    # Nf = 5 is n0 - 1, so the scan went on to Nf = 4, which is higher,
    # and the edge does not warn; the head is one draw at maxm 64
    (msg,) = msgs
    assert "Nf = 5 rests on a single solve at maxm = 64" in msg
    assert "starts=3 gives two solves" in msg
    assert c.head_sector == dict(Nf=5, Sz=1) and c.maxm == 64
    scan = c.head_scan
    assert sorted(scan["solves"]) == [(4, 0), (5, 1), (6, 0), (7, 1)]
    for key, runs in scan["solves"].items():
        assert [r["maxm"] for r in runs] == [32, 64]
        assert runs[0]["energy"] == en[key]
        assert scan["spread"][key] is None
        # the bound of the scan energies of test_charge_scan_and_the_sum_
        # rule_of_the_enriched_basis; it held on both backends (Triton job
        # 22231938)
        assert abs(scan["lowest"][key] - runs[1]["energy"]) < 1e-6
    assert e0 == scan["lowest"][(5, 1)]
    # the scan states alone (states="auto" adds the spin state of 2Sz + 2,
    # one more solve, see spin_states)
    r = nrgclustermps.tail_poles(c, 1, {"o1": 1}, keep=None, T=0.03,
                                 states=nrgclustermps.scan_states(c))
    assert r.states == [dict(Nf=4, Sz=0), dict(Nf=6, Sz=0)]
    assert sorted(calls) == sorted([(nf, m) for nf in (4, 5, 6, 7)
                                    for m in (32, 64)])


@pytest.mark.skipif(not os.environ.get("DMRGPY_SCAN_M2"),
                    reason="about 15 minutes per backend: set DMRGPY_SCAN_M2=1")
@pytest.mark.parametrize("version", VERSIONS)
def test_the_scan_of_m2_finds_its_doublet(version):
    """The cluster M2 itself, off by default (set DMRGPY_SCAN_M2=1): with
    starts=4 the head is the sector (17, 1), whose energy at maxm 64 is
    -1.8874025, and the solves of every sector are recorded. It passed on
    both backends (26 minutes for the two, Triton job 22231938). The
    three solves of a sector at maxm 64 decide, and none of 16 starts of
    (17, 1) at maxm 64 stopped high, so a failure here on a draw would be
    news; the seed is set for "python", and v3 draws its starts from a
    counter of the process."""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "docs", "new_methods",
                                    "impurity_cluster_nrg"))
    import calibrate_certificates as cal
    from dmrgpy import nrgspectral, wilsonchain
    p, model, tips, v, mu, E, F, ops = cal.setup("M2")
    eps, t = wilsonchain.wilson_chain(cal.NWILSON, Lambda=cal.LAMBDA,
                                      band=(-cal.D, cal.D), z=0.0, mesh="zp")
    tD = nrgspectral.bath_hopping(p["Gamma"], D=cal.D, Lambda=cal.LAMBDA,
                                  mesh="zp")
    nh, ns = p["nh"], p["ns"]
    np.random.seed(0)
    fc = nrgclustermps.cluster_head_chain(
        cal.hcluster(model), v, tD, eps[:nh], t[:nh - 1], mu=mu,
        order=list(range(ns - 1, -1, -1)), itensor_version=version,
        maxm=64, nsweeps=30)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, ne=p["ne"], starts=4)
    print(version, c.head_sector, e0, c.head_scan["solves"],
          c.head_scan["spread"], scan_warnings(wl))
    assert c.head_sector == dict(Nf=17, Sz=1)
    assert e0 == pytest.approx(LOW64, abs=2e-5)
    assert all(len(x) == 4 for x in c.head_scan["solves"].values())
