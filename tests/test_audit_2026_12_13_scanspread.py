"""The spread of a sector of nrgclustermps.charge_scan is unknown, not 0,
when no two of its solves share a bond dimension (2026-12-13).

With scan_maxm below maxm the default starts=2 is one solve at scan_maxm
and one at maxm per sector. _start_spread counted only a solve above
another one of the same or a smaller bond dimension, so the pair gave a
spread of exactly 0.0, and the error of the order fell to START_TOL, as
if the starts had been measured to agree. The retry of a sector fires only
when its solve at maxm ends above its scan, which a truncation gain larger
than the offset of a solve stopped high hides, and with sector= there is
no recheck. On a head of 34 sites at maxm 128 one start of a sector in
four found its lowest state, the others in orthogonal local minima up to
1e-2 above it (docs/new_methods/impurity_cluster_nrg/
spin_control_design.md, Step 0), so a head was one draw at maxm whose
reported spread said 0. The lead measured it on a 6-site head at maxm 16
and scan_maxm 8 on v3: every sector "solves at maxm 8: 1, at maxm 16: 1,
spread 0.0", with sector= and in a free scan.

Now the spread is None there, the error of the order reads only the known
spreads, and a head that rests on a single solve at maxm warns, naming
starts. The selection is tested on scripted solves, as in
test_nrgclustermps_scan.py, and on that 6-site head on both backends,
where only what the recorded solves fix is asserted, since a retry can add
a solve and v3 draws its starts from a counter of the process."""

import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgspectral, wilsonchain

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])
SINGLE = "rests on a single solve"

# {(Nf, 2Sz): {maxm: energy}} of a scripted head of 18 sites, the energies
# of test_nrgclustermps_sector.py: (17, 1) is the lowest sector, 3.4e-3
# below (16, 0), and every gain from the scan is far below that gap, so a
# free scan rechecks nothing
SCRIPT = {(15, 1): {32: -1.8700, 64: -1.8701},
          (16, 0): {32: -1.8839674, 64: -1.88399},
          (17, 1): {32: -1.887085, 64: -1.8874025},
          (18, 0): {32: -1.8832578, 64: -1.88326}}


def scripted(monkeypatch):
    """A head of 18 sites at maxm 64 and a sector_state that hands out the
    energies of SCRIPT. Returns (fc, calls), calls the (Nf, 2Sz, maxm) of
    every solve."""
    fc = types.SimpleNamespace(impurity=[0, 1, 2, 3],
                               wilson=list(range(4, 18)), maxm=64,
                               nsweeps=30)
    calls = []

    def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        Sz = Nf % 2 if Sz is None else Sz
        m = chain.maxm if maxm is None else maxm
        calls.append((Nf, Sz, m))
        e = SCRIPT[(Nf, Sz)][m]
        return types.SimpleNamespace(
            maxm=m, nsweeps=chain.nsweeps if nsweeps is None else nsweeps,
            head_sector=dict(Nf=Nf, Sz=Sz), head_energy=e,
            head_source=chain), e

    monkeypatch.setattr(nrgclustermps, "sector_state", fake)
    return fc, calls


def scan(fc, **kw):
    """charge_scan and its own warnings."""
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc, **kw)
    return c, e0, [str(w.message) for w in wl
                   if str(w.message).startswith("charge_scan: ")]


@pytest.mark.parametrize("kw", [dict(ne=3), dict(sector=17)])
def test_one_solve_at_maxm_is_an_unknown_spread(monkeypatch, kw):
    """The default starts=2 with scan_maxm 32 below maxm 64: one solve of
    every sector at each, so every spread is None, and the head (17, 1)
    rests on its single solve at maxm 64, which warns once, naming starts
    and that starts=3 gives two solves at maxm. The free scan and sector=
    alike, and nothing else warns: the order is not read on an unknown
    error."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, **kw)
    assert c.head_sector == dict(Nf=17, Sz=1) and e0 == SCRIPT[(17, 1)][64]
    assert len(calls) == 6 and c.head_scan["recheck"] == []
    assert c.head_scan["spread"] == {(16, 0): None, (17, 1): None,
                                     (18, 0): None}
    (msg,) = msgs
    assert SINGLE in msg and "at maxm = 64" in msg
    assert "starts=2" in msg and "starts=3 gives two solves at maxm = 64" \
        in msg
    assert "head_scan['spread']" in msg


@pytest.mark.parametrize("kw", [dict(ne=3), dict(sector=17)])
def test_two_solves_at_maxm_that_agree_are_measured(monkeypatch, kw):
    """starts=3: two solves of every sector at maxm 64, which agree, so
    every spread is 0.0, a number, and nothing warns."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, starts=3, **kw)
    assert c.head_sector == dict(Nf=17, Sz=1) and e0 == SCRIPT[(17, 1)][64]
    assert len(calls) == 9 and not msgs
    for key, s in c.head_scan["spread"].items():
        assert isinstance(s, float) and s == 0.0, key


def test_a_scan_at_maxm_counts_as_a_solve_there(monkeypatch):
    """scan_maxm at maxm: the scan is a solve at maxm, so starts=2 gives
    two there, a measured spread and no warning; starts=1 is the scan
    alone, and the warning says that starts=2 gives two solves at maxm."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, ne=3, scan_maxm=64)
    assert not msgs and all(s == 0.0 for s in c.head_scan["spread"].values())
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, ne=3, scan_maxm=64, starts=1)
    assert len(calls) == 3 and c.head_scan["spread"][(17, 1)] is None
    (msg,) = msgs
    assert SINGLE in msg and "starts=1" in msg
    assert "starts=2 gives two solves at maxm = 64" in msg


def test_a_neighbour_below_with_an_unknown_spread(monkeypatch):
    """sector=16, whose neighbour (17, 1) is 3.4e-3 below: with the
    default starts no spread is measured, so the bound is START_TOL alone
    and the warning says that the spread was not measured and that the
    head solve may have stopped high, besides the warning on the single
    solve of the head. With starts=3 the spreads are measured (0) and the
    warning reads the error of the order."""
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=16)
    single = [m for m in msgs if SINGLE in m]
    (msg,) = [m for m in msgs if SINGLE not in m]
    assert len(single) == 1 and "(16, 0) of sector=" in single[0]
    assert "(17, 1) is 0.00341 below" in msg and "not measured" in msg
    assert "raise starts" in msg and "as asked" in msg
    fc, calls = scripted(monkeypatch)
    c, e0, msgs = scan(fc, sector=16, starts=3)
    (msg,) = msgs
    assert "(17, 1) is 0.00341 below" in msg
    assert "error of the order" in msg and "not measured" not in msg


# ---------------------------------------------------------------------------
# The 6-site head of the lead's measurement: two Hubbard orbitals on four
# Wilson sites, maxm 16, scan_maxm 8
# ---------------------------------------------------------------------------

U, E_LEVEL, T12, NH = 0.5, -0.25, 0.3, 4


def hcluster(fc, pos):
    out = 0
    for i in range(2):
        p = pos[i]
        out = out + E_LEVEL*(fc.Nup[p] + fc.Ndn[p]) + U*fc.Nup[p]*fc.Ndn[p]
    return out + T12*nrgclustermps._hop(fc, pos[0], pos[1])


def head(version):
    np.random.seed(0)
    eps, t = wilsonchain.wilson_chain(20, Lambda=2.0, band=(-0.5, 0.5),
                                      z=0.0, mesh="zp")
    tD = nrgspectral.bath_hopping(0.05, D=0.5, Lambda=2.0, mesh="zp")
    return nrgclustermps.cluster_head_chain(
        hcluster, [1.0, 0.3], tD, eps[:NH], t[:NH - 1],
        itensor_version=version, maxm=16, nsweeps=12)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("kw", [dict(ne=2), dict(sector=(6, 0))],
                         ids=["free", "sector"])
def test_the_spread_on_a_real_head(version, kw):
    """With the default starts every sector has one solve at maxm 8, and
    one or more at maxm 16 (a retry or the recheck can add one): the
    spread is None exactly when no bond dimension holds two solves, and
    the head warns, naming starts, exactly when it is one solve at maxm
    16. On v3 the lead measured one solve at each for every sector, so
    every spread None. With starts=3 every sector has two solves at maxm
    16 or more: every spread is a number and the head does not warn. How
    far two solves at maxm 16 may differ was not measured, so no bound is
    set on the number."""
    for starts in (None, 3):
        fc = head(version)
        c, e0, msgs = scan(fc, scan_maxm=8, starts=starts, **kw)
        scan_ = c.head_scan
        win = (c.head_sector["Nf"], c.head_sector["Sz"])
        if "sector" in kw:
            assert win == (6, 0) and scan_["fixed"] == (6, 0)
        for key, runs in scan_["solves"].items():
            ms = [r["maxm"] for r in runs]
            assert ms.count(8) == 1 and ms.count(16) >= (2 if starts else 1)
            repeated = any(ms.count(m) > 1 for m in set(ms))
            if repeated:
                assert isinstance(scan_["spread"][key], float)
                assert scan_["spread"][key] >= 0.0
            else:
                assert scan_["spread"][key] is None
        nfull = sum(1 for r in scan_["solves"][win] if r["maxm"] == 16)
        single = [m for m in msgs if SINGLE in m]
        assert len(single) == (nfull == 1 and c.maxm == 16)
        if single:
            assert "starts=2" in single[0]
            assert "starts=3 gives two solves at maxm = 16" in single[0]
        if starts == 3:
            assert not single
