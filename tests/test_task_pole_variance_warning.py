"""The TASK correlator checks its own poles (2026-12-02).

A pole that carries part of the curve and whose energy spread, the square
root of its two-site variance, is above the broadening delta is not one
line at that resolution: the one-site tangent space misses part of the
excitation, and the pole comes out displaced or split. On two spins on a
metal (8 sites, ED pole at 0.291217, ED weight 0.9341471645 at
omega=0.3) the pole sits at 0.29165 with sqrt(variance) = 1.13 delta,
and the curve at 0.3 is 1.8% high; the method now warns once per call,
names the keywords that move the pole, and still returns the curve.
"""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain, taskdmrg, ysr
from dmrgpy.pyitensor import task
from dmrgpy.ysrtk import zaverage

ED_POLE = 0.291217 # the ED pole near omega=0.3, 8 sites
ED_WEIGHT = 0.9341471645250949 # ED weight at omega=0.3, eta=0.02
ETA = 0.02


@pytest.fixture
def no_rounds(monkeypatch):
    """a default call that may not enlarge its tangent space by itself, so
    that it keeps the displaced pole and has to warn"""
    monkeypatch.setattr(task, "AUTO_WORK", 0.0)
    monkeypatch.setattr(task, "AUTO_FACTOR", 0.0)


def two_spins_on_metal(version):
    JK = 2*0.15*ysr.lambda_factor(2.0)
    fc = ysr.spin_chain_on_metal(2, 3, site=[0, 1], Js=0.3, JK=JK,
                                 Lambda=2.0, order="sides",
                                 itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 40, 1e-10
    return fc


def electron_pair(fc):
    X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
    return (X.get_dagger(), X)


def task_warnings(rec):
    return [w for w in rec if issubclass(w.category, taskdmrg.TaskPoleWarning)]


def call(fc, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        out = fc.get_dynamical_correlator(submode="TASK",
                                          name=electron_pair(fc),
                                          delta=ETA, **kw)
    return out, task_warnings(rec)


def heisenberg(n=6, version="python"):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1] \
            + sc.Sz[i]*sc.Sz[i + 1]
    sc.set_hamiltonian(h + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps, sc.cutoff = 64, 20, 0.
    return sc


@pytest.mark.parametrize("version", ["python"])
def test_displaced_pole_warns_once_and_curve_is_returned(version, no_rounds):
    fc = two_spins_on_metal(version)
    for es in (np.array([0.0, 0.3]), np.linspace(-1., 1., 201)):
        (x, y), tw = call(fc, es=es)
        assert len(tw) == 1 # one warning per call, however many lines
        assert tw[0].filename == __file__ # it points at the caller
        msg = str(tw[0].message)
        assert "expand_bonds" in msg and "cutoff" in msg
        assert "CVM_explicit" in msg
        line = [d for d in tw[0].message.poles
                if abs(d["omega"] - ED_POLE) < 0.01]
        assert len(line) == 1
        assert line[0]["omega"] == pytest.approx(0.29165, abs=5e-5)
        assert line[0]["spread"] > ETA
        # the curve is still there, with the error the warning is about
        k = int(np.argmin(np.abs(es - 0.3)))
        assert np.real(y[k])/ED_WEIGHT == pytest.approx(1.018, abs=2e-3)


def test_a_default_call_puts_the_pole_back_by_itself():
    """1.8 percent off in the plain tangent space"""
    (x, y), tw = call(two_spins_on_metal("python"), es=np.array([0.0, 0.3]))
    assert tw == []
    assert np.real(y[1]) == pytest.approx(ED_WEIGHT, rel=1e-3)


def test_expansion_puts_the_pole_back_and_silences_the_warning():
    fc = two_spins_on_metal("python")
    (x, y), tw = call(fc, es=np.array([0.0, 0.3]), expand_bonds=16,
                      expand_rounds=2)
    assert tw == []
    assert np.real(y[1]) == pytest.approx(ED_WEIGHT, rel=1e-5)


def test_return_poles_fills_the_variance_the_check_read(no_rounds):
    fc = two_spins_on_metal("python")
    es = np.array([0.0, 0.3])
    (_, _, p), tw = call(fc, es=es, return_poles=True)
    assert len(tw) == 1
    assert np.all(np.isfinite(p["variance"])) # every pole by default
    assert len(p["loose_poles"]) >= 1
    (_, _, q), tw = call(fc, es=es, return_poles=True, variance="relevant")
    assert len(tw) == 1
    v = q["variance"]
    checked = np.isfinite(v)
    # one pole per line above the share, NaN elsewhere
    share = taskdmrg.line_shares(q["omega"], q["weight"], es, ETA)
    assert np.all(share[checked] > taskdmrg.POLE_SHARE)
    assert 1 <= checked.sum() < len(v)
    near = np.abs(np.asarray(q["omega"]) - 0.29165) < 1e-3 # its copies
    assert np.isfinite(v[near]).sum() == 1 # one of them is read
    assert np.sqrt(np.nanmax(v[near])) > ETA
    # one copy of the split pole against the largest of all copies: they
    # differ by about 1%
    assert q["loose_poles"][0]["spread"] == pytest.approx(
        p["loose_poles"][0]["spread"], rel=3e-2)
    # variance=False: nothing computed, nothing checked
    (_, _, r), tw = call(fc, es=es, return_poles=True, variance=False)
    assert tw == [] and r["variance"] is None and r["loose_poles"] is None


@pytest.mark.parametrize("version", ["python"])
def test_converged_chain_does_not_warn(version):
    sc = heisenberg(version=version)
    es = np.linspace(-0.5, 5., 300)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        sc.get_dynamical_correlator(submode="TASK", name=(sc.Sz[2], sc.Sz[2]),
                                    es=es, delta=0.05)
        sc.get_dynamical_correlator(submode="TASK", name=(sc.Sx[0], sc.Sx[3]),
                                    es=es, delta=0.05)
    assert task_warnings(rec) == []


@pytest.mark.skipif(not cppext.available(3),
                    reason="v3 extension not compiled")
def test_python_and_v3_flag_the_same_line(no_rounds):
    lines = {}
    for version in ("python", 3):
        (_, _, p), tw = call(two_spins_on_metal(version),
                             es=np.array([0.0, 0.3]), return_poles=True)
        assert len(tw) == 1
        w, wt = np.asarray(p["omega"]), np.abs(p["weight"])
        near = np.abs(w - 0.29165) < 1e-3 # the copies of the split pole
        lines[version] = (wt[near].sum(),
                          np.max(np.sqrt(np.abs(p["variance"][near]))))
    # two solves of this chain put the spread between 1.121 and 1.151
    # delta, and the weight of the line between 6.97e-2 and 6.99e-2
    assert lines["python"][0] == pytest.approx(lines[3][0], rel=1e-2)
    assert lines["python"][1] == pytest.approx(lines[3][1], rel=5e-2)


def kondo(maxm):
    fc = ysr.kondo_chain(6, J=0.6, Lambda=2.0, itensor_version="python")
    fc.maxm, fc.nsweeps, fc.cutoff = maxm, 40, 1e-10
    return fc


@pytest.mark.parametrize("maxm,n", [pytest.param(8, 1, id="maxm8"),
                                    pytest.param(64, 0, id="maxm64")])
def test_stm_routes_warn_once(maxm, n, request):
    """get_stm_spectrum sums four TASK correlators and stm_poles four pole
    sets; each call gives one warning. At maxm=8 the 7-site Kondo chain
    has loose lines in all four when it may not enlarge the tangent space;
    the default call at maxm=64 has none (without the rounds one solve in
    about five leaves a line at the edge of the warning)."""
    if n: request.getfixturevalue("no_rounds")
    es = np.linspace(-1., 1., 101)
    fc = kondo(maxm)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        ysr.get_stm_spectrum(fc, es, delta=ETA, nkry=100)
    tw = task_warnings(rec)
    assert len(tw) == n
    if n:
        assert tw[0].filename == __file__
        assert str(tw[0].message).startswith("get_stm_spectrum")
        # electron and hole lines, the hole ones at negative bias
        om = [d["omega"] for d in tw[0].message.poles]
        assert min(om) < 0. < max(om)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        p = zaverage.stm_poles(fc, nkry=100, parity=False)
    assert len(task_warnings(rec)) == n
    assert (len(p["loose_poles"]) >= 1) == bool(n)
    assert np.isfinite(p["variance"]).sum() >= 1


def test_zaverage_warns_once_over_the_twists(no_rounds):
    es = np.linspace(-1., 1., 101)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        zaverage.zaverage_stm_spectrum(6, es, J=0.6, Lambda=2.0, nz=2,
                                       maxm=8, nsweeps=40, nkry=100,
                                       parity=False,
                                       itensor_version="python")
    tw = task_warnings(rec)
    assert len(tw) == 1
    assert str(tw[0].message).startswith("zaverage_stm_spectrum")


def test_int_pad_bonds_is_not_checked():
    """An int pad_bonds below the bound inflates the variance, so it is
    not read (return_poles still computes it, as before)."""
    fc = two_spins_on_metal("python")
    (_, _, p), tw = call(fc, es=np.array([0.0, 0.3]), pad_bonds=8,
                         return_poles=True)
    assert tw == [] and p["loose_poles"] is None


def test_a_vanishing_correlator_is_not_checked():
    """Poles of rounding weight (a correlator whose B|GS> vanishes) carry
    no line, whatever their variance."""
    w = np.array([0.1, 0.5, 0.9])
    wt = np.array([1e-34, 3e-34, 2e-34])
    var = np.array([1., 1., 1.])
    share = taskdmrg.line_shares(w, wt, np.linspace(0., 1., 11), ETA)
    assert len(taskdmrg.loose_poles(w, wt, var, share, ETA)) == 3
    assert taskdmrg.loose_poles(w, wt, var, share, ETA,
                                floor=taskdmrg.WEIGHT_FLOOR) == []
