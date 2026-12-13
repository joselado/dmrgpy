"""Regression of the spin route of nrgmps (the third hunt of
docs/audit_2026_12_13_hole_hunt.md, candidates cand2 and cand4 of the
spin route).

(A) head_tail_poles certified nothing about its TASK part: the Krylov run
had no check, and the TASK missing weight was returned and never read. On
one spin at rho J = 0.2 with a head of 10 Wilson sites at maxm 64, nkry 8
against 90 moved the curve by 0.173 of the peak above w_join/Lambda, with
no warning. It now carries the certificate of the cluster route
(nrgclustermps._TaskStop at TASK_TOL, read and not stopped on, so the
poles are those of nkry blocks to the bit) and warns naming nkry, and the
missing weight warns above TASK_MISSING_TOL naming maxm.

(B) A head of S >= 1 was closed under the flip R but not under S^+, so
the truncation split its multiplet in the tail like an anisotropy: a
triplet of 3 spins (11 Wilson sites, maxm 64) was 57% off the exact route
with its last shell split by 1.8e-2 omega_N. The hand-over now joins the
other members of the multiplet (su2="auto", as on the cluster route,
nrgclustermps.multiplet_members and _union_basis), and a doublet head,
which has no other member on its half of S^z, keeps the joined basis bit
for bit."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps, nrgspectral, ysr

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])
LAM = 4.0
_HEADS = {}
_EXACT = {}


def _solved(fc):
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, _ = nrgmps.head_state(fc)
    return c


def one_spin_head(version):
    """The head of cand2: one spin at rho J = 0.2, 10 Wilson sites, maxm
    64 (2Sz = 1)."""
    key = ("one", version)
    if key not in _HEADS:
        fc = ysr.spin_chain_on_metal(1, 10, JK=0.4*ysr.lambda_factor(LAM),
                                     Lambda=LAM, itensor_version=version)
        fc.maxm, fc.nsweeps = 64, 20
        _HEADS[key] = _solved(fc)
    return _HEADS[key]


TRIPLET = dict(ns=3, site=1, Js=0.01, JK=0.3, Lambda=LAM)


def triplet_head(version):
    """The head of cand4: 3 spins with the metal under the middle one, 11
    Wilson sites (Nf = 14, a triplet solved at 2Sz = 0), maxm 64."""
    key = ("triplet", version)
    if key not in _HEADS:
        p = dict(TRIPLET)
        fc = ysr.spin_chain_on_metal(p.pop("ns"), 11, itensor_version=version,
                                     **p)
        fc.maxm, fc.nsweeps = 64, 20
        _HEADS[key] = _solved(fc)
    return _HEADS[key]


def triplet_exact():
    """The exact route of the triplet chain at keep 800, as cand4."""
    if "triplet" not in _EXACT:
        _EXACT["triplet"] = nrgspectral.chain_poles(
            n=nrgmps.max_sites(LAM), keep=800, stop_tol=1e-4, stop_extra=6,
            **TRIPLET)
    return _EXACT["triplet"]


def doublet_head(version):
    """3 spins on 4 Wilson sites (Nf = 7, 2Sz = 1): a doublet."""
    key = ("doublet", version)
    if key not in _HEADS:
        fc = ysr.spin_chain_on_metal(3, 4, site=1, JK=0.4, Js=0.3,
                                     Lambda=LAM, itensor_version=version)
        fc.maxm, fc.nsweeps = 64, 20
        _HEADS[key] = _solved(fc)
    return _HEADS[key]


def _tail_poles(c, **kw):
    """head_tail_poles on the solved head c, its warnings recorded."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgmps.head_tail_poles(c, solved=True, **kw)
    return r, [str(w.message) for w in rec
               if issubclass(w.category, RuntimeWarning)]


# ---------------------------------------------------------------- (A) TASK


@pytest.mark.parametrize("version", VERSIONS)
def test_the_task_certificate_stops_nothing(version):
    """The certificate reads the Krylov run and does not end it: on one
    export of the head, the poles with the certificate are those of the
    plain run, to the bit (task_poles: a stop that never returns True),
    and the certificate describes nkry blocks."""
    from dmrgpy.ysr import tunneling_operators
    c = one_spin_head(version)
    inputs = nrgmps.task_inputs(c, tunneling_operators(c, site=len(
        c.impurity)))
    a = nrgmps.task_poles_from_inputs(inputs, nkry=20)
    b, x = nrgmps._task_certificate(inputs, 1.0, 20, nrgclustermps.TASK_TOL,
                                    1e-2, LAM, "fade", 0.0)
    assert x["nkry"] == 20 and x["tol"] == nrgclustermps.TASK_TOL
    assert x["stopped"] == [False] and x["converged"] in (True, False)
    assert x["checks"][0] >= 2 # the checks inside the run, and the end
    for key in ("omega", "weight", "residual", "dimension"):
        assert np.array_equal(a[key], b[key])
    # the wrapper: no certificate without tol
    assert nrgmps.head_task_poles(c, nkry=5)["krylov"] is None


@pytest.mark.parametrize("version", VERSIONS)
def test_a_short_krylov_space_warns_naming_nkry(version):
    """At nkry 8 the curve TASK feeds is not converged (0.173 of the peak
    from nkry 90 on v3, cand2), and with two checks needed in a row (every
    TASK_EVERY = 5 blocks) it cannot pass: a warning names nkry and the
    certificate says converged False. At the default nkry 90 nothing names
    nkry, and the TASK missing weight, 5e-16 of the sum rule on v3 there,
    does not warn."""
    c = one_spin_head(version)
    r8, w8 = _tail_poles(c, m=4, keep=400, nkry=8)
    assert any("nkry" in m and "Krylov" in m for m in w8), w8
    assert r8.task["krylov"]["converged"] is False
    # the warning is earned: the curve itself moved by more than the stop
    # tolerance between the two checks (the first check alone, change inf,
    # would hold any curve)
    assert r8.task["krylov"]["change"] > nrgclustermps.TASK_TOL
    assert r8.task["krylov"]["nkry"] == 8
    r90, w90 = _tail_poles(c, m=4, keep=400)
    assert not any("nkry" in m or "TASK" in m for m in w90), w90
    # measured on v3: at 90 blocks the curve passes its change test, while
    # the residual gate of the cluster route reads 1.97 (also at 180, where
    # the window weights moved by 0.4%), so the certificate says converged
    # False held by the residual, and the warning, which reads the change
    # only, stays quiet
    held = r90.task["krylov"]["held"]
    held = list(held) if isinstance(held, (list, tuple)) else [held]
    assert "change" not in held
    assert r90.task["missing_share"] <= nrgclustermps.TASK_MISSING_TOL
    assert r90.task["krylov"]["stopped"] == [False]


def test_task_missing_weight_warns_naming_maxm():
    """A TASK missing weight above TASK_MISSING_TOL of the sum rule warns
    naming maxm and not nkry (it does not depend on the Krylov space)."""
    p = dict(sum_rule=2.0, missing_weight=0.2, krylov=None)
    with pytest.warns(RuntimeWarning, match="raise maxm") as rec:
        nrgmps._warn_task(p, 90, 64)
    assert not any("nkry" in str(w.message) for w in rec)
    assert p["missing_share"] == pytest.approx(0.1)
    p = dict(sum_rule=2.0, missing_weight=np.nan, krylov=None)
    with pytest.warns(RuntimeWarning, match="raise maxm"): # NaN fails
        nrgmps._warn_task(p, 90, 64)


# ------------------------------------------------------------ (B) members


def _split(res, wN):
    """The spread of the lowest levels of 2Sz = -2, 0, 2 in the charge of
    the ground state of the last shell, in units of omega_N (cand4)."""
    lab = res.labels
    e = np.asarray(res.spectrum)
    g = lab[int(np.argmin(e))]
    low = []
    for s2 in (-2, 0, 2):
        ix = [i for i, x in enumerate(lab) if x == (g[0], s2)]
        low.append(float(np.min(e[ix])) if ix else np.nan)
    return (max(low) - min(low))/wN


@pytest.mark.parametrize("version", VERSIONS)
def test_a_triplet_head_joins_its_members(version):
    """The triplet head of cand4 (2Sz = 0, <S^2> = 1.957 on v3) builds one
    member, S^+|GS>, which joins with the flip images; its mixing,
    (2 - 1.957)/2 = 2.1e-2, is above SU2_TOL, so a warning of the mixing
    is expected and allowed. Measured on v3 at this maxm 64: the joined
    basis alone (su2=False) is 57% off the exact route from w_join/3 down
    to 1e-6 with the triplet of the last shell split by 1.8e-2 omega_N, and
    the members bring that to 45% and 8.8e-3 ("python" 45%); the rest is
    the truncation of the head, since at maxm 128 the same route is 16%
    off with a split of 1.7e-5 omega_N. So the test pins the improvement
    over su2=False, and the size at this maxm."""
    c = triplet_head(version)
    ex = triplet_exact()

    def measure(**kw):
        r, msgs = _tail_poles(c, m=4, keep=800, task=False, **kw)
        pos = np.logspace(np.log10(r.w_join/3.0), -6, 80)
        es = np.concatenate([-pos, pos[::-1]])
        floor = nrgspectral.FLOOR*max(r.omega_N, ex.omega_n[-1])
        A = nrgspectral.curve(es, r.omega, r.weight, omega_N=r.omega_N,
                              b=0.8, floor=floor)
        E = nrgspectral.curve(es, ex.omega, ex.weight,
                              omega_N=ex.omega_n[-1], b=0.8, floor=floor)
        m = E > 0.05*np.max(E)
        rel = float(np.max(np.abs(A[m] - E[m])/E[m]))
        return r, rel, _split(r.tail, r.omega_N)
    r, rel, split = measure()
    r0, rel0, split0 = measure(su2=False)
    print(version, "members: rel %.3e split %.3e chi %d; su2=False: rel "
          "%.3e split %.3e chi %d" % (rel, split, r.chi, rel0, split0,
                                      r0.chi))
    assert r.su2 is not None and r.su2["S"] == 1.0
    assert r.su2["members"] == 1
    assert r0.su2 is None and r0.chi < r.chi
    assert rel < 0.5 and rel < rel0 - 0.05
    assert split < 0.75*split0


@pytest.mark.parametrize("version", VERSIONS)
def test_a_doublet_head_keeps_the_joined_basis(version):
    """A doublet (2Sz = 1, S = 1/2) has no other member on its half of
    S^z, so su2="auto" builds none and hands over the basis of su2=False,
    the joined basis, with the same poles to 1e-10 of the largest weight
    (the tail of one head is the same to about 1e-15 from call to call)."""
    c = doublet_head(version)
    kw = dict(k0=1, keep=200, task=False, n_tail=20)
    np.random.seed(1)
    ra, _ = _tail_poles(c, **kw)
    np.random.seed(1)
    rb, _ = _tail_poles(c, su2=False, **kw)
    assert ra.su2["S"] == 0.5 and ra.su2["members"] == 0
    assert rb.su2 is None and ra.chi == rb.chi
    x = np.logspace(-8, 0, 81)
    es = np.concatenate([-x[::-1], x])
    A = nrgspectral.curve(es, ra.omega, ra.weight, omega_N=ra.omega_N, b=0.8)
    B = nrgspectral.curve(es, rb.omega, rb.weight, omega_N=rb.omega_N, b=0.8)
    assert np.max(np.abs(A - B)) < 1e-10*np.max(np.abs(B))


def test_su2_keywords_are_checked_before_the_solve():
    """su2 is "auto", True or False, and su2=True needs the joined basis;
    both are refused before the head is solved."""
    fc = ysr.spin_chain_on_metal(1, 4, JK=0.4, Lambda=LAM,
                                 itensor_version="python")
    with pytest.raises(ValueError, match="su2 must be"):
        nrgmps.head_tail_poles(fc, su2="yes", task=False)
    with pytest.raises(ValueError, match="symmetric=False"):
        nrgmps.head_tail_poles(fc, su2=True, symmetric=False, task=False)
