"""Regressions of the 2026-12-13 hole hunt of nrgclustermps, one test (or
one group) per fix:

1. the keywords of the join, the certificates and TASK are refused
   before any solve, in head_tail_poles, cluster_poles and cluster_didv;
2. a certificate that is inf or NaN fails its bound, with one warning;
3. didv_from_twists reads T off the results and refuses twists that are
   not those of one average;
4. span reaches the charge scan from cluster_poles and cluster_didv, and
   the edge warning names sector=;
5. order= takes a NumPy permutation;
6. a term of zero coefficient does not set the default order;
7. a cluster that breaks the spin flip (a Zeeman field) is refused;
8. spin_states steps from the measured spin of the head.

Most tests need no solve: the solvers are replaced by functions that
fail when called, or the head chain is only built. The test of fix 8 on
a real head solves two small sectors at maxm 32."""

import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, nrgclustermps
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson
from test_nrgclustermps_api import (ES, GAMMA, KW as API, MODEL, TIPS, V,
                                    _never)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])


def _refuse(*args, **kwargs):
    raise AssertionError("a solver was called before the refusal")


def no_solver(monkeypatch):
    """Every step of head_tail_poles that solves or reads a state fails
    when called."""
    for name in ("tail_poles", "sector_state", "_task_stage", "scan_states",
                 "spin_states", "charge_scan"):
        monkeypatch.setattr(nrgclustermps, name, _refuse)


# ---------------------------------------------------------------------------
# 1. Refusals before any solve
# ---------------------------------------------------------------------------

BAD_TAIL = [
    (dict(b=0.0), "b, the broadening"), (dict(b=float("nan")), "b, the"),
    (dict(b=-1.0), "b, the"), (dict(b=True), "b, the"),
    (dict(es=[0.1, float("nan")]), "es, the energies"),
    (dict(es=[]), "es, the energies"),
    (dict(join="step"), "join must be"),
    (dict(window=0.5), "finite and above 1"),
    (dict(window=np.inf), "finite and above 1"),
    (dict(task=None), "task must be"), (dict(task=1), "task must be"),
    (dict(task="later"), "task must be"),
    (dict(states="x"), "states must be"),
    (dict(states=object()), "states must be"),
    (dict(keep=0), "keep must be"), (dict(keep=1.5), "keep must be"),
    (dict(nkry=0), "nkry must be"), (dict(nkry=-3), "nkry must be"),
    (dict(nkry=20.0), "nkry must be"),
    (dict(task_tol=0.0), "task_tol must be"),
    (dict(task_tol=float("nan")), "task_tol must be")]


@pytest.mark.parametrize("bad,match", BAD_TAIL)
def test_head_tail_poles_refuses_before_any_solve(monkeypatch, bad, match):
    """Each keyword that only a late step reads is refused at the top of
    head_tail_poles, inline and deferred: no tail, sector state, scan
    state or TASK is solved (they all fail here when called), and the
    head is not read (a bare object stands for it)."""
    no_solver(monkeypatch)
    c = types.SimpleNamespace()
    for task in (True, "defer"):
        kw = dict(dict(task=task, info=True), **bad)
        with pytest.raises(ValueError, match=match):
            nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, **kw)


def test_the_window_is_refused_before_the_states_of_finite_temperature(
        monkeypatch):
    """At T > 0 states="auto" solves the scan and spin states. A chain
    whose fade window cannot be read off its hoppings is refused before
    them: sector_state, scan_states and spin_states are never called."""
    no_solver(monkeypatch)
    c = types.SimpleNamespace(
        wilson_chain=(np.zeros(3), np.array([0.3, 0.2])),
        head_sector=dict(Nf=5, Sz=1),
        head_scan=dict(source=object(), states=None, energies={}))
    with pytest.raises(ValueError, match="three nonzero Wilson hoppings"):
        nrgclustermps.head_tail_poles(c, 0, {"o0": 0}, T=0.01, keep=None)


def _api(**change):
    kw = dict(API, itensor_version="python")
    kw.update(change)
    return kw


@pytest.mark.parametrize("bad,error,match", [
    (dict(join="step"), ValueError, "join must be"),
    (dict(window=0.5), ValueError, "finite and above 1"),
    (dict(task="later"), ValueError, "task must be"),
    (dict(task=None), ValueError, "task must be"),
    (dict(states="x"), ValueError, "states must be"),
    (dict(keep=0), ValueError, "keep must be"),
    (dict(b=0.0), ValueError, "b, the broadening"),
    (dict(nkry=-1), ValueError, "nkry must be"),
    (dict(task_tol=0.0), ValueError, "task_tol must be"),
    (dict(es=[np.inf]), ValueError, "es, the energies"),
    (dict(span=-1), ValueError, "span must be"),
    (dict(span=2, sector=8), ValueError, "span is not read"),
    (dict(nkyr=30), TypeError, "nkyr"),
    (dict(wilson=([0.0], [])), TypeError, "wilson="),
    (dict(c=None), TypeError, "c=")])
def test_cluster_poles_refuses_before_the_head_chain(monkeypatch, bad, error,
                                                     match):
    """In cluster_poles each refusal comes before the head chain is built
    (hcluster is never called) and so before charge_scan: the keywords of
    head_tail_poles, span, a keyword that cluster_poles sets itself
    (wilson, c) and one that no function of the route takes (a typo)."""
    monkeypatch.setattr(nrgclustermps, "charge_scan", _refuse)
    with pytest.raises(error, match=match):
        nrgclustermps.cluster_poles(_never, V, GAMMA, TIPS, **_api(**bad))
    if not set(bad) & {"b", "es"}: # arguments of cluster_didv itself
        with pytest.raises(error, match=match):
            nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, nz=2,
                                       **_api(**bad))


@pytest.mark.parametrize("bad,match", [
    (dict(b=0.0), "b must be"), (dict(b=float("nan")), "b must be"),
    (dict(omega0=-1.0), "omega0 must be"),
    (dict(spin_factor=float("nan")), "spin_factor must be")])
def test_cluster_didv_checks_its_own_keywords_before_the_twists(monkeypatch,
                                                                bad, match):
    """b, omega0 and spin_factor of cluster_didv are refused before the
    first twist is solved: cluster_poles is never called."""
    calls = []

    def fake(*args, **kwargs):
        calls.append(1)
        raise AssertionError("a twist was solved before the refusal")
    monkeypatch.setattr(nrgclustermps, "cluster_poles", fake)
    with pytest.raises(ValueError, match=match):
        nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, nz=4,
                                   **dict(_api(), **bad))
    assert not calls


# ---------------------------------------------------------------------------
# 2. Certificates that are not finite fail their bound
# ---------------------------------------------------------------------------

def _phase(half_weight=0.5, head_weight=0.0, error=None):
    """The data of phase A of head_tail_poles, by hand: one tip whose tail
    has two poles of weight head_weight each, a half head whose tail has
    them at half_weight (or a recorded failure, error), and a hand-over
    at k0 + 1 equal to the tail, so that handover_change is 0. No TASK."""
    om = np.array([-1e-3, 1e-3])
    r = types.SimpleNamespace(
        by_operator={"o0_up": (om, head_weight*np.ones(2))},
        ecut_next_min=None, ecut_next=np.array([]), omega_k0=0.1, chi=4,
        head_energy=-1.0, sector=dict(Nf=5, Sz=1), sector_energies={},
        states=[], su2=None)
    x = np.logspace(-5, 0, 60)
    half = dict(ch=None, head=None, error=error,
                by_operator=(None if error else
                             {"o0_up": (om, half_weight*np.ones(2))}))
    return dict(
        k0=1, tips={"o0": 0}, keep=None, T=0.0, basis="joined", task=False,
        nkry=30, w_join=0.1, window=2.0, join="fade", info=True,
        check_basis=True, b=0.5, task_tol=nrgclustermps.TASK_TOL, maxm=32,
        head=(-1.0, 32), nh=6, r=r, es=np.concatenate([-x[::-1], x]),
        half=half, th=None, tk=None,
        handover=dict(by_operator={"o0_up": r.by_operator["o0_up"]},
                      omega_k0=0.05, error=None),
        cost=dict(result=0.0, task=0.0, basis_change=0.0,
                  handover_change=0.0))


def _run_phase_b(P):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out, info = nrgclustermps._phase_b(P, 0.0, 0.0)
    return info, [str(w.message) for w in wl
                  if issubclass(w.category, RuntimeWarning)]


def test_an_infinite_basis_change_fails_with_one_warning():
    """A tip whose curve has a peak of zero on es, against a half head
    with weight, gives basis_change = inf (the inf branch of _change).
    It used to pass as converged without a word; now converged is False
    with one warning, and handover_change (0) passes. The same data with
    equal weights is converged and silent."""
    info, msgs = _run_phase_b(_phase(half_weight=0.5, head_weight=0.0))
    assert info["basis_change"]["max"] == np.inf
    assert info["handover_change"]["max"] == 0.0
    assert info["converged"] is False
    (msg,) = msgs
    assert "basis_change of o0_up is inf, not a finite number" in msg
    assert "check es and b" in msg
    info, msgs = _run_phase_b(_phase(half_weight=0.5, head_weight=0.5))
    assert info["basis_change"]["max"] == 0.0
    assert info["converged"] is True and not msgs


def test_a_failed_check_warns_once():
    """A check that raised (recorded in phase A) is inf for every tip and
    warned once, by the warning that quotes the error; the bound test
    after it does not warn a second time."""
    info, msgs = _run_phase_b(_phase(error=("RuntimeError", "boom")))
    assert info["basis_change"] == {"o0_up": np.inf, "max": np.inf}
    assert info["converged"] is False
    assert len(msgs) == 1 and "could not be computed" in msgs[0]
    assert "boom" in msgs[0]


def test_nan_fails_every_bound():
    """_over reads NaN and inf as above the bound, and _worst names a NaN
    certificate first; a NaN change of _change is the max."""
    assert nrgclustermps._over(float("nan"), 1.0)
    assert nrgclustermps._over(np.inf, 1.0)
    assert not nrgclustermps._over(0.5, 1.0)
    assert nrgclustermps._worst({"a": 2.0, "b": float("nan"),
                                 "max": 2.0}) == "b"
    A = {"a": np.array([1.0, 2.0]), "b": np.array([1.0, np.nan])}
    B = {"a": np.array([1.0, 1.0]), "b": np.array([1.0, 1.0])}
    ch = nrgclustermps._change(A, B, {"a": 2.0, "b": 1.0})
    assert np.isnan(ch["max"]) and ch["a"] == 0.5


# ---------------------------------------------------------------------------
# 3. The twists of one average
# ---------------------------------------------------------------------------

MODEL_FIELDS = dict(Gamma=0.05, D=0.5, Lambda=2.0, mesh="zp", n=30, nh=6,
                    mu=0.3, k0=1)


def twist(z, T=1e-3, weight=1.0, maxm=64, **change):
    """A result of cluster_poles at the twist z, by hand: one pole pair,
    the fields of the model (change replaces some), its T and maxm."""
    fields = dict(MODEL_FIELDS, **change)
    return types.SimpleNamespace(
        by_operator={"o0_up": (np.array([-5e-5, 5e-5]),
                               weight*np.array([0.5, 0.5]))},
        tail=types.SimpleNamespace(omega_n=np.array([1e-6])),
        sector=dict(Nf=7, Sz=1), T=T, z=z, maxm=maxm, **fields)


def test_twists_of_one_model_agree_to_the_last_bits():
    """One job per twist may run on another node: a mu, a Gamma or a T that
    differs in the last bits is the same model, and a 0-d array T (as
    np.load gives it) is a T."""
    es = np.linspace(-1e-3, 1e-3, 21)
    a = twist(0.0)
    b = twist(0.5, T=1e-3*(1 + 1e-15), mu=0.3*(1 + 1e-15),
              Gamma=0.05*(1 + 1e-15))
    nrgclustermps.didv_from_twists(es, [a, b])
    nrgclustermps.didv_from_twists(es, [a, twist(0.5)], T=np.array(1e-3))
    with pytest.raises(ValueError, match="differ in mu"):
        nrgclustermps.didv_from_twists(es, [a, twist(0.5, mu=0.31)])


def test_didv_from_twists_reads_t_off_the_results():
    """T defaults to the T of the results, and the curves are those of T
    given; results of mixed maxm are averaged."""
    es = np.linspace(-1e-3, 1e-3, 21)
    rs = [twist(0.0, maxm=32), twist(0.5, weight=1.1, maxm=64)]
    a, ea = nrgclustermps.didv_from_twists(es, rs)
    b, eb = nrgclustermps.didv_from_twists(es, rs, 1e-3)
    assert np.array_equal(a["o0_up"], b["o0_up"])
    assert np.all(np.isfinite(a["o0_up"]))


@pytest.mark.parametrize("rs,T,match", [
    ([twist(0.0), twist(0.5)], 0.0, "solved at T = 0.001"),
    ([twist(0.0), twist(0.5)], 1e-2, "solved at T = 0.001"),
    ([twist(0.0), twist(0.5, T=2e-3)], None, "different T"),
    ([twist(0.0), twist(0.0)], None, "there twice"),
    ([twist(0.0), twist(0.5, Lambda=4.0)], None, "differ in Lambda"),
    ([twist(0.0), twist(0.5, k0=2)], None, "differ in k0"),
    ([twist(0.0), twist(0.5, mesh="mean")], None, "differ in mesh"),
    ([twist(0.0), twist(0.5)], -1.0, "T must be")])
def test_didv_from_twists_refuses_twists_of_another_average(rs, T, match):
    with pytest.raises(ValueError, match=match):
        nrgclustermps.didv_from_twists(np.linspace(-1e-3, 1e-3, 5), rs, T)


@pytest.mark.parametrize("change,match", [
    (dict(b=0.0), "b must be"), (dict(omega0=0.0), "omega0 must be"),
    (dict(spin_factor=-2.0), "spin_factor must be")])
def test_didv_from_twists_checks_its_keywords(change, match):
    with pytest.raises(ValueError, match=match):
        nrgclustermps.didv_from_twists(np.linspace(-1e-3, 1e-3, 5),
                                       [twist(0.0), twist(0.5)], **change)


def test_a_set_of_twists_off_the_comb_warns():
    """z = 1/4 and 3/4 are two twists, but not the comb k/2 of
    cluster_didv(nz=2): averaged, with a warning. The comb in any order
    is silent."""
    es = np.linspace(-1e-3, 1e-3, 5)
    with pytest.warns(RuntimeWarning, match="not the comb"):
        nrgclustermps.didv_from_twists(es, [twist(0.25), twist(0.75)])
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message="didv_from_twists: the",
                                category=RuntimeWarning)
        nrgclustermps.didv_from_twists(es, [twist(0.5), twist(0.0)])


# ---------------------------------------------------------------------------
# 4. span
# ---------------------------------------------------------------------------

class _Reached(Exception):
    pass


def test_span_reaches_the_charge_scan(monkeypatch):
    """cluster_poles(span=2) and cluster_didv(span=2) hand span to
    charge_scan; the default is 1."""
    seen = []

    def stop(fc, **kw):
        seen.append(kw["span"])
        raise _Reached()
    monkeypatch.setattr(nrgclustermps, "charge_scan", stop)
    model = hcluster(MODEL)
    for call in (
            lambda: nrgclustermps.cluster_poles(model, V, GAMMA, TIPS,
                                                **_api(span=2)),
            lambda: nrgclustermps.cluster_didv(ES, model, V, GAMMA, TIPS,
                                               0.0, nz=2, **_api(span=2)),
            lambda: nrgclustermps.cluster_poles(model, V, GAMMA, TIPS,
                                                **_api())):
        with pytest.raises(_Reached):
            call()
    assert seen == [2, 2, 1]
    assert nrgclustermps._POLES_DEFAULTS["span"] == 1


def test_the_edge_warning_names_sector(monkeypatch):
    """A lowest sector still at the edge after SCAN_EXTEND more charges
    (energies that fall with Nf, scripted) warns naming span, ne and
    sector=."""
    fc = types.SimpleNamespace(impurity=[0, 1], wilson=[2, 3, 4, 5],
                               maxm=64, nsweeps=10)

    def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        Sz = Nf % 2 if Sz is None else Sz
        m = chain.maxm if maxm is None else maxm
        e = -0.1*Nf
        return types.SimpleNamespace(
            maxm=m, nsweeps=chain.nsweeps, head_sector=dict(Nf=Nf, Sz=Sz),
            head_energy=e, head_source=chain), e
    monkeypatch.setattr(nrgclustermps, "sector_state", fake)
    with pytest.warns(RuntimeWarning, match="at the edge of the scan") as wl:
        c, e0, en = nrgclustermps.charge_scan(fc)
    msg = [str(w.message) for w in wl if "edge" in str(w.message)][0]
    assert "raise span (span=1) or give ne, or give sector=" in msg
    assert c.head_sector["Nf"] == 6 + 1 + nrgclustermps.SCAN_EXTEND


# ---------------------------------------------------------------------------
# 5. and 6. The order of the head
# ---------------------------------------------------------------------------

def test_a_numpy_permutation_is_an_order():
    """order= as a NumPy array (or np.argsort) gives the head of the same
    list, where the comparison with "index" used to raise."""
    eps, t = wilson(4)
    h = hcluster(CLUSTERS["dimer"])
    kw = dict(itensor_version="python")
    ref = nrgclustermps.cluster_head_chain(h, [1.0, 0.0], TD, eps, t,
                                           order=[1, 0], **kw)
    for order in (np.array([1, 0]), np.argsort([1.0, 0.0])):
        fc = nrgclustermps.cluster_head_chain(h, [1.0, 0.0], TD, eps, t,
                                              order=order, **kw)
        assert fc.orbital_pos == ref.orbital_pos
        assert (fc.hamiltonian - ref.hamiltonian).is_zero()


def test_terms_of_zero_coefficient_do_not_set_the_order():
    """Four orbitals, the bath on orbital 1 and its one real neighbour
    orbital 2; the hcluster of the tests always writes the Jp and JH terms
    on orbitals 0 and 1, here with Jp = JH = 0. The default order is the
    one of the canonical form, [0, 2, 3, 1] (the zero terms gave
    [3, 2, 0, 1]), graph_order skips a zero coefficient also on the raw
    operator, and the H of the chain is the operator as given."""
    model = dict(e=[0.0, 0.0, 0.0, 0.0],
                 hop={(1, 2): 0.3, (2, 3): 0.2, (0, 3): 0.1},
                 U=[1.0, 1.0, 1.0, 1.0], Jp=0.0, JH=0.0)
    v = [0.0, 1.0, 0.0, 0.0]
    fc0 = fermionchain.Spinful_Fermionic_Chain_Native(4)
    h = hcluster(model)(fc0, list(range(4)))
    assert nrgclustermps.graph_order(h.simplify(), v) == [0, 2, 3, 1]
    assert nrgclustermps.graph_order(h, v) == [0, 2, 3, 1]
    eps, t = wilson(4)
    kw = dict(itensor_version="python")
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                          **kw)
    assert [fc.orbital_pos.index(j) for j in range(4)] == [0, 2, 3, 1]
    ref = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                           order=[0, 2, 3, 1], **kw)
    assert (fc.hamiltonian - ref.hamiltonian).is_zero()


# ---------------------------------------------------------------------------
# 7. The spin flip of the cluster
# ---------------------------------------------------------------------------

def with_field(field):
    base = hcluster(CLUSTERS["dimer"])

    def h(fc, pos):
        out = base(fc, pos)
        for i in range(2):
            out = out + field*(fc.Nup[pos[i]] - fc.Ndn[pos[i]])
        return out
    return h


def _build(h, version):
    eps, t = wilson(3)
    return nrgclustermps.cluster_head_chain(h, [1.0, 0.0], TD, eps, t,
                                            itensor_version=version)


@pytest.mark.parametrize("version", VERSIONS)
def test_a_zeeman_field_is_refused_before_any_solve(version, monkeypatch):
    """The dimer with a field 0.02 (n_up - n_dn) on both orbitals, which
    put the head in the higher member 2Sz = +1, 3.7e-2 above 2Sz = -1, is
    refused with a ValueError naming the field, by the exact check (the
    symbolic proof cannot close on a field). No solve: the chain is only
    built."""
    monkeypatch.setattr(nrgclustermps, "sector_state", _refuse)
    with pytest.raises(ValueError, match="magnetic field"):
        _build(with_field(0.02), version)


@pytest.mark.parametrize("version", VERSIONS)
def test_a_constant_does_not_loosen_the_field_check(version, monkeypatch):
    """A constant of H is its own image under the flip, so it does not set
    the scale of the check: a field of 2e-5 is refused with a constant of
    100 added as it is without (the second hunt of 2026-12-13 found it
    accepted with the constant, which set the bound)."""
    monkeypatch.setattr(nrgclustermps, "sector_state", _refuse)
    field = with_field(2e-5)

    def offset(fc, pos):
        return field(fc, pos) + 100.0
    for h in (field, offset):
        with pytest.raises(ValueError, match="magnetic field"):
            _build(h, version)


@pytest.mark.parametrize("version", VERSIONS)
def test_clusters_that_keep_the_flip_are_proven_symbolically(version,
                                                             monkeypatch):
    """The dimer and the trimer of the tests (hoppings, U, pair hopping
    and Hund coupling), an isotropic and an XXZ Heisenberg coupling: the
    symbolic proof closes, so the exact check never runs (it fails here
    when called), and nothing warns. An anisotropic cluster that keeps
    the flip is not refused."""
    monkeypatch.setattr(nrgclustermps, "_hs_rms", _refuse)

    def xxz(delta):
        def h(fc, pos):
            a, b = pos[0], pos[1]
            return 0.1*(fc.Sx[a]*fc.Sx[b] + fc.Sy[a]*fc.Sy[b]
                        + delta*fc.Sz[a]*fc.Sz[b])
        return h
    eps, t = wilson(3)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        _build(hcluster(CLUSTERS["dimer"]), version)
        _build(xxz(1.0), version)
        _build(xxz(0.3), version)
        nrgclustermps.cluster_head_chain(
            hcluster(CLUSTERS["trimer"]), [0.0, 1.0, 0.0], TD, eps, t,
            itensor_version=version)


@pytest.mark.parametrize("version", VERSIONS)
def test_a_symmetric_cluster_the_proof_misses_is_decided_exactly(
        version, monkeypatch):
    """c_up c^dag_up - n_dn = 1 - n_up - n_dn keeps the flip, but its
    image c_dn c^dag_dn - n_up is spelled otherwise, so the symbolic
    proof does not close (one-sided): the exact check runs, finds the
    difference zero to the rounding of the build, and the cluster is
    accepted without a warning."""
    real, calls = nrgclustermps._hs_rms, []

    def spy(fc, op):
        calls.append(1)
        out = real(fc, op)
        calls.append(out)
        return out
    monkeypatch.setattr(nrgclustermps, "_hs_rms", spy)

    def h(fc, pos):
        a = pos[0]
        return 0.4*(fc.Cup[a]*fc.Cdagup[a] - fc.Ndn[a]) + 0.2*nrgclustermps \
            ._hop(fc, pos[0], pos[1])
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        _build(h, version)
    assert calls and calls[0] == 1
    # the rounding of the build, measured 4.9e-9 on v3 (eps on "python"),
    # far below FLIP_TOL
    assert calls[1] < 1e-2*nrgclustermps.FLIP_TOL


# ---------------------------------------------------------------------------
# 8. The spin state steps from the measured spin
# ---------------------------------------------------------------------------

def scripted_head(monkeypatch, S=None, error=None):
    """A head (6, 0) of 6 sites with its scan, a sector_state that records
    its calls, and _head_multiplet giving S (or raising error)."""
    calls = []

    def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
        calls.append((Nf, Sz, maxm))
        return types.SimpleNamespace(head_sector=dict(Nf=Nf, Sz=Sz),
                                     maxm=maxm), -1.0

    def multiplet(c, src=None):
        if error is not None:
            raise error
        return dict(info=dict(S=S), members=[], warnings=[])
    monkeypatch.setattr(nrgclustermps, "sector_state", fake)
    monkeypatch.setattr(nrgclustermps, "_head_multiplet", multiplet)
    src = types.SimpleNamespace(impurity=[0, 1], wilson=[2, 3, 4, 5])
    c = types.SimpleNamespace(head_sector=dict(Nf=6, Sz=0), maxm=32,
                              head_scan=dict(source=src))
    return c, calls


@pytest.mark.parametrize("S,want", [(0.0, 2), (1.0, 4), (2.0, 6),
                                    (3.0, None)])
def test_the_spin_state_is_at_twice_s_plus_two(monkeypatch, S, want):
    """A head (6, 0) of spin S: the spin state is the lowest of (6, 2S +
    2), not (6, 2), which is a member of the head itself for S >= 1; none
    when 2S + 2 is above the largest 2Sz of the charge (6 on 6 sites)."""
    c, calls = scripted_head(monkeypatch, S=S)
    out = nrgclustermps.spin_states(c)
    if want is None:
        assert out == [] and calls == []
    else:
        assert calls == [(6, want, 32)]
        assert [s.head_sector for s in out] == [dict(Nf=6, Sz=want)]


def test_a_spin_that_cannot_be_read_falls_back_and_says_so(monkeypatch):
    c, calls = scripted_head(monkeypatch, error=RuntimeError("no state"))
    with pytest.warns(RuntimeWarning, match="could not be read"):
        nrgclustermps.spin_states(c)
    assert calls == [(6, 2, 32)]


TRIPLET = dict(e=[-0.5, -0.35], hop={(0, 1): 0.05}, U=[1.0, 0.7], Jp=0.0,
               JH=0.3) # the triplet dimer of test_nrgclustermps_su2.py


@pytest.mark.parametrize("version", VERSIONS)
def test_a_triplet_head_gets_a_new_multiplet_measured_once(version,
                                                           monkeypatch):
    """The triplet dimer on 4 Wilson sites solved at (6, 0), maxm 32: its
    spin S = 1 is read off the head, the spin state is the lowest of
    (6, 4), not the head's own member |1, 1> at (6, 2), and the hand-over
    reads the multiplet of the head from the same measurement: S^+|GS>
    of the head is built once over spin_states and tail_poles, so
    multiplet_members runs once in spin_states (the head) and once in
    the hand-over (the spin state), not three times."""
    np.random.seed(0)
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(hcluster(TRIPLET), [0.5, 0.0], TD,
                                          eps, t, itensor_version=version,
                                          maxm=32, nsweeps=10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = nrgclustermps.sector_state(fc, 6, 0)
    c.head_scan = dict(source=c.head_source, energies={}, states=None)
    seen = []
    real = nrgclustermps.multiplet_members

    def spy(chain, *args, **kwargs):
        seen.append(chain)
        return real(chain, *args, **kwargs)
    monkeypatch.setattr(nrgclustermps, "multiplet_members", spy)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sp = nrgclustermps.spin_states(c)
        assert len(seen) == 1 # the spin of the head
        assert [s.head_sector for s in sp] == [dict(Nf=6, Sz=4)]
        assert sp[0].head_energy - e0 > 1e-6
        r = nrgclustermps.tail_poles(c, 1, {"o0": 0}, keep=None, states=sp)
    assert len(seen) == 2 # and the spin state only
    assert r.su2["S"] == 1.0 and r.su2["members"] >= 1
