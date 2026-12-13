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

from dmrgpy import cppext, nrgclustermps
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson
from test_nrgclustermps_api import ES, GAMMA, KW as API, TIPS, V, _never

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

BAD_TAIL = [(dict(task="later"), "task must be")]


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


def _api(**change):
    kw = dict(API, itensor_version="python")
    kw.update(change)
    return kw


@pytest.mark.parametrize("bad,error,match", [
    (dict(span=2, sector=8), ValueError, "span is not read"),
    (dict(nkyr=30), TypeError, "nkyr")])
def test_cluster_poles_refuses_before_the_head_chain(monkeypatch, bad, error,
                                                     match):
    """In cluster_poles each refusal comes before the head chain is built
    (hcluster is never called) and so before charge_scan: span given with
    sector, and a keyword that no function of the route takes (a typo)."""
    monkeypatch.setattr(nrgclustermps, "charge_scan", _refuse)
    with pytest.raises(error, match=match):
        nrgclustermps.cluster_poles(_never, V, GAMMA, TIPS, **_api(**bad))
    if not set(bad) & {"b", "es"}: # arguments of cluster_didv itself
        with pytest.raises(error, match=match):
            nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, nz=2,
                                       **_api(**bad))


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
    ([twist(0.0), twist(0.0)], None, "there twice"),
    ([twist(0.0), twist(0.5, Lambda=4.0)], None, "differ in Lambda")])
def test_didv_from_twists_refuses_twists_of_another_average(rs, T, match):
    with pytest.raises(ValueError, match=match):
        nrgclustermps.didv_from_twists(np.linspace(-1e-3, 1e-3, 5), rs, T)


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


@pytest.mark.parametrize("version", ["python"])
def test_a_zeeman_field_is_refused_before_any_solve(version, monkeypatch):
    """The dimer with a field 0.02 (n_up - n_dn) on both orbitals, which
    put the head in the higher member 2Sz = +1, 3.7e-2 above 2Sz = -1, is
    refused with a ValueError naming the field, by the exact check (the
    symbolic proof cannot close on a field). No solve: the chain is only
    built."""
    monkeypatch.setattr(nrgclustermps, "sector_state", _refuse)
    with pytest.raises(ValueError, match="magnetic field"):
        _build(with_field(0.02), version)


@pytest.mark.parametrize("version", ["python"])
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


@pytest.mark.parametrize("S,want", [(1.0, 4), (3.0, None)])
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


@pytest.mark.parametrize("version", ["python"])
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
