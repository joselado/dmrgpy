"""Tests of the public calls of nrgclustermps, cluster_poles and
cluster_didv (step 5 of
docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md): the MPS head
route against the exact-shell route of nrgspectral.impurity_poles on
the same model and the same Wilson chain, the refusals before any solve,
the twist average and its scatter certificate, and device= passed down
to the NRG tail.

The model is the dimer of test_impurity_cluster_nrg.py, coupled through
orbital 0, on a Wilson chain of N sites whose first NH sites are in the
head. The bounds were not set from a measurement: they passed on Triton
on 2026-12-11 and are left as they were argued."""

import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import hcluster

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])
MODEL = CLUSTERS["dimer"]
V = [1.0, 0.0]
TIPS = {"o0": 0}
MU = 0.3
D, LAMBDA, MESH, Z = 0.5, 2.0, "zp", 0.3
GAMMA = np.pi*0.17**2/(2.0*D) # tD = 0.17 on the zp mesh, as in the other tests
NH, K0, N = 6, 1, 30 # N sets the last scale, so that the floor of curve
# at T = 0 (30 omega_N, about 7e-4 here) is far below the hand-over scale
MAXM, KEEP, NKRY = 64, 400, 30
KW = dict(nh=NH, k0=K0, n=N, Lambda=LAMBDA, D=D, mesh=MESH, mu=MU,
          maxm=MAXM, keep=KEEP, nkry=NKRY)
ES = np.concatenate([-np.logspace(-0.3, -4, 60), [0.0],
                     np.logspace(-4, -0.3, 60)])
_POLES = {}


def head_route(version):
    """cluster_poles of the dimer at the twist Z, seeded, cached per
    backend."""
    if version not in _POLES:
        np.random.seed(0)
        _POLES[version] = nrgclustermps.cluster_poles(
            hcluster(MODEL), V, GAMMA, TIPS, z=Z, itensor_version=version,
            **KW)
    return _POLES[version]


def exact_route():
    """impurity_poles on the exact cluster shell (shell 0 whole) with the
    same Gamma, Wilson chain and keep."""
    if "exact" not in _POLES:
        st = cluster_shell(MODEL, V, TIPS, mu=MU)
        _POLES["exact"] = nrgspectral.impurity_poles(
            st, GAMMA, n=N, Lambda=LAMBDA, D=D, z=Z, mesh=MESH, keep=KEEP,
            keep0=None)
    return _POLES["exact"]


def head_curve(r, floor):
    return nrgspectral.curve(ES, *r.by_operator["o0_up"], T=0.0,
                             omega_N=r.tail.omega_n[-1], b=0.6, floor=floor)


@pytest.mark.parametrize("version", VERSIONS)
def test_cluster_poles_against_the_exact_shell(version):
    """cluster_poles is the model of impurity_poles: the same tD, the same
    Wilson chain of N sites, the head on its first NH sites and the tail
    on the sites after the hand-over at K0. Below w_join/2, where only the
    tail counts, the curve of the head route (joined basis, maxm 64)
    follows the exact-shell route at the same keep. The tail weight is
    below 1, since the joined basis does not hold all of a^dag|GS>."""
    r = head_route(version)
    rr = exact_route()
    assert r.tD == pytest.approx(rr.tD, rel=1e-14)
    assert r.Gamma == GAMMA and r.n == N and r.nh == NH and r.k0 == K0
    assert np.allclose(r.wilson[0], rr.eps) and np.allclose(r.wilson[1],
                                                            rr.t)
    assert len(r.tail.eps) == N - K0 - 1 # the tail continues the head
    assert r.basis == nrgclustermps.DEFAULT_BASIS
    assert r.w_join == pytest.approx(abs(rr.t[K0 - 1]), rel=1e-12)
    floor = nrgspectral.FLOOR*max(r.tail.omega_n[-1], rr.omega_n[-1])
    A = nrgspectral.curve(ES, *rr.by_operator["o0_up"], T=0.0,
                          omega_N=rr.omega_n[-1], b=0.6, floor=floor)
    A1 = head_curve(r, floor)
    sel = (np.abs(ES) < r.w_join/2) & (np.abs(ES) > floor)
    assert np.sum(sel) > 20
    err = np.max(np.abs(A1 - A)[sel])/np.max(A)
    # Not measured; the bound passed on 2026-12-11. At maxm 24 and a tail that ended at the head, the
    # joined basis was 5.6e-2 of the peak off below w_join/2
    # (test_truncated_handover_against_the_exact_route); maxm 64 holds
    # more of the block, and both routes cut at keep 400 from shell 3 on.
    assert err < 0.1
    assert 0.0 < r.tail_weight["o0_up"] <= 1.0 + 1e-9


def _never(fc, pos):
    raise AssertionError("hcluster was called: a refusal came after the "
                         "chain was built")


@pytest.mark.parametrize("change,match", [
    (dict(k0=-1), "k0"), (dict(k0=NH - 1), "k0"), (dict(nh=1), "nh"),
    (dict(n=NH), "n > nh"), (dict(Gamma=0.0), "Gamma"),
    (dict(Gamma=-0.1), "Gamma"), (dict(T=-1e-3), "T must"), (dict(tips={}), "tips"),
    (dict(tips={"x": 2}), "orbital"), (dict(tips={"x": 0.0}), "orbital"),
    (dict(basis="exact"), "basis"), (dict(Lambda=1.0), "Lambda"),
    (dict(D=0.0), "D must"), (dict(nh=6.0), "integer")])
def test_refusals_come_before_any_solve(change, match):
    """Each input that cannot work raises a ValueError before the head
    chain is built, in cluster_poles and in cluster_didv: hcluster is
    never called. No solve, so this runs anywhere."""
    kw = dict(KW, itensor_version="python")
    kw.update(change)
    gamma = kw.pop("Gamma", GAMMA)
    tips = kw.pop("tips", TIPS)
    T = kw.pop("T", 0.0)
    with pytest.raises(ValueError, match=match):
        nrgclustermps.cluster_poles(_never, V, gamma, tips, T=T, **kw)
    with pytest.raises(ValueError, match=match):
        nrgclustermps.cluster_didv(ES, _never, V, gamma, tips, T, nz=2, **kw)


def test_cluster_didv_refuses_z_and_a_bad_nz():
    with pytest.raises(ValueError, match="nz"):
        nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, nz=0)
    with pytest.raises(ValueError, match="cluster_poles for one z"):
        nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0, z=0.1)


def test_twist_scatter_and_its_warning():
    """twist_scatter is the standard deviation over the peak of the
    averaged curve, None for one twist or a zero peak, and finite at a
    zero-bias dip, where the mean is near zero. The warning names Lambda
    and nz when the lowest sector changes between twists, and keep and
    maxm when it does not."""
    s = nrgclustermps.twist_scatter(
        {"a_up": [1.0, 1.2], "b_up": [2.0, 2.0], "c_up": [3.0],
         "d_up": [1.0, -1.0], "e_up": [1e-3, -1e-3]},
        {"a_up": 2.0, "b_up": 2.0, "c_up": 3.0, "d_up": 0.0, "e_up": 1.0})
    assert s["a_up"] == pytest.approx(0.1/2.0, rel=1e-12)
    assert s["b_up"] == 0.0
    assert s["c_up"] is None and s["d_up"] is None
    assert s["e_up"] == pytest.approx(1e-3, rel=1e-12)
    s = {"a_up": 0.1/1.1, "b_up": 0.0, "c_up": None, "d_up": None}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert not nrgclustermps._warn_twist_scatter(
            {"b_up": 0.0, "c_up": None}, [(7, 1)])
    with pytest.warns(RuntimeWarning, match="raise keep or maxm"):
        assert nrgclustermps._warn_twist_scatter(s, [(7, 1), (7, 1)])
    with pytest.warns(RuntimeWarning, match="raise nz or change Lambda"):
        nrgclustermps._warn_twist_scatter(s, [(7, 1), (8, 0)])


def _fake_twists(weights, sectors):
    """A stand-in for cluster_poles: twist k has one pole pair of weight
    weights[k] and the lowest sector sectors[k], and info={"converged":
    True}."""
    zs = list(np.arange(len(weights))/float(len(weights)))

    def fake(hcluster, v, Gamma, tips, z=0.0, T=0.0, info=False, **kw):
        k = zs.index(z)
        r = types.SimpleNamespace(
            by_operator={"o0_up": (np.array([-5e-5, 5e-5]),
                                   weights[k]*np.array([0.5, 0.5]))},
            tail=types.SimpleNamespace(omega_n=np.array([1e-6])),
            sector=dict(Nf=sectors[k][0], Sz=sectors[k][1]))
        return (r, {"converged": True, "z": z}) if info else r
    return fake


def test_cluster_didv_info_and_its_scatter(monkeypatch):
    """The plumbing of cluster_didv with cluster_poles replaced by a stand
    in, so no solve: the curve is spin_factor times the mean of the twist
    curves, info holds the twist infos, the sectors and the scatter, and
    a scatter of 0.1/1.1 warns once and fails "converged"."""
    monkeypatch.setattr(nrgclustermps, "cluster_poles",
                        _fake_twists([1.0, 1.0], [(7, 1), (7, 1)]))
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message="cluster_didv: the zero",
                                category=RuntimeWarning)
        es, A, info = nrgclustermps.cluster_didv(
            ES, _never, V, GAMMA, TIPS, 0.0, nz=2, b=0.6, info=True)
    assert set(A) == {"o0_up"}
    assert set(info) >= {"twists", "twist_scatter", "sectors", "converged"}
    assert info["twists"] == [{"converged": True, "z": 0.0},
                              {"converged": True, "z": 0.5}]
    assert info["sectors"] == [(7, 1), (7, 1)]
    assert info["twist_scatter"]["o0_up"] == pytest.approx(0.0, abs=1e-14)
    assert info["converged"] is True
    om = np.array([-5e-5, 5e-5])
    floor = nrgspectral.FLOOR*1e-6
    ref = 2.0*nrgspectral.curve(ES, om, np.array([0.5, 0.5]), T=0.0,
                                omega_N=1e-6, b=0.6, floor=floor)
    assert np.max(np.abs(A["o0_up"] - ref)) < 1e-13*np.max(ref)
    es2, A2 = nrgclustermps.cluster_didv(ES, _never, V, GAMMA, TIPS, 0.0,
                                         nz=2, b=0.6)
    assert np.array_equal(A2["o0_up"], A["o0_up"])

    monkeypatch.setattr(nrgclustermps, "cluster_poles",
                        _fake_twists([1.0, 1.2], [(7, 1), (8, 0)]))
    with pytest.warns(RuntimeWarning, match="raise nz or change Lambda"):
        _, _, info = nrgclustermps.cluster_didv(
            ES, _never, V, GAMMA, TIPS, 0.0, nz=2, info=True)
    zero = [2.0*w*nrgspectral.curve(np.array([0.0]), om,
                                    np.array([0.5, 0.5]), T=0.0,
                                    omega_N=1e-6, b=0.6, floor=floor)[0]
            for w in (1.0, 1.2)]
    peak = np.max(np.abs(info["A_z"]["o0_up"][0]
                         + info["A_z"]["o0_up"][1]))/2.0
    assert info["twist_scatter"]["o0_up"] == pytest.approx(
        np.std(zero)/peak, rel=1e-9)
    assert info["converged"] is False


def test_cluster_didv_is_the_average_of_its_twists():
    """cluster_didv at nz = 2 is the mean of 2 curve() over cluster_poles
    at z = 0 and 1/2, read with one floor. The "python" solve is
    deterministic once np.random is seeded, so the hand loop repeats the
    same heads."""
    kw = dict(KW, itensor_version="python")
    np.random.seed(1)
    es, A = nrgclustermps.cluster_didv(ES, hcluster(MODEL), V, GAMMA, TIPS,
                                       0.0, nz=2, b=0.6, **kw)
    np.random.seed(1)
    rs = [nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS, z=z,
                                      **kw) for z in (0.0, 0.5)]
    floor = nrgspectral.FLOOR*max(r.tail.omega_n[-1] for r in rs)
    ref = np.mean([2.0*head_curve(r, floor) for r in rs], axis=0)
    # Not measured; the bound passed on 2026-12-11. Two solves of the same seeded head on "python" should
    # agree to roundoff; 1e-8 of the peak leaves room for the eigensolvers
    assert np.max(np.abs(A["o0_up"] - ref)) < 1e-8*np.max(ref)


def test_cluster_poles_info_has_the_certificates_of_head_tail_poles():
    """With info=True cluster_poles returns (result, info), info the dict
    of head_tail_poles with the keys of its contract. Needs the
    certificates of head_tail_poles (step 4 of the plan)."""
    np.random.seed(0)
    r, info = nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                                          z=Z, itensor_version="python",
                                          info=True, **KW)
    assert set(info) >= {"basis_change", "handover_change", "ecut_next",
                         "ecut_next_min", "tail_weight", "task_missing",
                         "task_krylov", "converged", "cost", "bounds"}
    assert info["cost"]["scan"] > 0.0
    assert r.n == N and r.sector == head_route("python").sector


def test_device_reaches_the_tail(monkeypatch):
    """device="torch:cpu" goes down to nrgspectral.spectral_poles, and the
    curve is that of the host with the same seeded "python" head: the
    device changes only the eigensolver and the products of the tail."""
    pytest.importorskip("torch")
    seen = []
    real = nrgspectral.nrgdevice.get_device

    def spy(device):
        seen.append(device)
        return real(device)
    monkeypatch.setattr(nrgspectral.nrgdevice, "get_device", spy)
    host = head_route("python")
    np.random.seed(0)
    dev = nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS, z=Z,
                                      itensor_version="python",
                                      device="torch:cpu", **KW)
    assert "torch:cpu" in seen
    floor = nrgspectral.FLOOR*host.tail.omega_n[-1]
    A0, A1 = head_curve(host, floor), head_curve(dev, floor)
    # Not measured; the bound passed on 2026-12-11. On a V100 the device moved a curve by 2e-14 of the
    # peak with the same start shell; here the two heads are separate
    # seeded solves, so 1e-10 leaves room
    assert np.max(np.abs(A1 - A0)) < 1e-10*np.max(A0)


@pytest.mark.parametrize("version", [2, "julia_live"])
def test_backends_without_the_route_raise_not_implemented(version):
    """v2 and julia_live have no sectors on this route: the "no" cells of
    the capability row stm.nrg_cluster_mps, which raise the table's
    refusal, NotImplementedError, before the head chain is built."""
    kw = dict(KW, itensor_version=version)
    with pytest.raises(NotImplementedError, match="\"python\" or 3"):
        nrgclustermps.cluster_poles(_never, V, GAMMA, TIPS, **kw)
