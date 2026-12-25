"""Regressions of the hunt of 2026-12-25, the exact NRG: both spins of a
tip in a magnetic field on superconducting leads, both spins given by
hand on a normal metal, and a Wilson chain that reaches the
temperature."""
import warnings

import numpy as np
import pytest

import test_nrg_junction as junction
from dmrgpy import nrgclustermps, nrgpairing, nrgspectral
from test_audit_2026_12_24_hunt import _level
from test_impurity_cluster_nrg import cluster_shell
from test_nrgclustermps import hcluster

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


TWO_LEADS = (junction.DIMER, [[1.0, 0.0], [0.0, 1.0]],
             (0.1, 0.1*np.exp(0.7j)), (0.05, 0.03))
EVEN_LEAD = (dict(e=[0.1, 0.1], hop={(0, 1): 0.1}, U=[0.5, 0.5]),
             [[np.sqrt(0.5), np.sqrt(0.5)]], (0.1,), (0.05,))


@pytest.mark.parametrize("setup,fields,T", [
    (TWO_LEADS, (0.12, 0.12), 0.0), (TWO_LEADS, (0.1, -0.1), 0.03),
    (EVEN_LEAD, (0.2, -0.2), 0.0)],
    ids=["uniform-T0", "staggered-T", "even-lead"])
def test_a_junction_in_a_field_holds_both_spins(monkeypatch, setup, fields,
                                                T):
    """The spectrum of a dimer on superconductors in a field, uniform or
    staggered, times spin_factor is the sum over spin of the dense physical
    H. It was twice the spin up, 0.3 to 0.9 of the peak off. With one lead
    on the even orbital of a symmetric dimer, the flip that also exchanges
    the two orbitals keeps the shell and the lead, and not the tip"""
    model, vs, Deltas, Gammas = setup
    plain, sign = junction.cluster_h, [1.0]

    def in_field(cu, cd, **model):
        return plain(cu, cd, **model) + sum(
            0.5*sign[0]*b*(u.T @ u - d.T @ d)
            for b, u, d in zip(fields, cu, cd))
    monkeypatch.setattr(junction, "cluster_h", in_field)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # the flip average
        st = junction.junction_shell(model, vs, {"o0": 0, "o1": 1})
    om, wt, info = nrgpairing.junction_poles(
        st, Deltas, Gammas, tip="o0", n=1, D=1.0, keep=None, T=T,
        stop_gap=1e-9, check=False)
    ref = 0.0
    for sign[0] in (1.0, -1.0): # the spin down is the spin up at -B
        w, W, _ = junction.physical_ed(model, vs, info["chains"],
                                       info["leads"]["tD"], Deltas,
                                       [1.0, 0.0], T)
        ref = ref + junction.resolvent(w, W)
    A = info["spin_factor"]*junction.resolvent(om, wt)
    assert np.max(np.abs(A - ref)) < 1e-10*np.max(np.abs(ref))


@pytest.mark.parametrize("B", [0.0, 0.2])
def test_both_spins_given_by_hand_add_up_to_didv(B):
    """The curves of d_up and d_dn of one level add up to its dI/dV, with
    and without a field. Their sum was twice dI/dV"""
    a = np.array([[0.0, 1.0], [0.0, 0.0]])
    cu, cd = np.kron(a, np.eye(2)), np.kron(np.diag([1.0, -1.0]), a)
    H = 0.5*B*(cu.T @ cu - cd.T @ cd)
    E, F, _ = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0)
    es = np.array([-0.1, 0.0, 0.1])
    kw = dict(D=1.0, Lambda=4.0, nz=2, b=0.5, keep=100)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # flip average, comb
        st = nrgspectral.fermion_impurity_shell(
            E, F, ops={"d_up": (1, F[1], 1.0), "d_dn": (-1, F[-1], 1.0)})
        A = nrgspectral.impurity_didv(es, st, 0.03, 1e-2, **kw)[1]
        ref = nrgspectral.impurity_didv(es, _level(B), 0.03, 1e-2, **kw)[1]
    assert A["d_up"] + A["d_dn"] == pytest.approx(ref["d_up"], rel=1e-8)


def test_the_default_chain_reaches_a_low_temperature():
    """dI/dV(0) of a resonant level at T = 1e-13 D is 2/(pi Gamma) on the
    default chain. It was that of the last levels of 40 sites, several
    times too large; a chain that short warns now, and one that ends just
    below T has the value of the long one"""
    es, G, T = np.array([0.0]), 0.05, 1e-13
    kw = dict(D=1.0, Lambda=4.0, nz=4, b=0.4, keep=100)

    def didv(**extra):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, A, info = nrgspectral.impurity_didv(es, _level(0.0), G, T,
                                                   **kw, **extra)
        ends = any("chain ends" in str(x.message) for x in w)
        assert ends == (not info["reached"])
        return A["d_up"][0], info["reached"]
    A, reached = didv()
    assert reached and A == pytest.approx(2/(np.pi*G), rel=0.05)
    assert didv(n=46) == (pytest.approx(A, rel=0.01), True)
    short, reached = didv(n=40)
    assert not reached and short > 2*A


def test_the_default_chain_of_an_mps_head_reaches_a_low_temperature():
    """The same with an MPS head: dI/dV(0) of a free dimer at T = 1e-13 D
    on the default chain is that of the exact shell, to the weight that the
    small hand-over basis misses. On 40 sites it is that of the last
    levels, here nearly zero, and it warns"""
    model = dict(e=[0.0, 0.3], hop={(0, 1): 0.2}, U=[0.0, 0.0])
    es, G, T, tips = np.array([0.0]), 0.05, 1e-13, {"o0": 0}
    kw = dict(D=1.0, Lambda=4.0, nz=1, b=0.6, keep=100)
    head = dict(kw, nh=3, k0=1, maxm=32, check_basis=False, info=True,
                itensor_version="python")
    np.random.seed(0)
    ref = nrgspectral.impurity_didv(es, cluster_shell(model, [1.0, 0.0], tips),
                                    G, T, adaptive=False, **kw)[1]["o0_up"][0]
    _, A, info = nrgclustermps.cluster_didv(es, hcluster(model), [1.0, 0.0],
                                            G, tips, T, **head)
    assert info["reached"] and A["o0_up"][0] == pytest.approx(ref, rel=0.25)
    with pytest.warns(RuntimeWarning, match="chain ends"):
        _, A, info = nrgclustermps.cluster_didv(
            es, hcluster(model), [1.0, 0.0], G, tips, T, n=40, **head)
    assert not info["reached"] and A["o0_up"][0] < 0.1*ref
