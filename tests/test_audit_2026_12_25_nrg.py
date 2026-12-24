"""Regressions of the hunt of 2026-12-25, the exact NRG: both spins of a
tip in a magnetic field on superconducting leads, both spins given by
hand on a normal metal, and a Wilson chain that reaches the
temperature."""
import warnings

import numpy as np
import pytest

import test_nrg_junction as junction
from dmrgpy import nrgpairing, nrgspectral
from test_audit_2026_12_24_hunt import _level

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


@pytest.mark.parametrize("fields,T", [((0.12, 0.12), 0.0),
                                      ((0.1, -0.1), 0.03)],
                         ids=["uniform-T0", "staggered-T"])
def test_a_junction_in_a_field_holds_both_spins(monkeypatch, fields, T):
    """The spectrum of a dimer between two superconductors in a field,
    uniform or staggered, times spin_factor is the sum over spin of the
    dense physical H. It was twice the spin up, 0.3 to 0.9 of the peak
    off"""
    plain, sign = junction.cluster_h, [1.0]

    def in_field(cu, cd, **model):
        return plain(cu, cd, **model) + sum(
            0.5*sign[0]*b*(u.T @ u - d.T @ d)
            for b, u, d in zip(fields, cu, cd))
    monkeypatch.setattr(junction, "cluster_h", in_field)
    vs, Deltas = [[1.0, 0.0], [0.0, 1.0]], (0.1, 0.1*np.exp(0.7j))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # the flip average
        st = junction.junction_shell(junction.DIMER, vs, {"o0": 0, "o1": 1})
    om, wt, info = nrgpairing.junction_poles(
        st, Deltas, (0.05, 0.03), tip="o0", n=1, D=1.0, keep=None, T=T,
        stop_gap=1e-9, check=False)
    ref = 0.0
    for sign[0] in (1.0, -1.0): # the spin down is the spin up at -B
        w, W, _ = junction.physical_ed(junction.DIMER, vs, info["chains"],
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
