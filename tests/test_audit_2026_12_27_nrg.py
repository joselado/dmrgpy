"""Regressions of the hole hunt of 2026-12-27 (docs/audit_2026_12_27_hole_hunt.md)
for the exact NRG and the chains of ysr. Every reference is computed here: free
levels, free fermions, the same chain with no state cut, or dense matrices."""
import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain, ysr

PY = dict(itensor_version="python")


def free_levels(E, m, Ts):
    """(S, <m^2> - <m>^2, C) of levels E with the moments m"""
    out = []
    for T in Ts:
        x = (E - np.min(E))/T
        p = np.exp(-x)/np.sum(np.exp(-x))
        out.append((np.log(np.sum(np.exp(-x))) + p @ x,
                    p @ m**2 - (p @ m)**2, p @ x**2 - (p @ x)**2))
    return np.array(out).T


def one_fermion(w, T):
    """(S, Tchi, C) of free fermions with the levels w and both spins"""
    x = np.abs(w)/T
    f = 1.0/(1.0 + np.exp(np.minimum(x, 700.0)))
    return np.array([2*np.sum(np.logaddexp(0.0, -x) + x*f),
                     0.5*np.sum(f*(1 - f)), 2*np.sum(x*x*f*(1 - f))])


def curves(r):
    return np.array([r["S_imp"], r["Tchi_imp"], r["C_imp"]])


cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2))
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]])


def level(ed, U, B, **ops):
    nu, nd = cu.T @ cu, cd.T @ cd
    H = ed*(nu + nd) + U*nu @ nd + 0.5*B*(nu - nd)
    E, F, c = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0, **ops)
    return nrgspectral.fermion_impurity_shell(E, F, **{list(ops)[0]: c})


def static(r, prefix, sfx):
    s = nrgspectral._static([r], prefix, r.T, sfx)[0]
    return np.array([s["zz"], s["pm"]])


# finding 11: the default penalty of an anisotropy on spins 1/2

@pytest.mark.parametrize("kw", [dict(ns=1, n=2, JK=0.5),
                                dict(ns=2, n=1, JK=0.5, Js=0.3, site=[0, 1]),
                                dict(ns=2, n=1, JK=0.5, Js=0.3, site=[0, 1],
                                     shared=0.4)])
def test_a_large_anisotropy_is_a_constant_for_spins_one_half(kw):
    """(S^z)^2 = 1/4. One spin gave 2.87 for 3.84: the spin site was empty."""
    e0, e = (ysr.spin_chain_on_metal(Dz=x, **kw, **PY).gs_energy(mode="ED")
             for x in (0.0, 20.0))
    assert e == pytest.approx(e0 + kw["ns"]*20.0/4, abs=1e-8)


# finding 12: an operator named by a tuple or a number

@pytest.mark.parametrize("name", [("x", 1), 1])
def test_didv_of_an_operator_whose_name_is_not_a_string(name):
    H = -0.25*(cu.T @ cu + cd.T @ cd) + 0.6*cu.T @ cu @ cd.T @ cd
    E, F, tips = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=[1.0],
                                                  tips={"t": [1.0]})
    es, kw = np.array([-0.3, 0.0, 0.2]), dict(nz=1, b=0.3, n=3, Lambda=2.0,
                                              keep=None)
    a = nrgspectral.impurity_didv(es, nrgspectral.fermion_impurity_shell(
        E, F, tips), 0.05, 0.02, **kw)[1]["t_up"]
    b = nrgspectral.impurity_didv(es, nrgspectral.fermion_impurity_shell(
        E, F, {name: (1, F[1], 1.0)}), 0.05, 0.02, **kw)[1][name]
    assert np.max(np.abs(a - b)) < 1e-10*np.max(a)
