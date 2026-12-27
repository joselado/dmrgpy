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


# finding 32: spectra of operators that keep the parity, at T > 0

@pytest.mark.parametrize("su2", [False, "auto"])
def test_charge_susceptibility_of_a_free_level(su2):
    """The bubble of free fermions on the same chain. The static value was 6.6
    for 5.52: the cut of the states goes through multiplets of the free chain
    that the labels do not hold."""
    G, T, L = 0.005, 0.02, 3.0
    r = nrgspectral.impurity_poles(level(0.0, 0.0, 0.0, charges={"d": 0}), G,
                                   Lambda=L, mesh="zp", keep=300, T=T,
                                   stop_omega=T/100, su2=su2)
    n = r.nshells - 1
    eps, t = wilsonchain.wilson_chain(n, Lambda=L, band=(-1.0, 1.0),
                                      mesh="zp")
    o = np.append(nrgspectral.bath_hopping(G, 1.0, L, "zp"), t)
    w, v = np.linalg.eigh(np.diag(np.append(0.0, eps)) + np.diag(o, 1)
                          + np.diag(o, -1))
    f = 1.0/(np.exp(np.clip(w/T, -500, 500)) + 1.0)
    d = w[None] - w[:, None]
    near = np.abs(d) < 1e-12
    k = np.where(near, (f*(1 - f)/T)[:, None],
                 (f[:, None] - f[None])/np.where(near, 1.0, d))
    bubble = 0.5*np.sum((v[0]**2)[:, None]*(v[0]**2)[None]*k)
    assert static(r, "d_", nrgspectral.ETA) == pytest.approx(
        [bubble, 2*bubble], rel=0.01)


def test_spin_susceptibility_of_a_level_in_a_weak_field():
    """An Anderson level with B = T/1000 on five sites, against the same chain
    with no state cut. The transverse value was 44% high: the cut goes
    between the two states of a doublet."""
    kw = dict(n=5, Lambda=2.5, z=0.4, mesh="zp", T=0.1, su2=False)
    ops = dict(spins={"S": [0]})
    ref = nrgspectral.impurity_poles(level(-0.05, 0.1, 1e-4, **ops), 0.02,
                                     keep=None, **kw)
    r = nrgspectral.impurity_poles(level(-0.05, 0.1, 1e-4, **ops), 0.02,
                                   keep=150, **kw)
    assert np.sum(r.nkept) < np.sum(ref.nkept)
    assert static(r, "S_", nrgspectral.SPIN) == pytest.approx(
        static(ref, "S_", nrgspectral.SPIN), rel=6e-3)


def test_cross_spectra_of_two_spins_in_a_weak_field():
    """chi_ij of two spins, one on the metal, against the same chain with no
    state cut, and the curve itself at low energy."""
    es = np.array([0.005, 0.02, 0.1])
    out = [nrgspectral.spin_correlations(
        es, ns=2, n=4, nz=1, Js=0.1, JK=0.2, B=1e-4, T=0.1, Lambda=2.5,
        keep=keep) for keep in (None, 150)]
    for key in ((0, 0), (0, 1), (1, 1)):
        a, b = (x[2]["static"][key]["pm"] for x in out)
        assert b == pytest.approx(a, rel=0.01)
        a, b = (x[1][key]["pm"] for x in out)
        assert np.max(np.abs(a - b)) < 0.01*np.max(np.abs(a))


# finding 10: a chain given by hand whose hopping falls and rises

@pytest.mark.parametrize("t", [[0.5, 1e-5, 0.3, 0.25], [0.5, 0.0, 0.3, 0.25]])
def test_a_free_moment_on_a_chain_that_rises_again(t):
    """ln 2 and 1/4. S_imp was 1.87."""
    eps = np.array([0.1, -0.2, 0.3, 0.4, 0.05])
    fc = ysr.spin_chain_on_metal(1, 5, JK=1e-9, wilson=(eps, np.array(t)),
                                 **PY)
    r = ysr.get_impurity_thermodynamics(fc, [0.2, 0.22], nz=1)
    ref = [[np.log(2)]*2, [0.25]*2, [0.0]*2]
    assert np.max(np.abs(curves(r) - ref)) < 1e-6


def test_a_kondo_spin_on_a_chain_with_a_zero_hopping():
    """The two sites after the zero hopping are a metal of their own, so the
    spin has the thermodynamics of its own site (dense, 8 states). S_imp was
    3.12 at the last shell."""
    J, e0 = 0.3, 0.1
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
    r = nrgspectral.channel_thermo(
        np.zeros((2, 2)), [1, -1], [(sz, sp)], [J], n=3, keep=None,
        wilson=(np.array([e0, -0.2, 0.3]), np.array([0.0, 0.3])))
    T = r["T"][-1]
    # empty, up, down, full
    Sz, Sp = np.diag([0, 0.5, -0.5, 0]), np.zeros((4, 4))
    Sp[1, 2] = 1.0
    H = (e0*np.kron(np.eye(2), np.diag([0.0, 1, 1, 2])) + J*np.kron(sz, Sz)
         + 0.5*J*(np.kron(sp, Sp.T) + np.kron(sp.T, Sp)))
    M = np.kron(sz, np.eye(4)) + np.kron(np.eye(2), Sz)
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T)
    p = p/np.sum(p)
    e = p @ E
    ref = np.array([-p @ np.log(p), p @ np.diag(V.T @ M @ M @ V),
                    (p @ E**2 - e**2)/T**2]) - one_fermion(np.array([e0]), T)
    got = [r[k][-1] for k in ("S_imp", "Tchi_imp", "C_imp")]
    assert got == pytest.approx(ref, abs=1e-10)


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
