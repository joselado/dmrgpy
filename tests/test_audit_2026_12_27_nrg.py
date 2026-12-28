"""Regressions of the hole hunt of 2026-12-27 (docs/audit_2026_12_27_hole_hunt.md)
for the exact NRG and the chains of ysr. Every reference is computed here: free
levels, free fermions, the same chain with no state cut, or dense matrices."""
import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain, ysr
from dmrgpy.ysrtk import metalnrg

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


# finding 7: the thermodynamics of an impurity at a temperature T

@pytest.mark.parametrize("case", ["field", "anisotropy", "dimer"])
def test_a_free_spin_brings_its_own_thermodynamics(case):
    """Without a coupling to the metal the levels are known. S_imp was 0.078
    for 0.040 at T = B/5, and C_imp 0.36 for 0.53 on the spin 2."""
    Ts = np.array([0.03, 0.01, 0.004, 0.002])
    if case == "field":
        fc = ysr.kondo_chain(4, J=0.0, B=0.01, Lambda=4.0, **PY)
        E, m = np.array([0.005, -0.005]), np.array([0.5, -0.5])
    elif case == "anisotropy":
        fc = ysr.kondo_chain(4, J=0.0, S="2", Dz=-0.01, Lambda=4.0, **PY)
        m = np.arange(-2.0, 3.0)
        E = -0.01*m**2
    else:
        fc = ysr.spin_chain_on_metal(2, 4, Js=0.02, JK=0.0, Lambda=4.0, **PY)
        E, m = np.array([-0.06, 0.02, 0.02, 0.02])/4, np.array([0, 1, 0, -1.0])
    r = ysr.get_impurity_thermodynamics(fc, Ts, nz=1, keep=600)
    assert np.max(np.abs(curves(r) - free_levels(E, m, Ts))) < 2e-3


def test_thermodynamics_of_a_resonant_level_and_its_error():
    """Free fermions. Two twists at Lambda = 3 were 0.055 off in S and 0.066 in
    C. One twist at Lambda = 4 oscillates in ln T, and mesh_error says so."""
    G, ed, Ts = 0.03, 0.05, np.array([0.03, 0.01, 0.004])
    M = 3000
    band = (2*np.arange(M) + 1)/M - 1
    H = np.diag(np.append(band, ed))
    H[-1, :-1] = H[:-1, -1] = np.sqrt(2*G/(np.pi*M))
    w = np.linalg.eigvalsh(H)
    ref = np.array([one_fermion(w, T) - one_fermion(band, T) for T in Ts]).T

    def run(Lambda, nz, keep):
        fc = ysr.anderson_spin_chain(1, 4, site=0, Js=0.0, ed=ed, U=0.0,
                                     tD=np.sqrt(2*G/np.pi), Lambda=Lambda,
                                     mesh="zp", **PY)
        r = ysr.get_impurity_thermodynamics(fc, Ts, nz=nz, keep=keep)
        return (np.abs(curves(r) - ref).max(axis=1),
                max(np.max(v) for v in r["mesh_error"].values()))
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        err, mesh = run(3.0, 2, 700)
    assert np.all(err < [3e-3, 1e-3, 0.012]) and mesh < 0.02
    with pytest.warns(RuntimeWarning):
        err, mesh = run(4.0, 1, 400)
    assert err[2] > 0.05 and mesh > err[2]/3


def resonant_level(G, ed, Ts):
    """(S, Tchi, C) of a level of width G on a flat band, free fermions on a
    logarithmic mesh"""
    x = np.append(1.03**-np.arange(600.0), 0.0)
    e, w = 0.5*(x[:-1] + x[1:]), 0.5*(x[:-1] - x[1:])
    e, w = np.append(e, -e), np.append(w, w)
    H = np.diag(np.append(e, ed))
    H[-1, :-1] = H[:-1, -1] = np.sqrt(2*G/np.pi*w)
    lev = np.linalg.eigvalsh(H)
    return np.array([one_fermion(lev, T) - one_fermion(e, T) for T in Ts]).T


def level_chain(G, ed, z=0.0):
    return ysr.anderson_spin_chain(1, 4, site=0, Js=0.0, ed=ed, U=0.0,
                                   tD=np.sqrt(2*G/np.pi), mesh="zp", z=z, **PY)


def test_thermodynamics_at_a_third_of_the_bandwidth():
    """The first shells hold all their states, so longer chains can carry a
    high T. On those of one to three sites S was 0.023 off and C 0.058."""
    Ts = np.array([0.33, 0.3, 0.28])
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = ysr.get_impurity_thermodynamics(level_chain(0.1, 0.0), Ts,
                                            keep=900)
    err = np.max(np.abs(curves(r) - resonant_level(0.1, 0.0, Ts)), axis=1)
    assert np.all(err < [6e-3, 2e-3, 0.015])


@pytest.mark.parametrize("z, keep", [(0.0, 200), (0.25, 500)])
def test_the_error_of_the_states_cut_is_not_hidden(z, keep, monkeypatch):
    """One mesh and few states: C is 0.09 off with cut_heat below its
    tolerance, and mesh_error was below 0.02 with no warning. The shells
    alone, without the whole chains of high T."""
    monkeypatch.setattr(metalnrg, "FULL_STATES", 1)
    Ts = np.logspace(-0.8, -3, 16)
    with pytest.warns(RuntimeWarning, match="states cut"):
        r = ysr.get_impurity_thermodynamics(level_chain(0.005, -0.02, z), Ts,
                                            nz=1, keep=keep)
    err = np.max(np.abs(curves(r) - resonant_level(0.005, -0.02, Ts)))
    assert np.max(r["cut_heat"]) < 0.05 and err > 0.07
    assert max(np.max(v) for v in r["mesh_error"].values()) > err/2


def test_two_metals_keep_the_plateau():
    """Two resonant levels, each on its own metal, at T far below them: no
    entropy and no moment are left. A shell read above its own temperature,
    where the states cut are missing, does not give this."""
    G = 0.03
    fc = ysr.anderson_spin_chain(2, 4, site=[0, 1], Js=0.0, ed=0.0, U=0.0,
                                 tD=np.sqrt(2*G/np.pi), Lambda=4.0,
                                 mesh="zp", **PY)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # keep is small
        r = ysr.get_impurity_thermodynamics(fc, [1e-4, 5e-5], nz=2, keep=800)
    assert np.max(np.abs(r["S_imp"])) < 0.02
    assert np.max(np.abs(r["Tchi_imp"])) < 0.005


def test_the_kondo_crossover_does_not_depend_on_lambda():
    """S_imp, T chi and C of a Kondo spin around T_K = 0.002 at Lambda = 4
    and 2.5. S was 0.02 low there at Lambda = 4."""
    Ts = np.array([0.03, 0.01, 0.003, 0.001])
    a, b = [curves(ysr.get_impurity_thermodynamics(
        ysr.kondo_chain(4, J=0.4, Lambda=L, mesh="zp", **PY), Ts, nz=nz,
        keep=keep)) for L, nz, keep in ((4.0, 4, 400), (2.5, 2, 700))]
    assert np.all(np.max(np.abs(a - b), axis=1) < [2e-3, 1e-3, 8e-3])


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
