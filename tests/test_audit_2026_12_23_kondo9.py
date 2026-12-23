"""The routes of the Kondo tunneling spectra that use a symmetry or a common
time grid, each against the sum or the evolution it replaces:

- the third-order sum with the members of every level summed in the
  coefficients, against the triple sum over single states, at zero bias on a
  degenerate ground state too;
- the leading-log flow at T>0 on one state per spin multiplet, against the
  flow on every occupied state, and the cases where the symmetry is absent;
- the two-time DMRG route from one trajectory per spin component, against the
  exact evolution in the ED eigenbasis;
- the same evolution from a start that no two-site step opens by itself.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.kondospectrumtk import conductance as cd
from dmrgpy.kondospectrumtk import dmrgtwotime as tt
from dmrgpy.kondospectrumtk import leadinglog
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
from dmrgpy.kondospectrumtk.edtwotimeref import _levi_civita_coeff_G_chunk
from dmrgpy.kondospectrumtk.twotime import kondo_term_from_two_time

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled"))]

OM, G0 = 4., 1e-2 # units of the exchange, kB = 1


def heisenberg(n, version="python", bz=0., bx=0., by=0., ising=0., dm=0.,
               cut_bond=None, sign=1.):
    """n spins 1/2 with uneven exchange, so that no level is shared by two
    multiplets for a reason other than the total spin; cut_bond removes one
    bond and makes the other two equal; sign=-1 is a ferromagnet"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    S = sc.Sx, sc.Sy, sc.Sz
    h = 0
    for i in range(n - 1):
        J = 1. + 0.2*np.cos(1.7*i)
        if cut_bond is not None: J = 0. if i == cut_bond else 1.
        if J == 0.: continue
        h = h + sign*J*sum(s[i]*s[i+1] for s in S) + ising*sc.Sz[i]*sc.Sz[i+1]
        if dm: h = h + dm*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        for b, s in ((bx, sc.Sx), (by, sc.Sy), (bz, sc.Sz)):
            if b: h = h + b*s[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 30, 15
    return sc


def hubbard_dimer():
    """no sector of Nf: singlets, doublets and a triplet at once"""
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    h = -(fc.Cdagup[0]*fc.Cup[1] + fc.Cdagdn[0]*fc.Cdn[1])
    h = h + h.get_dagger()
    for i in range(2):
        h = h + 2.*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    return fc


# the third-order sum on levels


def triple_sum(ks, eVs, Jrho_s, F):
    """The third-order Kondo term over every i, f and m one by one. The
    members of a level are put at one energy, since the step at T=0 would
    read the rounding of their difference."""
    _, first, level = np.unique(np.round(ks.e, 10), return_index=True,
                                return_inverse=True)
    e = ks.e[first][np.ravel(level)]
    R = np.imag(cd._triple_product_coefficients(ks))/2. # [i,f,m]
    d = e[None, :] - e[:, None] # [a,b] = e_b - e_a
    out = np.zeros(len(eVs))
    for n, v in enumerate(eVs):
        for x in (v, -v):
            Th = cd._theta_raw(ks, x - d)
            Fd = F((x - d).ravel()).reshape(d.shape) # x - (e_m - e_i)
            Fx = F((x + d).ravel()).reshape(d.shape) # x - (e_f - e_m)
            out[n] += np.einsum("i,ifm,if,im->", ks.p, R, Th, Fd, optimize=True)
            out[n] += np.einsum("i,ifm,if,fm->", ks.p, R, Th, Fx, optimize=True)
    return 4*np.pi*Jrho_s*out


@pytest.mark.parametrize("numba", [False, True])
@pytest.mark.parametrize("T,dm,sign", [(0., 0., 1.), (0., 0., -1.),
                                       (0.7, 0., 1.), (0.7, 0.3, 1.)])
def test_levels_give_the_sum_over_states(T, dm, sign, numba, monkeypatch):
    """The ground state of 5 spins is a doublet, and at zero bias and T=0
    the step between its two members is 1/2. With dm H is complex and only
    the Kramers pairs are left. The ferromagnet (sign=-1) has a ground level
    of 6 states, and next to S^z = 5/2 its levels are too distinct to be
    summed, so summed and single states meet in one curve."""
    ks = KondoSpectrum(heisenberg(5, dm=dm, sign=sign), 0, T, kB=1.)
    eV = np.array([-1.3, -0.4, 0., 0.4, 2.1])
    F = cd._get_F(ks, OM, G0, None)
    ref = triple_sum(ks, eV, -0.1, F)
    if numba: monkeypatch.setattr(cd, "NUMBA_ENTRIES", 0)
    built, build = [], cd._levi_civita_levels
    monkeypatch.setattr(cd, "_levi_civita_levels",
                        lambda *a: (built.append(1), build(*a))[1])
    got = cd.third_order_kondo_dIdV(ks, eV, -0.1, omega0=OM, Gamma0=G0)
    assert built # the levels were summed
    assert np.max(np.abs(got - ref)) < 1e-11*np.max(np.abs(ref))


# the leading-log flow on one state per multiplet


@pytest.mark.parametrize("model,fewer", [
    (lambda: heisenberg(4), True),
    (hubbard_dimer, True),
    # two free dimers: S = 0, 1 and 2 share the level of two triplets, so
    # the states at S^z_tot = 0 have no definite S
    (lambda: heisenberg(4, cut_bond=1), None)], ids=["spins", "hubbard", "dimers"])
def test_leading_log_on_one_state_per_multiplet(model, fewer):
    ks = KondoSpectrum(model(), 0, 0.5, kB=1.)
    eV = np.array([-1.2, 0.1, 0.7])
    kw = dict(U=0.2, omega0=OM, Gamma0=G0, return_info=True)
    ref, full = leadinglog.leading_log_dIdV(ks, eV, -0.05, su2=False, **kw)
    got, info = leadinglog.leading_log_dIdV(ks, eV, -0.05, **kw)
    assert full["n_columns"] == full["n_occ"] == info["n_occ"]
    if fewer: assert info["n_columns"] < info["n_occ"]
    assert np.all(np.isfinite(ref))
    assert np.max(np.abs(got - ref)) < 1e-8*np.max(np.abs(ref))
    assert np.all(info["coupling"] <= full["coupling"]*(1 + 1e-6))


def test_multiplets_are_counted_once():
    """4 spins 1/2 hold 2 singlets, 3 triplets and a quintet. The dimer
    holds 5 singlets and a triplet at even Nf and 4 doublets at odd Nf."""
    for chain, n in ((heisenberg(4), 6), (hubbard_dimer(), 6 + 4)):
        ks = KondoSpectrum(chain, 0, 0.5, kB=1.)
        cols, w = leadinglog._multiplet_columns(ks, np.arange(ks.dim))
        assert len(cols) == n
        assert np.sum(w) == pytest.approx(1., abs=1e-12)


@pytest.mark.parametrize("broken", [dict(bz=1e-3), dict(bz=1e-8), dict(bx=0.1),
                                    dict(by=0.1), dict(ising=0.1), dict(dm=0.1)])
def test_a_broken_symmetry_keeps_every_state(broken):
    ks = KondoSpectrum(heisenberg(4, **broken), 0, 0.5, kB=1.)
    assert leadinglog._multiplet_columns(ks, np.arange(ks.dim)) is None


# the two-time route


def exact_rows(ks, t, tau):
    return (_levi_civita_coeff_G_chunk(ks, t, tau),
            _levi_civita_coeff_G_chunk(ks, t, tau, exchange=True))


def rows_off(sc, dt2, n2, dtau, nt):
    """The largest error of the rows G and Gx against the exact evolution,
    over the largest value, and the exact rows"""
    t2, tau = dt2*np.arange(-n2, n2 + 1), dtau*np.arange(-nt, nt + 1)
    ref = exact_rows(KondoSpectrum(sc, 0, 0.), t2, tau)
    rows = list(tt._levi_civita_coeff_G_batches_dmrg(sc, 0, dt2, n2, dtau, nt))
    assert np.allclose(np.concatenate([r[0] for r in rows]), t2)
    assert all(np.allclose(r[1], tau) for r in rows)
    got = np.concatenate([r[2] for r in rows]), np.concatenate([r[3] for r in rows])
    scale = max(np.max(np.abs(x)) for x in ref)
    return max(np.max(np.abs(a - b)) for a, b in zip(got, ref))/scale, ref


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("dt2,dtau", [(0.5, 0.5), (0.8, 0.4), (0.3, 0.9)])
def test_one_trajectory_gives_the_exact_rows(version, dt2, dtau):
    """In a tilted field, where G and Gx are complex and differ"""
    sc = heisenberg(3, version, bz=0.5, bx=0.2, by=0.3)
    assert tt._one_trajectory_grid(dt2, 3, dtau, 3) is not None
    off, (G, Gx) = rows_off(sc, dt2, 3, dtau, 3)
    assert np.max(np.abs(G - Gx)) > 1e-2
    assert off < 1e-6


def test_incommensurate_steps_keep_the_rows():
    sc = heisenberg(3, bz=0.5, bx=0.2, by=0.3)
    assert tt._one_trajectory_grid(0.5, 2, 0.3, 2) is None
    assert rows_off(sc, 0.5, 2, 0.3, 2)[0] < 1e-6


def test_two_time_term_over_both_signs_of_the_bias():
    sc = heisenberg(3, bz=0.5)
    eV = np.array([-1.1, -0.4, 0., 0.4, 1.1, 0.7])
    dt, n2, nt = 0.5, 4, 5
    got = tt.two_time_kondo_term_dmrg(sc, 0, eV, omega0=OM, Gamma0=0.1, dt2=dt,
                                      n_t2_half=n2, dtau=dt, n_tau_half=nt)
    t2, tau = dt*np.arange(-n2, n2 + 1), dt*np.arange(-nt, nt + 1)
    ref = kondo_term_from_two_time(
        t2, tau, [(t2,) + exact_rows(KondoSpectrum(sc, 0, 0.), t2, tau)], eV, OM, 0.1)
    assert np.max(np.abs(got - ref)) < 1e-6*np.max(np.abs(ref))


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("dt2", [0.15, 0.1]) # one trajectory, and the rows
def test_a_magnon_that_hops_over_a_site(version, dt2):
    """A polarized ground state with an exchange between second neighbours
    only: a flip of spin 0 moves to spin 2 over spin 1, on a product state,
    where a two-site step sees no term that moves it."""
    sc = spinchain.Spin_Chain(["S=1/2"]*5, itensor_version=version)
    h = 0
    for i in range(3):
        h = h - (sc.Sx[i]*sc.Sx[i+2] + sc.Sy[i]*sc.Sy[i+2] + sc.Sz[i]*sc.Sz[i+2])
    for i in range(5): h = h + 0.5*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 20, 10
    one = tt._one_trajectory_grid(dt2, 6, 0.15, 6) is not None
    assert one == (dt2 == 0.15)
    off, (G, _) = rows_off(sc, dt2, 6, 0.15, 6)
    assert np.ptp(np.abs(G)) > 0.1*np.max(np.abs(G)) # the flip leaves spin 0
    assert off < 1e-2
