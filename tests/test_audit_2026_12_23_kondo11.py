"""The symmetries and the closed forms that shorten the third-order Kondo
routes, each against the exact evolution, the full sum or an adaptive
quadrature:

- the two-time DMRG rows of a real H, whose negative times are conjugates;
- the time kernel of the log next to t = 0, averaged over a cell;
- the third-order ED sum on one hub per spin multiplet;
- the Krylov spaces of an initial state of definite S^z_tot, one per sector.
"""
import numpy as np
import pytest
from scipy.integrate import quad

from dmrgpy import spinchain
from dmrgpy.kondospectrumtk import conductance as cd
from dmrgpy.kondospectrumtk import dmrgtwotime as tt
from dmrgpy.kondospectrumtk import krylovkondo, twotime
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum

from test_audit_2026_12_23_kondo9 import (VERSIONS, heisenberg, hubbard_dimer,
                                          rows_off)


# the two-time rows of a real H


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("dt2,dtau", [(0.5, 0.5), (0.8, 0.4), (0.5, 0.3)])
def test_conjugate_times_give_the_exact_rows(version, dt2, dtau):
    """A field in the xz plane keeps H real. The last pair of steps is
    incommensurate and takes the rows route."""
    sc = heisenberg(3, version, bz=0.5, bx=0.2)
    one = tt._one_trajectory_grid(dt2, 2, dtau, 2) is not None
    assert one == (dtau != 0.3)
    assert tt._conjugation_factors(sc, 0, sc.get_gs()) is not None
    assert rows_off(sc, dt2, 2, dtau, 2)[0] < 1e-6


def test_a_complex_hamiltonian_walks_both_ways():
    sc = heisenberg(3, bz=0.5, by=0.3)
    assert tt._conjugation_factors(sc, 0, sc.get_gs()) is None


@pytest.mark.parametrize("dtau", [0.5, 0.3])
def test_the_phase_of_the_ground_state_drops_out(dtau, monkeypatch):
    sc = heisenberg(3, bz=0.5, bx=0.2)
    gs = complex(np.exp(0.7j))*sc.get_gs()
    monkeypatch.setattr(sc, "get_gs", lambda *a, **k: gs)
    assert abs(tt._conjugation_factors(sc, 0, gs)["Sx"].imag) > 0.1
    assert rows_off(sc, 0.5, 2, dtau, 2)[0] < 1e-6


@pytest.mark.parametrize("dtau", [0.5, 0.3])
def test_a_complex_member_of_a_doublet(dtau, monkeypatch):
    """The ground doublet of 3 spins at B = 0. |GS> - 2 S^y_tot|GS> is an
    eigenstate of S^y_tot, not real up to any phase. The rows are the vev of
    a rotation invariant, so they are those of every other member."""
    sc = heisenberg(3)
    gs = sc.get_gs()
    psi = gs - (2.*sum(sc.Sy))*gs
    psi = float(1./np.sqrt(psi.dot(psi).real))*psi
    assert tt._conjugation_factors(sc, 0, psi) is None
    monkeypatch.setattr(sc, "get_gs", lambda *a, **k: psi)
    assert rows_off(sc, 0.5, 2, dtau, 2)[0] < 1e-6


# the time kernel


def integral_of_K_F(c, eV, omega0, Gamma0):
    """int_0^c K_F(t;eV) dt by adaptive quadrature, decade by decade
    towards the log at t = 0"""
    a = abs(c)
    if a == 0.: return 0.
    total = 0.
    for k in range(15):
        lo, hi = a*10.**(-k - 1), a*10.**(-k)
        for part, unit in ((np.real, 1.), (np.imag, 1j)):
            total += unit*quad(
                lambda t: float(part(twotime.K_F(np.array([t]), eV, omega0, Gamma0)[0])),
                lo, hi, limit=1000, epsabs=1e-12, epsrel=1e-11)[0]
    return total if c > 0. else -np.conj(total) # K_F(-t) = conj K_F(t)


@pytest.mark.parametrize("omega0,eV", [(0.3, 0.3), (30., -7.), (1000., 1000.)])
@pytest.mark.parametrize("t", [0., 1., -1., 0.5, -0.5])
def test_cell_averages_of_the_kernel(omega0, eV, t):
    """On a grid of spacing 1 that holds t = 0, and on one shifted by half a
    cell, where the log sits at the end of a cell"""
    got = twotime.K_F(np.array([t]), eV, omega0, 1e-2, dt=1.)[0]
    ref = (integral_of_K_F(t + 0.5, eV, omega0, 1e-2)
           - integral_of_K_F(t - 0.5, eV, omega0, 1e-2))
    scale = abs(integral_of_K_F(0.5, 0., omega0, 1e-2))
    assert abs(got - ref) < 1e-8*scale


@pytest.mark.parametrize("n_tau", [40, 41])
def test_two_time_term_at_every_bias_at_once(n_tau):
    """Against one bias at a time, with the discrete Hilbert transform by
    FFT, on rows in chunks of unequal length"""
    rng = np.random.default_rng(4)
    t2 = 0.3*np.arange(-15, 16)
    tau = 0.2*(np.arange(n_tau) - n_tau//2)
    G, Gx = (rng.standard_normal((2, len(t2), n_tau, 2)) @ np.array([1., 1j]))
    eVs, om, g = np.array([-1.3, 0., 0.4, 5.]), 4., 0.1
    w = np.full(len(t2), 0.3)
    w[[0, -1]] /= 2.

    def step(X, eV): # int K_theta(tau;eV) X(tau) dtau
        h = X*np.exp(1j*eV*tau)
        H = np.fft.ifft(-1j*np.sign(np.fft.fftfreq(n_tau))*np.fft.fft(h, axis=-1), axis=-1)
        return 0.5*(h + 1j*H)[:, n_tau//2]
    ref = [np.imag(sum(np.sum(w*twotime.K_F(t2, x, om, g, dt=0.3)*step(G + Gx, x))
                       for x in (v, -v)))/2. for v in eVs]
    cuts = [0, 1, 9, 31]
    got = twotime.kondo_term_from_two_time(
        t2, tau, [(t2[a:b], G[a:b], Gx[a:b]) for a, b in zip(cuts, cuts[1:])],
        eVs, om, g)
    assert np.max(np.abs(got - ref)) < 1e-12*np.max(np.abs(ref))


# one hub per spin multiplet


@pytest.mark.parametrize("model", [
    lambda: heisenberg(5), lambda: heisenberg(6), lambda: heisenberg(5, sign=-1.),
    hubbard_dimer], ids=["doublet", "singlet", "ferromagnet", "hubbard"])
@pytest.mark.parametrize("T", [0., 0.7])
def test_one_hub_per_multiplet_is_the_sum_over_hubs(model, T, monkeypatch):
    """Integer and half-integer S, both at once on the Hubbard dimer"""
    monkeypatch.setattr(cd, "SU2_HUBS", 1)
    ks = KondoSpectrum(model(), 0, T, kB=1.)
    eV = np.array([-1.3, -0.4, 0., 0.45, 2.1])
    kw = dict(omega0=4., Gamma0=1e-2)
    weight = cd._multiplet_weights(ks)
    assert np.sum(weight) == ks.dim and np.count_nonzero(weight) < ks.dim
    got = cd.third_order_kondo_dIdV(ks, eV, -0.1, **kw)
    monkeypatch.setattr(cd, "_multiplet_weights", lambda ks: None)
    ref = cd.third_order_kondo_dIdV(ks, eV, -0.1, **kw)
    assert np.max(np.abs(got - ref)) < 1e-11*np.max(np.abs(ref))


@pytest.mark.parametrize("T", [0., 0.5])
@pytest.mark.parametrize("broken", [dict(bz=1e-3), dict(bz=1e-8), dict(bx=0.1),
                                    dict(ising=0.1), dict(dm=0.1)])
def test_a_broken_spin_symmetry_keeps_every_hub(broken, T):
    ks = KondoSpectrum(heisenberg(4, **broken), 0, T, kB=1.)
    assert cd._multiplet_weights(ks) is None


# the Krylov spaces of the three sectors


meV = 1e-3
EV = np.linspace(-3*meV, 3*meV, 13) + 1.3e-5


def chain_along_z(n, dm):
    """Uneven exchange and an uneven field along z, so that every level has
    a definite S^z_tot; dm adds a Dzyaloshinskii-Moriya term along z, and
    H is then complex"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n - 1):
        J = meV*(1. + 0.3*np.cos(i))
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
        if dm: h = h + 0.3*meV*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n): h = h + 0.1*meV*(1. + 0.5*np.cos(i))*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


def both_routes(monkeypatch, sc, emax=None, **kw):
    """[(sectors, one block)] of the first initial states, from the same
    eigenvectors"""
    kks = krylovkondo.KrylovKondoSpectrum(sc, 1, 1., p_cut=1e-6, su2=False, **kw)
    n = range(min(4, len(kks.weights)))
    with monkeypatch.context() as m: # the sector route does not call it
        m.setattr(krylovkondo, "block_krylov", None)
        sectors = [kks.state_spectrum(i, emax) for i in n]
    kks._two_m = None
    return kks, list(zip(sectors, [kks.state_spectrum(i, emax) for i in n]))


def curve(ks):
    Fb = cd._get_F(ks, 20*meV, 5e-5, None)
    return (cd.second_order_dIdV(ks, EV, U=0.3)
            + cd.third_order_kondo_dIdV(ks, EV, -0.08, omega0=20*meV, Gamma0=5e-5, Fb=Fb))


@pytest.mark.parametrize("dm", [False, True])
def test_sectors_span_the_block_space_when_truncated(dm, monkeypatch):
    """24 of more than 100 reachable states: a space that is not exhausted
    sees any change of its basis"""
    kks, pairs = both_routes(monkeypatch, chain_along_z(8, dm), nkry=8)
    assert kks.real != dm
    for a, b in pairs:
        assert a.dim == b.dim == 25
        assert np.max(np.abs(np.sort(a.e) - np.sort(b.e))) < 1e-10*np.max(np.abs(b.e))
        ref = curve(b)
        assert np.max(np.abs(curve(a) - ref)) < 1e-9*np.max(np.abs(ref))


def test_sectors_stop_with_the_block(monkeypatch):
    monkeypatch.setattr(krylovkondo, "CHECK_EVERY", 2)
    emax = 0.3*meV
    kks, pairs = both_routes(monkeypatch, chain_along_z(8, False), emax=-0.2,
                             nkry=60, tol=1e-8)
    first = [a.dim for a, _ in pairs]
    assert first == [b.dim for _, b in pairs] # an empty window: the first check
    kks = krylovkondo.KrylovKondoSpectrum(chain_along_z(8, False), 1, 0.05,
                                          p_cut=1e-6, su2=False, nkry=60, tol=1e-8)
    n = range(min(2, len(kks.weights)))
    sectors = [kks.state_spectrum(i, emax) for i in n]
    kks._two_m = None
    for i, ss in zip(n, sectors):
        assert ss.dim > first[i]
        assert ss.dim == kks.state_spectrum(i, emax).dim # the stop of one block
        window = ss.e[1:] <= kks.window(emax)
        assert np.all(ss.residual[1:][window] < 1e-8*kks.scale)


@pytest.mark.parametrize("dm", [False, True])
@pytest.mark.parametrize("T", [0., 1.])
def test_exhausted_sectors_give_the_full_spectrum(dm, T):
    kw = dict(site=1, Jrho_s=-0.08, U=0.3, T=T, omega0=20*meV, Gamma0=5e-5, order=3)
    sc = chain_along_z(5, dm)
    _, ref = sc.get_kondo_spectrum(EV, mode="ED", **kw)
    _, got = sc.get_kondo_spectrum(EV, mode="ED", submode="KRYLOV", nkry=40,
                                   p_cut=1e-14, **kw)
    assert np.max(np.abs(got - ref)) < 1e-10*np.max(np.abs(ref))
