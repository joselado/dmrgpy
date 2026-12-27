"""Coverage for the third-order STM/Kondo perturbation-theory spectrum
(kondospectrumtk/, Spin_Chain.get_kondo_spectrum), following Ternes, New
J. Phys. 17 063016 (2015), arXiv:1505.04430.

These checks are analytic/structural, not golden-value regressions: for
a single S=1/2 impurity the second-order term's plateau values can be
worked out exactly by hand (see second_order_dIdV's own derivation in
kondospectrumtk/conductance.py), and several qualitative features (the
paper's own Fig. 2/3) are unambiguous enough to assert on directly:
Theta(x) must be a bounded, symmetric step; F(eps,T) must be a positive,
peaked, decaying function (checked against digitized-by-eye values from
the paper's own Fig. F); the potential-interference term must vanish at
U=0 and be bias-asymmetric at U!=0.
"""
import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.kondospectrumtk.stepfunctions import Theta, Theta_prime, F
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
from dmrgpy.kondospectrumtk.conductance import (
    second_order_dIdV, third_order_potential_dIdV)

G = 2.0
MUB = 5.7883818066e-5 # eV/T
KB = 8.617333262e-5 # eV/K


def _single_spin_half(B, T=1.0):
    sc = spinchain.Spin_Chain(["1/2"])
    sc.set_hamiltonian(G*MUB*B*sc.Sz[0])
    return KondoSpectrum(sc, site=0, T=T)


def test_theta_bounded_and_symmetric():
    xs = np.linspace(-30, 30, 61)
    th = Theta(xs)
    assert np.all(th >= 0.) and np.all(th <= 1.)
    assert np.allclose(th + Theta(-xs), 1.)
    assert Theta(np.array([0.]))[0] == pytest.approx(0.5)


def test_theta_prime_matches_finite_difference():
    xs = np.linspace(-5, 5, 21)
    h = 1e-6
    fd = (Theta(xs+h) - Theta(xs-h))/(2*h)
    assert np.allclose(Theta_prime(xs), fd, atol=1e-4)


def test_F_matches_figure_F_reference_values():
    # digitized from the paper's own Fig. F(b) (arXiv v1: Fig. 5b), T=1K,
    # omega0=200meV, Gamma0=5ueV curve: F(0)~7.5, F(10meV)~3.1
    vals = F(np.array([0., 10e-3]), T=1.0, omega0=0.2, Gamma0=5e-6)
    assert vals[0] == pytest.approx(7.5, abs=0.1)
    assert vals[1] == pytest.approx(3.1, abs=0.2)
    assert vals[0] > vals[1] > 0. # peaked and positive
    # and the peak values of Fig. 5(b,c) at the two ends of its range, read
    # off the plot at T=0.5 and 20 K: 8.1 and 4.5 (the thermal broadening
    # kernel; a Fermi-derivative kernel instead of Theta' comes out 0.37 too
    # high at every T)
    peaks = [F(np.array([0.]), T=T, omega0=0.2, Gamma0=5e-6)[0]
             for T in (0.5, 20.)]
    assert np.allclose(peaks, [8.1, 4.5], atol=0.06)


def test_second_order_zeeman_step_plateaus():
    """Analytic plateaus for a single S=1/2 impurity, unpolarized leads,
    U=0, field large compared to kT (so the ground state is essentially
    fully occupied): at large positive bias only the t->s direction is
    above threshold for both its elastic (weight 0.25) and spin-flip
    (weight 0.5) channels, while s->t is deep below its own threshold
    (Theta(-eV-eps_if)~0) -- giving 2*pi*0.75. Exactly at eV=0 only the
    elastic channel sits at its own threshold in *both* directions at
    once (Theta(0)=1/2 each), giving 2*pi*2*(0.25*0.5) = pi/2."""
    ks = _single_spin_half(B=10.0, T=1.0)
    eVs = np.array([0., 5.0*G*MUB*10.0])
    dIdV = second_order_dIdV(ks, eVs, T0=1.0, U=0.0)
    assert dIdV[0] == pytest.approx(np.pi/2, abs=1e-3)
    assert dIdV[1] == pytest.approx(2*np.pi*0.75, abs=1e-3)


def test_third_order_potential_vanishes_at_U0_and_is_odd_in_bias():
    """Fig. 3c: the potential-interference term's two tunneling directions
    enter with opposite signs (eq. "asym_U"), so the term is odd in eV --
    the "sum" curve of Fig. 3c is antisymmetric about zero bias and
    crosses through it. Regression test for the same omitted-s->t bug as
    above: this term used to be one-sided (identically zero at negative
    bias for T=0, and finite at eV=0), which is not merely asymmetric but
    the wrong shape entirely."""
    ks = _single_spin_half(B=10.0, T=1.0)
    eVs = np.linspace(-2e-3, 2e-3, 21) # odd count -> eVs[10] is exactly 0
    dU0 = third_order_potential_dIdV(ks, eVs, Jrho_s=-0.05, U=0.0, T0=1.0)
    assert np.allclose(dU0, 0.)
    dU = third_order_potential_dIdV(ks, eVs, Jrho_s=-0.05, U=0.25, T0=1.0)
    assert not np.allclose(dU, dU[::-1], atol=1e-8) # bias asymmetric
    assert np.allclose(dU, -dU[::-1], atol=1e-12) # and specifically odd
    assert dU[len(eVs)//2] == pytest.approx(0., abs=1e-14)
    assert np.max(np.abs(dU)) > 1e-3 # not trivially zero everywhere


def test_get_kondo_spectrum_mode_dmrg_rejects_nonzero_T_and_missing_kwargs():
    sc = spinchain.Spin_Chain(["1/2"])
    sc.set_hamiltonian(G*MUB*5.0*sc.Sz[0])
    eVs = np.linspace(-1e-3, 1e-3, 5)
    # T>0 is refused by the correlator and two-time routes, which have no
    # thermal form, and by a negative temperature. submode="TASK" takes it
    # (tests/test_kondo_task_convergence.py); this chain is too short for
    # a session, so there it is the thermal ED spectrum itself.
    with pytest.raises(ValueError, match="only supports T=0"):
        sc.get_kondo_spectrum(eVs, site=0, T=1.0, mode="DMRG", submode="KPM",
                              es=np.linspace(-2e-3, 2e-3, 20))
    with pytest.raises(ValueError, match="T must be >= 0"):
        sc.get_kondo_spectrum(eVs, site=0, T=-1.0, mode="DMRG")
    _, short = sc.get_kondo_spectrum(eVs, site=0, T=1.0, mode="DMRG")
    _, ed = sc.get_kondo_spectrum(eVs, site=0, T=1.0, mode="ED")
    assert np.allclose(short, ed, rtol=0, atol=1e-12*np.max(np.abs(ed)))
    # U!=0, order=3 is implemented for mode="DMRG" (potentialdc.py), but
    # still requires the same mandatory `es` kwarg as the plain
    # second-order term (checked before the potential term is reached) --
    # see test_kondo_spectrum_potentialdc.py and
    # test_kondo_spectrum_dmrgtwotime.py for the functional coverage of
    # this path with a compiled backend.
    with pytest.raises(ValueError):
        sc.get_kondo_spectrum(eVs, site=0, T=0.0, U=0.1, order=3, mode="DMRG",
                              submode="KPM")
    with pytest.raises(ValueError):
        sc.get_kondo_spectrum(eVs, site=0, mode="bogus")


def test_get_kondo_spectrum_dmrg_combines_terms_correctly(monkeypatch):
    """Unit-level check of Spin_Chain._get_kondo_spectrum_dmrg's wiring --
    the correct linear combination of the second-order term, third-order
    Kondo term, and (if U!=0) the potential-interference term -- with the
    three underlying (expensive) computations monkeypatched out entirely.
    The individual pieces are numerically validated against their ED
    references elsewhere (test_kondo_spectrum_potentialdc.py,
    test_kondo_spectrum_dmrgtwotime.py); a real end-to-end run through
    mode="DMRG" submode="KPM" was tried here first and found
    impractically expensive for a routine test -- a single KPM dynamical-
    correlator call took ~40s on this repo's test hardware even with a
    trivially small number of moments, confirmed directly -- so this
    checks the arithmetic only, with no real DMRG computation and no
    compiled-backend dependency (the local `from .kondospectrumtk.X
    import Y` imports inside _get_kondo_spectrum_dmrg re-resolve Y from
    X's namespace on every call, so patching X.Y here is picked up)."""
    import dmrgpy.kondospectrumtk.secondorder_dc as secondorder_dc
    import dmrgpy.kondospectrumtk.potentialdc as potentialdc
    import dmrgpy.kondospectrumtk.dmrgtwotime as dmrgtwotime

    eVs = np.linspace(-1e-3, 1e-3, 3)
    monkeypatch.setattr(secondorder_dc, "second_order_dIdV_dc",
                         lambda *a, **kw: np.full(len(eVs), 1.0))
    monkeypatch.setattr(dmrgtwotime, "two_time_kondo_term_dmrg",
                         lambda *a, **kw: np.full(len(eVs), 2.0))
    monkeypatch.setattr(potentialdc, "third_order_potential_dIdV_dc",
                         lambda *a, **kw: np.full(len(eVs), 3.0))

    sc = spinchain.Spin_Chain(["1/2"])
    sc.set_hamiltonian(G*MUB*5.0*sc.Sz[0])
    # a one-site chain is too short for the session, where the Kondo term
    # now falls back to ED (2026-10 audit, finding 4); this test checks the
    # wiring of the DMRG route, so it is told the session is there
    monkeypatch.setattr(sc, "get_mode", lambda *a, **kw: "DMRG")
    T0, Jrho_s = 2.0, 0.5
    common = dict(es=np.array([0.]), dt2=1., n_t2_half=1, dtau=1.,
                  n_tau_half=1, submode="KPM")

    _, dIdV = sc._get_kondo_spectrum_dmrg(eVs, 0, Jrho_s, 0.0, T0, 20e-3,
                                           5e-6, order=3, **common)
    assert np.allclose(dIdV, 1.0 + 4*np.pi*T0**2*Jrho_s*2.0) # U=0: no potential term

    _, dIdV = sc._get_kondo_spectrum_dmrg(eVs, 0, Jrho_s, 0.3, T0, 20e-3,
                                           5e-6, order=3, **common)
    assert np.allclose(dIdV, 1.0 + 4*np.pi*T0**2*Jrho_s*2.0 + 3.0)

    _, dIdV = sc._get_kondo_spectrum_dmrg(eVs, 0, Jrho_s, 0.3, T0, 20e-3,
                                           5e-6, order=2, submode="KPM",
                                           es=common["es"])
    assert np.allclose(dIdV, 1.0) # order=2: no third-order terms at all


def test_two_time_kondo_term_dmrg_requires_explicit_grid():
    """dt2/n_t2_half/dtau/n_tau_half have no numeric default (see
    two_time_kondo_term_dmrg's docstring in dmrgtwotime.py): a small, fast
    default silently returns a badly wrong result for the also-default
    omega0/Gamma0 instead of erroring, so all four are mandatory. This
    check fires before the (here, nonsense) chain/site arguments are ever
    touched, so it needs no compiled itensor_version=3 backend -- unlike
    the rest of dmrgtwotime.py's coverage in
    test_kondo_spectrum_dmrgtwotime.py, which is skipped without one."""
    from dmrgpy.kondospectrumtk.dmrgtwotime import two_time_kondo_term_dmrg
    with pytest.raises(ValueError):
        two_time_kondo_term_dmrg(None, 0, [0.0])
    with pytest.raises(ValueError):
        two_time_kondo_term_dmrg(None, 0, [0.0], dt2=1.0, n_t2_half=5,
                                  dtau=1.0, n_tau_half=None)
