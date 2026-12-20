"""Tests of the spin spectral function of an underscreened spin 1 by the
exact-shell NRG (nrgspectral.spin_spectrum): a spin 1 on one channel is
screened by half, and a moment 1/2 stays free at T = 0, coupled
ferromagnetically to the metal, with a coupling that flows to zero as
1/ln of the scale.

The model is two spins 1/2 with a ferromagnetic Js, kept to their triplet by
project=3, with the spin on the metal Kondo coupled by JK. In the triplet
the spin on the metal is exactly S/2 of the spin 1, so this is the spin-1
Kondo model with J = JK/2, and the operator is S/2.

The residual moment. On an odd chain the ground state is a doublet, and by
the projection theorem S = g S_tot there, with g = <S.S_tot>/(3/4). The
spin s_c of the conduction electrons takes 1/2 or 3/2 in it, so
g = 4/3 - 2p, with p the weight of s_c = 3/2, and the Curie weight of
S^z/2, the weight of the degenerate pairs at T = 0 (info["curie"]), is
C = (2/3 - p)^2/4 <= 1/9. The bound 1/9 (4/9 for the spin 1 itself) is
reached only when the conduction electrons carry exactly spin 1/2, the
strong coupling limit. At finite J the ferromagnetic coupling of the
residual moment to the rest of the band adds weight to s_c = 3/2 from every
scale, so C falls with the scale of the last shell to a limit that depends
on J, as 1/ln since the coupling flows to zero as 1/ln. On an even chain
the rest of the chain has a free zero mode, which the residual moment binds
into a triplet, where S = (2/3) S_tot and C is 2/3 of the doublet value
(2/27 at strong coupling): the chains here are odd unless they test that."""

import functools
import warnings

import numpy as np
import pytest
from scipy.optimize import brentq

from dmrgpy import nrgspectral, wilsonchain, ysr
from test_nrg_spin_spectrum import chain_terms, modes

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

LF = ysr.lambda_factor(4.0) # on the mean mesh JK = J*LF stands for the
# continuum J
ES = np.array([-0.1, 0.1])


def spin_one(n, Jc, T=0.0, keep=200, **kw):
    """info of spin_spectrum of the spin 1 (the projected ferromagnetic
    dimer with JK = Jc*LF), one twist, with the warning of its free moment
    silenced."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*keeps a free moment")
        return nrgspectral.spin_spectrum(ES, ns=2, n=n, nz=1, Js=-1.0,
                                         JK=Jc*LF, project=3, keep=keep, T=T,
                                         **kw)[2]


@functools.lru_cache(maxsize=None)
def curie_at(n, Jc):
    """(ln(1/omega_N), 9C) of the spin 1 at T = 0 on n Wilson sites."""
    info = spin_one(n, Jc)
    return (-np.log(info["results"][0].omega_n[-1]),
            9.0*info["curie"]["zz"])


@pytest.mark.parametrize("J", [0.3, 3.0])
def test_the_curie_weight_is_the_moment_of_the_doublet(J):
    """keep=None on three Wilson sites: the Curie weight of S^z/2 is
    (2/3 - p)^2/4, with p the weight of conduction spin 3/2 in the ground
    doublet of the spin-1 Kondo model, diagonalized here (p = 2.0e-3 and
    2.1e-3, measured 2e-16 apart)."""
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.0)
    c = modes(6, 3)
    up, dn = c[0::2], c[1::2]
    sz = np.diag([1.0, 0.0, -1.0])
    sp = np.sqrt(2.0)*np.diag([1.0, 1.0], 1)
    Sz, Sp = np.kron(sz, np.eye(64)), np.kron(sp, np.eye(64))
    s0p = up[0].T @ dn[0]
    H = chain_terms(up, dn, eps, t) + J*(
        Sz @ (0.5*(up[0].T @ up[0] - dn[0].T @ dn[0]))
        + 0.5*(Sp @ s0p.T + Sp.T @ s0p))
    szc = sum(0.5*(u.T @ u - d.T @ d) for u, d in zip(up, dn))
    spc = sum(u.T @ d for u, d in zip(up, dn))
    s2c = szc @ szc + 0.5*(spc @ spc.T + spc.T @ spc)
    E, V = np.linalg.eigh(H)
    P = V[:, E - E[0] < 1e-9]
    assert P.shape[1] == 2 # a doublet on an odd chain
    p = (np.trace(P.T @ s2c @ P)/2 - 0.75)/3.0
    assert p > 1e-3 # the conduction electrons are not a pure spin 1/2
    info = spin_one(3, 2*J/LF, keep=None, wilson=(eps, t))
    assert info["curie"]["zz"] == pytest.approx((2/3 - p)**2/4, abs=1e-12)


def test_strong_coupling_binds_one_electron_into_the_doublet():
    """At JK -> infinity the spin 1 binds the electron of the first Wilson
    site into the doublet and C is 1/9 on an odd chain; on an even chain the
    residual moment and the zero mode of the rest make a triplet, and C is
    2/27. Measured at Jc = 40: 9C = 0.99794 (n = 21) and 27C/2 = 0.99825
    (n = 20); at Jc = 8, 9C = 0.97131 (n = 21)."""
    assert curie_at(21, 40.0)[1] == pytest.approx(1.0, abs=5e-3)
    assert curie_at(21, 40.0)[1] <= 1.0 + 1e-12
    assert 13.5*spin_one(20, 40.0)["curie"]["zz"] == pytest.approx(1.0,
                                                                    abs=5e-3)


def test_a_strong_ferromagnetic_dimer_is_the_spin_one():
    """Without the projection the dimer keeps its singlet, which JK mixes
    into the ground doublet at first order in JK/|Js|. On the route on
    multiplets (su2="auto"), at Jc = 0.8 and n = 21, 9C is 0.71957,
    0.74309, 0.75134 and 0.75370 at Js = -10, -30, -100 and -300, below
    the projected 0.75488 by 0.353/|Js| to 1.5e-3, and the abelian route
    gives the same curie to 4e-12."""
    proj = curie_at(21, 0.8)[1]
    gap = []
    for Js in (-10.0, -100.0):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*keeps a free moment")
            info = nrgspectral.spin_spectrum(ES, ns=2, n=21, nz=1, Js=Js,
                                             JK=0.8*LF, keep=200)[2]
            ref = nrgspectral.spin_spectrum(ES, ns=2, n=21, nz=1, Js=Js,
                                            JK=0.8*LF, keep=200,
                                            su2=False)[2]
        assert info["su2"] and not ref["su2"]
        assert info["curie"]["zz"] == pytest.approx(ref["curie"]["zz"],
                                                    abs=1e-10)
        gap.append(-Js*(proj - 9*info["curie"]["zz"]))
    assert gap[0] > 0.0
    assert gap[1] == pytest.approx(gap[0], rel=1e-2)


@pytest.mark.parametrize("Jc,lengths,tol", [(0.8, (21, 31, 41, 61), 2e-4),
                                            (0.4, (41, 61, 81, 99), 4e-5)],
                         ids=["moderate", "weak"])
def test_the_residual_moment_falls_as_one_over_the_log_of_the_scale(
        Jc, lengths, tol):
    """9C falls with the scale of the last shell, and the warning of a free
    moment fires. At Jc = 0.8 (rho J = 0.2 for the spin 1) 9C is 0.7549,
    0.7316, 0.7212 and 0.7116 at n = 21, 31, 41 and 61, and
    y = y_inf + a/(x - x0), with x = ln(1/omega_N), through the first
    three points predicts the fourth to 1.1e-5, where 1/(x - x0)^2 and
    1/(x - x0)^(1/2) miss by 8.6e-4 and 8.0e-4, so the approach is
    logarithmic. At Jc = 0.4 (n = 41 to 99, 6 s, full suite only) the
    three laws miss by 3.6e-6, 1.9e-4 and 1.7e-4. The limit is not
    universal: 0.694 at Jc = 0.8 and 0.626 at 0.4 (0.662 at 0.6 and 0.747
    at 1.2, from runs to n = 61 and 99 at keep 400). It is below 1, the
    strong coupling limit, and above 9/16, the value of g = 1 that we expect
    at weak coupling, by 0.13 and 0.06 here; a line through the limits at
    Jc = 0.4 and 0.6 gives 0.555 at J = 0, so 9/16 is consistent with them
    to about 0.01 but it is not a bound."""
    with pytest.warns(RuntimeWarning, match="keeps a free moment"):
        nrgspectral.spin_spectrum(ES, ns=2, n=11, nz=1, Js=-1.0, JK=Jc*LF,
                                  project=3, keep=200)
    (x1, y1), (x2, y2), (x3, y3), (x4, y4) = [curie_at(n, Jc)
                                              for n in lengths]
    assert 1.0 > y1 > y2 > y3 > y4 > 9/16

    def ratio(x0):
        return ((1/(x1 - x0) - 1/(x2 - x0))/(1/(x2 - x0) - 1/(x3 - x0))
                - (y1 - y2)/(y2 - y3))
    x0 = brentq(ratio, -1e3, x1 - 1e-9)
    a = (y1 - y2)/(1/(x1 - x0) - 1/(x2 - x0))
    y_inf = y3 - a/(x3 - x0)
    assert y_inf + a/(x4 - x0) == pytest.approx(y4, abs=tol)
    assert 9/16 < y_inf < y4


def test_t_chi_approaches_the_curie_weight_and_the_screened_spin_has_none():
    """At T > 0, 9 T chi (info["static"], the isothermal susceptibility)
    of the spin 1 is 0.7650 and 0.7268 at T = 1e-6 and 1e-12, 1.3% and
    0.8% above 9C at T = 0 on the chain whose last scale is T (n = 21 and
    41), and it falls with T. It does not meet the T = 0 law of the test
    above at this depth: at x = ln(1/T) it sits 0.011, 0.006, 0.007 and
    0.008 above it at T = 1e-6, 1e-12, 1e-16 and 1e-20 (one twist, Lambda
    = 4; four twists lower 9 T chi by 1.0e-3 and 1.4e-3 at 1e-12 and
    1e-20), and a 1/ln fit through its last three values ends at 0.709
    against 0.694. A spin 1/2 on the same metal is screened: its Curie
    weight at T = 0 is 6e-23 of its <(S^z)^2> on an even chain (the share
    of the impurity in the ground doublet of the chain end) and 6e-25,
    rounding, on an odd one, with no warning, and its chi is finite, the
    same at T = 1e-6 and 1e-8 to 1e-3, so T chi -> 0."""
    tchi = [9*T*spin_one(99, 0.8, T=T)["static"]["zz"] for T in (1e-6, 1e-12)]
    assert tchi[0] == pytest.approx(curie_at(21, 0.8)[1], rel=3e-2)
    assert tchi[1] == pytest.approx(curie_at(41, 0.8)[1], rel=3e-2)
    assert tchi[1] < tchi[0]
    for n in (40, 41):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            info = nrgspectral.spin_spectrum(ES, ns=1, n=n, nz=1, JK=0.8*LF,
                                             keep=200)[2]
        assert not any("free moment" in str(w.message) for w in caught)
        assert abs(info["curie"]["zz"]) < nrgspectral.CURIE_TOL*0.25
    chi = [nrgspectral.spin_spectrum(ES, ns=1, n=99, nz=1, JK=0.8*LF,
                                     keep=200, T=T)[2]["static"]["zz"]
           for T in (1e-6, 1e-8)]
    assert chi[1] == pytest.approx(chi[0], rel=1e-2)
