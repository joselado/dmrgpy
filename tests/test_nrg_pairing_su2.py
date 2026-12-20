"""Route A of the exact NRG with a gap (nrgpairing) on spin multiplets
(nrgsu2), against the abelian route on the same chain: phase 3 of
docs/nrg_pairing_plan.md, step 1."""

import numpy as np
import pytest

from dmrgpy import nrgpairing, nrgspectral, wilsonchain

# complex energies from the scale of the subgap peaks to the band, and on
# the scale of the band (that of tests/test_nrg_pairing.py)
ZS = np.concatenate([-np.logspace(-4, 0.3, 40), np.logspace(-4, 0.3, 40)])
ZS = ZS + 0.05j*np.abs(ZS)
ZS_BAND = np.linspace(-2.5, 2.5, 301) + 0.02j


def resolvent(w, W, zs=ZS):
    return np.array([np.sum(W/(z - w)) for z in zs])


def both_routes(**kw):
    """pairing_poles on multiplets (su2="auto") and on the abelian labels
    (su2=False), same chain and keep."""
    a = nrgpairing.pairing_poles(su2="auto", **kw)
    b = nrgpairing.pairing_poles(su2=False, **kw)
    assert a[2]["su2"] and not b[2]["su2"]
    return a, b


@pytest.mark.parametrize("ns,T", [(1, 0.0), (1, 2e-3), (2, 0.0), (2, 1e-3)])
def test_multiplets_give_the_poles_of_the_abelian_route(ns, T):
    """Raw poles under truncation: the resolvent of each tip spin, the
    weights of the three parts, the sum rule, the subgap energy and the
    certificates of the route on multiplets are those of the abelian
    route, which keeps whole multiplets at this keep (measured 1.6e-13 of
    the largest resolvent on D22 and 1.06e-12 with the MKL of the
    workstation, the rounding of the pole energies seen at
    |z| = 1e-4, and 9e-15 of the sum rule for the weights, at T = 0 and
    at T > 0, where the full density matrix counts the staggered energies
    of the later sites on both routes). The two are compared by
    resolvents and sums, never pole by pole: on multiplets a pole of a
    pair of multiplets carries the weight of all their members."""
    kw = dict(ns=ns, site=ns - 1, n=16, JK=0.3, Js=0.05, U=0.2, Delta=0.01,
              Lambda=4.0, z=0.3, keep=160, T=T)
    (om1, wt1, a), (om2, wt2, b) = both_routes(**kw)
    r = b["result"]
    assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
    for s in ("up", "dn"):
        g1, g2 = resolvent(*a["by_spin"][s]), resolvent(*b["by_spin"][s])
        assert np.max(np.abs(g1 - g2)) < 1e-10*np.max(np.abs(g2))
    rule = b["sum_rule"]
    assert a["sum_rule"] == pytest.approx(rule, abs=1e-13)
    for x in ("peaks", "background", "continuum"):
        assert a["weights"][x] == pytest.approx(b["weights"][x],
                                                abs=1e-12*rule)
    assert b["weights"]["peaks"] > 1e-5*rule # there are subgap peaks
    assert np.allclose(a["subgap"]["omega"], b["subgap"]["omega"],
                       rtol=0.0, atol=1e-12)
    assert np.allclose(a["subgap"]["weight"], b["subgap"]["weight"],
                       rtol=0.0, atol=1e-12*rule)
    assert a["E_parity"] == pytest.approx(b["E_parity"], abs=1e-14)
    assert np.allclose(a["E0"], b["E0"], rtol=0.0, atol=1e-12)
    for x in ("drift", "ingap", "kept_bound", "bound_top", "emax_last",
              "edge", "edge_resolution"):
        assert a["certificate"][x] == pytest.approx(b["certificate"][x],
                                                    rel=1e-9, abs=1e-14)
    for x in ("parities", "count_change"):
        assert a["certificate"][x] == b["certificate"][x]
    assert a["E_sub"] == b["E_sub"] or a["E_sub"] == pytest.approx(
        b["E_sub"], abs=1e-14)
    assert "final_multiplet" in a["peaks"] and "final" in b["peaks"]


@pytest.mark.parametrize("T", [0.0, 1e-3])
def test_multiplets_give_the_curves_of_the_abelian_route(T):
    """Binned on the mesh of a gapped bath: the curve of pairing_curve, the
    continuum broadened in xi and the peaks as Lorentzians at T = 0, dI/dV
    through the Fermi function of the tip at T > 0, is that of the abelian
    route to 1e-10 of its peak, the bound of the other route tests of
    nrgsu2 (measured 4.8e-13 at T = 0 on OpenBLAS, 1.6e-12 on the BLAS of
    the cluster, and 5e-14 at T > 0)."""
    kw = dict(ns=1, n=16, JK=0.3, U=0.2, Delta=0.01, Lambda=4.0, z=0.1,
              keep=160, T=T, bins_per_decade=1000)
    (_, _, a), (_, _, b) = both_routes(**kw)
    es = np.linspace(-0.05, 0.05, 201)
    A1, w1 = nrgpairing.pairing_curve(es, a, T=T, delta_sub=2e-4)
    A2, w2 = nrgpairing.pairing_curve(es, b, T=T, delta_sub=2e-4)
    assert w1 == pytest.approx(w2, rel=1e-12)
    assert np.max(np.abs(A1 - A2)) < 1e-10*np.max(A2)


def test_decoupled_tail_on_multiplets_at_finite_temperature():
    """Three coupled Wilson sites and three with t = 0, at B = 0 so that
    the run is on multiplets: the truncated result is the untruncated one
    of the three sites, which needs the environment of the full density
    matrix to count the staggered energies of the tail (env_eps of
    nrgsu2.spectral_poles; measured 6e-15 of the largest resolvent, and
    0.15 with 4 states at zero energy per tail site)."""
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    kw = dict(ns=1, site=0, JK=0.4, U=0.2, T=0.15, Delta=0.15, Lambda=4.0)
    _, _, a = nrgpairing.pairing_poles(n=3, wilson=(eps, t), keep=None,
                                       su2=False, **kw)
    _, _, b = nrgpairing.pairing_poles(
        n=6, wilson=(np.zeros(6), np.concatenate([t, np.zeros(3)])),
        keep=33, **kw)
    r = b["result"]
    assert b["su2"] and np.any(r.nkept[1:] < 4*r.nkept[:-1])
    assert np.sum(r.discarded_weight[:-1]) > 0.1
    for s in ("up", "dn"):
        ga = resolvent(*a["by_spin"][s], zs=ZS_BAND)
        gb = resolvent(*b["by_spin"][s], zs=ZS_BAND)
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert b["total"] == pytest.approx(b["sum_rule"], abs=1e-12)


def test_a_field_or_an_ising_spin_takes_the_abelian_route():
    """su2="auto" falls back to the abelian route with no warning where
    the shell has no spin symmetry (a field, an Ising exchange), and
    su2=True raises there."""
    kw = dict(n=6, JK=0.3, U=0.2, Delta=0.05, keep=None)
    for extra in (dict(B=0.01), dict(JK=0.0, Jz=0.3)):
        _, _, info = nrgpairing.pairing_poles(**dict(kw, **extra))
        assert not info["su2"]
        with pytest.raises(ValueError):
            nrgpairing.pairing_poles(su2=True, **dict(kw, **extra))


@pytest.mark.parametrize("T", [0.0, 0.02])
def test_env_eps_runs_on_multiplets_in_impurity_poles(T):
    """nrgspectral.impurity_poles with env_eps on a cluster with the spin
    symmetry runs on multiplets under su2="auto", with the poles of the
    abelian route under truncation (measured 1.1e-13 of the largest
    resolvent; the environment factor itself moves them by 1.9e-4 at
    T = 0.02)."""
    from test_nrgsu2 import CLUSTERS, public_shell
    start = public_shell(CLUSTERS["dimer"], [0.6, 0.8], {"o0": 0}, mu=0.12)
    n = 8
    kw = dict(n=n, D=1.0, keep=120, bins_per_decade=None, T=T, Lambda=2.5,
              env_eps=0.05*(-1.0)**np.arange(n))
    r1 = nrgspectral.impurity_poles(start, 0.05, **kw)
    r2 = nrgspectral.impurity_poles(start, 0.05, su2=False, **kw)
    assert r1.su2 and not r2.su2
    assert np.any(r2.nkept[1:] < 4*r2.nkept[:-1]) # it does truncate
    zs = ZS[np.abs(ZS) > 1e-3]
    g1 = resolvent(*r1.by_operator["o0_up"], zs=zs)
    g2 = resolvent(*r2.by_operator["o0_up"], zs=zs)
    assert np.max(np.abs(g1 - g2)) < 1e-12*np.max(np.abs(g2))
