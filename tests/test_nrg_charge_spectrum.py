"""Tests of the spectral function of a charge pseudospin by the exact-shell
NRG (nrgspectral.impurity_charge_spectrum): eta^z = (n - 1)/2 and the
pair operator eta^+ = c^dag_up c^dag_dn of a set of orbitals keep the
fermion parity and the total spin, so they take the commutator, with the
two halves kept apart, as a spin does, and they are operators of rank 0
on spin multiplets. The references are dense diagonalizations (in a
field and at T > 0), the abelian route for the route on multiplets, the
particle-hole map of the down spin, which takes the pseudospin of a
level at U < 0 to the spin of a level at -U in a local field, and the
response of <n> to the level energy."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, nrgsu2, wilsonchain
from test_nrg_spin_spectrum import (assert_halves, assert_same_route,
                                    chain_terms, dense_halves, hubbard_dimer,
                                    modes, resolvent)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def dense_dimer_charges(v, tD, eps, t, B, mu, charges):
    """The Hubbard dimer with d = sum_i v_i c_i hopping tD onto the chain
    (eps, t), diagonalized at once, and eta^z, eta^+ of the charges
    {name: orbitals}."""
    c = modes(4 + 2*len(eps))
    cu, cd, fu, fd = c[0:4:2], c[1:4:2], c[4::2], c[5::2]
    H = hubbard_dimer(cu, cd, B) - mu*sum(x.T @ x for x in cu + cd)
    H = H + chain_terms(fu, fd, eps, t)
    for cc, ff in ((cu, fu), (cd, fd)):
        h = (v[0]*cc[0] + v[1]*cc[1]).T @ ff[0]
        H = H + tD*(h + h.T)
    one = np.eye(H.shape[0])
    ops = {}
    for name, orb in charges.items():
        ops[name + "_etaz"] = 0.5*sum(cu[i].T @ cu[i] + cd[i].T @ cd[i] - one
                                      for i in orb)
        ops[name + "_eta+"] = sum(cu[i].T @ cd[i].T for i in orb)
    return H, ops


def dimer_shell(B=0.0, mu=0.12, spins=None, charges=None):
    c = modes(4)
    H = hubbard_dimer(c[0::2], c[1::2], B)
    E, F, ops = nrgspectral.dense_cluster_blocks(
        H, c[0::2], c[1::2], v=[0.6, 0.8], spins=spins, charges=charges)
    with warnings.catch_warnings(): # in a field the flip average is off
        warnings.simplefilter("ignore", RuntimeWarning)
        # spins and charges together, each entry read by its components
        return nrgspectral.fermion_impurity_shell(E, F, mu=mu, charges=ops)


@pytest.mark.parametrize("B,T", [(0.02, 0.0), (0.02, 0.03), (0.0, 0.03)])
def test_charge_cluster_against_dense_ed(B, T):
    """keep=None: eta^z and the pair operator of one orbital and of both
    orbitals of a Hubbard dimer that hybridizes through a combination of
    its orbitals, away from half filling, in a field and at T > 0, against
    the dense diagonalization of the dimer and three Wilson sites: the
    commutator and both halves, which differ there."""
    v, Gamma, D, mu = [0.6, 0.8], 0.05, 1.0, 0.12
    eps, t = wilsonchain.wilson_chain(3, Lambda=2.0, band=(-D, D), z=0.2,
                                      mesh="zp")
    charges = {"o0": [0], "all": [0, 1]}
    st = dimer_shell(B=B, mu=mu, charges=charges)
    assert st.shift["o0_eta+"] == (2, 0) and st.shift["o0_etaz"] == (0, 0)
    r = nrgspectral.impurity_poles(st, Gamma, n=3, D=D, keep=None, T=T,
                                   wilson=(eps, t), bins_per_decade=None,
                                   su2=False)
    tD = nrgspectral.bath_hopping(Gamma, D=D, mesh="zp")
    H, ops = dense_dimer_charges(v, tD, eps, t, B, mu, charges)
    assert_halves(r, dense_halves(H, ops, T,
                                  nrgspectral.DEG_TOL*r.omega_n[-1]))
    assert r.share == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("T,keep", [(0.0, None), (0.0, 120), (2e-3, 120),
                                    (0.3, 120)])
def test_charges_on_multiplets_equal_the_abelian_route(T, keep):
    """eta^z and eta^+ as spin scalars, rank 0 on multiplets, next to a
    spin of rank 1 on the same shell: the raw poles of the abelian route,
    untruncated and truncated (the abelian cut keeps whole multiplets).
    The rank is read off the blocks, since eta^z and S^z have the same
    shift."""
    st = dimer_shell(spins={"s0": 0}, charges={"o0": 0, "all": [0, 1]})
    conv = nrgsu2.multiplets(st)
    assert conv.rank == {"s0_Sz": 2, "s0_S+": 2, "o0_etaz": 0,
                         "o0_eta+": 0, "all_etaz": 0, "all_eta+": 0}
    kw = dict(n=10 if keep else 3, Lambda=2.0, D=1.0, keep=keep, T=T,
              bins_per_decade=None)
    ra = nrgspectral.impurity_poles(st, 0.05, su2=False, **kw)
    rs = nrgspectral.impurity_poles(st, 0.05, su2=True, **kw)
    assert rs.su2 and not ra.su2
    assert_same_route(ra, rs, ("s0_Sz", "s0_S+", "o0_etaz", "o0_eta+",
                               "all_etaz", "all_eta+"))


def level_shell(ed, U, B=0.0, what="charges"):
    """An Anderson level eps_d n + U n_up n_dn + B S^z, with its charge
    pseudospin (what="charges") or its spin (what="spins") as "d"."""
    c = modes(2)
    cu, cd = [c[0]], [c[1]]
    nu, nd = cu[0].T @ cu[0], cd[0].T @ cd[0]
    H = ed*(nu + nd) + U*nu @ nd + 0.5*B*(nu - nd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, cu, cd, v=0,
                                                 **{what: {"d": 0}})
    with warnings.catch_warnings(): # a field switches the flip average off
        warnings.simplefilter("ignore", RuntimeWarning)
        return nrgspectral.fermion_impurity_shell(E, F, **{what: ops})


@pytest.mark.parametrize("T,ed", [(0.0, -0.1), (2e-3, -0.1), (0.0, 0.15),
                                  (2e-3, 0.15)])
def test_attractive_level_pseudospin_is_the_repulsive_level_spin(T, ed):
    """The particle-hole map of the down spin, c_dn -> -c_dn^dag on the
    level and (-1)^n c_dn^dag on the Wilson sites, keeps the hoppings of a
    chain with eps_n = 0 and takes eta^z to S^z, eta^+ to S^+ up to a
    sign, and the level eps_d n + U n_up n_dn at U < 0 to the symmetric
    level at -U in the field (2 eps_d + U) S^z. So the raw poles of the
    pseudospin of the attractive level, on multiplets (rank 0), are those
    of the spin of the repulsive level in that field, on the abelian
    route, untruncated and truncated (the two spectra are the same, and
    so are the kept states; measured 4.5e-14 and 3e-12 of the
    resolvent). Away from the symmetric point (a pseudospin in a field)
    and at it, eps_d = -U/2, where the metal screens the pseudospin (the
    charge Kondo effect) and the mapped level has no field."""
    Ua, Gamma, D = -0.3, 0.05, 1.0
    for n, keep in ((3, None), (14, 200)):
        eps, t = wilsonchain.wilson_chain(n, Lambda=3.0, band=(-D, D),
                                          z=0.3, mesh="zp")
        assert np.max(np.abs(eps)) < 1e-14 # the map needs eps_n = 0
        kw = dict(n=n, Lambda=3.0, D=D, keep=keep, T=T, wilson=(eps, t),
                  bins_per_decade=None)
        rc = nrgspectral.impurity_poles(level_shell(ed, Ua), Gamma, **kw)
        rs = nrgspectral.impurity_poles(
            level_shell(Ua/2.0, -Ua, B=2*ed + Ua, what="spins"), Gamma,
            su2=False, **kw)
        assert rc.su2 and not rs.su2
        for ca, sa in (("d_etaz", "d_Sz"), ("d_eta+", "d_S+")):
            pairs = [(rc.by_operator[ca], rs.by_operator[sa])]
            pairs += [(rc.parts[ca][h], rs.parts[sa][h])
                      for h in ("particle", "hole")]
            scale = np.max(np.abs(resolvent(*rs.parts[sa]["particle"])))
            for a, b in pairs:
                assert np.max(np.abs(resolvent(*a) - resolvent(*b))) \
                    < 1e-10*scale
            assert rc.means[ca] == pytest.approx(rs.means[sa], abs=1e-12)


@pytest.mark.filterwarnings("ignore:.*comb of the twist average")
@pytest.mark.filterwarnings("ignore:.*keeps a free moment")
def test_public_charge_curves_are_the_spin_curves_of_the_mapped_level():
    """impurity_charge_spectrum of the attractive level (on multiplets)
    and impurity_spin_spectrum of the repulsive level in the mapped field
    (abelian): the same curves of every component, binned and broadened,
    and the same static susceptibility, curie and elastic weights
    (measured 7.3e-13 of the peak). A pole on the edge of a bin can fall
    on either side on the two routes, which moved the spin curves of
    test_nrg_spin_spectrum.py by up to 1.3e-9 on another BLAS, so the
    bound is that of the spin test."""
    es = np.concatenate([-np.logspace(0, -4, 17), [0.0],
                         np.logspace(-4, 0, 17)])
    Ua, ed, Gamma = -0.3, -0.1, 0.05
    kw = dict(nz=2, n=16, Lambda=3.0, D=1.0, keep=200)
    for kind, T in (("chi", 2e-3), ("S", 0.0)):
        c = nrgspectral.impurity_charge_spectrum(
            es, level_shell(ed, Ua), Gamma, T, kind=kind, **kw)
        s = nrgspectral.impurity_spin_spectrum(
            es, level_shell(Ua/2.0, -Ua, B=2*ed + Ua, what="spins"), Gamma,
            T, kind=kind, su2=False, **kw)
        assert c[2]["su2"] and not s[2]["su2"]
        for comp in ("zz", "pm", "mp", "total"):
            x, y = c[1]["d"][comp], s[1]["d"][comp]
            assert np.max(np.abs(x - y)) < 1e-8*np.max(np.abs(y))
        for key in ("static", "curie", "elastic"):
            for comp, val in s[2][key]["d"].items():
                assert c[2][key]["d"][comp] == pytest.approx(
                    val, rel=1e-8, abs=1e-12)


@pytest.mark.parametrize("U,ed", [(0.25, -0.05), (-0.25, 0.05)])
def test_static_charge_susceptibility_is_the_response_to_the_level(U, ed):
    """The Kubo sum of the commutator of eta^z is d<eta^z>/dh for
    H - h eta^z, which moves the level by -h/2, so it is
    -(1/2) d<eta^z>/d eps_d, computed by the NRG at two level energies:
    the charge susceptibility d<n>/dmu is four times it. A repulsive and
    an attractive level, each away from its symmetric point; n odd, so
    the ground state is a singlet and the Kubo and isothermal
    susceptibilities are the same (measured 4e-4 and 1.3e-4 at keep
    600)."""
    Gamma, D, n, Lambda = 0.05, 1.0, 31, 4.0
    kw = dict(n=n, Lambda=Lambda, D=D, keep=600, T=0.0,
              bins_per_decade=None)
    r = nrgspectral.impurity_poles(level_shell(ed, U), Gamma, **kw)
    assert r.su2
    w, W = r.by_operator["d_etaz"]
    chi = float(np.sum(W[w != 0.0]/w[w != 0.0]))
    h = 1e-4*Gamma
    up, dn = (nrgspectral.impurity_poles(level_shell(ed + s*h, U), Gamma,
                                         **kw).means["d_etaz"]
              for s in (1, -1))
    assert -0.5*(up - dn)/(2*h) == pytest.approx(chi, rel=2e-3)
