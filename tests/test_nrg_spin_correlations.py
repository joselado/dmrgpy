"""Tests of the cross spectra of two spins by the exact-shell NRG
(nrgspectral.spectral_poles(pairs=), spin_correlations,
impurity_spin_spectrum(cross=True), structure_factor). The references are
dense diagonalizations, the short chain for a truncated decoupled tail,
the abelian route for the route on multiplets, and two exact identities:
the spin of two orbitals is the sum of their spins, so its spectrum is
the two spectra plus twice the cross one, and the total spin of a
cluster decoupled from the metal commutes with H, so its commutator has
no weight away from w = 0."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain
from test_nrg_spin_spectrum import (chain_terms, hubbard_dimer, modes,
                                    resolvent)
from dmrgpy.nrgspectral import _PairView, _static

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def dense_cluster(ns, site, Js, JK, B, eps, t):
    """H of ns spins 1/2 with the exchange Js, the spin site Kondo coupled
    to the Wilson chain (eps, t), in a field B, and S^z, S^+ of every
    spin, {"s<i>_Sz": ..., "s<i>_S+": ...}, dense."""
    nm = 2*len(eps)
    c = modes(nm, 2**ns)
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])

    def spin(o, i):
        return np.kron(np.kron(np.kron(np.eye(2**i), o),
                               np.eye(2**(ns - i - 1))), np.eye(2**nm))
    Sz = [spin(sz, i) for i in range(ns)]
    Sp = [spin(sp, i) for i in range(ns)]
    up, dn = c[0], c[1]
    szl, spl = 0.5*(up.T @ up - dn.T @ dn), up.T @ dn
    H = chain_terms(c[0::2], c[1::2], eps, t)
    for i in range(ns - 1):
        H = H + Js*(Sz[i] @ Sz[i+1] + 0.5*(Sp[i] @ Sp[i+1].T
                                            + Sp[i].T @ Sp[i+1]))
    H = H + JK*(Sz[site] @ szl + 0.5*(Sp[site] @ spl.T + Sp[site].T @ spl))
    for i in range(ns):
        H = H + B*Sz[i]
    ops = {}
    for i in range(ns):
        ops["s%d_Sz" % i], ops["s%d_S+" % i] = Sz[i], Sp[i]
    return H, ops


def dense_cross(H, ops, pairs, T, tol):
    """{(A, B): (w, particle, hole)}: the poles of
    sum_ab p_b <a|A|b><a|B|b> and sum_ab p_a <a|A|b><a|B|b> at
    w = E_a - E_b."""
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T) if T > 0 else (E - E[0] <= tol).astype(float)
    p = p/np.sum(p)
    out = {}
    for A, B in pairs:
        MA, MB = V.T @ ops[A] @ V, V.T @ ops[B] @ V
        out[(A, B)] = ((E[:, None] - E[None, :]).ravel(),
                       (MA*MB*p[None, :]).ravel(), (MA*MB*p[:, None]).ravel())
    return out


def assert_cross(r, ref, tol=1e-10):
    """The commutator and both halves of every pair of r against the
    dense poles ref, on the resolvent relative to the largest resolvent
    of the halves, and the totals of the halves against their rules and
    the dense sums."""
    for pair, (w, P, Hh) in ref.items():
        scale = np.max(np.abs(resolvent(w, np.abs(P) + np.abs(Hh))))
        for got, W in ((r.cross[pair], P - Hh),
                       (r.cross_parts[pair]["particle"], P),
                       (r.cross_parts[pair]["hole"], Hh)):
            assert np.max(np.abs(resolvent(*got) - resolvent(w, W))) \
                < tol*scale
        assert r.cross_totals[pair] == pytest.approx(
            (np.sum(P), np.sum(Hh)), abs=1e-12)
        assert r.cross_rules[pair] == pytest.approx(
            (np.sum(P), np.sum(Hh)), abs=1e-12)


@pytest.mark.parametrize("ns,site,n,B,T", [
    (2, 1, 3, 0.02, 0.0), (3, 1, 2, 0.01, 0.1), (3, 2, 2, 0.0, 0.05)])
def test_cross_spectra_against_dense_ed(ns, site, n, B, T):
    """keep=None: the cross spectra of every two spins of a cluster on a
    metal, in a field and at T > 0, against the dense diagonalization of
    the spins and the Wilson sites: the commutator and both halves, with
    weights of both signs."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    pairs = nrgspectral.spin_pairs(["s%d_" % i for i in range(ns)])
    r = nrgspectral.chain_poles(ns=ns, n=n, site=site, Js=0.3, JK=0.4, B=B,
                                wilson=(eps, t), keep=None, T=T,
                                bins_per_decade=None, Lambda=4.0,
                                operators="spins", pairs=pairs)
    H, ops = dense_cluster(ns, site, 0.3, 0.4, B, eps, t)
    ref = dense_cross(H, ops, pairs, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    assert any(np.any(P < 0) for w, P, Hh in ref.values()) # both signs
    assert_cross(r, ref)


@pytest.mark.parametrize("T,keep", [(1.0, 100), (0.0, 100)])
def test_decoupled_tail_truncated_equals_short_chain(T, keep):
    """Three coupled Wilson sites and three with t = 0, cut from the last
    coupled shell on: the truncated complete basis gives the cross
    spectra of the untruncated three-site chain, in the three storages,
    and the totals of the binned run, whose discarded pairs at T > 0 are
    binned in the forward pass. The kept blocks of a decoupled tail have
    a diagonal density matrix, so this does not see which side of a pair
    takes R; test_spin_of_two_orbitals_is_the_sum_of_their_spins does."""
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    eps6 = np.concatenate([eps, np.zeros(3)])
    t6 = np.concatenate([t, np.zeros(3)])
    pairs = nrgspectral.spin_pairs(["s0_", "s1_"])
    kw = dict(ns=2, site=1, Js=0.3, JK=0.4, B=0.02, T=T, Lambda=4.0,
              operators="spins", pairs=pairs)
    r3 = nrgspectral.chain_poles(n=3, wilson=(eps, t), keep=None,
                                 bins_per_decade=None, **kw)
    for store in ("lean", "full", "disk"):
        r6 = nrgspectral.chain_poles(n=6, wilson=(eps6, t6), keep=keep,
                                     bins_per_decade=None, store=store, **kw)
        assert np.any(r6.nkept[2:] < 4*r6.nkept[1:-1]) # it does truncate
        for pair in pairs:
            for a, b in ((r3.cross[pair], r6.cross[pair]),
                         (r3.cross_parts[pair]["particle"],
                          r6.cross_parts[pair]["particle"]),
                         (r3.cross_parts[pair]["hole"],
                          r6.cross_parts[pair]["hole"])):
                assert np.max(np.abs(resolvent(*a) - resolvent(*b))) < 1e-12
    rb = nrgspectral.chain_poles(n=6, wilson=(eps6, t6), keep=keep, **kw)
    for pair in pairs:
        assert rb.cross_totals[pair] == pytest.approx(r3.cross_totals[pair],
                                                      abs=1e-13)


def dimer_shell(B=0.0, mu=0.12):
    c = modes(4)
    H = hubbard_dimer(c[0::2], c[1::2], B)
    E, F, sp = nrgspectral.dense_cluster_blocks(
        H, c[0::2], c[1::2], v=[0.6, 0.8],
        spins={"o0": 0, "o1": 1, "all": [0, 1]})
    with warnings.catch_warnings(): # in a field the flip average is off
        warnings.simplefilter("ignore", RuntimeWarning)
        return nrgspectral.fermion_impurity_shell(E, F, spins=sp, mu=mu)


@pytest.mark.parametrize("B,T,su2,bins", [(0.02, 0.0, False, None),
                                          (0.02, 0.05, False, None),
                                          (0.02, 0.05, False, 200),
                                          (0.0, 0.05, True, None),
                                          (0.0, 0.05, True, 200),
                                          (0.0, 0.0, True, None)])
def test_spin_of_two_orbitals_is_the_sum_of_their_spins(B, T, su2, bins):
    """S_all = S_o0 + S_o1 on the Hubbard dimer, so the Lehmann weights
    of S_all are those of o0 and o1 plus twice the cross weights of the
    pair (o0, o1), pole by pole and shell by shell, also truncated and on
    multiplets, where the kept density matrix is not diagonal: the
    commutator and both halves of all_Sz and all_S+ against that sum, at
    keep 120 on ten Wilson sites, raw and binned. The one-sided form
    MA*(MB R) of a cross weight breaks this, its average with (B, A)
    does not. At T = 0.05 about 5% of the weight is off the last shell,
    so the discarded pairs at T > 0 are in play."""
    st = dimer_shell(B=B)
    pairs = [("o0_Sz", "o1_Sz"), ("o0_S+", "o1_S+")]
    r = nrgspectral.impurity_poles(st, 0.05, n=10, Lambda=2.0, D=1.0,
                                   keep=120, T=T, bins_per_decade=bins,
                                   su2=su2, pairs=pairs)
    assert r.su2 is su2
    for comp, pair in (("Sz", pairs[0]), ("S+", pairs[1])):
        name = "all_" + comp
        scale = np.max(np.abs(resolvent(*r.parts[name]["particle"])))
        got = [r.by_operator[name], r.parts[name]["particle"],
               r.parts[name]["hole"]]
        parts = [lambda x: r.by_operator[x],
                 lambda x: r.parts[x]["particle"],
                 lambda x: r.parts[x]["hole"]]
        cross = [r.cross[pair], r.cross_parts[pair]["particle"],
                 r.cross_parts[pair]["hole"]]
        for g, part, x in zip(got, parts, cross):
            ref = (resolvent(*part("o0_" + comp))
                   + resolvent(*part("o1_" + comp)) + 2*resolvent(*x))
            assert np.max(np.abs(resolvent(*g) - ref)) < 1e-12*scale


@pytest.mark.parametrize("T,keep", [(0.0, None), (0.0, 120), (2e-3, 120)])
def test_cross_spectra_on_multiplets_equal_the_abelian_route(T, keep):
    """The cross spectra of two spins of rank 1 on multiplets, whose pole
    carries the factor of one operator times the product of the reduced
    elements, against the abelian route, raw poles, on a spin cluster
    untruncated and truncated."""
    pairs = nrgspectral.spin_pairs(["s0_", "s1_"])
    kw = dict(ns=2, n=9 if keep else 3, Js=0.2, JK=0.35, Lambda=4.0,
              keep=keep, T=T, operators="spins", bins_per_decade=None,
              pairs=pairs)
    ra = nrgspectral.chain_poles(su2=False, **kw)
    rs = nrgspectral.chain_poles(su2=True, **kw)
    assert rs.su2 and not ra.su2
    for pair in pairs:
        scale = np.max(np.abs(resolvent(
            *ra.parts[pair[0]]["particle"])))
        for a, s in ((ra.cross[pair], rs.cross[pair]),
                     (ra.cross_parts[pair]["particle"],
                      rs.cross_parts[pair]["particle"]),
                     (ra.cross_parts[pair]["hole"],
                      rs.cross_parts[pair]["hole"])):
            assert np.max(np.abs(resolvent(*a) - resolvent(*s))) \
                < 1e-10*scale
        assert rs.cross_totals[pair] == pytest.approx(ra.cross_totals[pair],
                                                      abs=1e-12)


@pytest.mark.parametrize("kind,T", [("chi", 0.05), ("S", 0.0)])
def test_cross_curves_of_a_cluster_sum_to_its_total_spin(kind, T):
    """impurity_spin_spectrum(cross=True): the curves, static, curie and
    elastic of the spin of both orbitals are those of the two orbitals
    plus twice their pair, which structure_factor at q = 0 gives with the
    positions of the two orbitals, leaving the composite spin out."""
    es = np.concatenate([-np.logspace(0, -3, 13), np.logspace(-3, 0, 13)])
    st = dimer_shell(B=0.02)
    es, cur, info = nrgspectral.impurity_spin_spectrum(
        es, st, 0.05, T, nz=2, b=0.3, n=10, Lambda=2.0, D=1.0, keep=120,
        kind=kind, cross=True)
    S = nrgspectral.structure_factor(info["cross"]["curves"], [0.0],
                                     positions={"o0": 0, "o1": 1})
    top = np.max(np.abs(cur["all"]["total"]))
    for comp in ("zz", "pm", "mp", "total"):
        assert np.max(np.abs(2*S[comp][0] - cur["all"][comp])) < 1e-12*top
    for key in ("static", "curie", "elastic"):
        x = info["cross"][key]
        for comp in ("zz", "pm"):
            ref = (x[("o0", "o0")][comp] + x[("o1", "o1")][comp]
                   + 2*x[("o0", "o1")][comp])
            assert info[key]["all"][comp] == pytest.approx(ref, rel=1e-10,
                                                           abs=1e-12)


def test_the_comb_of_the_pairs_warns():
    """A coarse average (two twists, a narrow kernel, Lambda = 8) leaves a
    comb above COMB_TOL, and spin_correlations warns, also for the curves
    of a pair, whose key is (i, j)."""
    es = np.logspace(-4, 0, 17)
    with pytest.warns(RuntimeWarning, match="comb of the twist average"):
        nrgspectral.spin_correlations(es, ns=2, n=10, nz=2, b=0.03,
                                      Lambda=8.0, Js=0.05, JK=0.4,
                                      keep=150)


def test_static_of_a_pair_subtracts_the_product_of_the_means():
    """keep=None, in a field and at T > 0: the static susceptibility of
    the pair (S^z_0, S^z_1) is the Kubo sum plus (the weight of the
    degenerate pairs - <S^z_0><S^z_1>)/T, the isothermal one, against
    the same sum on the dense eigenstates of the spins and the Wilson
    sites."""
    T, B = 0.1, 0.05
    eps, t = wilsonchain.wilson_chain(2, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    pairs = nrgspectral.spin_pairs(["s0_", "s1_"])
    r = nrgspectral.chain_poles(ns=2, n=2, site=1, Js=0.3, JK=0.4, B=B,
                                wilson=(eps, t), keep=None, T=T,
                                bins_per_decade=None, Lambda=4.0,
                                operators="spins", pairs=pairs)
    got = _static([_PairView(r, "s0_", "s1_")], "", T, warn=False)[0]["zz"]
    H, ops = dense_cluster(2, 1, 0.3, 0.4, B, eps, t)
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T)
    p = p/np.sum(p)
    A, Bm = V.T @ ops["s0_Sz"] @ V, V.T @ ops["s1_Sz"] @ V
    dE = E[:, None] - E[None, :]
    deg = np.abs(dE) < 1e-12
    W = (p[None, :] - p[:, None])*A*Bm
    kubo = np.sum(np.where(deg, 0.0, W/np.where(deg, 1.0, dE)))
    curie = np.sum(np.where(deg, p[None, :]*A*Bm, 0.0)) \
        - np.sum(p*np.diag(A))*np.sum(p*np.diag(Bm))
    assert abs(np.sum(p*np.diag(A))) > 1e-2 # a field: the means count
    assert got == pytest.approx(kubo + curie/T, rel=1e-9)


@pytest.mark.filterwarnings("ignore:.*comb of the twist average")
@pytest.mark.parametrize("T", [0.0, 0.01])
def test_total_spin_of_a_decoupled_cluster_has_no_dynamics(T):
    """At JK = 0 the total spin of the cluster commutes with H, so the
    commutator of its S^z and S^+ has no weight away from w = 0: the
    poles of the diagonal spectra and twice the cross ones cancel, and
    at T = 0 S(q = 0, w) of structure_factor, (1/N) sum_ij chi''_ij, is
    zero at every w. At T > 0 the curve holds the Curie line of the
    thermal triplet, w (C/T) G(w), by design, so there the poles are
    compared. At
    q = pi the triplet of a dimer at Js carries the whole weight, chi =
    sum W/w = (1/N) sum_ij (-1)^(i-j) chi_ij of a singlet, 1/Js per
    spin at T = 0. The cancellation at q = 0 holds also truncated, since
    S^z_tot commutes with H on every shell."""
    es = np.concatenate([-np.logspace(0, -3, 13), np.logspace(-3, 0, 13)])
    Js = 0.3
    es, cur, info = nrgspectral.spin_correlations(
        es, ns=2, n=10, nz=2, Js=Js, JK=0.0, T=T, keep=200,
        bins_per_decade=None) # raw poles: a bin centre moves chi by 0.3%
    S = nrgspectral.structure_factor(cur, [0.0, np.pi])
    top = max(np.max(np.abs(v)) for v in S.values())
    for comp in ("zz", "pm", "mp", "total"):
        if T == 0.0:
            assert np.max(np.abs(S[comp][0])) < 1e-12*top
        assert np.max(np.abs(S[comp][1])) > 0.1*top
    for r in info["results"]:
        for comp in ("Sz", "S+"):
            a, b = r.by_operator["s0_" + comp], r.by_operator["s1_" + comp]
            x = r.cross[("s0_" + comp, "s1_" + comp)]
            tot = resolvent(*a) + resolvent(*b) + 2*resolvent(*x)
            assert np.max(np.abs(tot)) < 1e-12*np.max(np.abs(resolvent(*a)))
    if T == 0.0:
        chi = 0.5*sum(m*info["static"][k]["zz"] for k, m in
                      (((0, 0), 1), ((1, 1), 1), ((0, 1), -2)))
        # the chain states of the singlet and of the triplet are cut in
        # different bases, which puts the triplet poles 1e-4 off Js
        # (measured 2.9e-4 at keep 200; 1e-14 untruncated)
        assert chi == pytest.approx(1.0/Js, rel=2e-3)
