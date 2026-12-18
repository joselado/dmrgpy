"""Tests of nrgsu2, the exact-shell NRG of nrgspectral on spin multiplets
(docs/new_methods/su2_nrg/README.md). The reference is the abelian
route of nrgspectral on the same start shell and the same keep: the two
must give the same poles, where the abelian truncation keeps whole
multiplets, which every comparison asserts. The models: one Anderson
level, Hubbard clusters of two and three orbitals with a pair hopping and
a Hund exchange, and two spins Kondo coupled to the chain with the tip
vertices of ysr."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, nrgsu2, wilsonchain

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

ZS = np.array([0.3+0.05j, -0.2+0.01j, 0.01+0.003j, 1.5+0.2j, -0.05+0.02j,
               0.002+0.001j, -0.7+0.1j, 0.12+0.02j])
ES = np.concatenate([-np.logspace(0, -5, 60), np.logspace(-5, 0, 60)])


def resolvent(w, W, zs=ZS):
    return np.array([np.sum(W/(z - w)) for z in zs])


def modes(nm):
    """Jordan-Wigner annihilation operators of nm modes, dense."""
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def cluster_h(cu, cd, e, hop, U, Jp=0.0, JH=0.0, mu=0.0, B=0.0):
    """Hubbard cluster (test_impurity_cluster_nrg.py), with a Zeeman
    field B on every orbital."""
    no = len(e)
    n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(no)]
    H = sum((e[i] - mu)*n[i] + U[i]*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i])
            + 0.5*B*(cu[i].T @ cu[i] - cd[i].T @ cd[i]) for i in range(no))
    for (i, j), t in hop.items():
        for c in (cu, cd):
            h = c[i].T @ c[j]
            H = H + t*(h + h.T)
    if Jp:
        p = cu[0].T @ cu[1] @ cd[0].T @ cd[1]
        H = H + Jp*(p + p.T)
    if JH:
        def S(i):
            return (0.5*(cu[i].T @ cu[i] - cd[i].T @ cd[i]), cu[i].T @ cd[i])
        z0, p0 = S(0)
        z1, p1 = S(1)
        H = H - 2*JH*(z0 @ z1 + 0.5*(p0 @ p1.T + p0.T @ p1))
    return H


CLUSTERS = {
    "dimer": dict(e=[0.1, -0.05], hop={(0, 1): 0.3}, U=[1.0, 0.7],
                  Jp=0.15, JH=0.1),
    "trimer": dict(e=[0.05, -0.1, 0.02], hop={(0, 1): 0.3, (1, 2): -0.25,
                                              (0, 2): 0.05},
                   U=[0.9, 0.6, 0.8], Jp=0.12, JH=0.08),
}


def hubbard_shell(model, v, tips, mu=0.0, B=0.0, **kw):
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], B=B, **model)
    E, F, ops, Sp = nrgsu2.dense_cluster_blocks(H, c[0::2], c[1::2], v=v,
                                                tips=tips)
    return nrgsu2.fermion_impurity_shell(E, F, ops, Sp=Sp, mu=mu, **kw)


def anderson_shell(ed=-0.15, U=0.5):
    E = {(0, 0): [0.0], (1, 1): [ed], (1, -1): [ed], (2, 0): [2*ed + U]}
    cl = nrgspectral._local_site()
    lab = {0: (0, 0), 1: (1, 1), 2: (1, -1), 3: (2, 0)}
    F = {s: {} for s in (1, -1)}
    for s in (1, -1):
        for a1 in range(4):
            for a2 in range(4):
                if cl[s][a1, a2] != 0.0:
                    F[s][(lab[a1], lab[a2])] = np.array([[cl[s][a1, a2]]])
    Sp = {((1, -1), (1, 1)): np.array([[1.0]])} # <up|c^dag_up c_dn|dn>
    return nrgsu2.fermion_impurity_shell(E, F, Sp=Sp)


def whole_multiplets(start, eps, t, keep, keep0):
    """Runs both forward passes and asserts that the abelian one keeps
    whole multiplets: its kept states per (Q, 2Sz) are those of the
    multiplets kept per (Q, 2S). Returns the kept states per shell."""
    flip = nrgspectral._flip_symmetric(start)
    ab = nrgspectral.iterate(start, eps, t, keep=keep, flip=flip, keep0=keep0)
    su = nrgsu2.iterate(nrgsu2.multiplets(start), eps, t, keep=keep,
                        keep0=keep0)
    assert len(ab) == len(su)
    for a, s in zip(ab, su):
        expanded = {}
        for (q, s2), k in s.nk.items():
            for m2 in range(-s2, s2 + 1, 2):
                expanded[(q, m2)] = expanded.get((q, m2), 0) + k
        nk = {lab: k for lab, k in a.nk.items() if k}
        assert nk == {lab: k for lab, k in expanded.items() if k}
    return [sum(sh.nk.values()) for sh in ab]


def truncated(kept):
    """Some shell after the first keeps fewer than all its states."""
    return any(b < 4*a for a, b in zip(kept[1:], kept[2:]))


def assert_same(ra, rs, names, tol=1e-10):
    """Resolvent of the raw poles and a broadened curve of every operator,
    in units of the peak of the abelian curve."""
    for name in names:
        wa, Wa = ra.by_operator[name]
        ws, Ws = rs.by_operator[name]
        scale = np.max(np.abs(resolvent(wa, np.abs(Wa))))
        assert np.max(np.abs(resolvent(wa, Wa) - resolvent(ws, Ws))) < tol*scale
        T = ra.T
        # at T > 0 the broadened A(w) (tip_fermi=False): the convolution
        # with the tip on raw poles is slow and adds nothing here
        kw = dict(T=T, omega_N=ra.omega_n[-1], b=0.5, tip_fermi=False)
        ca = nrgspectral.curve(ES, wa, Wa, **kw)
        cs = nrgspectral.curve(ES, ws, Ws, **kw)
        assert np.max(np.abs(ca - cs)) < tol*np.max(np.abs(ca))
    assert rs.total == pytest.approx(ra.total, abs=1e-12)
    assert rs.trace == pytest.approx(1.0, abs=1e-12)
    np.testing.assert_array_equal(rs.nkept, ra.nkept)


@pytest.mark.parametrize("T,keep", [(0.0, None), (0.0, 40), (0.02, 40)])
def test_anderson_level_equals_the_abelian_route(T, keep):
    """One Anderson level on a Wilson chain: poles, weights and the
    broadened curve of d^dag_up equal those of nrgspectral, untruncated
    on a short chain and truncated on a longer one."""
    start = anderson_shell()
    n = 5 if keep is None else 12
    eps, t = wilsonchain.wilson_chain(n, Lambda=2.0, band=(-1.0, 1.0), z=0.3,
                                      mesh="zp")
    kw = dict(n=n, D=1.0, keep=keep, T=T, wilson=(eps, t),
              bins_per_decade=None)
    ra = nrgspectral.impurity_poles(start, 0.04, su2=False, **kw)
    rs = nrgsu2.impurity_poles(start, 0.04, **kw)
    hops = np.concatenate([[ra.tD], t])
    st = nrgspectral.StartShell(start.E, start.F, start.ops, start.shift,
                                anti=start.anti, omega=1.0, info=start.info)
    st.Sp = start.Sp
    kept = whole_multiplets(st, eps[:len(ra.omega_n) - 1],
                            hops[:len(ra.omega_n) - 1], keep, None)
    if keep is not None:
        assert truncated(kept)
    assert_same(ra, rs, ["d_up"])
    assert rs.total == pytest.approx(rs.sum_rule, abs=1e-12)


@pytest.mark.parametrize("name,v,T,keep", [
    ("dimer", [0.6, 0.8], 0.0, 120), ("dimer", [0.0, 1.0], 0.03, 120),
    ("trimer", [0.0, 0.6, 0.8], 0.0, 150)])
def test_hubbard_cluster_equals_the_abelian_route(name, v, T, keep):
    """A Hubbard cluster with a pair hopping and a Hund exchange,
    hybridizing through a combination of orbitals, with a tip on every
    orbital, on a truncated chain: the same poles and curves as
    nrgspectral, and the sum rule."""
    model = CLUSTERS[name]
    no = len(model["e"])
    tips = {"o%d" % i: i for i in range(no)}
    start = hubbard_shell(model, v, tips, mu=0.12)
    n = 6
    eps, t = wilsonchain.wilson_chain(n, Lambda=2.0, band=(-1.0, 1.0), z=0.4,
                                      mesh="zp")
    kw = dict(n=n, D=1.0, keep=keep, T=T, wilson=(eps, t),
              bins_per_decade=None)
    ra = nrgspectral.impurity_poles(start, 0.05, su2=False, **kw)
    rs = nrgsu2.impurity_poles(start, 0.05, **kw)
    st = nrgspectral.StartShell(start.E, start.F, start.ops, start.shift,
                                anti=start.anti, omega=1.0, info=start.info)
    st.Sp = start.Sp
    hops = np.concatenate([[ra.tD], t])
    kept = whole_multiplets(st, eps, hops, keep, None)
    assert truncated(kept)
    assert_same(ra, rs, sorted(n + "_up" for n in tips))
    assert rs.total == pytest.approx(rs.sum_rule, abs=1e-12)
    assert rs.sum_rule == pytest.approx(no, abs=1e-12)


@pytest.mark.parametrize("T,operators", [(0.0, "tip"), (0.05, "tip"),
                                         (0.0, "ldos")])
def test_kondo_spins_equal_the_abelian_route(T, operators):
    """Two spins, one Kondo coupled to the chain, with the tip vertices
    X^dag_up and X^dag_dn of ysr (two components of one spin-1/2 tensor
    operator, read as q = +1/2 and q = -1/2): the same poles and curves
    as nrgspectral on the same shell, and that shell gives the poles of
    nrgspectral.spin_cluster_shell."""
    n, keep = 7, 60
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    omega = 2.0*abs(t[0])
    kw = dict(ns=2, Js=0.3, JK=0.4, U=0.2, eps0=eps[0], omega=omega,
              operators=operators)
    start = nrgsu2.spin_cluster_shell(**kw)
    ref = nrgspectral.spin_cluster_shell(**kw)
    ra = nrgspectral.spectral_poles(start, eps[1:], t, keep=keep, T=T,
                                    bins_per_decade=None)
    rr = nrgspectral.spectral_poles(ref, eps[1:], t, keep=keep, T=T,
                                    bins_per_decade=None)
    rs = nrgsu2.spectral_poles(start, eps[1:], t, keep=keep, T=T,
                               bins_per_decade=None)
    assert np.max(np.abs(resolvent(ra.omega, ra.weight)
                         - resolvent(rr.omega, rr.weight))) < 1e-12
    kept = whole_multiplets(start, eps[1:], t, keep, "keep")
    assert truncated(kept)
    assert_same(ra, rs, ["up", "dn"])
    assert rs.sum_rule == pytest.approx(ra.sum_rule, abs=1e-12)
    assert rs.total == pytest.approx(rs.sum_rule, abs=1e-12)


@pytest.mark.parametrize("T", [0.0, 0.03])
def test_binned_poles_equal_the_abelian_route(T):
    """The binned route, with the discarded pairs binned in the forward
    pass at T > 0: the same curve as nrgspectral on a truncated chain."""
    start = hubbard_shell(CLUSTERS["dimer"], [0.0, 1.0], {"o0": 0, "o1": 1},
                          mu=0.05)
    kw = dict(n=10, D=1.0, keep=150, T=T, z=0.2, mesh="zp", Lambda=2.0)
    ra = nrgspectral.impurity_poles(start, 0.05, su2=False, **kw)
    rs = nrgsu2.impurity_poles(start, 0.05, **kw)
    st = nrgspectral.StartShell(start.E, start.F, start.ops, start.shift,
                                anti=start.anti, omega=1.0, info=start.info)
    st.Sp = start.Sp
    n = len(ra.omega_n) - 1 # the shells added before the stop at T > 0
    kept = whole_multiplets(st, ra.eps[:n], np.concatenate(
        [[ra.tD], ra.t])[:n], 150, None)
    assert truncated(kept)
    for name in ("o0_up", "o1_up"):
        ca = nrgspectral.curve(ES, *ra.by_operator[name], T=T,
                               omega_N=ra.omega_n[-1], b=0.5)
        cs = nrgspectral.curve(ES, *rs.by_operator[name], T=T,
                               omega_N=rs.omega_n[-1], b=0.5)
        assert np.max(np.abs(ca - cs)) < 1e-10*np.max(np.abs(ca))
    assert rs.total == pytest.approx(rs.sum_rule, abs=1e-11)
    np.testing.assert_array_equal(rs.nkept, ra.nkept)


@pytest.mark.parametrize("T,bins", [(0.0, None), (0.03, 200)])
def test_stop_rule_of_the_fixed_point_equals_the_abelian_route(T, bins):
    """stop_tol, the stop at the fixed point, compares the lowest levels
    of a shell with those two shells before, counted in states: the route
    on multiplets stops at the shell of the abelian route, with its poles
    and curves, at T = 0 and at T > 0 with binned poles, where the
    discarded pairs wait for the backward pass."""
    start = hubbard_shell(CLUSTERS["dimer"], [0.6, 0.8], {"o0": 0, "o1": 1},
                          mu=0.12)
    kw = dict(n=30, D=1.0, keep=120, T=T, z=0.4, mesh="zp", Lambda=2.0,
              bins_per_decade=bins, stop_tol=0.05, stop_extra=2)
    ra = nrgspectral.impurity_poles(start, 0.05, su2=False, **kw)
    rs = nrgspectral.impurity_poles(start, 0.05, **kw)
    assert rs.su2 and not ra.su2
    assert ra.stop == rs.stop == "fixed point"
    assert rs.nshells == ra.nshells < 31
    assert_same(ra, rs, ["o0_up", "o1_up"])


def public_shell(model, v, tips, mu=0.0, B=0.0, v2=None):
    """A Hubbard cluster through the builders of nrgspectral, the public
    route: the E of dense_cluster_blocks carries the total S^+, and
    fermion_impurity_shell takes it."""
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], B=B, **model)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=v,
                                                 tips=tips, v2=v2)
    with warnings.catch_warnings(): # in a field the flip average is off
        warnings.simplefilter("ignore", RuntimeWarning)
        return nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)


@pytest.mark.parametrize("name,v,T,keep,keep0", [
    ("dimer", [0.6, 0.8], 0.0, 120, None),
    ("trimer", [0.0, 0.6, 0.8], 0.03, 150, None),
    ("trimer", [0.0, 0.6, 0.8], 0.0, 150, 24)])
def test_auto_route_gives_the_curves_of_the_abelian_route(name, v, T, keep,
                                                          keep0):
    """impurity_didv on a shell of the public builders: su2="auto" runs
    on multiplets, and its dI/dV is that of the abelian route (su2=False)
    with the same checks (comb, share, start_cut) and the same states
    kept on every twist, on a truncated chain, also with the cluster
    shell cut by keep0. The curves are compared, not the poles, and they
    agree to rounding: the abelian cut keeps whole multiplets."""
    model = CLUSTERS[name]
    tips = {"o%d" % i: i for i in range(len(model["e"]))}
    start = public_shell(model, v, tips, mu=0.12)
    es = np.concatenate([-np.logspace(0, -3, 25), [0.0],
                         np.logspace(-3, 0, 25)])
    kw = dict(nz=2, b=0.3, n=10, D=1.0, keep=keep, keep0=keep0)
    _, A, info = nrgspectral.impurity_didv(es, start, 0.05, T, **kw)
    _, B, ref = nrgspectral.impurity_didv(es, start, 0.05, T, su2=False,
                                          **kw)
    assert info["su2"] and not ref["su2"]
    for key in B:
        top = np.max(np.abs(B[key]))
        assert np.max(np.abs(A[key] - B[key])) < 1e-10*top
        assert info["comb"][key] == pytest.approx(ref["comb"][key], abs=1e-8)
    assert info["share"] == pytest.approx(ref["share"], abs=1e-12)
    assert info["start_cut"] == ref["start_cut"]
    assert (info["start_cut"]["dropped"] > 0) == (keep0 is not None)
    for rs, ra in zip(info["results"], ref["results"]):
        assert rs.su2 and not ra.su2
        np.testing.assert_array_equal(rs.nkept, ra.nkept)
    assert truncated(list(ref["results"][0].nkept))


@pytest.mark.parametrize("name,v,T,keep", [
    ("dimer", [0.6, 0.8], 0.0, 120), ("trimer", [0.0, 0.6, 0.8], 0.03, 150)])
def test_the_spectrum_of_the_last_shell_has_the_abelian_layout(name, v, T,
                                                               keep):
    """impurity_poles on multiplets gives the spectrum of the last shell
    as the abelian route does: one state per member of a multiplet, with
    the same labels (Q, 2Sz) in the same order and the same energies to
    rounding, on a truncated chain, so a caller reads both the same way."""
    model = CLUSTERS[name]
    tips = {"o%d" % i: i for i in range(len(model["e"]))}
    start = public_shell(model, v, tips, mu=0.12)
    kw = dict(n=10, D=1.0, keep=keep, T=T, z=0.4)
    rs = nrgspectral.impurity_poles(start, 0.05, **kw)
    ra = nrgspectral.impurity_poles(start, 0.05, su2=False, **kw)
    assert rs.su2 and not ra.su2
    assert truncated(list(ra.nkept))
    assert any(lab[1] < 0 for lab in ra.labels)
    assert len(rs.labels) == len(rs.spectrum)
    assert [tuple(map(int, x)) for x in rs.labels] == [
        tuple(map(int, x)) for x in ra.labels]
    top = np.max(np.abs(ra.spectrum))
    assert np.max(np.abs(rs.spectrum - ra.spectrum)) < 1e-10*top


@pytest.mark.parametrize("case", ["field", "no Sp", "two baths", "store"])
def test_the_auto_route_falls_back_where_multiplets_cannot_serve(case):
    """su2="auto" takes the abelian route, with its poles bit for bit,
    for a cluster in a field and for a shell without the total S^+, with
    no warning, since that is the route for them; for a shell with the
    symmetry and two baths, or a keyword the route on multiplets does not
    take (store="full"), it warns once. su2=True refuses all four, one
    case per mechanism."""
    model = CLUSTERS["dimer"]
    kw = dict(n=6, D=1.0, keep=120, bins_per_decade=None)
    Gamma = 0.05
    if case == "two baths":
        start = public_shell(model, 0, {"o0": 0}, mu=0.12, v2=1)
        Gamma = (0.05, 0.03)
    else:
        start = public_shell(model, [0.6, 0.8], {"o0": 0}, mu=0.12,
                             B=0.02 if case == "field" else 0.0)
    if case == "no Sp":
        start.Sp = None
    if case == "store":
        kw["store"] = "full"
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgspectral.impurity_poles(start, Gamma, **kw)
    ref = nrgspectral.impurity_poles(start, Gamma, su2=False, **kw)
    assert not r.su2
    for name in ref.by_operator:
        for a, b in zip(r.by_operator[name], ref.by_operator[name]):
            np.testing.assert_array_equal(a, b)
    warned = sum(issubclass(w.category, RuntimeWarning)
                 and "su2" in str(w.message) for w in rec)
    assert warned == (1 if case in ("two baths", "store") else 0)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(start, Gamma, su2=True, **kw)


def test_a_field_the_shell_records_keeps_the_abelian_route():
    """A field far below SU2_TOL of the spread of the cluster still
    polarizes a free moment at T = 0 (B/omega_N is about 1000 here), so a
    shell that records a field (info["B"] nonzero, or None from flip=False
    or a detected flip gap) takes the abelian route under su2="auto". One
    Anderson orbital, U = 1, B = 2e-9: decoupled (Gamma = 0) its ground
    state is |dn> exactly, so d_up has no weight below 0; the route on
    multiplets gave 0.5, the zero-field answer, at Gamma = 0 and 0.01
    (hole hunt of 2026-12-18)."""
    cu, cd = modes(2)
    nu, nd = cu.T @ cu, cd.T @ cd
    H = -0.5*(nu + nd) + nu @ nd + 0.5*2e-9*(nu - nd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd])
    start = nrgspectral.fermion_impurity_shell(E, F, ops, flip=False)
    kw = dict(n=40, Lambda=4.0, D=1.0, keep=200, T=0.0, bins_per_decade=None)
    for Gamma in (0.0, 0.01):
        r = nrgspectral.impurity_poles(start, Gamma, **kw)
        ref = nrgspectral.impurity_poles(start, Gamma, su2=False, **kw)
        om, wt = r.by_operator["d_up"]
        below = float(np.sum(wt[om < 0]))
        if Gamma == 0.0:
            assert below == pytest.approx(0.0, abs=1e-12)
        else: # polarized: of order Gamma/U, far from the 0.5 of B = 0
            assert below < 0.05
        for name in ref.by_operator:
            for a, b in zip(r.by_operator[name], ref.by_operator[name]):
                np.testing.assert_array_equal(a, b)
    with pytest.raises(nrgsu2.SU2Error): # a field the spin builder records
        nrgsu2.multiplets(nrgsu2.spin_cluster_shell(ns=1, JK=-0.2, B=1e-9))


def pole_difference(a, b):
    """The largest difference of two lists of raw poles (w, W) on the
    same shells, with the weights at one energy summed. A pole in one
    list only counts in full: the raw route drops a weight that is
    exactly zero, which a rounding of the other route need not be."""
    u, inv = np.unique(np.concatenate([a[0], b[0]]), return_inverse=True)
    return np.max(np.abs(np.bincount(inv, weights=np.concatenate(
        [a[1], -b[1]]))))


@pytest.mark.parametrize("T,stop_omega,deg_tol", [
    (0.0, None, 4.0), (0.0, 0.1, 4.0),
    (0.03, None, nrgspectral.DEG_TOL)])
def test_t0_carry_gives_the_poles_of_the_full_carry(monkeypatch, T,
                                                    stop_omega, deg_tol):
    """At T = 0 the carry of a shell but the last does not form its
    discarded-discarded blocks, which nothing reads there. Every raw pole
    is that of the carry of every block, at the same energy and with its
    weight to rounding (measured below 5e-16 of the largest weight on
    the models of this file), on a truncated chain that ends at its last
    site and on one cut by stop_omega. The ground manifold (deg_tol) is
    wide enough to reach discarded states of the last shell, which is how
    its full carry shows in the poles. At T > 0 the carry is the old one,
    bit for bit."""
    start = hubbard_shell(CLUSTERS["dimer"], [0.6, 0.8], {"o0": 0, "o1": 1},
                          mu=0.12)
    kw = dict(n=10, D=1.0, keep=120, T=T, z=0.4, mesh="zp", Lambda=2.0,
              bins_per_decade=None, deg_tol=deg_tol)
    if stop_omega is not None:
        kw["stop_omega"] = stop_omega
    new = nrgsu2.impurity_poles(start, 0.05, **kw)
    real = nrgsu2._carry
    monkeypatch.setattr(nrgsu2, "_carry", lambda *a, **k: real(*a))
    old = nrgsu2.impurity_poles(start, 0.05, **kw)
    assert new.nshells == old.nshells
    if stop_omega is not None:
        assert new.stop == "omega" and new.nshells < 11
    assert truncated(list(new.nkept))
    top = np.max(np.abs(old.weight))
    for name in ("o0_up", "o1_up"):
        p0, p1 = old.by_operator[name], new.by_operator[name]
        if T > 0.0:
            assert np.array_equal(p0[0], p1[0])
            assert np.array_equal(p0[1], p1[1])
        else:
            assert pole_difference(p0, p1) < 1e-14*top


def dense_reference(model, v, tips, eps, tD, t, mu, T, tol):
    """Poles of a^dag_{u up} of every tip orbital, on the cluster with
    d = sum_i v_i c_i hopping tD onto the chain (eps, t), all of it
    diagonalized at once (test_impurity_cluster_nrg.py)."""
    no = len(model["e"])
    c = modes(2*no + 2*len(eps))
    cu, cd = c[0:2*no:2], c[1:2*no:2]
    fu, fd = c[2*no::2], c[2*no+1::2]
    H = cluster_h(cu, cd, mu=mu, **model)
    v = np.asarray(v, dtype=float)
    for cc, ff in ((cu, fu), (cd, fd)):
        dd = sum(v[i]*cc[i] for i in range(no))
        h = dd.T @ ff[0]
        H = H + tD*(h + h.T)
        for k in range(len(eps)):
            H = H + eps[k]*ff[k].T @ ff[k]
        for k in range(len(eps) - 1):
            h = ff[k].T @ ff[k+1]
            H = H + t[k]*(h + h.T)
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T) if T > 0 else (E - E[0] <= tol).astype(float)
    p = p/np.sum(p)
    out = {}
    for name, u in tips.items():
        A = cu[u].T
        M = V.T @ A @ V
        out[name + "_up"] = ((E[:, None] - E[None, :]).ravel(),
                             (M*M*(p[:, None] + p[None, :])).ravel())
    return out


@pytest.mark.parametrize("T", [0.0, 0.04])
def test_untruncated_poles_equal_dense_ed(T):
    """With no truncation on a short chain the poles are those of a dense
    diagonalization of the dimer and two Wilson sites, as on the abelian
    route."""
    model = CLUSTERS["dimer"]
    eps, t = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0), z=0.4,
                                      mesh="zp")
    tips = {"o0": 0, "o1": 1}
    start = hubbard_shell(model, [0.6, 0.8], tips, mu=0.12)
    r = nrgsu2.impurity_poles(start, 0.05, n=2, D=1.0, keep=None, T=T,
                              wilson=(eps, t), bins_per_decade=None)
    ref = dense_reference(model, [0.6, 0.8], tips, eps, r.tD, t, 0.12, T,
                          nrgspectral.DEG_TOL*abs(t[-1]))
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
        assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)


def test_a_shell_without_the_symmetry_is_refused():
    """One case per mechanism: a field on the spins breaks [H, S^+] = 0
    (a field on the orbitals of a Hubbard cluster trips the same check);
    an operator with the blocks of one spin projection removed is no
    spin-1/2 tensor operator; and a shell of two bath channels is not
    taken."""
    field = nrgsu2.spin_cluster_shell(ns=2, B=1e-3)
    del field.info["B"] # read off the spectrum, not off the record
    with pytest.raises(nrgsu2.SU2Error):
        nrgsu2.multiplets(field)
    start = hubbard_shell(CLUSTERS["dimer"], [0.0, 1.0], {"o0": 0}, mu=0.05)
    name = "o0_up"
    bad = {}
    for (out, inn), M in start.ops[name].items():
        # drop the blocks that end at 2Sz = 1: what is left is the up
        # component of no tensor operator
        if out[1] != 1:
            bad[(out, inn)] = M
    two = nrgsu2._shell_with_spin(start, start.Sp)
    start.ops = dict(start.ops, **{name: bad})
    with pytest.raises(nrgsu2.SU2Error):
        nrgsu2.multiplets(start)
    two.F2 = two.F
    with pytest.raises(ValueError):
        nrgsu2.multiplets(two)


def sixj(a, b, c, d, e, f):
    """{a b c; d e f}, every argument doubled, by Racah's formula: the
    second derivation of the coefficients (README section 2)."""
    from fractions import Fraction
    from math import factorial as fa, sqrt

    def tri(x, y, z):
        if (x + y + z) % 2 or z > x + y or z < abs(x - y):
            return None
        return Fraction(fa((x + y - z)//2)*fa((x - y + z)//2)
                        *fa((-x + y + z)//2), fa((x + y + z)//2 + 1))

    ts = [tri(a, b, c), tri(a, e, f), tri(d, b, f), tri(d, e, c)]
    if any(x is None for x in ts):
        return 0.0
    pre = ts[0]*ts[1]*ts[2]*ts[3]
    lo = max(a + b + c, a + e + f, d + b + f, d + e + c)//2
    hi = min(a + b + d + e, b + c + e + f, c + a + f + d)//2
    s = Fraction(0)
    for t in range(lo, hi + 1):
        den = (fa(t - (a + b + c)//2)*fa(t - (a + e + f)//2)
               *fa(t - (d + b + f)//2)*fa(t - (d + e + c)//2)
               *fa((a + b + d + e)//2 - t)*fa((b + c + e + f)//2 - t)
               *fa((c + a + f + d)//2 - t))
        s += Fraction((-1)**t*fa(t + 1), den)
    return float(s)*sqrt(float(pre))


def phase(x2):
    """(-1)^(x2/2) for an even x2."""
    assert x2 % 2 == 0
    return -1.0 if (x2//2) % 2 else 1.0


S2 = (0, 1, 0) # doubled spin of the site multiplets a = 0, 1, 2
C_DAG = {(1, 0): 1.0, (2, 1): -np.sqrt(2.0)} # <a'||c^dag||a>
C_TILDE = {(0, 1): np.sqrt(2.0), (1, 2): 1.0} # <a'||c~||a>, c~_q = -2q c_-q


def test_recoupling_coefficients_have_their_closed_forms():
    """The coefficients of one step, computed in nrgsu2 by sums over
    Clebsch-Gordan coefficients at one member, against their closed forms
    with 6j symbols from the formulas of Edmonds 7.1.6 to 7.1.8 in the
    convention of the module (README section 2), on every spin up to 6."""
    n = 0
    for sl in range(0, 13):
        for a in range(3):
            for s in (sl + S2[a], sl - S2[a]):
                if s < 0:
                    continue
                # an operator of the old shell, l -> l'
                for slp in (sl + 1, sl - 1):
                    for sp in (s + 1, s - 1):
                        if slp < 0 or sp < 0 or abs(sp - slp) > S2[a] or \
                                sp > slp + S2[a]:
                            continue
                        ref = (phase(slp + S2[a] + s + 1)
                               *np.sqrt((s + 1)*(slp + 1))
                               *sixj(slp, sp, S2[a], s, sl, 1))
                        assert nrgsu2.old_coef(sl, slp, a, s, sp) == \
                            pytest.approx(ref, abs=1e-13)
                        n += 1
                # c^dag of the site, a -> a + 1
                if a < 2:
                    ap = a + 1
                    for sp in (s + 1, s - 1):
                        if sp < 0 or sp not in (sl + S2[ap], sl - S2[ap]):
                            continue
                        ref = (phase(sl + S2[a] + sp + 1)
                               *np.sqrt((s + 1)*(S2[ap] + 1))
                               *sixj(S2[ap], sp, sl, s, S2[a], 1)
                               *C_DAG[(ap, a)])
                        assert nrgsu2.new_coef(sl, a, ap, s, sp) == \
                            pytest.approx(ref, abs=1e-13)
                        n += 1
                # the hopping f^dag_q c_q, (l a) -> (l' a - 1)
                if a > 0:
                    ap = a - 1
                    for slp in (sl + 1, sl - 1):
                        if slp < 0 or s not in (slp + S2[ap], slp - S2[ap]):
                            continue
                        ref = (phase(sl + S2[ap] + s + 1)
                               *sixj(slp, sl, 1, S2[a], S2[ap], s)
                               *np.sqrt((slp + 1)*(S2[ap] + 1))
                               *C_TILDE[(ap, a)])
                        assert nrgsu2.hop_coef(sl, a, slp, ap, s) == \
                            pytest.approx(ref, abs=1e-13)
                        n += 1
    assert n > 100
