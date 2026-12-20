"""Tests of the spectral function of a spin by the exact-shell NRG
(nrgspectral.spin_spectrum, impurity_spin_spectrum): an operator that
keeps the fermion parity takes the commutator in spectral_poles, with its
two halves kept apart, on the abelian route and on spin multiplets. The
references are dense diagonalizations built here (in a field and at
T > 0, where the halves differ), the route on multiplets against the
abelian one, the closed form of the rank-1 coefficient, and two exact
relations of a screened spin: the static susceptibility as the response
to a local field, and the Korringa-Shiba relation (Shiba, Prog. Theor.
Phys. 54, 967)."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, nrgsu2, wilsonchain, ysr

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

ZS = np.array([0.3+0.05j, -0.2+0.01j, 0.01+0.003j, 1.5+0.2j, -0.05+0.02j,
               0.002+0.001j, -0.7+0.1j, 0.12+0.02j])


def resolvent(w, W, zs=ZS):
    return np.array([np.sum(W/(z - w)) for z in zs])


def modes(nm, left=1):
    """Jordan-Wigner annihilation operators of nm modes after a block of
    dimension left (the spins), dense."""
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.eye(left)
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def chain_terms(fu, fd, eps, t):
    H = 0.0
    for f in (fu, fd):
        for k in range(len(eps)):
            H = H + eps[k]*f[k].T @ f[k]
        for k in range(len(eps) - 1):
            h = f[k].T @ f[k+1]
            H = H + t[k]*(h + h.T)
    return H


def dense_spins(ns, site, Js, JK, B, eps, t):
    """H of ns spins 1/2 Kondo coupled at site to the Wilson chain (eps,
    t), and S^z, S^+ of that spin, dense."""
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
    return H, {"Sz": Sz[site], "S+": Sp[site]}


def hubbard_dimer(cu, cd, B=0.0):
    """The Hubbard dimer of test_nrgsu2.py, with a field B on both
    orbitals."""
    n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(2)]
    H = sum(e*n[i] + U*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i])
            + 0.5*B*(cu[i].T @ cu[i] - cd[i].T @ cd[i])
            for i, (e, U) in enumerate([(0.1, 1.0), (-0.05, 0.7)]))
    for c in (cu, cd):
        h = c[0].T @ c[1]
        H = H + 0.3*(h + h.T)
    return H


def dense_dimer(v, tD, eps, t, B, mu, spins):
    """The dimer with d = sum_i v_i c_i hopping tD onto the chain (eps,
    t), diagonalized at once, and S^z, S^+ of the spins {name: orbitals}."""
    c = modes(4 + 2*len(eps))
    cu, cd, fu, fd = c[0:4:2], c[1:4:2], c[4::2], c[5::2]
    H = hubbard_dimer(cu, cd, B) - mu*sum(x.T @ x for x in cu + cd)
    H = H + chain_terms(fu, fd, eps, t)
    for cc, ff in ((cu, fu), (cd, fd)):
        h = (v[0]*cc[0] + v[1]*cc[1]).T @ ff[0]
        H = H + tD*(h + h.T)
    ops = {}
    for name, orb in spins.items():
        ops[name + "_Sz"] = 0.5*sum(cu[i].T @ cu[i] - cd[i].T @ cd[i]
                                    for i in orb)
        ops[name + "_S+"] = sum(cu[i].T @ cd[i] for i in orb)
    return H, ops


def dense_halves(H, ops, T, tol):
    """{name: (w, particle, hole)}: the poles of sum_ab p_b |<a|O|b>|^2
    and sum_ab p_a |<a|O|b>|^2 at w = E_a - E_b."""
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T) if T > 0 else (E - E[0] <= tol).astype(float)
    p = p/np.sum(p)
    out = {}
    for name, O in ops.items():
        M = V.T @ O @ V
        out[name] = ((E[:, None] - E[None, :]).ravel(),
                     (M*M*p[None, :]).ravel(), (M*M*p[:, None]).ravel())
    return out


def dense_components(H, ops, T, tol, kind):
    """{component: (w, W)} of the pairs (S^z, S^z), (S^-, S^+) and
    (S^+, S^-) of Many_Body_Chain.get_spin_spectral_function, at
    w = E_a - E_b: kind="S" the weights p_b |<a|A|b>|^2 with A = S^z, S^+
    and S^- (= S^+ transposed), kind="chi" (p_b - p_a) |<a|A|b>|^2."""
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T) if T > 0 else (E - E[0] <= tol).astype(float)
    p = p/np.sum(p)
    occ = p[None, :] - (p[:, None] if kind == "chi" else 0.0)
    w = (E[:, None] - E[None, :]).ravel()
    Mz, Mp = V.T @ ops["Sz"] @ V, V.T @ ops["S+"] @ V
    return {"zz": (w, (Mz*Mz*occ).ravel()), "pm": (w, (Mp*Mp*occ).ravel()),
            "mp": (w, (Mp.T*Mp.T*occ).ravel())}


def assert_halves(r, ref, tol=1e-10):
    """The commutator and both halves of every operator of r against the
    dense poles ref, on the resolvent relative to its largest value, and
    the totals of the halves against their sums."""
    for name, (w, P, Hh) in ref.items():
        scale = np.max(np.abs(resolvent(w, P + Hh)))
        for got, W in ((r.by_operator[name], P - Hh),
                       (r.parts[name]["particle"], P),
                       (r.parts[name]["hole"], Hh)):
            assert np.max(np.abs(resolvent(*got) - resolvent(w, W))) \
                < tol*scale
        assert r.half_totals[name] == pytest.approx(
            (np.sum(P), np.sum(Hh)), abs=1e-12)
        assert r.half_rules[name] == pytest.approx(
            (np.sum(P), np.sum(Hh)), abs=1e-12)
    assert r.total == pytest.approx(r.sum_rule, abs=1e-12)


@pytest.mark.parametrize("ns,site,n,B,T", [
    (1, 0, 4, 0.03, 0.05), (2, 1, 3, 0.02, 0.0), (3, 1, 2, 0.01, 0.1)])
def test_spin_cluster_against_dense_ed(ns, site, n, B, T):
    """keep=None: S^z and S^+ of the spin on the metal, in a field, give
    the poles of a dense diagonalization: the commutator and both halves,
    which differ there, and the components zz, pm and mp of both kinds
    built from them, against the pairs (S^-, S^+) and (S^+, S^-) formed
    here (measured 2e-14 of the resolvent)."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    r = nrgspectral.chain_poles(ns=ns, n=n, site=site, Js=0.3, JK=0.4, B=B,
                                wilson=(eps, t), keep=None, T=T,
                                bins_per_decade=None, Lambda=4.0,
                                operators="spin")
    H, ops = dense_spins(ns, site, 0.3, 0.4, B, eps, t)
    tol = nrgspectral.DEG_TOL*r.omega_n[-1]
    assert_halves(r, dense_halves(H, ops, T, tol))
    for kind in nrgspectral.SPIN_KINDS: # which half is which pair
        ref = dense_components(H, ops, T, tol, kind)
        scale = np.max(np.abs(resolvent(*ref["pm"])))
        for comp, (w, W, _) in nrgspectral._spin_poles(r, "", kind,
                                                       False).items():
            assert np.max(np.abs(resolvent(w, W) - resolvent(*ref[comp]))) \
                < 1e-10*scale


def dimer_spin_shell(v, B=0.0, mu=0.12, spins=None):
    c = modes(4)
    H = hubbard_dimer(c[0::2], c[1::2], B)
    spins = {"o0": 0, "all": [0, 1]} if spins is None else spins
    E, F, sp = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=v,
                                                spins=spins)
    with warnings.catch_warnings(): # in a field the flip average is off
        warnings.simplefilter("ignore", RuntimeWarning)
        return nrgspectral.fermion_impurity_shell(E, F, spins=sp, mu=mu)


@pytest.mark.parametrize("B,T", [(0.02, 0.0), (0.02, 0.03), (0.0, 0.03)])
def test_fermion_cluster_against_dense_ed(B, T):
    """keep=None: the spin of one orbital and of both orbitals of a Hubbard
    dimer that hybridizes through a combination of its orbitals, in a
    field and at T > 0, against the dense diagonalization of the dimer and
    three Wilson sites (measured 1e-13 of the resolvent)."""
    v, Gamma, D, mu = [0.6, 0.8], 0.05, 1.0, 0.12
    eps, t = wilsonchain.wilson_chain(3, Lambda=2.0, band=(-D, D), z=0.2,
                                      mesh="zp")
    st = dimer_spin_shell(v, B=B, mu=mu)
    r = nrgspectral.impurity_poles(st, Gamma, n=3, D=D, keep=None, T=T,
                                   wilson=(eps, t), bins_per_decade=None,
                                   su2=False)
    tD = nrgspectral.bath_hopping(Gamma, D=D, mesh="zp")
    H, ops = dense_dimer(v, tD, eps, t, B, mu, {"o0": [0], "all": [0, 1]})
    assert_halves(r, dense_halves(H, ops, T,
                                  nrgspectral.DEG_TOL*r.omega_n[-1]))
    assert r.share == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("T,keep", [(1.0, 100), (0.0, 100)])
def test_decoupled_tail_truncated_equals_short_chain(T, keep):
    """Three coupled Wilson sites and three with t = 0, the cut from the
    last coupled shell on (two spins: 16, 64 and 256 states): the
    truncated complete basis must give the untruncated poles of the
    three-site chain, raw, which tests the kept-discarded and the
    discarded-discarded terms of both halves (measured 1e-15), and the
    totals of the halves of the binned run, whose discarded pairs at T > 0
    are binned in the forward pass."""
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    eps6 = np.concatenate([eps, np.zeros(3)])
    t6 = np.concatenate([t, np.zeros(3)])
    kw = dict(ns=2, site=1, Js=0.3, JK=0.4, B=0.02, T=T, Lambda=4.0,
              operators="spin")
    r3 = nrgspectral.chain_poles(n=3, wilson=(eps, t), keep=None,
                                 bins_per_decade=None, **kw)
    for store in ("lean", "full", "disk"):
        r6 = nrgspectral.chain_poles(n=6, wilson=(eps6, t6), keep=keep,
                                     bins_per_decade=None, store=store, **kw)
        assert np.any(r6.nkept[2:] < 4*r6.nkept[1:-1]) # it does truncate
        for name in ("Sz", "S+"):
            for a, b in ((r3.by_operator[name], r6.by_operator[name]),
                         (r3.parts[name]["particle"],
                          r6.parts[name]["particle"]),
                         (r3.parts[name]["hole"], r6.parts[name]["hole"])):
                assert np.max(np.abs(resolvent(*a) - resolvent(*b))) < 1e-12
    # binned: the discarded pairs of T > 0 go to the bins in the forward
    # pass; their totals are those of the raw poles
    rb = nrgspectral.chain_poles(n=6, wilson=(eps6, t6), keep=keep, **kw)
    for name in ("Sz", "S+"):
        assert rb.half_totals[name] == pytest.approx(r3.half_totals[name],
                                                     abs=1e-13)


@pytest.mark.parametrize("T", [0.0, 1e-4])
def test_halves_hold_their_sum_rules_at_small_keep(T):
    """Truncated on a real Wilson chain, binned, in a field: each half of
    S^z and S^+ adds up to its exact value, Tr rho S^dag S and
    Tr rho S S^dag on the start shell, to roundoff."""
    r = nrgspectral.chain_poles(ns=2, n=20, Js=0.05, JK=0.3, B=1e-3,
                                Lambda=4.0, keep=60, T=T, operators="spin")
    for name in ("Sz", "S+"):
        assert r.half_totals[name] == pytest.approx(r.half_rules[name],
                                                    abs=1e-12)
    assert r.trace == pytest.approx(1.0, abs=1e-12)


def assert_same_route(ra, rs, names, tol=1e-10):
    """The poles of the route on multiplets (rs) against the abelian ones
    (ra): resolvents of the commutator and of both halves, in units of
    the largest abelian value, and the totals of the halves."""
    for name in names:
        pairs = [(ra.by_operator[name], rs.by_operator[name])]
        pairs += [(ra.parts[name][h], rs.parts[name][h])
                  for h in ("particle", "hole")]
        scale = np.max(np.abs(resolvent(ra.parts[name]["particle"][0],
                                        ra.parts[name]["particle"][1])))
        for a, s in pairs:
            assert np.max(np.abs(resolvent(*a) - resolvent(*s))) < tol*scale
        assert rs.half_totals[name] == pytest.approx(ra.half_totals[name],
                                                     abs=1e-12)
        assert rs.half_rules[name] == pytest.approx(ra.half_rules[name],
                                                    abs=1e-12)


@pytest.mark.parametrize("T,keep", [(0.0, None), (0.0, 120), (2e-3, 120),
                                    (0.3, 120)])
def test_spins_on_multiplets_equal_the_abelian_route(T, keep):
    """S^z and S^+ as the components q = 0 and +1 of a rank-1 operator on
    multiplets: the raw poles of the abelian route, on the spin cluster of
    chain_poles and on the spins of a Hubbard dimer, untruncated and
    truncated (the abelian cut keeps whole multiplets; measured 2e-13).
    At T = 0.3, of the order of the kept energies of the first shells,
    the discarded pairs carry weight. Binned, a pole that sits on the edge of a bin can fall on either side
    on the two routes, so the binned routes are compared by their curves
    (test_the_public_curves_on_multiplets_are_the_abelian_ones)."""
    kw = dict(ns=2, n=9 if keep else 4, Js=0.2, JK=0.35, Lambda=4.0,
              keep=keep, T=T, operators="spin", bins_per_decade=None)
    ra = nrgspectral.chain_poles(su2=False, **kw)
    rs = nrgspectral.chain_poles(su2=True, **kw)
    assert rs.su2 and not ra.su2
    assert_same_route(ra, rs, ("Sz", "S+"))
    st = dimer_spin_shell([0.6, 0.8])
    kw = dict(n=10 if keep else 3, Lambda=2.0, D=1.0, keep=keep, T=T,
              bins_per_decade=None)
    ra = nrgspectral.impurity_poles(st, 0.05, su2=False, **kw)
    rs = nrgspectral.impurity_poles(st, 0.05, su2=True, **kw)
    assert_same_route(ra, rs, ("o0_Sz", "o0_S+", "all_Sz", "all_S+"))


@pytest.mark.filterwarnings("ignore:.*comb of the twist average")
@pytest.mark.parametrize("kind,T", [("chi", 2e-3), ("S", 0.0)])
def test_the_public_curves_on_multiplets_are_the_abelian_ones(kind, T):
    """impurity_spin_spectrum and spin_spectrum with su2="auto" (the
    route on multiplets) and su2=False: the same curves of every
    component, binned and broadened. Measured 1e-10 to 1.3e-9 of the
    peak, depending on the BLAS: a small pole on the edge of a bin falls
    on either side on the two routes, which moves the curve by a share of
    its weight."""
    es = np.concatenate([-np.logspace(0, -4, 17), [0.0],
                         np.logspace(-4, 0, 17)])
    st = dimer_spin_shell([0.6, 0.8])
    kw = dict(nz=2, n=10, Lambda=2.0, D=1.0, keep=120, kind=kind)
    a = nrgspectral.impurity_spin_spectrum(es, st, 0.05, T, su2=False, **kw)
    s = nrgspectral.impurity_spin_spectrum(es, st, 0.05, T, su2="auto", **kw)
    assert s[2]["su2"] and not a[2]["su2"]
    kw = dict(ns=2, n=9, nz=2, Js=0.2, JK=0.35, keep=120, T=T, kind=kind)
    a2 = nrgspectral.spin_spectrum(es, su2=False, **kw)
    s2 = nrgspectral.spin_spectrum(es, su2="auto", **kw)
    assert s2[2]["su2"] and not a2[2]["su2"]
    pairs = [(a[1][p][c], s[1][p][c]) for p in ("o0", "all")
             for c in ("zz", "pm", "mp", "total")]
    pairs += [(a2[1][c], s2[1][c]) for c in ("zz", "pm", "mp", "total")]
    for x, y in pairs:
        assert np.max(np.abs(x - y)) < 1e-8*np.max(np.abs(x))


def sixj(a, b, c, d, e, f):
    """{a b c; d e f}, every argument doubled, by Racah's formula."""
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
    for x in range(lo, hi + 1):
        den = (fa(x - (a + b + c)//2)*fa(x - (a + e + f)//2)
               *fa(x - (d + b + f)//2)*fa(x - (d + e + c)//2)
               *fa((a + b + d + e)//2 - x)*fa((b + c + e + f)//2 - x)
               *fa((c + a + f + d)//2 - x))
        s += Fraction((-1)**x*fa(x + 1), den)
    return float(s)*sqrt(float(pre))


def test_rank1_carry_coefficient_has_its_closed_form():
    """carry_coef of a rank-1 operator of the old shell against Edmonds
    7.1.7 in the convention of nrgsu2, (-1)^(l' + a + S + 1)
    sqrt((2S+1)(2l'+1)) {l' S' a; S l 1}, on every spin up to 6, and the
    rank-1/2 case against old_coef."""
    n = 0
    for sl in range(0, 13):
        for a, sa in enumerate((0, 1, 0)):
            for s in range(abs(sl - sa), sl + sa + 1, 2):
                for slp in (sl - 2, sl, sl + 2):
                    for sp in range(abs(slp - sa), slp + sa + 1, 2):
                        if slp < 0 or sp < 0:
                            continue
                        x = (slp + sa + s + 2)//2
                        ref = ((-1.0)**x*np.sqrt((s + 1)*(slp + 1))
                               *sixj(slp, sp, sa, s, sl, 2))
                        got = nrgsu2.carry_coef(sl, slp, a, s, sp, 2)
                        assert got == pytest.approx(ref, abs=1e-13)
                        n += 1
                for slp in (sl - 1, sl + 1):
                    for sp in (s - 1, s + 1):
                        if slp < 0 or sp < 0 or abs(sp - slp) > sa:
                            continue
                        assert nrgsu2.carry_coef(sl, slp, a, s, sp, 1) == \
                            pytest.approx(nrgsu2.old_coef(sl, slp, a, s, sp),
                                          abs=1e-13)
    assert n > 200


def anderson_spin_shell(ed, U):
    c = modes(2)
    cu, cd = [c[0]], [c[1]]
    n = cu[0].T @ cu[0] + cd[0].T @ cd[0]
    H = ed*n + U*(cu[0].T @ cu[0]) @ (cd[0].T @ cd[0])
    E, F, sp = nrgspectral.dense_cluster_blocks(H, cu, cd, v=0,
                                                spins={"d": 0})
    return nrgspectral.fermion_impurity_shell(E, F, spins=sp)


def kubo(r, name):
    """The static susceptibility sum_k W_k/w_k of the commutator of name,
    from its raw poles (w = 0 left out, where the commutator has no
    weight)."""
    w, W = r.by_operator[name]
    nz = w != 0.0
    return float(np.sum(W[nz]/w[nz]))


def magnetization(r, name):
    """<S^z> from the halves of S^+: <S^+ S^-> - <S^- S^+> = 2<S^z>."""
    p, h = r.half_rules[name]
    return 0.5*(h - p)


def level_chi(Gamma, n, Lambda, D):
    """chi of S^z of a free level at the Fermi energy on the Wilson chain
    of impurity_poles (mesh "zp", z = 0), from its single-particle
    states: (1/4) 2 (spins) 2 sum_{k occ, q empty} |u_k u_q|^2/(e_q - e_k),
    u the amplitude on the level."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                      z=0.0, mesh="zp")
    h = np.diag(np.concatenate([[0.0], eps]))
    h[0, 1] = h[1, 0] = nrgspectral.bath_hopping(Gamma, D=D, Lambda=Lambda,
                                                 mesh="zp")
    for k in range(n - 1):
        h[k + 1, k + 2] = h[k + 2, k + 1] = t[k]
    e, v = np.linalg.eigh(h)
    occ, a = e < 0.0, v[0]**2
    return float(np.sum(a[occ][:, None]*a[~occ][None, :]
                        /(e[~occ][None, :] - e[occ][:, None])))


@pytest.mark.parametrize("U", [0.0, 0.25])
def test_static_susceptibility_is_the_response_to_a_local_field(U):
    """The sum of W/w over the poles of the commutator of S^z_d, chi
    from the Kramers-Kronig relation at w = 0, is -d<S^z_d>/dB, the
    response to a field on the level alone, computed by the NRG in a
    small field. The ground state is a singlet (n odd), so the Kubo and
    the isothermal susceptibilities are the same (measured 9e-6 at U = 0
    and 9e-5 at U = 5 Gamma; the Kubo sum moves by up to 3e-3 between
    keep 300 and 2000). At U = 0 both are the chi of the free level on
    the same chain (1e-5), which is 3% above the flat-band
    1/(2 pi Gamma)."""
    Gamma, D, n, Lambda = 0.05, 1.0, 31, 4.0
    kw = dict(n=n, Lambda=Lambda, D=D, keep=600, T=0.0, su2=False,
              bins_per_decade=None)
    r = nrgspectral.impurity_poles(anderson_spin_shell(-U/2, U), Gamma, **kw)
    chi = kubo(r, "d_Sz")
    B = 1e-3*Gamma
    c = modes(2)
    nd = c[0].T @ c[0] + c[1].T @ c[1]
    H = (-U/2)*nd + U*(c[0].T @ c[0]) @ (c[1].T @ c[1]) \
        + 0.5*B*(c[0].T @ c[0] - c[1].T @ c[1])
    E, F, sp = nrgspectral.dense_cluster_blocks(H, [c[0]], [c[1]], v=0,
                                                spins={"d": 0})
    with warnings.catch_warnings(): # the field switches the flip average off
        warnings.simplefilter("ignore", RuntimeWarning)
        rb = nrgspectral.impurity_poles(
            nrgspectral.fermion_impurity_shell(E, F, spins=sp), Gamma, **kw)
    assert -magnetization(rb, "d_S+")/B == pytest.approx(chi, rel=2e-3)
    if U == 0.0:
        assert chi == pytest.approx(level_chi(Gamma, n, Lambda, D), rel=2e-3)


def isothermal_chi(E, O, T):
    """-d<O>/dB of the states E with the operator matrix O in them, at T:
    the Kubo sum over the pairs of different energy plus
    (sum over degenerate pairs of p_b |O_ab|^2 - <O>^2)/T."""
    p = np.exp(-(E - E[0])/T)
    p = p/np.sum(p)
    dE = E[:, None] - E[None, :]
    deg = np.abs(dE) < 1e-12
    W = (p[None, :] - p[:, None])*O*O
    kubo = np.sum(np.where(deg, 0.0, W/np.where(deg, 1.0, dE)))
    mean = np.sum(p*np.diag(O))
    return kubo + (np.sum(np.where(deg, p[None, :]*O*O, 0.0)) - mean**2)/T


@pytest.mark.parametrize("ns,project", [(1, None), (3, 2), (3, None)])
def test_static_susceptibility_at_finite_temperature(ns, project):
    """At T > 0 the static susceptibility from the poles is the isothermal
    one, the Kubo sum plus the degenerate pairs as (weight - <S^z>^2)/T.
    A spin cluster decoupled from the metal (JK = 0) in a field, against
    the same states diagonalized here: one free spin, sech^2(B/2T)/(4T),
    the ground doublet of three spins kept by project=2, where S^z is
    the projected one and <S^z> must be its mean, not the
    (<S^+ S^-> - <S^- S^+>)/2 of the projected S^+ (that gave 63.0 for
    2.96), and all states of three spins, where the excited levels add a
    Kubo part of a fifth of chi to the degenerate one. Binned poles move
    by the centre of a bin (2e-5). With all three spins the cut of the
    shells splits their levels unevenly and is not monotonic in keep
    (2e-6 at keep 800, 7e-5 at 1600, 1e-9 at 3200), so that case takes
    1e-4, which still sees an error of 5e-4 of its Kubo part. The cut of each shell takes the bath states of the two members
    unevenly, 5e-6 at keep 200 and 4e-13 at keep 800. At B = 0 a free spin
    gives 1/(4T) (the Kubo sum alone gave 0
    binned and 82.7 raw), and pm = 2 zz. The Anderson level at
    T = 1e-3 gives -d<S^z>/dB of the field response (measured 6e-4 at
    keep 400), with a degenerate part of 3.8% of chi there."""
    T, B, Js = 1e-3, 5e-3, 0.3
    site = ns - 1
    es = np.array([-0.01, 0.01])
    kw = dict(ns=ns, site=site, Js=Js, n=10, nz=1, JK=0.0, T=T, keep=800,
              su2=False, project=project)
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])

    def spin(o, i):
        return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(ns - i - 1)))
    H = sum(Js*(spin(sz, i) @ spin(sz, i + 1)
                + 0.5*(spin(sp, i) @ spin(sp, i + 1).T
                       + spin(sp, i).T @ spin(sp, i + 1)))
            for i in range(ns - 1)) + B*sum(spin(sz, i) for i in range(ns))
    E, V = np.linalg.eigh(H)
    k = len(E) if project is None else project
    ref = isothermal_chi(E[:k], V[:, :k].T @ spin(sz, site) @ V[:, :k], T)
    raw = 1e-4 if k == 2**ns and ns > 1 else 1e-9
    for bins, tol in ((200, 1e-4), (None, raw)):
        info = nrgspectral.spin_spectrum(es, B=B, bins_per_decade=bins,
                                         **kw)[2]
        assert info["static"]["zz"] == pytest.approx(ref, rel=tol)
        info = nrgspectral.spin_spectrum(es, B=0.0, bins_per_decade=bins,
                                         **dict(kw, ns=1, site=0,
                                                project=None))[2]
        assert info["static"]["zz"] == pytest.approx(1/(4*T), rel=1e-10)
        assert info["static"]["pm"] == pytest.approx(2/(4*T), rel=1e-10)
    if ns > 1:
        return
    Gamma, U = 0.05, 0.25
    kw = dict(n=60, Lambda=4.0, D=1.0, keep=400, T=T, su2=False,
              bins_per_decade=None, stop_omega=T/100)
    r = nrgspectral.impurity_poles(anderson_spin_shell(-U/2, U), Gamma, **kw)
    chi = nrgspectral._static([r], "d_", T)[0]["zz"]
    Bd = 1e-3*T
    c = modes(2)
    nd = c[0].T @ c[0] + c[1].T @ c[1]
    Hd = (-U/2)*nd + U*(c[0].T @ c[0]) @ (c[1].T @ c[1]) \
        + 0.5*Bd*(c[0].T @ c[0] - c[1].T @ c[1])
    Ed, F, spd = nrgspectral.dense_cluster_blocks(Hd, [c[0]], [c[1]], v=0,
                                                  spins={"d": 0})
    with warnings.catch_warnings(): # the field switches the flip average off
        warnings.simplefilter("ignore", RuntimeWarning)
        rb = nrgspectral.impurity_poles(
            nrgspectral.fermion_impurity_shell(Ed, F, spins=spd), Gamma, **kw)
    assert -nrgspectral._moment(rb, "d_")/Bd == pytest.approx(chi, rel=2e-3)


@pytest.mark.filterwarnings("ignore:.*comb of the twist average")
@pytest.mark.parametrize("B,adaptive", [(0.0, False), (1e-3, False),
                                        (1e-3, True)])
def test_the_curve_of_chi_at_finite_temperature(B, adaptive):
    """At T > 0 the curve of chi''/pi broadens chi''/w below omega0 = T
    with a Gaussian that is not reflected at w = 0: zz and total are odd,
    every component is zero at w = 0 and linear below T with one slope on
    both sides at w -> 0 (also pm alone in a field, whose A/w has an odd
    part), and the integral of A(w)/w over
    the whole axis is the static susceptibility of info, the Kubo part and
    the degenerate pairs together (measured 1e-5 on this grid). The
    halves (kind "S") are continuous at w = 0. The case with adaptive
    broadening (15 s) runs in the full suite only. The reflected Gaussian of a
    tip on W gave a step at w = 0, and that integral 1.25 times the Kubo
    sum at T = T_K."""
    T = 3e-3 # about T_K of this coupling
    x = np.logspace(np.log10(1e-5*T), 0.3, 600)
    es = np.concatenate([-x[::-1], [0.0], x])
    kw = dict(ns=1, n=40, nz=2, JK=0.4*ysr.lambda_factor(4.0), T=T,
              keep=200, B=B, adaptive=adaptive)
    c, info = nrgspectral.spin_spectrum(es, **kw)[1:]
    n = len(x)
    for comp in ("zz", "pm", "mp", "total"):
        A = c[comp]
        assert A[n] == 0.0
        kk = np.trapezoid(A[n+1:] - A[:n][::-1], np.log(x))
        assert kk == pytest.approx(info["static"][comp], rel=1e-3)
        up, dn = A[n+1:]/x, -A[:n][::-1]/x # A/w on both sides
        d = up - dn # the odd part of A/w: zero at B = 0, linear in a field
        j = np.searchsorted(x, 10*x[0])
        if B == 0.0 or comp in ("zz", "total"): # odd curves
            assert np.max(np.abs(d[:j])) < 1e-9*abs(up[0])
        else: # no kink: d goes to zero with w (a step would stay)
            assert d[0]/x[0] == pytest.approx(d[j]/x[j], rel=0.05)
        low = x < 1e-2*T # linear below T
        assert np.ptp(up[low]) < 1e-2*abs(up[0])
    for comp in ("zz", "total"):
        assert np.max(np.abs(c[comp][:n][::-1] + c[comp][n+1:])) \
            < 1e-12*np.max(np.abs(c[comp]))
    if B == 0.0:
        assert np.max(np.abs(c["pm"] - 2*c["zz"])) < 1e-12*np.max(c["pm"])
    S = nrgspectral.spin_spectrum(es, kind="S", **kw)[1]
    for comp in ("zz", "pm", "mp"):
        A = S[comp]
        assert abs(A[n+1] - A[n-1]) < 1e-3*abs(A[n])


def test_korringa_shiba_relation_of_the_anderson_level():
    """The symmetric Anderson level at U = 8 Gamma, a Kondo singlet at
    T = 0: chi''(w)/(pi w) -> 2 chi(0)^2 as w -> 0 (Shiba), with
    chi''/pi the curve of impurity_spin_spectrum, divided by exp(b^2/2),
    the lift of a linear curve by the log-Gaussian kernel, and chi(0) the
    sum of W/w over its poles. The relation is that of the wide band:
    with the lift removed the ratio is 0.947, 0.978 and 0.989 at
    Gamma/D = 0.05, 0.02 and 0.01, the same at b = 0.3 and 0.15; here
    Gamma/D = 0.01, measured 0.982 to 0.993 from w = 1e-4 to 1e-2 T_K."""
    Gamma, U = 0.01, 0.08
    st = anderson_spin_shell(-U/2, U)
    es = 4.24e-4*np.logspace(-4, -2, 9) # in units of T_K of chi_loc
    b = 0.3
    es, A, info = nrgspectral.impurity_spin_spectrum(
        es, st, Gamma, 0.0, nz=8, b=b, n=41, Lambda=4.0, D=1.0, keep=400)
    chi = info["static"]["d"]["zz"]
    ratio = A["d"]["zz"]/es/(2*chi**2)/np.exp(b*b/2)
    assert np.all(np.abs(ratio - 1.0) < 0.03)
    assert info["half_rules"] < 1e-12


def test_a_spin_does_not_take_a_gapped_bath_or_the_didv():
    """One case per mechanism: the spectra of spins are refused on the
    mesh of a gapped bath, and the dI/dV curves refuse a shell of spins."""
    st = anderson_spin_shell(-0.1, 0.2)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(st, 0.05, n=6, keep=60, gap=0.1,
                                   gap_bins=4)
    with pytest.raises(ValueError):
        nrgspectral.impurity_didv(np.array([0.0]), st, 0.05, 0.0, nz=1, n=6)
