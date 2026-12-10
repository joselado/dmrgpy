"""Tests of a fermionic many-body cluster as the impurity of the NRG
(nrgspectral.fermion_impurity_shell, impurity_poles, impurity_didv;
docs/new_methods/impurity_cluster_nrg/README.md). The references are
dense diagonalizations of the cluster with a short Wilson chain, built
here with their own Jordan-Wigner operators, on three models: the spin
cluster of spin_cluster_shell, one Anderson level, and Hubbard clusters
of two and three orbitals with a pair hopping and a Hund exchange."""

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

ZS = np.array([0.3+0.05j, -0.2+0.01j, 0.01+0.003j, 1.5+0.2j, -0.05+0.02j,
               0.002+0.001j, -0.7+0.1j, 0.12+0.02j])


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


def cluster_h(cu, cd, e, hop, U, Jp=0.0, JH=0.0, mu=0.0):
    """Hubbard cluster: onsite e_i - mu, hoppings hop {(i, j): t}, U_i,
    a pair hopping Jp (c^dag_0up c_1up c^dag_0dn c_1dn + h.c.) and a
    Hund exchange -2 JH S_0.S_1, on the operators cu, cd."""
    no = len(e)
    n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(no)]
    H = sum((e[i] - mu)*n[i] + U[i]*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i])
            for i in range(no))
    for (i, j), t in hop.items():
        for c in (cu, cd):
            h = c[i].T @ c[j]
            H = H + t*(h + h.T)
    if Jp:
        p = cu[0].T @ cu[1] @ cd[0].T @ cd[1]
        H = H + Jp*(p + p.T)
    if JH:
        def S(i):
            sz = 0.5*(cu[i].T @ cu[i] - cd[i].T @ cd[i])
            sp = cu[i].T @ cd[i]
            return sz, sp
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


def dense_reference(model, v, tips, eps, tD, t, mu, T, tol):
    """Poles of a^dag_{u up} of every tip orbital u, on the cluster with
    the orbital d = sum_i v_i c_i hopping tD onto the first site of the
    chain (eps, t), all of it diagonalized at once."""
    no = len(model["e"])
    nm = 2*no + 2*len(eps)
    c = modes(nm)
    cu, cd = c[0:2*no:2], c[1:2*no:2]
    fu, fd = c[2*no::2], c[2*no+1::2]
    H = cluster_h(cu, cd, mu=mu, **model)
    v = np.asarray(v, dtype=float)
    for cc, ff in ((cu, fu), (cd, fd)):
        dd = sum(v[i]*cc[i] for i in range(no))
        if len(eps):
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
        w = np.zeros(no)
        if np.ndim(u) == 0:
            w[int(u)] = 1.0
        else:
            w = np.asarray(u, dtype=float)
        A = sum(w[i]*cu[i] for i in range(no)).T
        M = V.T @ A @ V
        out[name + "_up"] = ((E[:, None] - E[None, :]).ravel(),
                             (M*M*(p[:, None] + p[None, :])).ravel())
    return out


def cluster_shell(model, v, tips, mu=0.0, **kw):
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], **model)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=v,
                                                 tips=tips)
    return nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu, **kw)


@pytest.mark.parametrize("n,keep,T,operators", [
    (4, None, 0.0, "ldos"), (4, None, 0.05, "tip"), (7, 60, 0.0, "tip"),
    (7, 60, 0.05, "ldos")])
def test_spin_cluster_as_a_fermion_cluster(n, keep, T, operators):
    """V1: the exact start shell of two spins and the Wilson site 0,
    passed through fermion_impurity_shell as if it were a fermion
    cluster, gives the poles of chain_poles, untruncated and truncated
    (measured 3e-14 on the resolvent, 0 at keep=60)."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    omega = 2.0*abs(t[0])
    s0 = nrgspectral.spin_cluster_shell(ns=2, Js=0.3, JK=0.4, eps0=eps[0],
                                        omega=omega, operators=operators,
                                        U=0.2)
    ops = {}
    for name, blocks in s0.ops.items():
        s = s0.shift[name][1]
        ops[name] = (s, {(li, lo): M.T for (lo, li), M in blocks.items()},
                     1.0 if operators == "ldos" else None)
    sh = nrgspectral.fermion_impurity_shell(s0.E, s0.F, ops, omega=omega)
    r = nrgspectral.spectral_poles(sh, eps[1:], t, keep=keep, T=T,
                                   bins_per_decade=None)
    ref = nrgspectral.chain_poles(ns=2, n=n, Js=0.3, JK=0.4, U=0.2,
                                  wilson=(eps, t), keep=keep, T=T,
                                  operators=operators, Lambda=4.0,
                                  bins_per_decade=None)
    assert np.max(np.abs(resolvent(r.omega, r.weight)
                         - resolvent(ref.omega, ref.weight))) < 1e-11
    if operators == "ldos":
        assert r.total == pytest.approx(r.sum_rule, abs=1e-12)
        assert r.sum_rule == pytest.approx(2.0, abs=1e-12)
    else:
        assert r.sum_rule is None


def anderson_level(ed, U):
    E = {(0, 0): [0.0], (1, 1): [ed], (1, -1): [ed], (2, 0): [2*ed + U]}
    cl = nrgspectral._local_site()
    lab = {0: (0, 0), 1: (1, 1), 2: (1, -1), 3: (2, 0)}
    F = {s: {} for s in (1, -1)}
    for s in (1, -1):
        for a1 in range(4):
            for a2 in range(4):
                if cl[s][a1, a2] != 0.0:
                    F[s][(lab[a1], lab[a2])] = np.array([[cl[s][a1, a2]]])
    return E, F


@pytest.mark.parametrize("T", [0.0, 0.05])
def test_anderson_level_against_dense_ed(T):
    """V2(i): one Anderson level on four Wilson sites, against the dense
    diagonalization of the level and the chain, and with the level energy
    moved into mu (E = (0, 0, U), mu = -ed) (measured 3e-13)."""
    keep = None
    U, ed, D = 0.5, -0.15, 1.0
    eps, t = wilsonchain.wilson_chain(4, Lambda=2.0, band=(-D, D), z=0.2,
                                      mesh="zp")
    Gamma = 0.04
    tD = nrgspectral.bath_hopping(Gamma, D=D, mesh="zp")
    model = dict(e=[ed], hop={}, U=[U])
    ref = dense_reference(model, [1.0], {"d": 0}, eps, tD, t, 0.0, T,
                          nrgspectral.DEG_TOL*abs(t[-1]))["d_up"]
    E, F = anderson_level(ed, U)
    for start in (nrgspectral.fermion_impurity_shell(E, F),
                  nrgspectral.fermion_impurity_shell(
                      anderson_level(0.0, U)[0], F, mu=-ed)):
        r = nrgspectral.impurity_poles(start, Gamma, n=4, D=D, keep=keep,
                                       T=T, wilson=(eps, t),
                                       bins_per_decade=None)
        assert np.max(np.abs(resolvent(r.omega, r.weight)
                             - resolvent(*ref))) < 1e-11
        assert r.total == pytest.approx(1.0, abs=1e-12)
        assert r.share == pytest.approx(1.0, abs=1e-12)
        assert r.tD == pytest.approx(np.sqrt(2*D*Gamma/np.pi), rel=1e-14)


@pytest.mark.parametrize("name,v,T", [
    ("dimer", [0.0, 1.0], 0.0), ("dimer", [0.6, 0.8], 0.03),
    ("trimer", [0.0, 0.0, 1.0], 0.0), ("trimer", [0.0, 1.0, 0.0], 0.0),
    ("trimer", [0.0, 0.6, 0.8], 0.02)])
def test_cluster_against_dense_ed(name, v, T):
    """V3: a Hubbard cluster with a pair hopping and a Hund exchange,
    hybridizing through one orbital or a combination, with a tip on each
    orbital, at mu != 0, against the dense diagonalization of the cluster
    with its Wilson chain. This checks the fermion signs between the
    cluster and the chain (measured 1.3e-12 at most)."""
    model = CLUSTERS[name]
    no = len(model["e"])
    n = 3 if no == 2 else 2
    eps, t = wilsonchain.wilson_chain(n, Lambda=2.0, band=(-1.0, 1.0),
                                      z=0.4, mesh="zp")
    Gamma, mu = 0.05, 0.12
    tD = nrgspectral.bath_hopping(Gamma, D=1.0, mesh="zp")
    tips = {"o%d" % i: i for i in range(no)}
    tips["d"] = v
    start = cluster_shell(model, v, tips, mu=mu)
    r = nrgspectral.impurity_poles(start, Gamma, n=n, D=1.0, keep=None, T=T,
                                   wilson=(eps, t), bins_per_decade=None)
    ref = dense_reference(model, v, tips, eps, tD, t, mu, T,
                          nrgspectral.DEG_TOL*abs(t[-1]))
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
        assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)
    assert r.total == pytest.approx(r.sum_rule, abs=1e-12)


def cluster_lehmann(model, tip, mu, window=None):
    """T = 0 poles of a^dag_{tip, up} on the bare cluster, averaged over
    its ground multiplet, from its own diagonalization, keeping (with a
    window) only the states with K - K0 <= window."""
    no = len(model["e"])
    c = modes(2*no)
    cu, cd = c[0::2], c[1::2]
    H = cluster_h(cu, cd, mu=mu, **model)
    E, V = np.linalg.eigh(H)
    keep = np.ones(len(E), bool) if window is None else E - E[0] <= window
    E, V = E[keep], V[:, keep]
    p = (E - E[0] < 1e-9).astype(float)
    p = p/np.sum(p)
    M = V.T @ cu[tip].T @ V
    return ((E[:, None] - E[None, :]).ravel(),
            (M*M*(p[:, None] + p[None, :])).ravel())


@pytest.mark.parametrize("window", [None, 0.6])
def test_no_bath_gives_the_poles_of_the_cluster(window):
    """V3 at tD -> 0: with no site added the poles are the Lehmann sum of
    the cluster, removal at (E0 - E_n) - mu, averaged over the ground
    multiplet; a window keeps the poles between the states inside it
    and its share of the weight is total over sum_rule (measured 3e-14;
    the window 0.6 keeps 15 of 64 states and 0.874 of the weight)."""
    model, mu = CLUSTERS["trimer"], -0.08
    start = cluster_shell(model, [0, 0, 1.0], {"o1": 1}, mu=mu,
                          window=window)
    r = nrgspectral.spectral_poles(start, [], [], T=0.0,
                                   bins_per_decade=None)
    w, W = cluster_lehmann(model, 1, mu, window)
    om, wt = r.by_operator["o1_up"]
    assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-12
    assert r.sum_rule == pytest.approx(1.0, abs=1e-12)
    if window is None:
        assert r.total == pytest.approx(1.0, abs=1e-12)
    else:
        assert start.info["nstates"] < 64
        assert r.total == pytest.approx(np.sum(W), abs=1e-12)
        assert r.total < 0.999


@pytest.mark.parametrize("T,keep", [(0.0, 120), (0.5, 150)])
def test_truncated_tail_equals_short_chain(T, keep):
    """Truncation: the dimer on two coupled Wilson sites and three with
    t = 0. The truncation acts from the last coupled shell on, where
    every discarded state is an exact eigenstate, so the truncated
    result must be the untruncated one of the short chain; at T > 0 this
    tests the backward pass and the kept-discarded terms."""
    model = CLUSTERS["dimer"]
    eps, t = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0),
                                      z=0.1, mesh="zp")
    eps5, t5 = np.concatenate([eps, np.zeros(3)]), np.concatenate([t, [0.0]*3])
    start = cluster_shell(model, [0.0, 1.0], {"o0": 0, "o1": 1}, mu=0.05)
    kw = dict(D=1.0, T=T, bins_per_decade=None)
    r2 = nrgspectral.impurity_poles(start, 0.05, n=2, keep=None,
                                    wilson=(eps, t), **kw)
    r5 = nrgspectral.impurity_poles(start, 0.05, n=5, keep=keep,
                                    wilson=(eps5, t5), **kw)
    assert np.any(r5.nkept[2:] < 4*r5.nkept[1:-1])
    assert np.max(np.abs(resolvent(r2.omega, r2.weight)
                         - resolvent(r5.omega, r5.weight))) < 1e-11
    assert r5.total == pytest.approx(r5.sum_rule, abs=1e-12)
    assert r5.trace == pytest.approx(1.0, abs=1e-12)
    if T > 0:
        assert np.sum(r5.discarded_weight[:-1]) > 0.1


def test_sum_rule_on_a_long_chain():
    """On a real Wilson chain at small keep the weights still add up to
    the sum rule, 1 per operator, to roundoff; the shell records how far
    its kept energies reach against the next hopping."""
    start = cluster_shell(CLUSTERS["dimer"], [0.0, 1.0], {"o0": 0, "o1": 1},
                          mu=0.05)
    r = nrgspectral.impurity_poles(start, 0.05, n=16, D=1.0, keep=80)
    assert r.sum_rule == pytest.approx(2.0, abs=1e-12)
    assert r.total == pytest.approx(r.sum_rule, abs=1e-11)
    assert len(r.ecut_next) == r.nshells and np.isnan(r.ecut_next[-1])
    assert np.all(r.ecut_next[1:-1] > 0)


def test_friedel_sum_rule_of_the_anderson_level():
    """V2(ii): the symmetric Anderson level, U = 10 Gamma, at T = 0: the
    spectral function at the Fermi level is 1/(pi Gamma), the unitary
    limit (measured 0.991, 0.9993 and 0.9999 at keep 150, 300, 600)."""
    U, Gamma = 0.5, 0.05
    E, F = anderson_level(-U/2, U)
    start = nrgspectral.fermion_impurity_shell(E, F)
    es, A, info = nrgspectral.impurity_didv(
        np.array([0.0]), start, Gamma, T=0.0, nz=2, b=0.6, n=30,
        Lambda=4.0, D=1.0, keep=300, spin_factor=1.0)
    assert np.pi*Gamma*A["d_up"][0] == pytest.approx(1.0, abs=0.03)
    assert info["share"] == pytest.approx(1.0, abs=1e-10)


def test_a_window_that_cuts_the_sum_rule_warns():
    """An Anderson level whose window keeps the doublet and the empty
    level, 0.25 above it, and drops the doublon, 0.55 above it: part of
    the weight of d_up is outside the shell, and impurity_didv says so."""
    E, F = anderson_level(-0.25, 0.8)
    start = nrgspectral.fermion_impurity_shell(E, F, window=0.3)
    assert start.info["nstates"] == 3
    with pytest.warns(RuntimeWarning, match="sum rule"):
        _, _, info = nrgspectral.impurity_didv(
            np.array([0.0]), start, 0.05, T=0.0, nz=2, b=0.6, n=30,
            Lambda=4.0, D=1.0, keep=300, spin_factor=1.0)
    assert info["share"] < nrgspectral.SHARE_TOL


def test_validation():
    E, F = anderson_level(-0.2, 0.5)
    with pytest.raises(ValueError, match="qref"):
        nrgspectral.fermion_impurity_shell(E, F, qref=1)
    # a sector stored up to an energy: the window may not reach it
    E2 = {k: v for k, v in E.items()}
    ceiling = {(1, 1): 0.05, (1, -1): 0.05}
    with pytest.warns(RuntimeWarning, match="store more states"):
        sh = nrgspectral.fermion_impurity_shell(E2, F, ceiling=ceiling,
                                                window=1.0)
    assert sh.info["nstates"] == 3 # the doublon at 0.1 is above the ceiling
    # the default window is then set by the ceiling, and says so
    with pytest.warns(RuntimeWarning, match="default window.*store more"):
        sh = nrgspectral.fermion_impurity_shell(E2, F, ceiling=ceiling)
    assert sh.info["nstates"] == 3
    with pytest.warns(RuntimeWarning, match="default window.*dn"):
        nrgspectral.fermion_impurity_shell(E, F, floor={3: 0.3})
    with pytest.raises(ValueError, match="outside E"):
        nrgspectral.fermion_impurity_shell(E, F, floor={3: -1.0}, mu=0.0)
    # an electron number that E does not hold, 0.5 above the ground state:
    # a window past it is cut below it, and says so
    with pytest.warns(RuntimeWarning, match="dn"):
        sh = nrgspectral.fermion_impurity_shell(E, F, floor={3: 0.3},
                                                window=1.0)
    assert sh.info["nstates"] == 4
    assert sh.info["floor_gap"] == pytest.approx(0.5)
    sh = nrgspectral.fermion_impurity_shell(E, F, floor={3: 0.3}, window=0.25)
    assert sh.info["nstates"] == 3
    sh = nrgspectral.fermion_impurity_shell(E, F, window=0.0)
    assert sh.info["nstates"] == 2 # the doublet, both members
    assert sh.info["ground"] == (1, 1) or sh.info["ground"] == (1, -1)


@pytest.mark.parametrize("v,T", [({0: 1.0}, 0.0), ({1: 0.6, 2: 0.8}, 0.02)])
def test_coupling_vector_on_blocks_by_orbital(v, T):
    """The coupling vector as a keyword: F given orbital by orbital and
    combined by fermion_impurity_shell(v=) gives the poles of the dense
    route, where the combination is built in the Fock space."""
    model = CLUSTERS["trimer"]
    c = modes(6)
    H = cluster_h(c[0::2], c[1::2], **model)
    Forb = {}
    for i in range(3):
        E, Fi, _ = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=i)
        Forb["o%d" % i] = Fi
    w = [v.get(i, 0.0) for i in range(3)]
    Ed, Fd, opsd = nrgspectral.dense_cluster_blocks(
        H, c[0::2], c[1::2], v=w, tips={"o0": 0, "o2": 2})
    eps, t = wilsonchain.wilson_chain(4, Lambda=2.0, band=(-1.0, 1.0), z=0.2)
    mu = 0.12
    a = nrgspectral.fermion_impurity_shell(
        E, Forb, mu=mu, v={"o%d" % i: x for i, x in v.items()},
        tips=["o0", "o2"])
    b = nrgspectral.fermion_impurity_shell(Ed, Fd, opsd, mu=mu)
    ra, rb = [nrgspectral.impurity_poles(st, 0.05, n=4, D=1.0, keep=40, T=T,
                                         wilson=(eps, t),
                                         bins_per_decade=None)
              for st in (a, b)]
    for key in ("o0_up", "o2_up"):
        assert np.max(np.abs(resolvent(*ra.by_operator[key])
                             - resolvent(*rb.by_operator[key]))) < 1e-10
    with pytest.raises(ValueError, match="does not hold"):
        nrgspectral.fermion_impurity_shell(E, Forb, v={"o7": 1.0})


def half_filled_chain(ns, U=1.0, t=0.2):
    c = modes(2*ns)
    H = cluster_h(c[0::2], c[1::2], e=[-U/2]*ns,
                  hop={(i, i + 1): t for i in range(ns - 1)}, U=[U]*ns)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=0)
    return nrgspectral.fermion_impurity_shell(E, F, ops)


def test_peak_on_a_doublet_and_dip_on_a_singlet():
    """The STM pattern on a synthetic model: half-filled Hubbard chains
    (U = 1, t = 0.2), bath and tip on the end site, Gamma = 0.12,
    T = 0.002. The trimer has a doublet ground state and shows a Kondo
    peak at zero bias (measured G0/G(0.02) = 2.56, G0/G(0.05) = 4.09);
    the dimer is a singlet and shows a gap up to its singlet-triplet
    step at J = 4t^2/U, with no peak (G0/G(0.05) = 0.006). The comb
    estimate stays below COMB_TOL at nz = 4, b = 0.3, and warns at
    nz = 2, b = 0.05."""
    es = np.array([-0.3, -0.05, -0.02, 0.0, 0.02, 0.05, 0.3])
    kw = dict(nz=4, b=0.3, D=1.0, keep=300)
    _, A3, info3 = nrgspectral.impurity_didv(es, half_filled_chain(3), 0.12,
                                             0.002, **kw)
    _, A2, info2 = nrgspectral.impurity_didv(es, half_filled_chain(2), 0.12,
                                             0.002, **kw)
    y3, y2 = A3["d_up"], A2["d_up"]
    assert np.allclose(y3, y3[::-1], rtol=1e-3) # particle-hole symmetry
    assert y3[3]/y3[2] > 1.5 and y3[3]/y3[1] > 2.0
    assert y2[3]/y2[1] < 0.05 and y2[3]/y2[0] < 0.01
    assert info3["comb"]["d_up"] < nrgspectral.COMB_TOL
    assert info2["comb"]["d_up"] < nrgspectral.COMB_TOL
    with pytest.warns(RuntimeWarning, match="comb"):
        nrgspectral.impurity_didv(es, half_filled_chain(3), 0.12, 0.002,
                                  nz=2, b=0.05, D=1.0, keep=100)
