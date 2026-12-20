"""Tests of a fermionic many-body cluster as the impurity of the NRG
(nrgspectral.fermion_impurity_shell, impurity_poles, impurity_didv;
docs/new_methods/impurity_cluster_nrg/README.md). The references are
dense diagonalizations of the cluster with a short Wilson chain, built
here with their own Jordan-Wigner operators, on three models: the spin
cluster of spin_cluster_shell, one Anderson level, and Hubbard clusters
of two and three orbitals with a pair hopping and a Hund exchange."""

import warnings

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


@pytest.mark.parametrize("adaptive", ["auto", False])
def test_friedel_sum_rule_of_the_anderson_level(adaptive):
    """V2(ii): the symmetric Anderson level, U = 10 Gamma, at T = 0: the
    spectral function at the Fermi level is 1/(pi Gamma), the unitary
    limit (measured 0.991, 0.9993 and 0.9999 at keep 150, 300, 600, with
    the fixed kernel; 1.0003 at keep 300 with the default adaptive one)."""
    U, Gamma = 0.5, 0.05
    E, F = anderson_level(-U/2, U)
    start = nrgspectral.fermion_impurity_shell(E, F)
    es, A, info = nrgspectral.impurity_didv(
        np.array([0.0]), start, Gamma, T=0.0, nz=2, b=0.6, n=30,
        Lambda=4.0, D=1.0, keep=300, spin_factor=1.0, adaptive=adaptive)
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


@pytest.mark.parametrize("v,T", [({1: 0.6, 2: 0.8}, 0.02)])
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
    estimate of the fixed kernel stays below COMB_TOL at nz = 4,
    b = 0.3, and warns at nz = 2, b = 0.05."""
    es = np.array([-0.3, -0.05, -0.02, 0.0, 0.02, 0.05, 0.3])
    kw = dict(nz=4, b=0.3, D=1.0, keep=300, adaptive=False)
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
                                  nz=2, b=0.05, D=1.0, keep=100,
                                  adaptive=False)


def random_cluster(kind, seed, ns=4, scale=0.25):
    """A synthetic cluster of ns orbitals with random real hoppings:
    "hub", every orbital a Hubbard site, or "and", orbital 0 a correlated
    level (e0 = -U/2) on a small band of the others. The bath and the tip
    sit on orbital 0, and mu is in the middle of the charge gaps of the
    odd electron number below ns, so the ground state is a doublet."""
    rng = np.random.default_rng(seed)
    if kind == "hub":
        e = rng.uniform(-0.3, 0.3, ns)
        U = rng.uniform(1.5, 3.0, ns)
        hop = {(i, j): rng.uniform(-0.6, 0.6) for i in range(ns)
               for j in range(i + 1, ns)}
        for i in range(ns - 1):
            hop[(i, i + 1)] = rng.choice([-1, 1])*rng.uniform(0.8, 1.5)
    else:
        e = np.concatenate([[0.0], rng.uniform(-1.5, 1.5, ns - 1)])
        U = np.zeros(ns)
        U[0] = rng.uniform(2.5, 4.0)
        e[0] = -U[0]/2
        hop = {(0, j): rng.uniform(-0.8, 0.8) for j in range(1, ns)}
        for i in range(1, ns - 1):
            hop[(i, i + 1)] = rng.uniform(-1.0, 1.0)
    c = modes(2*ns)
    H = scale*cluster_h(c[0::2], c[1::2], e=e, hop=hop, U=U)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=0,
                                                 tips={"d": 0})
    E0 = {}
    for (ne, s2), x in E.items():
        E0[ne] = min(E0.get(ne, np.inf), x[0])
    no = ns if ns % 2 else ns - 1
    mu = 0.5*(E0[no + 1] - E0[no - 1])
    return nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)


def test_keep0_default_keeps_the_whole_cluster():
    """keep0 left out keeps the whole cluster in the start shell (the
    author's pick of 2026-12-11): the same poles, bit for bit, as
    keep0=None, with nothing dropped; keep0="keep" is the old cut by keep,
    the same as keep0=keep."""
    st = random_cluster("hub", 0)
    kw = dict(n=10, D=0.5, keep=48, bins_per_decade=None)
    r = [nrgspectral.impurity_poles(st, 0.03, **kw),
         nrgspectral.impurity_poles(st, 0.03, keep0=None, **kw)]
    assert np.array_equal(r[1].omega, r[0].omega)
    assert np.array_equal(r[1].weight, r[0].weight)
    assert r[0].nkept[0] == st.info["nstates"]
    assert r[0].start_cut["dropped"] == 0
    old = [nrgspectral.impurity_poles(st, 0.03, keep0="keep", **kw),
           nrgspectral.impurity_poles(st, 0.03, keep0=48, **kw)]
    assert np.array_equal(old[0].omega, old[1].omega)
    assert np.array_equal(old[0].weight, old[1].weight)
    assert old[0].nkept[0] < st.info["nstates"]
    assert old[0].start_cut["dropped"] == (st.info["nstates"]
                                           - old[0].nkept[0])


@pytest.mark.parametrize("T", [0.05])
def test_whole_cluster_cut_from_shell_1_equals_short_chain(T):
    """keep0=None with the cut on shell 1: the cluster and the Wilson
    site 0 are coupled, the three sites after them are not (t = 0), so
    every state discarded on shell 1 is an exact eigenstate and the
    result must be the untruncated one of the cluster with one site. The
    cluster cut by keep (keep0="keep", the default before 2026-12-11) is
    not."""
    st = random_cluster("hub", 0)
    eps, _ = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0),
                                      z=0.1, mesh="zp")
    kw = dict(D=1.0, T=T, bins_per_decade=None)
    r1 = nrgspectral.impurity_poles(st, 0.05, n=1, keep=None,
                                    wilson=(eps[:1], []), **kw)
    tail = (np.concatenate([eps[:1], np.zeros(3)]), np.zeros(3))
    r4 = nrgspectral.impurity_poles(st, 0.05, n=4, keep=100, keep0=None,
                                    wilson=tail, **kw)
    old = nrgspectral.impurity_poles(st, 0.05, n=4, keep=100, keep0="keep",
                                     wilson=tail, **kw)
    assert r4.nkept[0] == 256 and r4.nkept[1] < 1024
    ref = resolvent(r1.omega, r1.weight)
    assert np.max(np.abs(resolvent(r4.omega, r4.weight) - ref)) < 1e-11
    assert np.max(np.abs(resolvent(old.omega, old.weight) - ref)) > 1e-3
    assert r4.total == pytest.approx(r4.sum_rule, abs=1e-12)
    assert r4.trace == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("kind,seed,scale,Gamma", [("hub", 0, 0.25, 0.03)])
def test_the_cut_of_the_cluster_alone_follows_its_exchange_share(
        kind, seed, scale, Gamma):
    """keep=None on two Wilson sites, so that every later shell is exact
    and only the cluster is cut, by keep0. As keep0 grows, the error of
    the poles against the whole cluster falls with the exchange share of
    start_cut (measured 5.3e-2, 3.0e-2, 7.6e-4, 2.1e-6 at shares 0.40,
    0.011, 2.1e-4, 4e-7, and 6.2e-2, 2.9e-2, 5.3e-4, 2.3e-5 at 0.061,
    0.028, 3.5e-4, 2.5e-6), and a share above START_CUT_TOL is an error
    above 1e-3 of the resolvent."""
    st = random_cluster(kind, seed, scale=scale)
    eps, t = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-0.5, 0.5),
                                      z=0.1, mesh="zp")
    kw = dict(n=2, D=0.5, keep=None, wilson=(eps, t), bins_per_decade=None)
    ref = nrgspectral.impurity_poles(st, Gamma, keep0=None, **kw)
    R = resolvent(ref.omega, ref.weight)
    errs, shares = [], []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for k0 in (32, 64, 128, 192):
            r = nrgspectral.impurity_poles(st, Gamma, keep0=k0, **kw)
            errs.append(np.max(np.abs(resolvent(r.omega, r.weight) - R))
                        / np.max(np.abs(R)))
            shares.append(r.start_cut["exchange"]["hyb"])
    assert np.all(np.diff(errs) < 0) and np.all(np.diff(shares) < 0)
    assert errs[-1] < 1e-4
    for e, x in zip(errs, shares):
        if x > nrgspectral.START_CUT_TOL:
            assert e > 1e-3


def test_start_cut_warns_only_when_the_cut_drops_exchange():
    """The warning reads the share of the exchange weight of the
    hybridizing orbital that the cut of the cluster drops: above
    START_CUT_TOL it warns, once per impurity_didv call, and a cut that
    drops only states with no weight from the ground state is silent.
    The cut is asked for by keep0="keep", since the default keeps the
    whole cluster."""
    st = random_cluster("and", 1, scale=0.5)
    kw = dict(n=12, D=0.5, nz=2, b=0.3, keep0="keep")
    with pytest.warns(RuntimeWarning, match="keep0") as rec:
        _, _, info = nrgspectral.impurity_didv(np.array([0.0]), st, 0.01,
                                               0.0, keep=48, **kw)
    assert sum("keep0" in str(w.message) for w in rec) == 1
    cut = info["start_cut"]
    assert cut["dropped"] > 0 and cut["exchange"]["hyb"] > 0.05
    assert 0.0 < cut["weight"]["d_up"] <= 1.0
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        _, _, info = nrgspectral.impurity_didv(np.array([0.0]), st, 0.01,
                                               0.0, keep=128, **kw)
    assert info["start_cut"]["dropped"] > 0
    assert info["start_cut"]["exchange"]["hyb"] < nrgspectral.START_CUT_TOL
    assert not any("keep0" in str(w.message) for w in rec)


@pytest.mark.parametrize("bins_per_decade,T,keep0,stop", [
    (200, 0.002, None, {}),
    (None, 0.002, "keep", {"stop_tol": 0.05, "stop_extra": 2}),
    (200, 0.0, None, {}),
    (200, 0.0, "keep", {"stop_tol": 0.05, "stop_extra": 0})])
def test_lean_storage_gives_the_poles_of_the_full_one(T, keep0, stop,
                                                      bins_per_decade):
    """store="lean" (the default) keeps of each shell but the last only
    the kept columns of its eigenvectors, the kept-discarded blocks of
    the operators and, at T > 0, the part of the backward step that its
    discarded states give, and bins the discarded pairs in the forward
    pass when the mesh is known before it (T > 0 and no stop_tol here).
    At T = 0 the carry of a shell but the last does not form its
    discarded-discarded blocks. The poles are those of store="full",
    which keeps and forms every block, to roundoff (measured below
    6e-17, with weights up to 0.2), and so does "disk" (not bit for bit:
    the arrays it reads back through a memory map can sit at another
    alignment, which BLAS may round differently). Two tip
    operators, keep below the cluster and the chain cut at several
    shells. At T = 0 the poles are binned, since the raw ones of "full"
    also hold the discarded pairs, at weight zero."""
    st = random_cluster("hub", 0)
    ops = dict(st.ops)
    ops["e_up"] = ops["d_up"] # a second operator, a copy of the first
    st = nrgspectral.StartShell(st.E, st.F, ops, dict(st.shift, e_up=(1, 1)),
                                anti=dict(st.anti, e_up=st.anti["d_up"]),
                                omega=st.omega, info=st.info)
    kw = dict(n=16, D=0.5, keep=60, keep0=keep0, T=T,
              bins_per_decade=bins_per_decade, **stop)
    r = {s: nrgspectral.impurity_poles(st, 0.03, store=s, **kw)
         for s in ("full", "lean", "disk")}
    full, lean = r["full"], r["lean"]
    assert lean.nshells == full.nshells and lean.store == "lean"
    top = np.max(np.abs(full.weight))
    for x in (lean, r["disk"]):
        for name in st.ops:
            om0, w0 = full.by_operator[name]
            om1, w1 = x.by_operator[name]
            assert np.array_equal(om0, om1)
            assert np.max(np.abs(w1 - w0)) < 1e-13*top
        assert np.array_equal(x.omega, full.omega)
        assert np.max(np.abs(x.weight - full.weight)) < 1e-13*top
        assert x.trace == pytest.approx(full.trace, abs=1e-13)
        assert x.total == pytest.approx(full.total, abs=1e-13)
        assert x.sum_rule == pytest.approx(full.sum_rule, abs=1e-13)
        assert np.max(np.abs(x.discarded_weight
                             - full.discarded_weight)) < 1e-15
    # what the shells hold: a third or less of the full storage, unless
    # the discarded pairs wait for the backward pass (T > 0 with raw
    # poles or the stop rule of the fixed point)
    assert lean.stored_bytes == r["disk"].stored_bytes
    binned = T == 0.0 or (bins_per_decade is not None and not stop)
    assert lean.stored_bytes < full.stored_bytes/(3 if binned else 1.2)


def full_carry(carry):
    """carry without its kept_next: every block formed, as before the
    T = 0 carry."""
    def full(*args, **kw):
        kw.pop("kept_next", None)
        return carry(*args, **kw)
    return full


def pole_difference(a, b):
    """The largest difference of two lists of raw poles (w, W) on the
    same shells, with the weights at one energy summed. A pole in one
    list only counts in full: the raw route drops a weight that is
    exactly zero, which a rounding of the other route need not be."""
    u, inv = np.unique(np.concatenate([a[0], b[0]]), return_inverse=True)
    return np.max(np.abs(np.bincount(inv, weights=np.concatenate(
        [a[1], -b[1]]))))


@pytest.mark.parametrize("T,stop,deg_tol", [
    (0.0, {"stop_tol": 0.05, "stop_extra": 0}, 4.0),
    (0.0, {}, 4.0),
    (0.002, {}, nrgspectral.DEG_TOL)])
def test_t0_carry_gives_the_poles_of_the_full_carry(monkeypatch, T, stop,
                                                    deg_tol):
    """At T = 0 the lean storage reads no discarded-discarded block of an
    operator off a shell but the last, so the carry does not form it.
    Every raw pole is that of the carry of every block, at the same
    energy and with its weight to rounding (measured below 2.2e-16 of
    the largest weight on the models of this file and of
    test_nrgspectral.py), with the chain cut at the fixed point (the
    last shell is then carried again in full) and at its end. The ground
    manifold (deg_tol) is wide enough to reach discarded states of the
    last shell, which is how its full carry shows in the poles. At T > 0
    the carry is the old one, bit for bit."""
    st = random_cluster("hub", 0)
    kw = dict(n=16, D=0.5, keep=60, keep0="keep", T=T, deg_tol=deg_tol,
              bins_per_decade=None, **stop)
    new = nrgspectral.impurity_poles(st, 0.03, su2=False, **kw)
    monkeypatch.setattr(nrgspectral, "_carry", full_carry(nrgspectral._carry))
    old = nrgspectral.impurity_poles(st, 0.03, su2=False, **kw)
    assert new.nshells == old.nshells
    if stop:
        assert new.stop == "fixed point" and new.nshells < 17
    top = np.max(np.abs(old.weight))
    for name in st.ops:
        p0, p1 = old.by_operator[name], new.by_operator[name]
        if T > 0.0:
            assert np.array_equal(p0[0], p1[0])
            assert np.array_equal(p0[1], p1[1])
        else:
            assert pole_difference(p0, p1) < 1e-14*top


def _dense_carry(blocks, nk, comps, U, shift, dev=None, Ud=None):
    """The product-basis form of nrgspectral._carry, as it was before the
    row slices: the dense matrix M and U^T M U."""
    out = {}
    pos = {lab: {(l, a): (o, k) for l, a, o, k in cl}
           for lab, (cl, d) in comps.items()}
    for li, (cl, d) in comps.items():
        lo = (li[0] + shift[0], li[1] + shift[1])
        if lo not in comps:
            continue
        M = np.zeros((comps[lo][1], d))
        hit = False
        for l, a, o, k in cl:
            lp = (l[0] + shift[0], l[1] + shift[1])
            if (lp, a) not in pos[lo] or (lp, l) not in blocks:
                continue
            o2, k2 = pos[lo][(lp, a)]
            M[o2:o2+k2, o:o+k] = blocks[(lp, l)][:k2, :k]
            hit = True
        if hit:
            out[(lo, li)] = U[lo].T @ M @ U[li]
    return out


def _dense_site_f(comps, U, nk, dev=None, Ud=None):
    """The product-basis form of nrgspectral._site_f, as it was before
    the row slices."""
    F = {1: {}, -1: {}}
    for s in (1, -1):
        for lab, k in nk.items():
            lab2 = (lab[0] - 1, lab[1] - s)
            if k == 0 or nk.get(lab2, 0) == 0:
                continue
            cl, d = comps[lab]
            cl2, d2 = comps[lab2]
            pos2 = {(l, a): (o, kk) for l, a, o, kk in cl2}
            M = np.zeros((d2, d))
            for (a1, a2), cv in nrgspectral._CLOC[s].items():
                for l, a, o, kk in cl:
                    if a == a2 and (l, a1) in pos2:
                        o1 = pos2[(l, a1)][0]
                        sign = -1.0 if l[0] % 2 else 1.0
                        M[o1:o1+kk, o:o+kk] += cv*sign*np.eye(kk)
            F[s][(lab2, lab)] = U[lab2][:, :nk[lab2]].T @ M @ U[lab][:, :k]
    return F


@pytest.mark.parametrize("T,keep0", [(0.02, 40)])
def test_sliced_carry_and_site_f_equal_the_dense_products(monkeypatch, T,
                                                         keep0):
    """_carry and _site_f form U^T M U from row slices of U, without the
    dense product-basis matrix M. Every shell and every pole is that of
    the dense products to roundoff, with keep below the cluster and
    with the cluster whole."""
    st = random_cluster("hub", 1)
    kw = dict(n=12, D=0.5, keep=80, keep0=keep0, T=T, store="full",
              bins_per_decade=None, su2=False)
    eps, t = wilsonchain.wilson_chain(6, Lambda=2.0, band=(-0.5, 0.5),
                                      z=0.0, mesh="zp")
    t = np.concatenate([[0.1], t])
    new = nrgspectral.iterate(st, eps, t, keep=80, keep0=keep0)
    r_new = nrgspectral.impurity_poles(st, 0.03, **kw)
    monkeypatch.setattr(nrgspectral, "_carry", _dense_carry)
    monkeypatch.setattr(nrgspectral, "_site_f", _dense_site_f)
    old = nrgspectral.iterate(st, eps, t, keep=80, keep0=keep0)
    r_old = nrgspectral.impurity_poles(st, 0.03, **kw)
    assert len(new) == len(old)
    for a, b in zip(new, old):
        assert a.nk == b.nk
        for lab in a.e:
            assert np.max(np.abs(a.e[lab] - b.e[lab]), initial=0.0) < 1e-12
    for name in r_old.by_operator:
        dev = np.max(np.abs(resolvent(*r_new.by_operator[name])
                            - resolvent(*r_old.by_operator[name])))
        assert dev < 1e-11
    assert r_new.total == pytest.approx(r_old.total, abs=1e-12)

