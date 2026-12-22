"""Tests of Route B of docs/nrg_pairing_plan.md: the exact NRG with a BCS
gap that keeps only the fermion parity and the spin, with the labels
(Q mod 2, 2Sz), for the models that the rotated frame of Route A cannot
take (an asymmetric band, an Anderson level away from eps_d = -U/2,
potential scattering). Every reference is a dense diagonalization of the
physical H with the pairing written out in plain Jordan-Wigner matrices,
or the other route on the same chain."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgpairing, nrgspectral, wilsonchain

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

# complex energies of the resolvent comparisons, on the scale of the chains
ZS = np.linspace(-2.5, 2.5, 301) + 0.02j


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


def anderson_model(eps_d, Ud, B, tD, Delta, eps, t, q=0.0):
    """H of an Anderson level (eps_d N_d + Ud n_up n_dn + B S^z_d) that
    hops tD onto the first site of the Wilson chain (eps, t), with the
    pairing Delta (f^dag_up f^dag_dn + h.c.) on every chain site; the
    modes are (level, spin), then (site, spin), up before dn. Returns H
    and the tip vertices X^dag_s = d^dag_s + q f^dag_{0 s}."""
    L = len(eps)
    c = modes(2 + 2*L)
    du, dd, fu, fd = c[0], c[1], c[2::2], c[3::2]
    nu, nd = du.T @ du, dd.T @ dd
    H = eps_d*(nu + nd) + Ud*(nu @ nd) + 0.5*B*(nu - nd)
    for d, f in ((du, fu[0]), (dd, fd[0])):
        h = d.T @ f
        H = H + tD*(h + h.T)
    for k in range(L):
        H = H + eps[k]*(fu[k].T @ fu[k] + fd[k].T @ fd[k])
        pair = fu[k].T @ fd[k].T # f^dag_up f^dag_dn
        H = H + Delta*(pair + pair.T)
    for k in range(L - 1):
        for f in (fu, fd):
            h = f[k].T @ f[k+1]
            H = H + t[k]*(h + h.T)
    return H, {"up": du.T + q*fu[0].T, "dn": dd.T + q*fd[0].T}


def kondo_model(ns, site, Js, JK, B, U, Delta, eps, t):
    """H of ns spins 1/2 (a Heisenberg chain Js, a field B on every spin)
    with the spin site Kondo coupled by JK to the first site of the Wilson
    chain (eps, t), with the pairing Delta (f^dag_up f^dag_dn + h.c.) on
    every chain site; the spins first, then the modes (site, spin), up
    before dn. Returns H, the tip vertices X^dag_s of
    ysr.tunneling_operators on site 0 with U, and f^dag_{0 s}."""
    L, m = len(eps), 2**ns
    c = [np.kron(np.eye(m), x) for x in modes(2*L)]
    fu, fd = c[0::2], c[1::2]
    one = np.eye(m*4**L)
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])

    def spin(o, i):
        x = np.kron(np.kron(np.eye(2**i), o), np.eye(2**(ns - i - 1)))
        return np.kron(x, np.eye(4**L))

    Sz = [spin(sz, i) for i in range(ns)]
    Sp = [spin(sp, i) for i in range(ns)]
    szl = 0.5*(fu[0].T @ fu[0] - fd[0].T @ fd[0])
    spl = fu[0].T @ fd[0]
    H = JK*(Sz[site] @ szl + 0.5*(Sp[site] @ spl.T + Sp[site].T @ spl))
    for i in range(ns - 1):
        H = H + Js*(Sz[i] @ Sz[i+1] + 0.5*(Sp[i] @ Sp[i+1].T
                                            + Sp[i].T @ Sp[i+1]))
    for i in range(ns):
        H = H + B*Sz[i]
    for k in range(L):
        H = H + eps[k]*(fu[k].T @ fu[k] + fd[k].T @ fd[k])
        pair = fu[k].T @ fd[k].T # f^dag_up f^dag_dn
        H = H + Delta*(pair + pair.T)
    for k in range(L - 1):
        for f in (fu, fd):
            h = f[k].T @ f[k+1]
            H = H + t[k]*(h + h.T)
    S, P = Sz[site], Sp[site]
    X = {"up": 0.5*(fu[0].T @ (U*one + S) + fd[0].T @ P),
         "dn": 0.5*(fu[0].T @ P.T + fd[0].T @ (U*one - S))}
    return H, X, {"up": fu[0].T, "dn": fd[0].T}


def level_shell(eps_d, Ud, B, parity=True):
    """fermion_impurity_shell of the level alone, its blocks (Q, 2Sz) of
    one parity merged with parity=True."""
    c = modes(2)
    nu, nd = c[0].T @ c[0], c[1].T @ c[1]
    H = eps_d*(nu + nd) + Ud*(nu @ nd) + 0.5*B*(nu - nd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [c[0]], [c[1]], v=0)
    return nrgspectral.fermion_impurity_shell(E, F, ops, flip=(B == 0.0),
                                              parity=parity)


def site_logz(eps, Delta):
    """ln of the partition function of each site alone, eps N +
    Delta (pair + h.c.), from its four levels: 0 and 2 eps mixed by
    Delta, and eps twice."""
    def logz(T):
        out = []
        for e in eps:
            h = np.array([[0.0, Delta], [Delta, 2.0*e]])
            lev = np.concatenate([np.linalg.eigvalsh(h), [e, e]])
            m = np.min(lev)
            out.append(-m/T + np.log(np.sum(np.exp(-(lev - m)/T))))
        return np.array(out)
    return logz


def asymmetric_chain(n, z=0.3, Lambda=4.0):
    """The Wilson chain of a band with the density of states 1 + 0.6 e on
    (-1, 1), whose eps_n are not zero (eps_0 = 0.2, the mean energy of
    the band)."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-1.0, 1.0),
                                      dos=lambda e: 1.0 + 0.6*e, z=z)
    assert abs(eps[0]) > 0.1
    return eps, t


def resolvent(w, W, zs=ZS):
    return np.array([np.sum(W/(z - w)) for z in zs])


def thermal_weights(E, T, tol):
    """Boltzmann weights, or at T = 0 the equal mixture of the states
    within tol of the ground state, which must be far from the next one."""
    if T > 0:
        p = np.exp(-(E - E[0])/T)
    else:
        p = (E - E[0] <= tol).astype(float)
        assert E[int(np.sum(p))] - E[0] > 10*tol
    return p/np.sum(p)


def lehmann(E, V, p, O):
    """Poles of sum_ab (p_a + p_b)|<a|O|b>|^2 delta(w - E_a + E_b)."""
    M = V.T @ O @ V
    return ((E[:, None] - E[None, :]).ravel(),
            (M*M*(p[:, None] + p[None, :])).ravel())


@pytest.mark.parametrize("keep,T,B", [(None, 0.0, 0.0), (None, 0.04, 0.03),
                                      (60, 0.0, 0.0), (60, 0.02, 0.03)])
def test_parity_labels_alone_give_the_charge_route(keep, T, B):
    """With no pairing (delta zeros) the labels (Q mod 2, 2Sz) and the
    merged blocks of an asymmetric level on an asymmetric chain give the
    spectrum of the labels (Q, 2Sz), untruncated and truncated, at T = 0
    and T > 0, with and without a field (measured 2e-14 to 4e-14 of the
    resolvent, the spectra to 9e-15). This checks the modulus of the
    labels alone, before any pairing."""
    eps, t = asymmetric_chain(4 if keep is None else 9)
    kw = dict(n=len(eps), wilson=(eps, t), keep=keep, T=T, D=1.0,
              bins_per_decade=None, su2=False)
    ra = nrgspectral.impurity_poles(level_shell(-0.25, 0.8, B, False), 0.05,
                                    **kw)
    rb = nrgspectral.impurity_poles(level_shell(-0.25, 0.8, B, True), 0.05,
                                    delta=np.zeros(len(eps)), **kw)
    if keep is not None:
        assert np.any(rb.nkept[1:] < 4*rb.nkept[:-1]) # it does truncate
    assert np.max(np.abs(np.sort(ra.spectrum) - np.sort(rb.spectrum))) < 1e-12
    ga = resolvent(*ra.by_operator["d_up"])
    gb = resolvent(*rb.by_operator["d_up"])
    assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert rb.total == pytest.approx(rb.sum_rule, abs=1e-12)


@pytest.mark.parametrize("T,B", [(0.0, 0.0), (0.0, 0.04), (0.05, 0.04),
                                 (0.08, 0.0)])
def test_anderson_level_with_a_gap_against_physical_ed(T, B):
    """An Anderson level away from eps_d = -U/2 on an asymmetric chain of
    three sites with the gap on every site, no truncation: the spectrum,
    the poles of d^dag_up and the sum rule are those of a dense
    diagonalization of the physical H. The pairing of the chain enters
    in the step (iterate's delta) on every site, and the full density
    matrix at T > 0 counts each later site with its own partition
    function (env_logz). Measured 5e-14 of the resolvent, the spectrum
    to 3e-15 and the sum rule to 1.3e-15."""
    eps, t = asymmetric_chain(3)
    Delta, Ud, eps_d = 0.12, 0.8, -0.25
    r = nrgspectral.impurity_poles(
        level_shell(eps_d, Ud, B), 0.05, n=3, wilson=(eps, t), keep=None,
        T=T, D=1.0, bins_per_decade=None, delta=Delta*np.ones(3),
        env_logz=site_logz(eps, Delta))
    H, X = anderson_model(eps_d, Ud, B, r.tD, Delta, eps, t)
    E, V = np.linalg.eigh(H)
    assert np.max(np.abs(np.sort(r.E0[-1] + r.spectrum) - E)) < 1e-12
    p = thermal_weights(E, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    w, W = lehmann(E, V, p, X["up"])
    ga, gb = resolvent(*r.by_operator["d_up"]), resolvent(w, W)
    assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(gb))
    assert r.sum_rule == pytest.approx(1.0, abs=1e-12)
    assert r.total == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("T,store", [(0.06, "lean"), (0.06, "full"),
                                     (0.0, "lean")])
def test_decoupled_tail_counts_its_partition_function(T, store):
    """Three coupled sites and three more with t = 0, each with its own
    onsite energy and the pairing. The tail does not change the spectrum
    of the level, and the truncation (keep 70, first on the shell of the
    whole head, 256 states) acts on exact eigenstates, so the truncated
    result is the untruncated one of three sites, at T > 0
    only when each tail site counts with ln z_k of eps_k N + Delta
    (pair + h.c.) (measured 6e-15). With the pairing alone, eps_k left
    out, the resolvent moves by 1.9e-3 at T = 0.06, and with the 4 states
    at zero energy of a normal chain by 2.9e-4, so the test sees the
    choice to count eps_k."""
    eps, t = asymmetric_chain(3)
    Delta, Ud, eps_d, B = 0.12, 0.8, -0.25, 0.04
    tail = np.array([0.07, -0.11, 0.05])
    kw = dict(T=T, D=1.0, bins_per_decade=None)
    a = nrgspectral.impurity_poles(
        level_shell(eps_d, Ud, B), 0.05, n=3, wilson=(eps, t), keep=None,
        delta=Delta*np.ones(3), env_logz=site_logz(eps, Delta), **kw)
    e6, t6 = np.concatenate([eps, tail]), np.concatenate([t, np.zeros(3)])
    runs = {}
    for name, ez in (("full", e6), ("pairing only", np.zeros(6))):
        runs[name] = nrgspectral.impurity_poles(
            level_shell(eps_d, Ud, B), 0.05, n=6, wilson=(e6, t6), keep=70,
            store=store, delta=Delta*np.ones(6),
            env_logz=site_logz(ez, Delta), **kw)
    b = runs["full"]
    assert np.any(b.nkept[1:] < 4*b.nkept[:-1]) # it does truncate
    ga = resolvent(*a.by_operator["d_up"])
    gb = resolvent(*b.by_operator["d_up"])
    assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert b.total == pytest.approx(b.sum_rule, abs=1e-12)
    gc = resolvent(*runs["pairing only"].by_operator["d_up"])
    if T > 0:
        assert np.max(np.abs(ga - gc)) > 1e-3*np.max(np.abs(ga))


@pytest.mark.parametrize("keep,T", [(None, 0.0), (150, 0.02)])
def test_merged_blocks_of_a_cluster_give_the_charge_route(keep, T):
    """The two-orbital cluster of test_impurity_cluster_nrg with two tips,
    whose blocks of one parity interleave in energy, so that the merge of
    fermion_impurity_shell(parity=True) sorts states and blocks: with no
    pairing (delta zeros) it gives the spectra of the labels (Q, 2Sz) on
    an asymmetric chain, untruncated and truncated (measured 6e-14 of
    the resolvent)."""
    from test_impurity_cluster_nrg import CLUSTERS, cluster_h
    c = modes(4)
    H = cluster_h(c[0::2], c[1::2], **CLUSTERS["dimer"])
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=0,
                                                 tips={"a": 0, "b": 1})
    plain = nrgspectral.fermion_impurity_shell(E, F, ops)
    merged = nrgspectral.fermion_impurity_shell(E, F, ops, parity=True)
    moved = False # the merge is not the order of the labels
    for lab, e in merged.E.items():
        parts = np.concatenate([plain.E[x] for x in sorted(plain.E)
                                if (x[0] % 2, x[1]) == lab])
        moved = moved or not np.array_equal(parts, e)
    assert moved
    eps, t = asymmetric_chain(3 if keep is None else 8)
    kw = dict(n=len(eps), wilson=(eps, t), keep=keep, T=T, D=1.0,
              bins_per_decade=None, su2=False)
    ra = nrgspectral.impurity_poles(plain, 0.05, **kw)
    rb = nrgspectral.impurity_poles(merged, 0.05, delta=np.zeros(len(eps)),
                                    **kw)
    if keep is not None:
        assert np.any(rb.nkept[1:] < 4*rb.nkept[:-1]) # it does truncate
    for name in ("a_up", "b_up"):
        ga = resolvent(*ra.by_operator[name])
        gb = resolvent(*rb.by_operator[name])
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert rb.total == pytest.approx(rb.sum_rule, abs=1e-12)


def test_a_parity_shell_and_a_pairing_go_together():
    """A shell with the labels of a pairing takes the route on multiplets
    under su2="auto" where it carries the total S^+ and no field, and the
    abelian route with a field; the pairing needs such a shell, and such
    a shell the pairing."""
    eps, t = asymmetric_chain(3)
    kw = dict(n=3, wilson=(eps, t), keep=None, D=1.0, bins_per_decade=None)
    st = level_shell(-0.25, 0.8, 0.0)
    r = nrgspectral.impurity_poles(st, 0.05, delta=0.1*np.ones(3), **kw)
    assert r.su2 is True
    r = nrgspectral.impurity_poles(level_shell(-0.25, 0.8, 0.02), 0.05,
                                   delta=0.1*np.ones(3), **kw)
    assert r.su2 is False
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(st, 0.05, su2=False, **kw)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(level_shell(-0.25, 0.8, 0.0, False), 0.05,
                                   delta=0.1*np.ones(3), su2=False, **kw)


@pytest.mark.parametrize("ns,site,B,T,U,operators,V", [
    (1, 0, 0.0, 0.0, 0.3, "tip", 0.0), (1, 0, 0.03, 0.06, 0.3, "tip", 0.05),
    (2, 1, 0.02, 0.0, -0.2, "tip", 0.0), (2, 0, 0.0, 0.08, 0.25, "tip", -0.04),
    (1, 0, 0.03, 0.0, 0.0, "ldos", 0.07)])
def test_untruncated_route_b_equals_physical_ed(ns, site, B, T, U, operators,
                                                V):
    """A Kondo spin or two on three sites of an asymmetric band (eps_n !=
    0), with potential scattering V on site 0 and the gap on every site,
    no truncation: the whole spectrum, the poles of X^dag_up and X^dag_dn
    with U and a field, at T = 0 and T > 0, and the sum rule are those of
    a dense diagonalization of the physical H with the pairing written
    out. The pairing of site 0 is in the start shell and that of the
    other sites in the step, so their relative sign is checked; the sign
    of a uniform Delta is a gauge of every normal spectrum, which these
    poles cannot see. At B = 0 the run is on multiplets (Q mod 2, 2S), and
    in a field on the abelian labels. Measured 1.1e-13 of the resolvent,
    the spectrum to 4e-15 and the sum rule to 2e-15."""
    eps, t = asymmetric_chain(3)
    Delta, Js, JK = 0.15, 0.3, 0.4
    om, wt, info = nrgpairing.routeb_poles(
        ns=ns, n=3, site=site, Js=Js, JK=JK, Delta=Delta, B=B, U=U,
        wilson=(eps, t), Lambda=4.0, keep=None, T=T, operators=operators,
        potential=V, check=False)
    r = info["result"]
    assert info["route"] == "B" and r.su2 == (B == 0.0)
    H, X, F = kondo_model(ns, site, Js, JK, B, U, Delta,
                          eps + np.array([V, 0.0, 0.0]), t)
    ops = X if operators == "tip" else F
    E, Vec = np.linalg.eigh(H)
    assert np.max(np.abs(np.sort(info["E0"][-1] + r.spectrum) - E)) < 1e-12
    p = thermal_weights(E, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    rho = (Vec*p) @ Vec.T
    rule = 0.0
    for s in ("up", "dn"):
        w, W = lehmann(E, Vec, p, ops[s])
        ga, gb = resolvent(*info["by_spin"][s]), resolvent(w, W)
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(gb))
        O = ops[s]
        rule += np.trace(rho @ (O @ O.T + O.T @ O))
    assert info["sum_rule"] == pytest.approx(rule, abs=1e-12)
    assert info["total"] == pytest.approx(rule, abs=1e-12)


@pytest.mark.parametrize("T,B,q", [(0.0, 0.0, 0.3), (0.05, 0.04, -0.4)])
def test_anderson_vertex_with_q_against_physical_ed(T, B, q):
    """The tip vertex d^dag_s + q f^dag_{0 s} of an Anderson level away
    from eps_d = -U/2 on three sites of an asymmetric band with the gap,
    no truncation, against the dense diagonalization of the physical H;
    its sum rule is 2 (1 + q^2). Measured 7e-14 of the resolvent and
    3e-15 of the sum rule."""
    eps, t = asymmetric_chain(3)
    Delta, Ud, eps_d = 0.12, 0.8, -0.25
    om, wt, info = nrgpairing.routeb_anderson_poles(
        eps_d=eps_d, Ud=Ud, Gamma=0.05, n=3, Delta=Delta, B=B,
        wilson=(eps, t), q=q, keep=None, T=T, check=False)
    r = info["result"]
    H, X = anderson_model(eps_d, Ud, B, info["tD"], Delta, eps, t, q=q)
    E, V = np.linalg.eigh(H)
    assert np.max(np.abs(np.sort(info["E0"][-1] + r.spectrum) - E)) < 1e-12
    p = thermal_weights(E, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    for s in ("up", "dn"):
        w, W = lehmann(E, V, p, X[s])
        ga, gb = resolvent(*info["by_spin"][s]), resolvent(w, W)
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(gb))
    assert info["sum_rule"] == pytest.approx(2.0*(1.0 + q*q), abs=1e-12)
    assert info["total"] == pytest.approx(2.0*(1.0 + q*q), abs=1e-12)


@pytest.mark.parametrize("T,B", [(0.0, 0.0), (1e-3, 0.01)])
def test_zero_gap_is_the_normal_route_bit_for_bit(T, B):
    """At Delta = 0 Route B keeps the labels (Q, 2Sz) and passes nothing
    of the gap, so on an asymmetric band its shells and poles on the
    abelian labels (su2=False) are those of nrgspectral.chain_poles, bit
    for bit. The default run (su2="auto": multiplets at zero field, the
    abelian labels of nrgsu2.cluster_shell in a field) gives the same
    resolvent to rounding."""
    eps, t = asymmetric_chain(12)
    kw = dict(ns=1, n=12, JK=0.3, U=0.3, B=B, Lambda=4.0, keep=80, T=T,
              wilson=(eps, t))
    _, _, info = nrgpairing.routeb_poles(Delta=0.0, su2=False, **kw)
    r = info["result"]
    ref = nrgspectral.chain_poles(bins_per_decade=None, su2=False, **kw)
    assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
    for x in ("E0", "spectrum", "nkept", "omega_n"):
        assert np.array_equal(getattr(r, x), getattr(ref, x))
    for s in ("up", "dn"):
        for x, y in zip(r.by_operator[s], ref.by_operator[s]):
            assert np.array_equal(x, y)
    _, _, ia = nrgpairing.routeb_poles(Delta=0.0, **kw)
    assert ia["result"].su2 == (B == 0.0)
    for s in ("up", "dn"):
        ga = resolvent(*info["by_spin"][s])
        gb = resolvent(*ia["by_spin"][s])
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))


@pytest.mark.parametrize("T", [0.0, 0.1])
def test_route_b_counts_a_decoupled_tail(T):
    """A spin on three sites of an asymmetric band and three more sites
    with t = 0, each with its own onsite energy and the gap: the result
    truncated on the shell of the whole head (keep 33) is the untruncated
    one of the three sites, at T > 0 through the partition functions of
    site_log_partition, which Route B passes (measured 6e-15)."""
    eps, t = asymmetric_chain(3)
    kw = dict(ns=1, site=0, JK=0.4, B=0.02, U=0.2, T=T, Delta=0.15,
              Lambda=4.0)
    _, _, a = nrgpairing.routeb_poles(n=3, wilson=(eps, t), keep=None,
                                      check=False, **kw)
    e6 = np.concatenate([eps, [0.06, -0.09, 0.04]])
    _, _, b = nrgpairing.routeb_poles(
        n=6, wilson=(e6, np.concatenate([t, np.zeros(3)])), keep=33,
        check=False, **kw)
    r = b["result"]
    assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
    for s in ("up", "dn"):
        ga = resolvent(*a["by_spin"][s])
        gb = resolvent(*b["by_spin"][s])
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert b["total"] == pytest.approx(b["sum_rule"], abs=1e-12)


def gap_mesh(Delta):
    """Energies inside the gap and in the continuum on both sides."""
    x = np.geomspace(1e-4, 9.0, 120)
    return np.concatenate([-(Delta + x[::-1]),
                           np.linspace(-0.99*Delta, 0.99*Delta, 41),
                           Delta + x])


@pytest.mark.parametrize("keep,B,ns,T", [
    (100, 0.0, 1, 0.0), (100, 0.01, 1, 0.0), (100, 0.0, 2, 0.0),
    (100, 0.0, 1, 0.1/3), (400, 0.0, 1, 0.0)])
def test_route_a_and_route_b_give_one_curve(keep, B, ns, T):
    """On the flat band, which Route A serves, Route B gives the same
    curve, the same subgap lines, the same subgap energies and the same
    checks (the drift, whose partner on Route B has the same label, the
    edge, the count of the bound states, converged) under truncation, on
    the chain down to Delta/50 at two twists, for one spin and for two,
    whose merged labels hold several bound states. The spectrum of a
    shell is the same in both frames, so the cut by keep takes the same
    states, and it falls in a gap of that spectrum since it moves past
    the partners within 1e-8 of it. At B = 0 the flip average acts on the
    merged blocks, and Route A runs on multiplets. At T = Delta/3 the
    curve is dI/dV through the Fermi function of the tip, with the full
    density matrix of both frames. Measured 1e-13 to 2e-12 of the peak at
    T = 0 and 3e-15 to 2.8e-14 at T = Delta/3, 1e-15 Delta on the subgap
    energies and on the drift and the edge, from keep 100 to 2000 (keep
    400 in the full suite)."""
    Delta = 0.1
    es = gap_mesh(Delta)
    kw = dict(ns=ns, JK=0.3, Delta=Delta, B=B, U=0.2, keep=keep, nz=2,
              T=T, info=True)
    _, Aa, ia = nrgpairing.pairing_spectrum(es, route="A", **kw)
    _, Ab, ib = nrgpairing.pairing_spectrum(es, route="B", **kw)
    assert (ia["route"], ib["route"]) == ("A", "B")
    assert np.max(np.abs(Aa - Ab)) < 1e-10*np.max(np.abs(Aa))
    for a, b in zip(ia["E_sub"], ib["E_sub"]):
        assert a is not None and abs(a - b) < 1e-10*Delta
    for sa, sb in zip(ia["subgap"], ib["subgap"]):
        assert len(sa["omega"]) == len(sb["omega"]) > 0
        assert np.max(np.abs(sa["omega"] - sb["omega"])) < 1e-10*Delta
        assert np.max(np.abs(sa["weight"] - sb["weight"])) < 1e-10
    ca, cb = ia["certificate"], ib["certificate"]
    for key in ("drift", "edge"):
        assert np.isfinite(ca[key]) and abs(ca[key] - cb[key]) < 1e-10
    assert ca["count_change"] == cb["count_change"]
    assert ia["converged"] == ib["converged"]


@pytest.mark.parametrize("T", [0.0, 0.01])
def test_an_asymmetric_band_takes_route_b(T):
    """pairing_spectrum with a density of states that is not even takes
    Route B on route="auto", and its three parts, the subgap peaks, the
    in-gap background and the continuum, add to the sum rule at T = 0 and
    T > 0 on every twist. Route A refuses the dos."""
    Delta = 0.1
    kw = dict(ns=1, JK=0.3, Delta=Delta, U=0.2, keep=100, nz=2, T=T,
              dos=lambda e: 1.0 + 0.6*e)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, A, info = nrgpairing.pairing_spectrum(gap_mesh(Delta), info=True,
                                                 **kw)
    assert info["route"] == "B"
    for w, rule in zip(info["weights"], info["sum_rule"]):
        total = w["peaks"] + w["background"] + w["continuum"]
        assert total == pytest.approx(rule, abs=1e-12)
    with pytest.raises(ValueError):
        nrgpairing.pairing_spectrum(gap_mesh(Delta), route="A", **kw)


def test_a_chain_given_by_hand_takes_the_route_its_energies_allow():
    """pairing_spectrum with wilson= has no record of a symmetric band.
    On route="auto" a chain whose |eps_n|/|t_n| is above rounding goes to
    Route B with a warning that names the switch (an input Route A cannot
    take falls back and says so), and route="A" raises; a chain with
    eps_n = 0 stays on Route A."""
    eps, t = asymmetric_chain(8)
    kw = dict(n=8, JK=0.3, Delta=0.1, keep=50, nz=1, keep_check=False,
              stop_gap=None, info=True)
    es = gap_mesh(0.1)
    with pytest.warns(RuntimeWarning, match="takes Route B"):
        out = nrgpairing.pairing_spectrum(es, wilson=(eps, t), **kw)
    assert out[2]["route"] == "B"
    with pytest.raises(ValueError):
        nrgpairing.pairing_spectrum(es, wilson=(eps, t), route="A", **kw)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = nrgpairing.pairing_spectrum(es, wilson=(0.0*eps, t), **kw)
    assert out[2]["route"] == "A"


def _level_resolvent(info, xs):
    """The resolvent of both tip spins on |x| >= 1e-2, at the imaginary
    part 0.3 |x|."""
    zs = xs + 0.3j*np.abs(xs)
    return sum(np.array([np.sum(W/(z - w)) for z in zs])
               for w, W in (info["by_spin"][s] for s in ("up", "dn")))


@pytest.mark.parametrize("T,B,Gamma,z", [(0.0, 0.0, 0.05, 0.0),
                                         (0.02, 0.01, 0.1, 0.5)])
def test_a_symmetric_level_on_route_b_is_route_a(T, B, Gamma, z):
    """An Anderson level at eps_d = -U/2 on the flat band, which Route A
    serves through the rotated cluster (cluster_pairing_poles), truncated
    (keep 200, 14 sites, stop at Delta/5): Route B gives the same
    resolvent, at T = 0 and at T > 0 with a field (measured 5e-14 and
    1.1e-13), and the same subgap energy."""
    U, Delta, n, keep = 0.6, 0.05, 14, 200
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=z)
    _, _, ib = nrgpairing.routeb_anderson_poles(
        eps_d=-U/2, Ud=U, Gamma=Gamma, n=n, Delta=Delta, B=B,
        wilson=(eps, t), keep=keep, T=T, stop_gap=0.2, check=False)
    c = modes(2)
    nu, nd = c[0].T @ c[0], c[1].T @ c[1]
    H = -U/2*(nu + nd) + U*(nu @ nd) + 0.5*B*(nu - nd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [c[0]], [c[1]], v=0,
                                                 sublattice=[-1])
    st = nrgspectral.fermion_impurity_shell(E, F, ops, flip=(B == 0.0))
    _, _, ia = nrgpairing.cluster_pairing_poles(
        st, Delta, (eps, t), ib["tD"], keep=keep, T=T, stop_gap=0.2,
        check=False)
    xs = np.concatenate([-np.geomspace(1e-2, 1.0, 60)[::-1],
                         np.geomspace(1e-2, 1.0, 60)])
    ga, gb = _level_resolvent(ia, xs), _level_resolvent(ib, xs)
    assert np.max(np.abs(ga - gb)) < 1e-10*np.max(np.abs(ga))
    assert ib["E_sub"] == pytest.approx(ia["E_sub"], abs=1e-10*Delta)


@pytest.mark.parametrize("keep,tol", [(600, 1e-7), (1500, 1e-11)])
def test_a_classical_spin_with_potential_is_the_bdg_level(keep, tol):
    """A classical spin (JK = 0, the Ising exchange Jz S^z s^z_0) with a
    potential V on site 0, on the asymmetric band, truncated: the subgap
    energy of Route B is the BdG level of the same chain, with the
    potential V + Jz/4 for spin up and V - Jz/4 for spin down on site 0.
    It is the check of a truncated step with both the pairing and the
    hopping on an asymmetric band. Measured 5.7e-9 Delta at keep 600 and
    5.7e-14 at 1500 (full suite)."""
    Delta, Jz, V = 0.05, 1.5, 0.2
    _, _, info = nrgpairing.routeb_poles(
        ns=1, n=18, JK=0.0, Jz=Jz, Delta=Delta, dos=lambda x: 1.0 + 0.6*x,
        z=0.5, potential=V, keep=keep, stop_gap=1.0/50, check=False)
    N = info["result"].nshells
    eps, t = info["eps"][:N], info["t"][:N - 1]
    h = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    H = np.block([[h, Delta*np.eye(N)], [Delta*np.eye(N), -h]])
    H[0, 0] += V + Jz/4
    H[N, N] += -V + Jz/4
    e_bdg = np.min(np.abs(np.linalg.eigvalsh(H)))
    assert info["E_sub"] == pytest.approx(e_bdg, abs=tol*Delta)


@pytest.mark.parametrize("keep,tol", [(200, 2e-2), (800, 5e-3)])
def test_zero_coupling_on_an_asymmetric_band_is_the_bdg_chain(keep, tol):
    """At J = 0 the density of states of site 0 by Route B, on the
    asymmetric band that Route A cannot take, is that of the BdG poles
    of the same chains through the same kernel (two twists, 14 sites,
    Delta = 0.01). It converges in keep in windows, as on Route A
    (nrgpairing, the keep window): measured 9.8e-3 of the peak at keep
    200, 1.6e-2 at 400, and 2.5e-3 at 800 and 1000 (full suite)."""
    from dmrgpy.ysr import lambda_factor
    from dmrgpy.ysrtk import zaverage

    def dos(e):
        return 1.0 + 0.6*e

    n, Delta, nz = 14, 0.01, 2
    xi = np.geomspace(1.5*Delta, 0.3, 30)
    es = np.concatenate([-np.sqrt(xi**2 + Delta**2)[::-1],
                         np.sqrt(xi**2 + Delta**2)])
    w0 = abs(wilsonchain.wilson_chain(n, Lambda=4.0, dos=dos)[1][-1])
    ref = np.zeros(len(es))
    for z in zaverage.twists(nz):
        eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, dos=dos, z=z)
        w, wt = zaverage.bdg_poles(eps, t, Delta)
        ref += zaverage.broaden_poles(es, w, wt, b=0.4, omega0=w0,
                                      gap=Delta)[0]
    ref = ref/nz*lambda_factor(4.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, A, info = nrgpairing.pairing_spectrum(
            es, n=n, JK=0.0, Delta=Delta, keep=keep, nz=nz, stop_gap=None,
            omega0=w0, operators="ldos", dos=dos, info=True)
    assert info["route"] == "B"
    assert np.max(np.abs(A/2.0 - ref)) < tol*np.max(ref)
    assert all(x["peaks"] == 0.0 for x in info["weights"]) # no bound state


@pytest.mark.parametrize("model,T", [("spin", 0.0), ("spin", 0.1/3),
                                     ("two spins", 0.0), ("level", 0.1/3)])
def test_route_b_on_multiplets_is_the_abelian_route_b(model, T):
    """Route B on multiplets (labels (Q mod 2, 2S), the default at zero
    field) against Route B on the abelian labels (Q mod 2, 2Sz), on the
    asymmetric band with potential scattering, truncated at keep 100: a
    Kondo spin, two spins, and an Anderson level away from -U/2 with q.
    The abelian cut keeps whole multiplets, so the two are one run, read
    by the resolvent (never pole by pole), the subgap energy and the
    drift, at T = 0 and T = Delta/3. Measured 2.6e-14 to 9.4e-14 of the
    resolvent and 8e-15 Delta, at keep 100 and 300."""
    Delta = 0.1
    kw = dict(n=14, Delta=Delta, keep=100, T=T, stop_gap=0.2, check=False,
              dos=lambda x: 1.0 + 0.6*x, z=0.3)
    if model == "level":
        f = nrgpairing.routeb_anderson_poles
        kw.update(eps_d=-0.15, Ud=0.6, Gamma=0.05, q=0.3)
    else:
        f = nrgpairing.routeb_poles
        kw.update(ns=1 if model == "spin" else 2, JK=0.3, Js=0.2, U=0.2,
                  potential=0.1)
    _, _, ia = f(su2=False, **kw)
    _, _, ib = f(**kw)
    assert ia["result"].su2 is False and ib["result"].su2 is True
    zs = np.linspace(-2.5, 2.5, 301) + 0.02j
    for s in ("up", "dn"):
        ga = resolvent(*ia["by_spin"][s], zs=zs)
        gb = resolvent(*ib["by_spin"][s], zs=zs)
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert ib["E_sub"] == pytest.approx(ia["E_sub"], abs=1e-12*Delta)
    assert ib["certificate"]["drift"] == pytest.approx(
        ia["certificate"]["drift"], abs=1e-12)


def test_a_curve_on_multiplets_is_the_abelian_curve():
    """pairing_spectrum on the asymmetric band with potential takes Route
    B, on multiplets by default: its curve at T = Delta/3 (dI/dV through
    the Fermi function of the tip, two twists, keep 300) is that of the
    abelian labels (measured 6.6e-15 of the peak, 3e-14 at T = 0)."""
    Delta = 0.1
    es = np.linspace(-0.3, 0.3, 241)
    kw = dict(ns=1, JK=0.3, U=0.2, Delta=Delta, keep=300, nz=2, T=Delta/3,
              dos=lambda x: 1.0 + 0.6*x, potential=0.1, info=True,
              keep_check=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, A, ia = nrgpairing.pairing_spectrum(es, su2=False, **kw)
        _, B, ib = nrgpairing.pairing_spectrum(es, **kw)
    assert ia["route"] == ib["route"] == "B"
    assert np.max(np.abs(A - B)) < 1e-12*np.max(np.abs(A))


def _own_pairing_level(eps_d, Ud, tD, D0, Dd, eps0, lam, omega, spin):
    """The start shell of an Anderson level with its own pairing Dd that
    hops tD onto Wilson site 0, which carries eps0 and the pairing D0,
    with the spinor vertices X_s = c^dag_s + lam s c_{-s} on the level
    (d) and on site 0 (f), whose cross term is odd in the pairing."""
    from dmrgpy import nrgsu2
    from dmrgpy.nrgthermo import _NLOC, _S2LOC, _shifted
    cl = nrgspectral._local_site()
    P4, I4 = np.diag([1.0, -1.0, -1.0, 1.0]), np.eye(4)
    d = {s: np.kron(cl[s], I4) for s in (1, -1)}
    f = {s: np.kron(P4, cl[s]) for s in (1, -1)}
    nu, nd = d[1].T @ d[1], d[-1].T @ d[-1]
    H = eps_d*(nu + nd) + Ud*(nu @ nd)
    H = H + eps0*(f[1].T @ f[1] + f[-1].T @ f[-1])
    for s in (1, -1):
        h = d[s].T @ f[s]
        H = H + tD*(h + h.T)
    pf, pd = f[1].T @ f[-1].T, d[1].T @ d[-1].T
    H = H + D0*(pf + pf.T) + Dd*(pd + pd.T)
    ops = {"d_up": d[1].T + lam*d[-1], "d_dn": d[-1].T - lam*d[1],
           "f_up": f[1].T + lam*f[-1], "f_dn": f[-1].T - lam*f[1]}
    shift = {k: (1, 1 if k.endswith("up") else -1) for k in ops}
    labels = [_shifted((_NLOC[a], _S2LOC[a]), (_NLOC[b], _S2LOC[b]), 2)
              for a in range(4) for b in range(4)]
    if spin:
        Sp = d[1].T @ d[-1] + f[1].T @ f[-1]
        return nrgsu2._dense_spin_shell(H, labels, f, ops, shift, Sp, omega,
                                        dict(B=0.0), mod=2)
    return nrgspectral._shell_from_dense(H, labels, f, ops, shift, omega,
                                         info=dict(B=0.0), mod=2)


def _own_pairing_dense(eps_d, Ud, tD, Dd, eps, t, dels, lam):
    """The same model as a dense matrix of the whole chain, with the
    pairing dels[k] on Wilson site k."""
    L = len(eps)
    c = modes(2 + 2*L)
    du, dd, fu, fd = c[0], c[1], c[2::2], c[3::2]
    nu, nd = du.T @ du, dd.T @ dd
    H = eps_d*(nu + nd) + Ud*(nu @ nd)
    pd = du.T @ dd.T
    H = H + Dd*(pd + pd.T)
    for a, b in ((du, fu[0]), (dd, fd[0])):
        h = a.T @ b
        H = H + tD*(h + h.T)
    for k in range(L):
        H = H + eps[k]*(fu[k].T @ fu[k] + fd[k].T @ fd[k])
        pr = fu[k].T @ fd[k].T
        H = H + dels[k]*(pr + pr.T)
    for k in range(L - 1):
        for g in (fu, fd):
            h = g[k].T @ g[k+1]
            H = H + t[k]*(h + h.T)
    ops = {"d_up": du.T + lam*dd, "d_dn": dd.T - lam*du,
           "f_up": fu[0].T + lam*fd[0], "f_dn": fd[0].T - lam*fu[0]}
    return H, ops


def _nonzero(w, W):
    """The poles of nonzero weight, which are all a resolvent needs."""
    w, W = np.asarray(w).ravel(), np.asarray(W).ravel()
    k = W != 0.0
    return w[k], W[k]


def _site_logz_per_site(eps, dels):
    """env_logz for a pairing that changes from site to site."""
    def logz(T):
        out = []
        for e, D in zip(eps, dels):
            lev = np.concatenate([np.linalg.eigvalsh(
                np.array([[0.0, D], [D, 2.0*e]])), [e, e]])
            m = np.min(lev)
            out.append(-m/T + np.log(np.sum(np.exp(-(lev - m)/T))))
        return np.array(out)
    return logz


@pytest.mark.parametrize("T", [0.0, 0.05])
@pytest.mark.parametrize("spin", [False, True])
def test_a_pairing_that_changes_sign_against_dense_ed(T, spin):
    """The sign of the pairing of the step is a gauge only when it is the
    same everywhere and no vertex mixes particle and hole. Here the level
    has its own pairing, the pairing of the chain changes from site to
    site and changes sign, and the vertices c^dag_s + lam s c_{-s} have a
    cross term odd in the pairing (a global flip moves them by about
    0.8). Untruncated, on an asymmetric band, at T = 0 and T > 0, on
    abelian labels and on multiplets, against a dense H: measured 1.2e-13
    to 1.7e-13 of the resolvent. With the pairing of the step negated the
    result is about 1 off."""
    from dmrgpy import nrgsu2
    eps, t = wilsonchain.wilson_chain(4, Lambda=4.0, band=(-1.0, 1.0),
                                      dos=lambda e: 1.0 + 0.6*e, z=0.3)
    eps_d, Ud, tD, Dd, lam, D0 = -0.2, 0.7, 0.25, 0.09, 0.6, 0.12
    delta = np.array([0.15, -0.08, 0.11])
    H, ops = _own_pairing_dense(eps_d, Ud, tD, Dd, eps, t,
                                np.concatenate([[D0], delta]), lam)
    E, V = np.linalg.eigh(H)
    st = _own_pairing_level(eps_d, Ud, tD, D0, Dd, eps[0], lam,
                            2.0*abs(t[0]), spin)
    route = nrgsu2.spectral_poles if spin else nrgspectral.spectral_poles

    def worst(r):
        p = thermal_weights(E, T, nrgspectral.DEG_TOL*r.omega_n[-1])
        out = 0.0
        for name, O in ops.items():
            gb = resolvent(*_nonzero(*lehmann(E, V, p, O)), zs=ZS[::6])
            ga = resolvent(*_nonzero(*r.by_operator[name]), zs=ZS[::6])
            out = max(out, np.max(np.abs(ga - gb))/np.max(np.abs(gb)))
        return out
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = route(st, eps[1:], t, keep=None, T=T, bins_per_decade=None,
                  delta=delta, env_logz=_site_logz_per_site(eps[1:], delta))
        bad = route(st, eps[1:], t, keep=None, T=T, bins_per_decade=None,
                    delta=-delta,
                    env_logz=_site_logz_per_site(eps[1:], -delta))
    assert worst(r) < 1e-11
    assert worst(bad) > 1e-2


def test_the_recorded_lambda_of_a_short_hand_lead_moves_nothing():
    """A lead given by hand sets the scale of the start shell from the
    Lambda its builder records, which is any number there. On a 3-site
    lead the curve, the subgap energy and every check are the same at
    Lambda 2 and 8: the drift and the kept window read shells 1 and up
    only (before, the drift was 0.076 at Lambda 2 and 0.017 at 8)."""
    from dmrgpy import ysr
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0),
                                      dos=lambda e: 1.0 + 0.6*e, z=0.2)
    es = np.linspace(-0.4, 0.4, 81)
    out = {}
    for Lam in (2.0, 8.0):
        fc = ysr.spin_chain_on_metal(2, 3, site=[1], Js=0.2, JK=0.4,
                                     Delta=0.15, Lambda=Lam,
                                     wilson=(eps, t),
                                     itensor_version="python")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out[Lam] = ysr.get_stm_spectrum(fc, es, submode="NRG", U=0.3,
                                            keep=None, stop_gap=0.01,
                                            keep_check=False,
                                            return_poles=True)
    (_, A2, i2), (_, A8, i8) = out[2.0], out[8.0]
    assert np.max(np.abs(A2 - A8)) <= 1e-12*np.max(np.abs(A2))
    assert i2["E_sub"] == pytest.approx(i8["E_sub"], abs=1e-14)
    c2, c8 = i2["certificate"], i8["certificate"]
    for key in c2:
        a, b = c2[key], c8[key]
        if isinstance(a, float) and isinstance(b, float):
            assert a == pytest.approx(b, rel=1e-9, abs=1e-14), key
        else:
            assert a == b, key
