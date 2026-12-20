"""Tests of the cluster NRG with two baths, two independent Wilson chains
coupled to two orbitals (or combinations) of the cluster (nrgspectral:
fermion_impurity_shell with v2 or F as a pair, impurity_poles with Gamma
a pair; docs/new_methods/impurity_cluster_nrg/README.md, section "Two
baths"). The references are block diagonalizations of the cluster with
both chains, built here with their own Jordan-Wigner operators in the
order cluster, chain A, chain B, so they share neither the labels nor
the interleaved order of the iteration; and the exact limits of one
orbital on both baths and of a bath with Gamma = 0."""

import numpy as np
import pytest
import scipy.sparse as sp

from dmrgpy import nrgspectral, wilsonchain
from test_impurity_cluster_nrg import (CLUSTERS, anderson_level, cluster_h,
                                       modes, resolvent)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def sparse_modes(nm):
    """Jordan-Wigner annihilation operators of nm modes, sparse."""
    Z = sp.csr_matrix(np.diag([1.0, -1.0]))
    a = sp.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))
    one = sp.identity(2, format="csr")
    out = []
    for j in range(nm):
        m = sp.identity(1, format="csr")
        for o in [Z]*j + [a] + [one]*(nm - j - 1):
            m = sp.kron(m, o, format="csr")
        out.append(m)
    return out


def two_bath_reference(model, vs, chains, tDs, tips, mu, T, tol):
    """Poles of a^dag_{u up} of every tip u (weights over the orbitals),
    on the cluster with d_k = sum_i vs[k]_i c_i hopping tDs[k] onto the
    first site of chain k = (eps, t), diagonalized in blocks of
    (N_up, N_dn)."""
    no = len(model["e"])
    nm = 2*no + sum(2*len(eps) for eps, t in chains)
    c = sparse_modes(nm)
    cu, cd = c[0:2*no:2], c[1:2*no:2]
    H = cluster_h(cu, cd, mu=mu, **model)
    off = 2*no
    for (eps, t), v, tD in zip(chains, vs, tDs):
        fu, fd = c[off:off+2*len(eps):2], c[off+1:off+2*len(eps):2]
        off += 2*len(eps)
        for cc, ff in ((cu, fu), (cd, fd)):
            d = sum(v[i]*cc[i] for i in range(no))
            h = d.T @ ff[0]
            H = H + tD*(h + h.T)
            for k in range(len(eps)):
                H = H + eps[k]*(ff[k].T @ ff[k])
            for k in range(len(eps) - 1):
                h = ff[k].T @ ff[k+1]
                H = H + t[k]*(h + h.T)
    H = sp.csr_matrix(H)
    x = np.arange(2**nm)
    bits = (x[:, None] >> np.arange(nm)[::-1][None, :]) & 1
    nup, ndn = bits[:, 0::2].sum(1), bits[:, 1::2].sum(1)
    idx = {lab: np.where((nup == lab[0]) & (ndn == lab[1]))[0]
           for lab in set(zip(nup.tolist(), ndn.tolist()))}
    E, V = {}, {}
    for lab, ix in idx.items():
        E[lab], V[lab] = np.linalg.eigh(H[ix][:, ix].toarray())
    e0 = min(e[0] for e in E.values())
    p = {lab: (np.exp(-(e - e0)/T) if T > 0 else (e - e0 <= tol)*1.0)
         for lab, e in E.items()}
    Z = sum(np.sum(q) for q in p.values())
    out = {}
    for name, w in tips.items():
        A = sum(w[i]*cu[i] for i in range(no)).T.tocsr()
        ws, Ws = [], []
        for lab, ix in idx.items():
            up = (lab[0] + 1, lab[1])
            if up not in idx:
                continue
            M = V[up].T @ (A[idx[up]][:, ix] @ V[lab])
            ws.append((E[up][:, None] - E[lab][None, :]).ravel())
            Ws.append((M*M*(p[up][:, None] + p[lab][None, :])/Z).ravel())
        out[name + "_up"] = (np.concatenate(ws), np.concatenate(Ws))
    return out


def two_bath_shell(model, vA, vB, tips, mu):
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], **model)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=vA,
                                                 v2=vB, tips=tips)
    return nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)


def weights(u, no):
    return np.eye(no)[u] if np.ndim(u) == 0 else np.asarray(u, dtype=float)


@pytest.mark.parametrize("name,vA,vB,T", [
    ("dimer", [1.0, 0.0], [0.0, 1.0], 0.0),
    ("dimer", [0.6, 0.8], [0.0, 1.0], 0.03),
    ("trimer", [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.02)])
def test_two_baths_against_block_ed(name, vA, vB, T):
    """Two Wilson chains of two sites each, with different twists z and
    different Gamma, on two orbitals (or a combination) of a Hubbard
    cluster with a pair hopping and a Hund exchange, untruncated, at
    mu != 0: the site A1 hops to A0 across B0 and B1 to B0 across A1, so
    this checks the fermion signs of the interleaved chains (measured
    1.2e-12 to 3.6e-12 on the dimer, 4.5e-13 on the middle orbital of the
    trimer; a swap of the two chains moves the dimer by 8e-2)."""
    model = CLUSTERS[name]
    no = len(model["e"])
    chains = [wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0), z=z,
                                       mesh="zp") for z in (0.2, 0.7)]
    tDs = [nrgspectral.bath_hopping(g, D=1.0, mesh="zp") for g in (0.05, 0.03)]
    tips = {"o%d" % i: i for i in range(no)} if no == 2 else {"o1": 1}
    start = two_bath_shell(model, vA, vB, tips, mu=0.12)
    assert start.channels == 2
    eps = np.ravel(np.column_stack([chains[0][0], chains[1][0]]))
    hops = np.concatenate([tDs, np.ravel(np.column_stack([chains[0][1],
                                                          chains[1][1]]))])
    r = nrgspectral.spectral_poles(start, eps, hops, keep=None, T=T,
                                   bins_per_decade=None)
    ref = two_bath_reference(model, [weights(vA, no), weights(vB, no)],
                             chains, tDs,
                             {k: weights(u, no) for k, u in tips.items()},
                             0.12, T, nrgspectral.DEG_TOL*abs(hops[-1]))
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
        assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)
    assert r.trace == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("T", [0.0, 0.04])
def test_two_baths_through_impurity_poles(T):
    """The public route: dense_cluster_blocks(v2=) gives the pair of
    blocks and the tips d and d2, impurity_poles takes Gamma as a pair
    and the same Wilson chain for both baths, here one site each on the
    two ends of the trimer, against the block diagonalization."""
    model = CLUSTERS["trimer"]
    eps, t = wilsonchain.wilson_chain(1, Lambda=2.0, band=(-1.0, 1.0),
                                      z=0.4, mesh="zp")
    Gamma = (0.05, 0.02)
    c = modes(6)
    H = cluster_h(c[0::2], c[1::2], **model)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=0,
                                                 v2=2)
    assert sorted(ops) == ["d2_up", "d_up"]
    start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=0.12)
    r = nrgspectral.impurity_poles(start, Gamma, n=1, D=1.0, keep=None, T=T,
                                   wilson=(eps, t), bins_per_decade=None)
    assert r.channels == 2 and len(r.tD) == 2
    tDs = [nrgspectral.bath_hopping(g, D=1.0, mesh="zp") for g in Gamma]
    ref = two_bath_reference(model, [np.eye(3)[0], np.eye(3)[2]],
                             [(eps, t), (eps, t)], tDs,
                             {"d": np.eye(3)[0], "d2": np.eye(3)[2]}, 0.12, T,
                             nrgspectral.DEG_TOL*abs(tDs[1]))
    for key, (w, W) in ref.items():
        assert np.max(np.abs(resolvent(*r.by_operator[key])
                             - resolvent(w, W))) < 1e-10


@pytest.mark.parametrize("T", [0.0, 0.05])
def test_one_orbital_on_both_baths_is_one_bath(T):
    """Exact limits at keep=None, on one Anderson level. With d on both
    identical chains, the combination (tD1 f_A + tD2 f_B)/tD of the two
    chains couples with tD^2 = tD1^2 + tD2^2 and the other one is free,
    so A(w) is that of one bath with Gamma1 + Gamma2 (measured 4.5e-13 of
    a resolvent of 40). With Gamma2 = 0 the second chain is free, and
    A(w) is that of one bath with Gamma1 (1.8e-12 of 19). F by orbital
    with v and v2 gives the same shell."""
    U, G1, G2 = 0.5, 0.03, 0.02
    E, F = anderson_level(-U/2, U)
    one = nrgspectral.fermion_impurity_shell(E, F)
    two = nrgspectral.fermion_impurity_shell(E, (F, F))
    orb = nrgspectral.fermion_impurity_shell(E, {"d": F}, v={"d": 1.0},
                                             v2={"d": 1.0}, tips=["d"])
    eps, t = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0),
                                      z=0.3, mesh="zp")
    kw = dict(n=2, D=1.0, keep=None, T=T, wilson=(eps, t),
              bins_per_decade=None)
    for g1, g2 in ((G1, G2), (G1, 0.0)):
        ref = nrgspectral.impurity_poles(one, g1 + g2, **kw)
        R = resolvent(*ref.by_operator["d_up"])
        for start in (two, orb):
            r = nrgspectral.impurity_poles(start, (g1, g2), **kw)
            assert np.max(np.abs(resolvent(*r.by_operator["d_up"]) - R)) \
                < 1e-11
            assert r.total == pytest.approx(r.sum_rule, abs=1e-12)


@pytest.mark.parametrize("T", [0.0, 0.5])
def test_two_baths_truncated_tail_equals_short_chain(T):
    """Truncation with two baths: the dimer with two coupled sites on each
    chain and two more pairs with t = 0. Each pair of sites is one step,
    cut after its second site; keep 300 cuts from the last coupled step
    on, where every discarded state is an exact eigenstate, so the result
    is the untruncated one of the short chains. At T > 0 this checks the
    weights 4^(N-n) of the discarded states, counted per site, and the
    backward pass across the uncut shells inside each step."""
    model = CLUSTERS["dimer"]
    eps, t = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0),
                                      z=0.1, mesh="zp")
    eps4, t4 = np.concatenate([eps, np.zeros(2)]), np.concatenate([t, [0.0]*2])
    start = two_bath_shell(model, [1.0, 0.0], [0.0, 1.0],
                           {"o0": 0, "o1": 1}, mu=0.05)
    kw = dict(D=1.0, T=T, bins_per_decade=None)
    r2 = nrgspectral.impurity_poles(start, (0.05, 0.03), n=2, keep=None,
                                    wilson=(eps, t), **kw)
    r4 = nrgspectral.impurity_poles(start, (0.05, 0.03), n=4, keep=300,
                                    wilson=(eps4, t4), **kw)
    assert r4.nkept[-1] < 16*r4.nkept[-3] # the steps after the coupled ones cut
    assert np.max(np.abs(resolvent(r2.omega, r2.weight)
                         - resolvent(r4.omega, r4.weight))) < 1e-11
    assert r4.total == pytest.approx(r4.sum_rule, abs=1e-12)
    assert r4.trace == pytest.approx(1.0, abs=1e-12)
    if T > 0:
        assert np.sum(r4.discarded_weight[:-1]) > 0.1


def test_two_baths_sum_rule_on_a_long_chain():
    """On real Wilson chains at a small keep the weights still add up to
    the sum rule, 1 per operator, to roundoff: the complete basis of the
    discarded states holds with steps of two sites."""
    start = two_bath_shell(CLUSTERS["dimer"], [1.0, 0.0], [0.0, 1.0],
                           {"o0": 0, "o1": 1}, mu=0.05)
    r = nrgspectral.impurity_poles(start, (0.05, 0.05), n=8, D=1.0, keep=80,
                                   Lambda=4.0)
    assert r.sum_rule == pytest.approx(2.0, abs=1e-12)
    assert r.total == pytest.approx(r.sum_rule, abs=1e-11)
    assert r.trace == pytest.approx(1.0, abs=1e-12)


def test_two_baths_stop_after_a_pair():
    """stop_omega with two chains of different twists, where the scale of
    an A site falls below stop_omega before that of the B site after it.
    The stop is read after a pair only, so the run ends after a later B
    site, and the mesh of the binned lean store (_last_omega, the rule of
    iterate replayed on t) follows it: the poles are those of the full
    store and of the two chains cut at that pair with no stop."""
    start = two_bath_shell(CLUSTERS["dimer"], [1.0, 0.0], [0.0, 1.0],
                           {"o0": 0, "o1": 1}, mu=0.05)
    chA, chB = (wilsonchain.wilson_chain(8, Lambda=4.0, band=(-1.0, 1.0),
                                         z=z, mesh="zp") for z in (0.7, 0.2))
    k = 5
    assert abs(chA[1][k]) < abs(chB[1][k]) # A falls first at the pair k
    eps = np.ravel(np.column_stack([chA[0], chB[0]]))
    hops = np.concatenate([[0.3, 0.2], np.ravel(np.column_stack(
        [chA[1], chB[1]]))])
    stop = np.sqrt(abs(chA[1][k]*chB[1][k]))
    kw = dict(keep=80, T=0.1, stop_omega=stop) # T above omega_N: the mesh
    # is set by the last omega
    r = {s: nrgspectral.spectral_poles(start, eps, hops, store=s, **kw)
         for s in ("full", "lean")}
    m = r["lean"].nshells - 1 # the sites added
    assert m % 2 == 0 and m == 2*k + 6 # after B of the pair k + 1
    short = nrgspectral.spectral_poles(start, eps[:m], hops[:m], keep=80,
                                       T=0.1)
    for name in ("o0_up", "o1_up"):
        om0, w0 = r["full"].by_operator[name]
        top = np.max(np.abs(w0))
        for x in (r["lean"], short):
            om1, w1 = x.by_operator[name]
            assert np.array_equal(om0, om1)
            assert np.max(np.abs(w1 - w0)) < 1e-12*top


@pytest.mark.parametrize("adaptive", ["auto", False])
def test_friedel_sum_rule_with_two_baths(adaptive):
    """The symmetric Anderson level on both baths at T = 0, truncated: the
    unitary limit pi (Gamma1 + Gamma2) A(0) = 1, and the curve of one bath
    with Gamma1 + Gamma2 at the same keep (measured 1.0063 and 6.4e-3 of
    the peak at keep 600; 1.39 and 0.81 at keep 150 and 300, where the
    free combination of the two chains takes most of the kept states;
    1.0024 and 6.0e-3 at keep 600 with the default adaptive kernel)."""
    U, G1, G2 = 0.5, 0.03, 0.02
    E, F = anderson_level(-U/2, U)
    es = np.array([-0.3, -0.1, -0.03, -0.01, 0.0, 0.01, 0.03, 0.1, 0.3])
    kw = dict(T=0.0, nz=2, b=0.6, n=30, Lambda=4.0, D=1.0, keep=600,
              spin_factor=1.0, adaptive=adaptive)
    _, A1, _ = nrgspectral.impurity_didv(
        es, nrgspectral.fermion_impurity_shell(E, F), G1 + G2, **kw)
    _, A2, info = nrgspectral.impurity_didv(
        es, nrgspectral.fermion_impurity_shell(E, (F, F)), (G1, G2), **kw)
    a1, a2 = A1["d_up"], A2["d_up"]
    assert np.pi*(G1 + G2)*a2[4] == pytest.approx(1.0, abs=0.03)
    assert np.max(np.abs(a2 - a1)) < 0.03*np.max(a1)
    assert info["share"] == pytest.approx(1.0, abs=1e-10)


def test_two_bath_refusals():
    """What two baths do not support is refused before any work: Gamma
    that does not match the number of baths, an odd number of sites, the
    stop rule of the fixed point and a device."""
    E, F = anderson_level(-0.25, 0.5)
    one = nrgspectral.fermion_impurity_shell(E, F)
    two = nrgspectral.fermion_impurity_shell(E, (F, F))
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(two, 0.05, n=4)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(one, (0.03, 0.02), n=4)
    with pytest.raises(ValueError):
        nrgspectral.spectral_poles(two, [0.0]*3, [0.1]*3)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(two, (0.03, 0.02), n=4, stop_tol=0.05)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(two, (0.03, 0.02), n=4, device="torch:cpu")
