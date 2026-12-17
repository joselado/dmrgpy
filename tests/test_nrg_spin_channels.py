"""Tests of the spin impurity with K = 1 or 2 Kondo channels in the NRG
(nrgspectral: channel_spin_shell, tunneling_tips, channel_poles,
channel_thermo; docs/new_methods/impurity_cluster_nrg/README.md, section
"A spin impurity with two channels"). The references are the present
one-channel spin route (cluster_shell, chain_poles, nrgthermo.kondo_nrg),
a block diagonalization of the impurity with both chains built here with
its own operators, and the fixed points of the two-channel Kondo model."""

import numpy as np
import pytest
import scipy.sparse as sp

from dmrgpy import nrgspectral, nrgthermo, wilsonchain
from test_impurity_cluster_nrg import resolvent
from test_impurity_cluster_nrg_two_bath import sparse_modes

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

SZ, SP = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
SZ1 = np.diag([1.0, 0.0, -1.0])
SP1 = np.sqrt(2.0)*np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0],
                             [0.0, 0.0, 0.0]])


def same_shell(a, b):
    """Two StartShells hold the same arrays, bit for bit."""
    ok = a.E.keys() == b.E.keys() and all(np.array_equal(a.E[k], b.E[k])
                                          for k in a.E)
    for s in (1, -1):
        ok &= a.F[s].keys() == b.F[s].keys()
        ok &= all(np.array_equal(a.F[s][k], b.F[s][k]) for k in a.F[s])
    for name in a.ops:
        ok &= a.shift[name] == b.shift[name]
        ok &= a.ops[name].keys() == b.ops[name].keys()
        ok &= all(np.array_equal(a.ops[name][k], b.ops[name][k])
                  for k in a.ops[name])
        ok &= all(np.array_equal(a.anti[name][k], b.anti[name][k])
                  for k in a.anti[name])
    return ok


@pytest.mark.parametrize("ns,site,U", [(1, 0, 0.0), (3, 1, -0.2)])
def test_one_channel_is_the_spin_route(ns, site, U):
    """K = 1 with the tip of tunneling_tips(U, 1) is cluster_shell bit for
    bit, and channel_poles is chain_poles bit for bit."""
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(ns, 0.5, 0.01)
    spin = (Sz[site], Sp[site])
    a = nrgspectral.cluster_shell(Hc, s2, *spin, JK=0.2, U=U, eps0=0.03,
                                  omega=0.7)
    b = nrgspectral.channel_spin_shell(
        Hc, s2, [spin], 0.2, eps0=0.03, omega=0.7,
        tips=nrgspectral.tunneling_tips(U, 1.0, *spin))
    assert b.F2 is None and same_shell(a, b)
    r1 = nrgspectral.chain_poles(ns=ns, n=8, site=site, Js=0.5, JK=0.2, U=U,
                                 B=0.01, keep=60, T=0.01)
    r2 = nrgspectral.channel_poles(
        Hc, s2, [spin], 0.2, n=8, keep=60, T=0.01,
        tips=nrgspectral.tunneling_tips(U, 1.0, *spin))
    for name in r1.by_operator:
        for j in (0, 1):
            assert np.array_equal(r1.by_operator[name][j],
                                  r2.by_operator[name][j])


def test_one_channel_thermodynamics_is_kondo_nrg():
    """channel_thermo with K = 1 on a spin 1/2 gives the S_imp and
    T chi_imp of nrgthermo.kondo_nrg (measured 1.5e-14 and 3e-15)."""
    th = nrgspectral.channel_thermo(np.zeros((2, 2)), [1, -1], [(SZ, SP)],
                                    0.3, n=20, keep=200)
    kn = nrgthermo.kondo_nrg(20, J=0.3, keep=200)
    assert np.max(np.abs(th["S_imp"] - kn.S_imp)) < 1e-12
    assert np.max(np.abs(th["Tchi_imp"] - kn.Tchi_imp)) < 1e-12


def spin_reference(Hc, s2, spins, J, chains, tips, T, tol):
    """Poles of each tip {name: [(a, s, M)]} on the impurity Hc (spins, no
    charge) with the Kondo terms J_a S_a.s_{a,0} and the chains (eps, t),
    the modes in the order A0, A1, ..., B0, B1, ..., diagonalized in
    blocks of (N, 2Sz)."""
    m = Hc.shape[0]
    nsite = [len(e) for e, _ in chains]
    nm = 2*sum(nsite)
    c = sparse_modes(nm)
    If = sp.identity(2**nm, format="csr")
    H = sp.kron(sp.csr_matrix(Hc), If, format="csr")
    first, off = [], 0
    for (eps, t), a in zip(chains, range(len(chains))):
        fu, fd = c[off:off+2*nsite[a]:2], c[off+1:off+2*nsite[a]:2]
        first.append({1: fu[0], -1: fd[0]})
        off += 2*nsite[a]
        h = 0*If
        for k in range(nsite[a]):
            h = h + eps[k]*(fu[k].T @ fu[k] + fd[k].T @ fd[k])
        for k in range(nsite[a] - 1):
            x = fu[k].T @ fu[k+1] + fd[k].T @ fd[k+1]
            h = h + t[k]*(x + x.T)
        sz = 0.5*(fu[0].T @ fu[0] - fd[0].T @ fd[0])
        spl = fu[0].T @ fd[0]
        Sz, Sp = (sp.csr_matrix(x) for x in spins[a])
        H = H + sp.kron(sp.identity(m), h)
        H = H + J[a]*(sp.kron(Sz, sz) + 0.5*(sp.kron(Sp, spl.T)
                                             + sp.kron(Sp.T, spl)))
    H = sp.csr_matrix(H)
    x = np.arange(2**nm)
    bits = (x[:, None] >> np.arange(nm)[::-1][None, :]) & 1
    nf = bits.sum(1)
    sf = bits[:, 0::2].sum(1) - bits[:, 1::2].sum(1)
    N = np.repeat(np.zeros(m, dtype=int), 2**nm) + np.tile(nf, m)
    S2 = np.repeat(np.asarray(s2), 2**nm) + np.tile(sf, m)
    idx = {lab: np.where((N == lab[0]) & (S2 == lab[1]))[0]
           for lab in set(zip(N.tolist(), S2.tolist()))}
    E, V = {}, {}
    for lab, ix in idx.items():
        E[lab], V[lab] = np.linalg.eigh(H[ix][:, ix].toarray())
    e0 = min(e[0] for e in E.values())
    p = {lab: (np.exp(-(e - e0)/T) if T > 0 else (e - e0 <= tol)*1.0)
         for lab, e in E.items()}
    Z = sum(np.sum(q) for q in p.values())
    out = {}
    for name, terms in tips.items():
        A = sum(sp.kron(sp.csr_matrix(M), first[a][s].T)
                for a, s, M in terms).tocsr()
        ws, Ws = [], []
        for lab, ix in idx.items():
            for up in idx:
                if up[0] != lab[0] + 1:
                    continue
                Mx = A[idx[up]][:, ix]
                if Mx.nnz == 0:
                    continue
                Mx = V[up].T @ (Mx @ V[lab])
                ws.append((E[up][:, None] - E[lab][None, :]).ravel())
                Ws.append((Mx*Mx*(p[up][:, None] + p[lab][None, :])
                           / Z).ravel())
        out[name] = (np.concatenate(ws), np.concatenate(Ws))
    return out


@pytest.mark.parametrize("T", [0.0, 0.03])
def test_two_channels_against_block_ed(T):
    """Three spins 1/2 with a Heisenberg exchange and a field, the end
    spins Kondo coupled to two Wilson chains of two sites with different
    twists and couplings, and the tip on the middle spin, which has no
    bath of its own: X^dag of tunneling_tips with u_a and b_a per channel,
    and an operator of a general M on both channels. Untruncated, against
    the block diagonalization with the modes of chain A before those of
    chain B, while the NRG adds them interleaved."""
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(3, 0.4, 0.02)
    spins = [(Sz[0], Sp[0]), (Sz[2], Sp[2])]
    J = [0.35, 0.25]
    chains = [wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0), z=z,
                                       mesh="mean") for z in (0.2, 0.7)]
    tips = nrgspectral.tunneling_tips([0.3, -0.2], [1.0, 0.7], Sz[1], Sp[1])
    tips["g"] = [(0, 1, Sz[0] @ Sz[2] + 0.1*np.eye(8)), (1, -1, Sp[1])]
    r = nrgspectral.channel_poles(Hc, s2, spins, J, tips=tips, n=2,
                                  wilson=chains, keep=None, T=T,
                                  bins_per_decade=None)
    ref = spin_reference(Hc, s2, spins, J, chains, tips, T,
                         nrgspectral.DEG_TOL*abs(chains[1][1][-1]))
    for name, (w, W) in ref.items():
        om, wt = r.by_operator[name]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
    assert r.total == pytest.approx(r.sum_rule, abs=1e-12)


def thermo(Hc, labels, spins, J, n):
    """The even-odd average of S_imp (nrgthermo.even_odd_average) on two
    channels at Lambda = 8 and beta_bar = 1.5, keep 300. At Lambda = 4
    and beta_bar = 0.75 the keep 300 of a step of two sites misses so
    many states that a free spin came out at S_imp = 0.45 for ln 2; here
    it is ln 2 to 3 digits."""
    th = nrgspectral.channel_thermo(Hc, labels, spins, J, n=n, keep=300,
                                    Lambda=8.0, beta_bar=1.5)
    return nrgthermo.even_odd_average(th["T"], th["S_imp"])[1]


def test_two_channel_kondo_entropy():
    """A spin 1/2 with equal couplings to two channels has the residual
    entropy ln sqrt 2 of the two-channel Kondo fixed point (measured
    0.350 at keep 300 and at keep 600, for 0.3466). A spin 1 with two
    equal channels is screened, S_imp -> 0 (a Fermi liquid). A small
    asymmetry, J2 = 0.995 J1, follows the two-channel curve on its way
    to ln sqrt 2 (0.375 against 0.377 at T = 3e-5) and then flows to
    the screened fixed point of one channel (below 1e-3 under
    T = 1e-8)."""
    ck = thermo(np.zeros((2, 2)), [1, -1], [(SZ, SP)]*2, [0.4, 0.4], 24)
    assert ck[-1] == pytest.approx(0.5*np.log(2.0), abs=0.01)
    s1 = thermo(np.zeros((3, 3)), [2, 0, -2], [(SZ1, SP1)]*2, [0.4, 0.4], 24)
    assert abs(s1[-1]) < 0.005 and s1[0] > 0.9 # ln 3 at the top
    asym = thermo(np.zeros((2, 2)), [1, -1], [(SZ, SP)]*2, [0.4, 0.398], 24)
    assert abs(asym[9] - ck[9]) < 0.01 # N = 10, T = 3e-5
    assert abs(asym[-1]) < 0.005


def test_spin_one_on_two_channels_depletes_the_bath_site():
    """At T = 0 the local density of states of the first site of a
    channel is rho (1 - pi rho T(0)): zero at the unitary limit of a
    screened spin 1 on two equal channels (measured below 2e-6 of the
    free value), against the free value of one channel at the same
    broadening."""
    es = np.array([1e-9, 1e-8])
    kw = dict(n=22, Lambda=8.0, keep=200)
    free = nrgspectral.channel_poles(np.zeros((2, 2)), [1, -1], [(SZ, SP)],
                                     0.0, **kw)
    r = nrgspectral.channel_poles(np.zeros((3, 3)), [2, 0, -2],
                                  [(SZ1, SP1)]*2, [0.4, 0.4], **kw)
    a0 = nrgspectral.curve(es, *free.by_operator["f0_up"], T=0.0,
                           omega_N=free.omega_n[-1], b=0.8)
    a = nrgspectral.curve(es, *r.by_operator["f0_up"], T=0.0,
                          omega_N=r.omega_n[-1], b=0.8)
    assert np.max(np.abs(a))/np.min(a0) < 1e-4
    assert r.total == pytest.approx(r.sum_rule, abs=1e-10)


def test_spin_channel_refusals():
    """A tip whose terms change (Q, 2Sz) differently, a matrix that
    changes the impurity charge, and three channels are refused before
    any diagonalization."""
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(2, 0.5, 0.0)
    spins = [(Sz[0], Sp[0]), (Sz[1], Sp[1])]
    with pytest.raises(ValueError):
        nrgspectral.channel_spin_shell(Hc, s2, spins, 0.3,
                                       tips={"x": [(0, 1, Sz[0]),
                                                   (1, 1, Sp[1])]})
    with pytest.raises(ValueError):
        nrgspectral.channel_spin_shell(np.zeros((2, 2)), [(0, 1), (1, 0)],
                                       [(SZ, SP)], 0.3,
                                       tips={"x": [(0, 1, SP.T @ SZ)]})
    with pytest.raises(ValueError):
        nrgspectral.channel_spin_shell(Hc, s2, spins*2, 0.3)


def test_two_channel_fixed_point_levels():
    """The lowest levels of the last step, over omega_N, are those of one
    fixed point for a spin 1/2 on two equal channels at J = 0.4 and at
    J = 0.3 (measured 1.6e-5 apart, a doublet, then 0.2109 four times and
    0.8898), and differ from the end point of J2 = 0.37 J1/0.4, the
    one-channel Fermi liquid (a fourfold ground level, then 0.9345)."""
    def levels(J):
        th = nrgspectral.channel_thermo(np.zeros((2, 2)), [1, -1],
                                        [(SZ, SP)]*2, J, n=26, keep=300,
                                        Lambda=8.0, beta_bar=1.5)
        return np.sort(np.concatenate(list(th["levels"].values())))[:16]
    a, b, c = levels([0.4, 0.4]), levels([0.3, 0.3]), levels([0.4, 0.37])
    assert np.max(np.abs(a - b)) < 1e-3
    assert np.max(np.abs(a - c)) > 0.1
