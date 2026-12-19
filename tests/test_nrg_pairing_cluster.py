"""Route A of the exact NRG with a gap (nrgpairing) for an Anderson level
and a bipartite cluster, against a dense diagonalization of the physical
model with the pairing written out: phase 3 of docs/nrg_pairing_plan.md,
step 2. The reference builds its own Jordan-Wigner operators and knows
nothing of the rotated frame."""

import numpy as np
import pytest
import scipy.sparse as sps

from dmrgpy import nrgpairing, nrgspectral, wilsonchain

ZS = np.linspace(-2.5, 2.5, 301) + 0.02j # on the scale of the chains


def annihilators(nm):
    """c_j of nm fermion modes, Jordan-Wigner, sparse."""
    Z = sps.diags([1.0, -1.0])
    a = sps.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))
    out = []
    for j in range(nm):
        m = sps.identity(1, format="csr")
        for o in [Z]*j + [a] + [sps.identity(2)]*(nm - j - 1):
            m = sps.kron(m, o, format="csr")
        out.append(m)
    return out


def number(c, i):
    return c[2*i].T @ c[2*i] + c[2*i+1].T @ c[2*i+1]


def hop(c, i, j):
    h = c[2*i].T @ c[2*j] + c[2*i+1].T @ c[2*j+1]
    return h + h.T


def pair(c, i):
    """f^dag_up f^dag_dn + h.c. of orbital i."""
    p = c[2*i].T @ c[2*i+1].T
    return p + p.T


def spin_dot(c, i, j):
    def s(k):
        u, d = c[2*k], c[2*k+1]
        return 0.5*(u.T @ u - d.T @ d), u.T @ d
    zi, pi = s(i)
    zj, pj = s(j)
    return zi @ zj + 0.5*(pi @ pj.T + pi.T @ pj)


def level(c, i, U, ed, B=0.0):
    """ed N + U n_up n_dn + (B/2)(n_up - n_dn) of orbital i."""
    u, d = c[2*i], c[2*i+1]
    return (ed*number(c, i) + U*(u.T @ u) @ (d.T @ d)
            + 0.5*B*(u.T @ u - d.T @ d))


def chain_terms(c, first, eps, t, Delta):
    """The Wilson chain on the orbitals first.. with the pairing."""
    H = 0
    for k in range(len(eps)):
        H = H + eps[k]*number(c, first + k) + Delta*pair(c, first + k)
    for k in range(len(t)):
        H = H + t[k]*hop(c, first + k, first + k + 1)
    return H


def exact(H, ops, T):
    """Eigenvalues and the poles of sum_ab (p_a + p_b)|<a|O|b>|^2 of every
    operator, and sum_O Tr[rho {O, O^dag}]."""
    E, V = np.linalg.eigh(H.toarray())
    if T > 0:
        p = np.exp(-(E - E[0])/T)
    else:
        p = (E - E[0] < 1e-9).astype(float)
        assert E[int(np.sum(p))] - E[0] > 1e-6
    p = p/np.sum(p)
    rho = (V*p) @ V.T
    poles, rule = {}, 0.0
    for name, O in ops.items():
        O = O.toarray()
        M = V.T @ O @ V
        poles[name] = ((E[:, None] - E[None, :]).ravel(),
                       (M*M*(p[:, None] + p[None, :])).ravel())
        rule += np.trace(rho @ (O @ O.T + O.T @ O))
    return E, poles, rule


def merged(w1, W1, w2, W2, tol=1e-9):
    """The weight and the first moment of two sets of poles on every
    cluster of their joint energies, so that degenerate poles compare in
    any order."""
    w = np.concatenate([w1, w2])
    order = np.argsort(w)
    cid = np.empty(len(w), dtype=int)
    cid[order] = np.cumsum(np.concatenate([[0], np.diff(w[order]) > tol]))
    m = cid.max() + 1
    out = []
    for i, ww, WW in ((cid[:len(w1)], w1, W1), (cid[len(w1):], w2, W2)):
        out.append(np.concatenate([np.bincount(i, weights=WW, minlength=m),
                                   np.bincount(i, weights=WW*ww,
                                               minlength=m)]))
    return out


def cluster_shell(no, terms, sublattice, v, tips, flip=True):
    """The start shell of a cluster of no orbitals with the Hamiltonian
    terms(c) in the rotated frame (dense_cluster_blocks, sublattice=)."""
    c = annihilators(2*no)
    E, F, ops = nrgspectral.dense_cluster_blocks(
        terms(c), c[0::2], c[1::2], v=v, tips=tips, sublattice=sublattice)
    return nrgspectral.fermion_impurity_shell(E, F, ops, flip=flip)


def check_against_ed(info, H, X, T):
    """The spectrum with the constant, the poles of each spin and the sum
    rule of a run of cluster_pairing_poles against the dense ones."""
    r = info["result"]
    E, poles, rule = exact(H, X, T)
    assert np.max(np.abs(np.sort(info["E0"][-1] + r.spectrum) - E)) < 1e-12
    for s in ("up", "dn"):
        a, b = merged(*info["by_spin"][s], *poles[s])
        assert np.max(np.abs(a - b)) < 1e-12
    assert info["sum_rule"] == pytest.approx(rule, abs=1e-12)
    assert info["total"] == pytest.approx(rule, abs=1e-12)


U, ED, TD, DELTA = 0.6, -0.3, 0.3, 0.15


@pytest.mark.parametrize("T,B,q", [(0.0, 0.0, 0.0), (0.05, 0.0, 0.0),
                                   (0.0, 0.03, 0.0), (0.0, 0.0, 0.4),
                                   (0.05, 0.02, -0.3)])
def test_anderson_level_against_physical_ed(T, B, q):
    """A symmetric Anderson level (ed = -U/2) on three Wilson sites with
    the gap, untruncated: the spectrum with the constant, the poles of
    d^dag_s + q f^dag_{0 s} for both spins and the sum rule are those of a
    dense diagonalization of the physical H, to 1e-12 (measured 4.4e-15).
    The level and site 0 have opposite signs, so the mirror of the vertex
    is the one at -q (taken at +q the poles were 0.23 off); with q the
    cluster is the level and site 0, and the chain goes on from site 1.
    B = 0 runs on spin multiplets, a field on the abelian labels."""
    n = 3
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    c = annihilators(2*(n + 1))
    H = (level(c, 0, U, ED, B) + TD*hop(c, 0, 1)
         + chain_terms(c, 1, eps, t, DELTA))
    X = {s: c[k].T + q*c[2 + k].T for s, k in (("up", 0), ("dn", 1))}
    if q == 0.0:
        start = cluster_shell(1, lambda c: level(c, 0, U, ED, B), [-1], 0,
                              None, flip=B == 0.0)
        _, _, info = nrgpairing.cluster_pairing_poles(
            start, DELTA, (eps, t), TD, keep=None, T=T)
    else:
        def head(c):
            return (level(c, 0, U, ED, B) + TD*hop(c, 0, 1)
                    + eps[0]*number(c, 1) + DELTA*pair(c, 1))
        start = cluster_shell(2, head, [-1, 1], 1, {"X": [1.0, q]},
                              flip=B == 0.0)
        _, _, info = nrgpairing.cluster_pairing_poles(
            start, DELTA, (eps[1:], t[1:]), t[0], keep=None, T=T)
    assert info["su2"] == (B == 0.0)
    check_against_ed(info, H, X, T)


@pytest.mark.parametrize("T", [0.0, 0.05])
def test_bipartite_cluster_against_physical_ed(T):
    """Two Hubbard orbitals at half filling, a on the sublattice +1 and b
    on -1, with a hopping and an exchange between them, b on three Wilson
    sites with the gap: the tips on a, on b and on a combination of both
    (whose mirror has the weights s_i w_i) are those of the dense
    diagonalization of the physical H, to 1e-12 (measured 3.4e-15). At
    B = 0 the run is on spin multiplets."""
    n, tab, J = 3, 0.25, 0.1
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.1)

    def cluster(c):
        return (level(c, 0, U, ED) + level(c, 1, U, ED) + tab*hop(c, 0, 1)
                + J*spin_dot(c, 0, 1))
    c = annihilators(2*(n + 2))
    H = cluster(c) + TD*hop(c, 1, 2) + chain_terms(c, 2, eps, t, DELTA)
    tips = {"a": [1.0, 0.0], "b": [0.0, 1.0], "ab": [0.6, 0.8]}
    start = cluster_shell(2, cluster, [1, -1], 1, tips)
    for name, w in tips.items():
        X = {s: w[0]*c[k].T + w[1]*c[2 + k].T for s, k in (("up", 0),
                                                          ("dn", 1))}
        _, _, info = nrgpairing.cluster_pairing_poles(
            start, DELTA, (eps, t), TD, tip=name, keep=None, T=T)
        check_against_ed(info, H, X, T)


@pytest.mark.parametrize("T", [0.0, 0.15])
def test_decoupled_tail_of_an_anderson_level(T):
    """Three coupled Wilson sites and three with t = 0, truncated after
    the last coupled site (keep 100 of its 256 states): the truncation
    acts on exact eigenstates of the head, so the result is the
    untruncated one of the three sites, which at T > 0 needs the
    staggered energies of the tail in the full density matrix (measured
    8.7e-16 of the largest resolvent, and 4.8e-2 with 4 states at zero
    energy per tail site, with 0.08 of the weight on discarded states)."""
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    start = cluster_shell(1, lambda c: level(c, 0, U, ED), [-1], 0, None)
    _, _, a = nrgpairing.cluster_pairing_poles(start, DELTA, (eps, t), TD,
                                               keep=None, T=T)
    _, _, b = nrgpairing.cluster_pairing_poles(
        start, DELTA, (np.zeros(6), np.concatenate([t, np.zeros(3)])), TD,
        keep=100, T=T)
    r = b["result"]
    assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
    if T > 0:
        assert np.sum(r.discarded_weight[:-1]) > 0.05
    for s in ("up", "dn"):
        ga = np.array([np.sum(a["by_spin"][s][1]/(z - a["by_spin"][s][0]))
                       for z in ZS])
        gb = np.array([np.sum(b["by_spin"][s][1]/(z - b["by_spin"][s][0]))
                       for z in ZS])
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))


@pytest.mark.parametrize("case", ["asymmetric level", "density-density",
                                  "one sublattice"])
def test_a_cluster_that_breaks_the_charge_of_the_frame_raises(case):
    """An onsite energy away from -U/2, a density-density term between
    two orbitals and a hopping within one sublattice each change the
    number of electrons of the rotated frame: dense_cluster_blocks raises
    and names Route B."""
    if case == "asymmetric level":
        no, s = 1, [-1]

        def terms(c):
            return level(c, 0, U, ED + 0.05)
    else:
        no, s = 2, [1, -1] if case == "density-density" else [1, 1]

        def terms(c):
            H = level(c, 0, U, ED) + level(c, 1, U, ED)
            if case == "density-density":
                one = sps.identity(c[0].shape[0])
                return H + 0.1*(number(c, 0) - one) @ (number(c, 1) - one)
            return H + 0.2*hop(c, 0, 1)
    c = annihilators(2*no)
    with pytest.raises(ValueError, match="Route B"):
        nrgspectral.dense_cluster_blocks(terms(c), c[0::2], c[1::2],
                                         sublattice=s)
