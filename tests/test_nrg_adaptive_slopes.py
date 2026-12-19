"""The slopes of adaptive broadening on the abelian NRG route (phase 1 of
docs/adaptive_broadening_plan.md): dH/dx carried through the shells,
x = z ln(Lambda), against dense ED of the same chain, against the exact
one-body slopes of a resonant level (U = 0), against an identity that
holds under truncation, and through the wrappers. r is the sensitivity
of the exact level; the carried slope is its estimate, so no test reads
the motion of a truncated pole as the reference."""
import numpy as np
import pytest

from dmrgpy import nrgspectral as ns
from dmrgpy import wilsonchain as wc


def tilted(e):
    return 1.0 + 0.8*e + 0.5*e*e


def _modes(m):
    """Annihilators of m fermion modes, Jordan-Wigner, dense."""
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    out = []
    for k in range(m):
        M = np.ones((1, 1))
        for o in [Z]*k + [a] + [I]*(m - k - 1):
            M = np.kron(M, o)
        out.append(M)
    return out


def _chain_terms(c, first, eps, t):
    """sum eps_k n_k + t_k (hop k, k+1) on the spinful sites first,
    first + 1, ... of the modes c (up 2i, dn 2i+1)."""
    H = 0.0
    for k, e in enumerate(eps):
        for s in (0, 1):
            f = c[2*(first + k) + s]
            H = H + e*f.T @ f
    for k, tk in enumerate(t):
        for s in (0, 1):
            f, g = c[2*(first + k) + s], c[2*(first + k + 1) + s]
            H = H + tk*(f.T @ g + g.T @ f)
    return H


def _levels(E, S, tol=1e-9):
    """(energy, multiplicity, trace of the slopes) of each level of the
    spectrum E with slopes S, relative to the mean slope of the ground
    level."""
    o = np.argsort(E)
    E, S = np.asarray(E)[o], np.asarray(S)[o]
    E = E - E[0]
    cut = np.where(np.diff(E) > tol*max(1.0, np.max(np.abs(E))))[0] + 1
    groups = np.split(np.arange(len(E)), cut)
    g0 = np.mean(S[groups[0]])
    return np.array([(E[g[0]], len(g), np.sum(S[g]) - len(g)*g0)
                     for g in groups])


def _clusters(E, S, gap):
    """The slopes summed over clusters of levels, the clusters cut where
    two neighbouring levels are more than gap apart, relative to the
    mean slope of the ground level. Within a cluster levels may cross
    between z - h and z + h, so the sum over the indices of a cluster is
    the derivative of its trace when the cluster stays apart from the
    others."""
    o = np.argsort(E)
    E, S = np.asarray(E)[o], np.asarray(S)[o]
    g = np.abs(E - E[0]) < 1e-9*max(1.0, np.max(np.abs(E)))
    S = S - np.mean(S[g])
    cut = np.where(np.diff(E) > gap)[0] + 1
    return np.array([np.sum(x) for x in np.split(S, cut)]), cut


def _fd_check(nrg_e, nrg_d, E, S, fd, h, Lambda):
    """NRG slopes against the difference of the dense levels by index,
    summed over clusters that no level of another cluster can reach
    within the step of the difference."""
    gap = 8*h*np.log(Lambda)*np.max(np.abs(S))
    cf, cut = _clusters(E, fd, gap)
    cn, cut_n = _clusters(nrg_e, nrg_d, gap)
    assert np.array_equal(cut, cut_n) and len(cut) > 10
    assert np.max(np.abs(cn - cf)) < 1e-7*np.max(np.abs(S))


def _check(nrg_e, nrg_d, Hz, dH, Hp, Hm, h, Lambda):
    """The levels of the last NRG shell (keep None: every state) against
    <a|dH/dx|a> of the dense eigenvectors and against the central
    difference of the dense levels at z +- h, as traces over levels."""
    E, V = np.linalg.eigh(Hz)
    S = np.einsum("ij,ik,kj->j", V, dH, V)
    ln = _levels(nrg_e, nrg_d)
    ld = _levels(E, S)
    assert ln.shape == ld.shape
    assert np.allclose(ln[:, :2], ld[:, :2], atol=1e-9)
    scale = np.max(np.abs(ld[:, 2]))
    assert np.max(np.abs(ln[:, 2] - ld[:, 2])) < 1e-7*scale
    fd = (np.linalg.eigvalsh(Hp) - np.linalg.eigvalsh(Hm))/(2*h*np.log(Lambda))
    _fd_check(nrg_e, nrg_d, E, S, fd, h, Lambda)


def _last(shells):
    sh = shells[-1]
    labs = sorted(sh.e)
    return (np.concatenate([sh.e[l] for l in labs]),
            np.concatenate([sh.d[l] for l in labs]))


def test_slopes_of_an_anderson_orbital_equal_dense_ed():
    """An Anderson orbital with U > 0 away from particle-hole symmetry on
    four sites of a flat band, no truncation: every level of the last
    shell, its slope summed over the level."""
    n, L, D, Gamma, ed, U, z = 4, 2.5, 1.0, 0.05, -0.12, 0.3, 0.5
    h = 1e-5 # of the dense difference; wilson_chain_dz takes its own
    c4 = _modes(2)
    Himp = ed*(c4[0].T @ c4[0] + c4[1].T @ c4[1]) \
        + U*(c4[0].T @ c4[0]) @ (c4[1].T @ c4[1])
    start = ns.fermion_impurity_shell(*ns.dense_cluster_blocks(Himp, [c4[0]],
                                                               [c4[1]]))
    tD = ns.bath_hopping(Gamma, D=D, Lambda=L, mesh="zp")

    def chain(zz):
        return wc.wilson_chain(n, Lambda=L, band=(-D, D), z=zz, mesh="zp")
    eps, t = chain(z)
    deps, dt = wc.wilson_chain_dz(n, Lambda=L, band=(-D, D), z=z, mesh="zp")
    shells = ns.iterate(start, eps, np.concatenate([[tD], t]), keep=None,
                        flip=True, dz=(deps, np.concatenate([[0.0], dt])))
    c = _modes(2*(n + 1))

    def dense(eps, t):
        H = ed*(c[0].T @ c[0] + c[1].T @ c[1]) \
            + U*(c[0].T @ c[0]) @ (c[1].T @ c[1])
        H = H + _chain_terms(c, 1, eps, t)
        for s in (0, 1):
            H = H + tD*(c[s].T @ c[2 + s] + c[2 + s].T @ c[s])
        return H
    _check(*_last(shells), dense(eps, t), _chain_terms(c, 1, deps, dt),
           dense(*chain(z + h)), dense(*chain(z - h)), h, L)


def test_slopes_of_a_kondo_coupled_heisenberg_cluster_equal_dense_ed():
    """Two spins 1/2 with an exchange, the end one Kondo coupled to the
    first site of a chain of a tilted density of states (eps_n != 0, so
    the seed of the start shell, deps_0 N_0, counts), at z = 0, where
    the derivative is the backward one of z = 1."""
    n, L, D, Js, JK = 4, 2.0, 1.0, 0.4, 0.3
    h = 1e-5 # of the dense difference; wilson_chain_dz takes its own
    band = (-0.7, 1.0)

    def chain(zz, nint=n + 20):
        return wc.wilson_chain(n, Lambda=L, band=band, dos=tilted, z=zz,
                               mesh="zp", nint=nint)
    eps, t = chain(0.0)
    deps, dt = wc.wilson_chain_dz(n, Lambda=L, band=band, dos=tilted, z=0.0,
                                  mesh="zp")
    start = ns.spin_cluster_shell(ns=2, Js=Js, JK=JK, eps0=eps[0],
                                  operators="ldos")
    shells = ns.iterate(start, eps[1:], t, keep=None, flip=True,
                        dz=(deps[1:], dt), seed=[deps[0]])
    c = [np.kron(np.eye(4), f) for f in _modes(2*n)]
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
    I2, If = np.eye(2), np.eye(4**n)
    S1 = [np.kron(np.kron(o, I2), If) for o in (sz, sp)]
    S2 = [np.kron(np.kron(I2, o), If) for o in (sz, sp)]
    s0z = 0.5*(c[0].T @ c[0] - c[1].T @ c[1])
    s0p = c[0].T @ c[1]

    def dot(A, B):
        return A[0] @ B[0] + 0.5*(A[1] @ B[1].T + A[1].T @ B[1])

    def dense(eps, t):
        return (Js*dot(S1, S2) + JK*dot(S2, [s0z, s0p])
                + _chain_terms(c, 0, eps, t))
    p = (1.0 - h, n + 19), (1.0 - 2*h, n + 19)
    Hp, Hm = dense(*chain(*p[0])), dense(*chain(*p[1]))
    E0, E1, E2 = (np.linalg.eigvalsh(H) for H in (dense(eps, t), Hp, Hm))
    E, V = np.linalg.eigh(dense(eps, t))
    S = np.einsum("ij,ik,kj->j", V, _chain_terms(c, 0, deps, dt), V)
    fd = (3*E0 - 4*E1 + E2)/(2*h*np.log(L))
    ln, ld = _levels(*_last(shells)), _levels(E, S)
    assert ln.shape == ld.shape
    scale = np.max(np.abs(ld[:, 2]))
    assert np.max(np.abs(ln[:, 2] - ld[:, 2])) < 1e-7*scale
    _fd_check(*_last(shells), E, S, fd, h, L)


def _raw_poles(monkeypatch):
    """Raw poles that keep the entries of zero weight, so that runs at
    nearby twists list the same transitions in the same order."""
    orig = ns._Collector.add

    def add(self, w, W, r=None):
        if self.raw:
            self.w.append(np.array(w, dtype=float).ravel())
            self.W.append(np.array(W, dtype=float).ravel())
            if r is not None:
                self.r.append(np.array(r, dtype=float).ravel())
            return
        return orig(self, w, W, r)
    monkeypatch.setattr(ns._Collector, "add", add)


def _orbital(ed=-0.05, U=0.1):
    c4 = _modes(2)
    H = ed*(c4[0].T @ c4[0] + c4[1].T @ c4[1]) \
        + U*(c4[0].T @ c4[0]) @ (c4[1].T @ c4[1])
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, [c4[0]],
                                                              [c4[1]]))


def _onebody(e0, v, eps, t):
    """The one-body matrix of a level e0 hopping by v to a chain."""
    n = len(eps)
    h = np.zeros((n + 1, n + 1))
    h[0, 0] = e0
    if n:
        h[0, 1] = h[1, 0] = v
        h[1:, 1:] = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    return h


def _resonant_level(n, Lambda, z, keep, ed=-0.05, Gamma=0.01):
    """The shells of a resonant level (U = 0) on n sites of a flat band
    with their slopes, and the chain (eps, t, deps, dt, tD)."""
    tD = ns.bath_hopping(Gamma, D=1.0, Lambda=Lambda, mesh="zp")
    eps, t = wc.wilson_chain(n, Lambda=Lambda, z=z, mesh="zp")
    deps, dt = wc.wilson_chain_dz(n, Lambda=Lambda, z=z, mesh="zp")
    shells = ns.iterate(_orbital(ed, 0.0), eps, np.concatenate([[tD], t]),
                        keep=keep, flip=True, keep0=None,
                        dz=(deps, np.concatenate([[0.0], dt])))
    return shells, (eps, t, deps, dt, tD)


def _poles_with_slopes(shells, start_ops, R=None):
    """(shell, w, |W|, carried slope) of the poles of every shell: the
    elements of the operators on the last shell when R is None (above
    1e-9 of the largest, which leaves out the rounding between states
    that no single electron connects), else the Lehmann weights of the
    density matrices R at T = 0."""
    out = []
    N = len(shells) - 1
    for m, sh in enumerate(shells):
        if R is None and m < N:
            continue
        for name in start_ops:
            for (lo, li), M in sh.ops[name].items():
                if R is None:
                    W = np.abs(M)
                else:
                    W = M*(M @ R[m][li] + R[m][lo] @ M)
                    if m < N:
                        W[:sh.nk[lo], :sh.nk[li]] = 0.0
                sel = np.abs(W) > (1e-9 if R is None else 1e-12)
                w = (sh.e[lo][:, None] - sh.e[li][None, :])[sel]
                d = (sh.d[lo][:, None] - sh.d[li][None, :])[sel]
                out.append(np.column_stack([np.full(len(w), m), w,
                                            np.abs(W[sel]), d]))
    return np.concatenate(out)


def test_slopes_of_a_resonant_level_are_the_one_body_slopes():
    """U = 0, keep None: every pole of d^dag adds one electron to a level
    e_k of the one-body matrix, so its energy is e_k and its carried
    slope is <k|dh/dx|k>, signed, to rounding."""
    n, L, z = 6, 2.5, 0.3
    shells, (eps, t, deps, dt, tD) = _resonant_level(n, L, z, None,
                                                    Gamma=0.05)
    E, V = np.linalg.eigh(_onebody(-0.05, tD, eps, t))
    S = np.einsum("ik,ij,jk->k", V, _onebody(0.0, 0.0, deps, dt), V)
    P = _poles_with_slopes(shells, _orbital().ops)
    w, d = P[:, 1], P[:, 3]
    k = np.argmin(np.abs(w[:, None] - E[None, :]), axis=1)
    assert len(w) > 1000
    assert np.max(np.abs(w - E[k])) < 1e-12*np.max(np.abs(E))
    assert np.max(np.abs(d - S[k])) < 1e-12*np.max(np.abs(S))


@pytest.mark.parametrize("n,keep,kind", [
    (14, 30, "fermion"), (14, 100, "spin"), (60, 100, "fermion")])
def test_a_hamiltonian_that_is_its_own_derivative_under_truncation(
        n, keep, kind):
    """dz = 2 (eps, t) on a start shell of zero energy (a free orbital, or
    a free spin with Wilson site 0 and its seed): dH/dx = 2 H, so every
    shell has d = 2 e exactly, truncated, with the flip average and
    after the centering of every shell (n = 60: the centering of 60
    shells). The chain of a tilted density has eps != 0, so the seed
    counts."""
    eps, t = wc.wilson_chain(n, Lambda=2.5, band=(-0.7, 1.0), dos=tilted,
                             z=0.3, mesh="zp")
    if kind == "fermion":
        hops = np.concatenate([[0.07], t])
        shells = ns.iterate(_orbital(0.0, 0.0), eps, hops, keep=keep,
                            flip=True, dz=(2*eps, 2*hops))
    else:
        start = ns.spin_cluster_shell(ns=1, JK=0.0, eps0=eps[0], omega=1.0)
        shells = ns.iterate(start, eps[1:], t, keep=keep, flip=True,
                            dz=(2*eps[1:], 2*t), seed=[2*eps[0]])
    assert any(np.any(sh.nk[l] < len(sh.e[l])) for sh in shells
               for l in sh.e) # it does truncate
    err = max(np.max(np.abs(sh.d[l] - 2*sh.e[l]))/sh.omega
              for sh in shells for l in sh.e if len(sh.e[l]))
    assert err < 1e-10


@pytest.mark.parametrize("keep,z", [(400, 0.5), (1000, 1/16.)],
                         ids=["small", "full"])
def test_carried_sensitivities_estimate_those_of_the_exact_levels(keep, z):
    """U = 0, truncated: every pole of shell m sits near a level e_k of
    the one-body matrix of the first m sites, whose sensitivity
    |<k|dh/dx|k>/e_k| is exact. The |W|-weighted mean of |r - r_k| over
    the poles of the full density matrix at T = 0 is below 1e-2 at keep
    400 at z = 1/2, and at keep 1000 at z = 1/16, where the first bonds
    move fastest (measured 1.7e-3 and 2.1e-3)."""
    n, L = 10, 2.5
    shells, (eps, t, deps, dt, tD) = _resonant_level(n, L, z, keep)
    R, _ = ns.density_matrices(shells, T=0.0)
    P = _poles_with_slopes(shells, _orbital().ops, R)
    err, tot = 0.0, 0.0
    for m in range(len(shells)):
        sel = P[:, 0] == m
        if not np.any(sel):
            continue
        w, aW, d = P[sel, 1], P[sel, 2], P[sel, 3]
        E, V = np.linalg.eigh(_onebody(-0.05, tD, eps[:m],
                                       t[:max(m - 1, 0)]))
        S = np.einsum("ik,ij,jk->k", V, _onebody(0.0, 0.0, deps[:m],
                                                 dt[:max(m - 1, 0)]), V)
        k = np.empty(len(w), dtype=int) # the nearest level of the same sign
        for sign in (1, -1):
            on, cand = np.sign(w) == sign, np.where(np.sign(E) == sign)[0]
            if np.any(on):
                k[on] = cand[np.argmin(np.abs(np.log(
                    np.abs(w[on])[:, None]/np.abs(E[cand])[None, :])), axis=1)]
        err += np.sum(aW*np.abs(np.abs(d/w) - np.abs(S[k]/E[k])))
        tot += np.sum(aW)
    assert err/tot < 1e-2, err/tot


def test_the_slopes_of_a_free_moment_stay_at_its_fixed_point():
    """A spin with a ferromagnetic Kondo coupling flows to a free moment
    whose partner levels (Q, 2Sz) and (Q, -2Sz) are split only by
    rounding. With the flip average of the slopes the fixed-point
    relation d/e = -1 of the low levels holds to about 1e-2 (the fixed
    point spectrum depends on z) down to omega 1e-17; without it the
    slopes of the partners run away below omega 1e-11."""
    n, L = 62, 4.0
    eps, t = wc.wilson_chain(n, Lambda=L, z=0.5, mesh="zp")
    deps, dt = wc.wilson_chain_dz(n, Lambda=L, z=0.5, mesh="zp")
    start = ns.spin_cluster_shell(ns=1, JK=-0.3, eps0=eps[0],
                                  omega=np.sqrt(L)*t[0])
    shells = ns.iterate(start, eps[1:], t, keep=300, flip=True,
                        dz=(deps[1:], dt), seed=[deps[0]])
    worst = []
    for sh in shells[1:]:
        if sh.omega > 1e-16:
            continue
        e = np.concatenate([sh.e[l] for l in sorted(sh.e)])
        d = np.concatenate([sh.d[l] for l in sorted(sh.e)])
        low = (e > 1e-6*sh.omega) & (e < 10*sh.omega)
        worst.append(np.max(np.abs(d[low]/e[low] + 1.0)))
    assert len(worst) >= 4 and max(worst) < 0.1, worst


def _sens_error(r, a, b, h, Lambda, backward=False):
    """The |W|-weighted mean of |sens - r_fd| of the raw poles of r, with
    r_fd = |dw/dx|/|w| from the poles of the runs a and b at z + h and
    z - h, or at z - h and z - 2h (backward), matched by index: right at
    keep None only, where nothing is cut."""
    if backward:
        dw = (3*r.omega - 4*a.omega + b.omega)/(2*h*np.log(Lambda))
    else:
        dw = (a.omega - b.omega)/(2*h*np.log(Lambda))
    assert len(a.omega) == len(r.omega) == len(b.omega)
    sel = (r.omega != 0.0) & (r.weight != 0.0)
    rfd = np.abs(dw[sel])/np.abs(r.omega[sel])
    W = np.abs(r.weight[sel])
    return np.sum(W*np.abs(r.sens[sel] - rfd))/np.sum(W)


BAND = (-0.7, 1.0)


def _tilted_chain(z, n):
    return wc.wilson_chain(n, Lambda=2.0, band=BAND, dos=tilted, z=z,
                           mesh="zp", nint=n + 20)


def _tilted_dz(z, n):
    return wc.wilson_chain_dz(n, Lambda=2.0, band=BAND, dos=tilted, z=z,
                              mesh="zp", nint=n + 20)


def _two_orbitals():
    c = _modes(4)
    cu, cd = c[0::2], c[1::2]
    H = sum(e*(a.T @ a + b.T @ b) for e, a, b in zip((-0.2, 0.1), cu, cd))
    H = H + 0.3*(cu[0].T @ cu[0]) @ (cd[0].T @ cd[0])
    H = H + 0.15*sum(a[0].T @ a[1] + a[1].T @ a[0] for a in (cu, cd))
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, cu, cd, v=0,
                                                              v2=1))


@pytest.mark.parametrize("route", ["chain", "channels", "pair",
                                   "interleaved-wrapped"])
def test_the_wrappers_give_the_motion_of_their_poles(monkeypatch, route):
    """keep None, so the poles at z +- h are the same transitions and
    their motion is exact: chain_poles (two spins, the seed of a tilted
    chain given by hand), channel_poles on the interleaved step (a seed
    per chain), and impurity_poles with two baths, a density of states
    on one of them, on the pair step and on the interleaved step at
    z = 3/4, where the twist of the second chain wraps to 0 and its
    derivative is the one from below."""
    _raw_poles(monkeypatch)
    L, h, z = 2.0, 1e-4, 0.4
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
    if route == "chain":
        def run(zz, **kw):
            return ns.chain_poles(ns=2, n=4, JK=0.3, Js=0.4, Lambda=L,
                                  keep=None, bins_per_decade=None,
                                  wilson=_tilted_chain(zz, 4), **kw)
        extra = dict(wilson_dz=_tilted_dz(z, 4))
    elif route == "channels":
        def run(zz, **kw):
            return ns.channel_poles(
                np.zeros((2, 2)), [1, -1], [(sz, sp)]*2, [0.3, 0.2], n=3,
                Lambda=L, z=zz, keep=None, step="interleaved",
                bins_per_decade=None, **kw,
                wilson=[_tilted_chain(x, 3) for x in ns.channel_twists(zz, 2)])
        extra = dict(wilson_dz=[_tilted_dz(x, 3)
                                for x in ns.channel_twists(z, 2)])
    else:
        step = "pair" if route == "pair" else "interleaved"
        dos = (None, tilted) if route == "pair" else (tilted, None)
        z = 0.3 if route == "pair" else 0.75

        def run(zz, **kw):
            return ns.impurity_poles(_two_orbitals(), (0.05, 0.03), n=2,
                                     Lambda=L, D=1.0, z=zz, keep=None,
                                     step=step, dos=dos, su2=False,
                                     bins_per_decade=None, **kw)
        extra = {}
    r = run(z, adaptive=True, **extra)
    if route == "interleaved-wrapped":
        err = _sens_error(r, run(z - h), run(z - 2*h), h, L, backward=True)
    else:
        err = _sens_error(r, run(z + h), run(z - h), h, L)
    assert err < 1e-6, err


ZS = np.array([0.3 + 0.05j, -0.02 + 0.01j, 0.001 + 0.002j, 0.1 + 0.3j])


@pytest.mark.parametrize("nspin,site,B,T,keep,store", [
    (1, 0, 0.0, 0.0, 33, "lean"), (1, 0, 0.0, 0.0, 33, "full"),
    (3, 1, 0.01, 0.4, 130, "lean")])
def test_a_decoupled_tail_keeps_the_slopes_of_the_short_chain(
        nspin, site, B, T, keep, store):
    """Three coupled Wilson sites and three with t = 0, eps = 0 and no
    derivative. The truncation acts from the last coupled shell on, where
    every state is an exact eigenstate of the short chain, so the
    truncated run carries the slopes of the untruncated short chain: the
    poles weighted by their sensitivity give the same resolvent, at
    T > 0 (the discarded pairs of the backward pass) and in a field too."""
    eps, t = wc.wilson_chain(3, Lambda=4.0, z=0.2)
    de, dt = wc.wilson_chain_dz(3, Lambda=4.0, z=0.2)
    z3 = np.zeros(3)
    kw = dict(ns=nspin, site=site, Js=0.3, JK=0.4, B=B, U=0.2, T=T,
              Lambda=4.0, bins_per_decade=None, adaptive=True, store=store)
    r3 = ns.chain_poles(n=3, wilson=(eps, t), wilson_dz=(de, dt), keep=None,
                        **kw)
    r6 = ns.chain_poles(n=6, wilson=(np.concatenate([eps, z3]),
                                     np.concatenate([t, z3])),
                        wilson_dz=(np.concatenate([de, z3]),
                                   np.concatenate([dt, z3])), keep=keep, **kw)
    assert np.any(r6.nkept[2:] < 4*r6.nkept[1:-1]) # it does truncate
    g3, g6 = (np.array([np.sum(r.weight*r.sens/(x - r.omega)) for x in ZS])
              for r in (r3, r6))
    assert np.max(np.abs(g3 - g6)) < 1e-10*np.max(np.abs(g3))


def test_wilson_without_its_derivative_falls_back_to_r_one():
    """A chain given by hand without wilson_dz has no slopes: the call
    warns and every pole takes r = 1, the fixed kernel."""
    eps, t = wc.wilson_chain(6, Lambda=2.5, mesh="zp")
    with pytest.warns(RuntimeWarning):
        r = ns.impurity_poles(_orbital(), 0.01, n=6, Lambda=2.5, D=1.0,
                              keep=32, wilson=(eps, t), bins_per_decade=None,
                              su2=False, adaptive=True)
    assert len(r.sens) == len(r.omega) > 0
    assert np.all(r.sens == 1.0)


def test_the_cluster_route_refuses_slopes_before_the_head_chain(monkeypatch):
    """The hand-over shell of the cluster route has no seed of its slopes
    yet, so cluster_poles refuses adaptive=True before the head chain is
    built and before any solve."""
    from dmrgpy import nrgclustermps
    from test_nrgclustermps_api import GAMMA, KW, TIPS, V, _never

    def refuse(*args, **kwargs):
        raise AssertionError("a solver was called before the refusal")
    monkeypatch.setattr(nrgclustermps, "charge_scan", refuse)
    kw = dict(KW, itensor_version="python", adaptive=True)
    with pytest.raises(TypeError):
        nrgclustermps.cluster_poles(_never, V, GAMMA, TIPS, **kw)


def test_the_hand_over_tail_refuses_slopes_before_the_head_is_read():
    """tail_poles and head_tail_poles pass their keywords to
    spectral_poles, where dz would start from a hand-over shell with a
    zero seed: both refuse it before they read the head (a bare object
    stands for it)."""
    import types
    from dmrgpy import nrgclustermps
    c = types.SimpleNamespace()
    for f in (nrgclustermps.tail_poles, nrgclustermps.head_tail_poles):
        with pytest.raises(TypeError):
            f(c, 1, {"o0": 0}, dz=(np.zeros(3), np.zeros(3)))


@pytest.mark.parametrize("which", ["impurity_didv", "stm_spectrum"])
def test_curves_refuse_adaptive_until_the_broadening_reads_it(which):
    """impurity_didv and stm_spectrum return the curve of the fixed
    kernel, so adaptive=True is refused there before any pole."""
    es = np.geomspace(1e-3, 0.5, 5)
    with pytest.raises(TypeError):
        if which == "impurity_didv":
            ns.impurity_didv(es, _orbital(), 0.01, 0.0, nz=2, n=4,
                             adaptive=True, bins_per_decade=None)
        else:
            ns.stm_spectrum(es, ns=1, n=4, nz=2, adaptive=True,
                            bins_per_decade=None)


def test_the_derivative_below_one_continues_that_of_zero():
    """z -> 1- with nint intervals is the mesh of z = 0 with nint + 1, so
    just below 1 (where the central step does not fit, and which
    channel_twists reaches) the backward derivative is the one of z = 0
    with one more interval, up to the step in z."""
    n, nint, L = 12, 32, 2.5
    a = np.concatenate(wc.wilson_chain_dz(n, Lambda=L, z=1 - 5e-5,
                                          nint=nint, mesh="zp"))
    b = np.concatenate(wc.wilson_chain_dz(n, Lambda=L, z=0.0, nint=nint + 1,
                                          mesh="zp"))
    t = wc.wilson_chain(n, Lambda=L, z=0.0, nint=nint + 1, mesh="zp")[1]
    assert np.max(np.abs(a - b)) < 1e-3*np.max(np.abs(t))
