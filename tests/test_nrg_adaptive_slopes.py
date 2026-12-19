"""The slopes of adaptive broadening on the abelian NRG route (phase 1 of
docs/adaptive_broadening_plan.md): dH/dx carried through the shells,
x = z ln(Lambda), against dense ED of the same chain, and the
sensitivities of the raw poles of a truncated run against the
differences of the poles at z +- h."""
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


def _anderson_start(ed=-0.05, U=0.1):
    c4 = _modes(2)
    H = ed*(c4[0].T @ c4[0] + c4[1].T @ c4[1]) \
        + U*(c4[0].T @ c4[0]) @ (c4[1].T @ c4[1])
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, [c4[0]],
                                                              [c4[1]]))


def _sens_error(r, a, b, z, h, Lambda):
    """The |W|-weighted mean of |sens - r_fd| of the raw poles of r, with
    r_fd = |dw/dx|/|w| from the poles of the runs a and b at z + h and
    z - h, or at 1 - h and 1 - 2h for z = 0 (the backward difference),
    matched by index."""
    if z == 0.0:
        dw = (3*r.omega - 4*a.omega + b.omega)/(2*h*np.log(Lambda))
    else:
        dw = (a.omega - b.omega)/(2*h*np.log(Lambda))
    assert len(a.omega) == len(r.omega) == len(b.omega)
    sel = (r.omega != 0.0) & (r.weight != 0.0)
    rfd = np.abs(dw[sel])/np.abs(r.omega[sel])
    W = np.abs(r.weight[sel])
    return np.sum(W*np.abs(r.sens[sel] - rfd))/np.sum(W)


def _spin_one_half():
    return np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])


@pytest.mark.parametrize("route", ["chain", "channels"])
def test_sensitivities_of_the_spin_routes_are_the_motion_of_the_poles(
        monkeypatch, route):
    """No truncation, so the carried slopes are exact: the sensitivities
    of chain_poles (two spins, the seed of the Wilson site in the start
    shell, mean mesh) and of channel_poles on the interleaved step (a
    spin on two chains at their own twists, merged by scale) against the
    motion of their poles at z +- h."""
    _raw_poles(monkeypatch)
    L, z, h = 2.0, 0.5, 1e-4
    if route == "chain":
        def run(zz, **kw):
            return ns.chain_poles(ns=2, n=4, JK=0.3, Js=0.4, Lambda=L, z=zz,
                                  keep=None, bins_per_decade=None, **kw)
    else:
        sz, sp = _spin_one_half()

        def run(zz, **kw):
            return ns.channel_poles(np.zeros((2, 2)), [1, -1], [(sz, sp)]*2,
                                    [0.3, 0.2], n=2, Lambda=L, z=zz,
                                    keep=None, step="interleaved",
                                    bins_per_decade=None, **kw)
    r = run(z, adaptive=True)
    assert _sens_error(r, run(z + h), run(z - h), z, h, L) < 1e-6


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


CASES = [(8, 1000, (0.5, 1/16.))]
FULL = [(14, 1500, (0.0, 0.5, 1/16.))]


@pytest.mark.parametrize("n,keep,zs", CASES + FULL,
                         ids=["small", "full"])
def test_carried_sensitivities_follow_the_poles(monkeypatch, n, keep, zs):
    """A truncated run (U > 0, Lambda = 2.5): the sensitivity of every raw
    pole from the carried slopes against r = |dw/dx|/|w| from the poles
    of the runs at z +- h, matched by index; the |W|-weighted mean of
    |delta r| is below 0.01, at z = 1/nz of nz = 16 too, where the chain
    moves fastest. The carried slope is <a|dH/dx|a> on the NRG state,
    and the pole also moves as the kept basis turns with z: a truncation
    error, 0.37 at keep 400 on n = 10 at z = 1/16, so keep 1000 here."""
    _raw_poles(monkeypatch)
    L, D, Gamma, h = 2.5, 1.0, 0.01, 1e-4
    start = _anderson_start()

    def run(zz, nint=n + 20, adaptive=False):
        eps, t = wc.wilson_chain(n, Lambda=L, band=(-D, D), z=zz, mesh="zp",
                                 nint=nint)
        kw = {}
        if adaptive:
            kw = dict(adaptive=True, wilson_dz=wc.wilson_chain_dz(
                n, Lambda=L, band=(-D, D), z=zz, mesh="zp"))
        r = ns.impurity_poles(start, Gamma, n=n, Lambda=L, D=D, keep=keep,
                              wilson=(eps, t), bins_per_decade=None,
                              su2=False, **kw)
        return r
    for z in zs:
        r = run(z, adaptive=True)
        if z == 0.0:
            a, b = run(1 - h, n + 19), run(1 - 2*h, n + 19)
        else:
            a, b = run(z + h), run(z - h)
        err = _sens_error(r, a, b, z, h, L)
        assert err < 0.01, (z, err)


def test_wilson_without_its_derivative_falls_back_to_r_one():
    """A chain given by hand without wilson_dz has no slopes: the call
    warns and every pole takes r = 1, the fixed kernel."""
    eps, t = wc.wilson_chain(6, Lambda=2.5, mesh="zp")
    with pytest.warns(RuntimeWarning):
        r = ns.impurity_poles(_anderson_start(), 0.01, n=6, Lambda=2.5, D=1.0,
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
