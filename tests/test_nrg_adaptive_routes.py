"""Adaptive broadening through every route of the NRG (phase 3 of
docs/adaptive_broadening_plan.md): the stores full, lean and disk, two
and three baths on both steps, and the agreement of the routes. Two
routes are compared by resolvents of W and of W r and by curves, never
pole by pole. The references are a second route to the same numbers, the
motion of the poles at keep None, and dH/dx = 2H on a start shell of
zero energy, which holds under truncation."""
import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral as ns
from dmrgpy import wilsonchain as wc
from test_nrg_adaptive_slopes import (_modes, _raw_poles, _sens_error,
                                      tilted)

ZS = np.array([0.3 + 0.05j, -0.02 + 0.01j, 0.003 + 0.002j, 0.1 + 0.3j,
               -0.4 + 0.2j])


def _resolvents(r, name=None):
    """The resolvents of W and of W r of the poles of r (or of its
    operator name) at the points ZS."""
    if name is None:
        w, W, s = r.omega, r.weight, r.sens
    else:
        (w, W), s = r.by_operator[name], r.sens_by_operator[name]
    return np.array([[np.sum(W/(z - w)), np.sum(W*s/(z - w))] for z in ZS])


def _close(a, b, tol):
    return np.max(np.abs(a - b)) < tol*np.max(np.abs(b))


def _cluster(no, H=None, **v):
    """A cluster of no orbitals (onsite energies, a U on the first one and
    a hopping between neighbours, or H given) with the baths v=, v2=,
    v3=."""
    c = _modes(2*no)
    cu, cd = c[0::2], c[1::2]
    if H is None:
        eps = (-0.2, 0.1, 0.05)[:no]
        H = sum(e*(a.T @ a + b.T @ b) for e, a, b in zip(eps, cu, cd))
        H = H + 0.3*(cu[0].T @ cu[0]) @ (cd[0].T @ cd[0])
        for i in range(no - 1):
            H = H + 0.15*sum(a[i].T @ a[i + 1] + a[i + 1].T @ a[i]
                             for a in (cu, cd))
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, cu, cd,
                                                              **v))


def _siam():
    return _cluster(1, H=None, v=0)


@pytest.mark.parametrize("baths,T,bins", [
    (1, 0.0, None), (1, 0.0, 200), (1, 2e-3, None), (2, 0.0, 200),
    (2, 2e-3, 200), (2, 2e-3, None)])
def test_every_store_gives_the_same_poles_and_sensitivities(baths, T, bins):
    """The stores full, lean and disk of adaptive=True give the same
    poles and sensitivities to rounding (resolvents of W and of W r of
    each operator), at T = 0 and T > 0, raw and binned, with one bath and
    with two (pair step). On disk the slopes and the cells of the
    discarded pairs come back from the file of each shell."""
    if baths == 1:
        st, G, kw = _siam(), 0.01, dict(n=12, keep=60)
    else:
        st, G, kw = _cluster(2, v=0, v2=1), (0.05, 0.03), dict(n=6, keep=80)
    out = {}
    for store in ("full", "lean", "disk"):
        r = ns.impurity_poles(st, G, Lambda=2.5, D=1.0, z=0.3, T=T,
                              bins_per_decade=bins, su2=False, store=store,
                              adaptive=True, **kw)
        assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
        out[store] = np.array([_resolvents(r, name) for name in st.ops])
    for store in ("lean", "disk"):
        assert _close(out[store], out["full"], 1e-12), store


def test_adaptive_on_a_device_runs_on_the_host():
    """The slopes are carried on the host only: device= with adaptive
    warns and gives the poles of the host route (no device library is
    needed for that)."""
    kw = dict(n=10, Lambda=2.5, D=1.0, z=0.3, keep=40, su2=False,
              adaptive=True)
    host = ns.impurity_poles(_siam(), 0.01, **kw)
    with pytest.warns(RuntimeWarning):
        dev = ns.impurity_poles(_siam(), 0.01, device="torch:cpu", **kw)
    for x in ("omega", "weight", "sens"):
        assert np.array_equal(getattr(host, x), getattr(dev, x))


def test_stm_spectrum_gives_one_curve_on_every_store():
    """stm_spectrum(adaptive=True) of two spins on the three stores: the
    same curve to rounding (the stores at T > 0 are those of the test
    above)."""
    es = np.concatenate([-np.geomspace(0.5, 1e-3, 30),
                         np.geomspace(1e-3, 0.5, 30)])
    kw = dict(ns=2, n=12, nz=2, b=0.4, JK=0.3, Js=0.1, Lambda=4.0, keep=80,
              adaptive=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A = {store: ns.stm_spectrum(es, store=store, su2=False, **kw)[1]
             for store in ("full", "lean", "disk")}
    for store in ("lean", "disk"):
        assert _close(A[store], A["full"], 1e-12), store


H = 1e-4


def test_three_baths_give_the_motion_of_their_poles(monkeypatch):
    """keep None, so the poles at nearby twists are the same transitions
    and their motion is exact: three baths on one orbital, the
    interleaved step with the twists channel_twists(z, 3), a density of
    states on the second chain and one chain of one site (a length per
    bath). At z = 5/6 the twist of the second chain wraps to 0, so its
    derivative is the one from below, and the motion is the backward
    difference."""
    _raw_poles(monkeypatch)
    z = 5/6.
    assert ns.channel_twists(z, 3)[1] == 0.0

    def run(zz, **kw):
        return ns.impurity_poles(_cluster(1, v=0, v2=0, v3=0),
                                 (0.05, 0.03, 0.04), n=(2, 2, 1),
                                 Lambda=2.0, D=1.0, z=zz, keep=None,
                                 dos=(None, tilted, None), su2=False,
                                 bins_per_decade=None, **kw)
    r = run(z, adaptive=True)
    err = _sens_error(r, run(z - H), run(z - 2*H), H, 2.0, backward=True)
    assert err < 1e-6, err


def test_two_spin_channels_on_the_pair_step_give_the_motion_of_their_poles(
        monkeypatch):
    """channel_poles on the pair step at keep None: one spin with two
    Kondo channels, a seed per chain (the start shell holds the first
    site of both), and the motion of the poles at z +- h."""
    _raw_poles(monkeypatch)
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
    z = 0.4

    def run(zz, **kw):
        return ns.channel_poles(np.zeros((2, 2)), [1, -1], [(sz, sp)]*2,
                                [0.3, 0.2], n=3, Lambda=2.0, z=zz, mesh="zp",
                                keep=None, step="pair", bins_per_decade=None,
                                **kw)
    r = run(z, adaptive=True)
    err = _sens_error(r, run(z + H), run(z - H), H, 2.0)
    assert err < 1e-6, err


@pytest.mark.parametrize("K,step", [(2, "pair"), (2, "interleaved"),
                                    (3, "interleaved")])
def test_a_hamiltonian_that_is_its_own_derivative_with_several_baths(
        K, step):
    """dz = 2 (eps, t) on a cluster of zero energy with two or three
    baths: dH/dx = 2 H, so every shell has d = 2 e exactly under
    truncation. It holds the uncut shell inside a pair, the annihilators
    of the other chains carried as O x 1, a chain that ends before the
    others (three baths, a length per chain) and the centering."""
    no = 2
    v = dict(v=0, v2=1) if K == 2 else dict(v=0, v2=1, v3=0)
    st = _cluster(no, H=np.zeros((4**no, 4**no)), **v)
    zs = ns.channel_twists(0.3, K)
    if step == "pair":
        ch = [wc.wilson_chain(12, Lambda=2.5, band=(-0.7, 1.0), dos=tilted,
                              z=0.3, mesh="zp")]*2
        eps, t = ns._interleave(ch)
        chan = None
    else:
        lens = (12, 12) if K == 2 else (12, 10, 4)
        ch = [wc.wilson_chain(m, Lambda=2.5, band=(-0.7, 1.0), dos=tilted,
                              z=za, mesh="zp") for m, za in zip(lens, zs)]
        eps, t, chan = ns.merge_chains(ch)
        chan = list(range(K)) + list(chan)
    tD = [0.07, 0.05, 0.06][:K]
    eps = np.concatenate([[c[0][0] for c in ch], eps])
    hops = np.concatenate([tD, t])
    shells = ns.iterate(st, eps, hops, keep=60, flip=True, step=step,
                        channels=chan, dz=(2*eps, 2*hops))
    assert any(np.any(sh.nk[l] < len(sh.e[l])) for sh in shells
               for l in sh.e) # it does truncate
    err = max(np.max(np.abs(sh.d[l] - 2*sh.e[l]))/sh.omega
              for sh in shells for l in sh.e if len(sh.e[l]))
    assert err < 1e-10, err


@pytest.mark.parametrize("T", [0.0, 1e-2])
@pytest.mark.parametrize("K,step", [(2, "pair"), (3, "interleaved")])
def test_a_bath_at_zero_coupling_leaves_the_poles_of_the_others(T, K, step):
    """keep None: a last bath at Gamma = 0 on the same chains is decoupled
    from the cluster, so the poles of the cluster and their
    sensitivities are those of the run without it (resolvents of W and
    of W r), at T = 0 and T > 0. Two baths against one on the pair
    step, and three against two on the interleaved step, the chains and
    their derivatives given by hand at the twists of the larger run."""
    L, z, n = 2.0, 0.3, 2
    if K == 2:
        big = _cluster(2, v=0, v2=1)
        small = _cluster(2, v=0)
        zs = [z, z]
    else:
        big = _cluster(1, v=0, v2=0, v3=0)
        small = _cluster(1, v=0, v2=0)
        zs = ns.channel_twists(z, 3)
    kw = dict(Lambda=L, D=1.0, keep=None, T=T, su2=False,
              bins_per_decade=None, adaptive=True)
    ch = [wc.wilson_chain(n, Lambda=L, band=(-0.7, 1.0), dos=tilted, z=za,
                          mesh="zp") for za in zs]
    dch = [wc.wilson_chain_dz(n, Lambda=L, band=(-0.7, 1.0), dos=tilted,
                              z=za, mesh="zp") for za in zs]
    G = (0.05, 0.03, 0.04)[:K - 1]
    if K == 2: # the pair step takes one chain for both baths
        rs = ns.impurity_poles(small, G[0], n=n, wilson=ch[0],
                               wilson_dz=dch[0], **kw)
        rb = ns.impurity_poles(big, G + (0.0,), n=n, wilson=ch[0],
                               wilson_dz=dch[0], step=step, **kw)
    else: # the decoupled third chain of one site
        rs = ns.impurity_poles(small, G, n=n, wilson=ch[:2],
                               wilson_dz=dch[:2], step=step, **kw)
        ch[2] = (ch[2][0][:1], ch[2][1][:0])
        dch[2] = (dch[2][0][:1], dch[2][1][:0])
        rb = ns.impurity_poles(big, G + (0.0,), n=n, wilson=ch,
                               wilson_dz=dch, step=step, **kw)
    assert np.any(np.abs(rs.sens - 1.0) > 0.1) # not all on the mesh
    for name in small.ops:
        assert _close(_resolvents(rb, name), _resolvents(rs, name), 1e-11)


@pytest.mark.parametrize("T", [0.0, 2e-2])
def test_impurity_didv_of_two_baths_with_the_second_at_zero_coupling(T):
    """The adaptive dI/dV of a cluster with two baths, the second at
    Gamma = 0, is that of the cluster with one bath: on the pair step
    impurity_didv builds the same chain at every twist for both runs."""
    es = np.linspace(-0.3, 0.3, 31)
    kw = dict(nz=2, b=0.3, n=2, Lambda=2.0, D=1.0, keep=None, su2=False,
              adaptive=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, one, _ = ns.impurity_didv(es, _cluster(2, v=0), 0.05, T, **kw)
        _, two, _ = ns.impurity_didv(es, _cluster(2, v=0, v2=1),
                                     (0.05, 0.0), T, step="pair", **kw)
    for name in one:
        assert _close(two[name], one[name], 1e-11), name


MULTIPLET_MODELS = { # baths, Gamma, the chain and keep
    "one": (dict(v=0), 0.05, dict(n=14, keep=120)),
    "pair": (dict(v=0, v2=1), (0.05, 0.03), dict(n=7, keep=200,
                                                 step="pair")),
    "interleaved": (dict(v=0, v2=1), (0.05, 0.03),
                    dict(n=7, keep=120, step="interleaved")),
    "three": (dict(v=0, v2=1, v3=0), (0.05, 0.03, 0.04),
              dict(n=5, keep=150, step="interleaved")),
    # a second bath at zero coupling: its first site is added with t = 0
    "pair-zero": (dict(v=0, v2=1), (0.05, 0.0), dict(n=7, keep=200,
                                                     step="pair")),
    "one-full": (dict(v=0), 0.05, dict(n=30, keep=1000,
                                        bins_per_decade=200)),
    "pair-full": (dict(v=0, v2=1), (0.05, 0.03),
                  dict(n=14, keep=800, step="pair", bins_per_decade=200))}


@pytest.mark.parametrize("T", [0.0, 2e-3])
@pytest.mark.parametrize("model", list(MULTIPLET_MODELS))
def test_multiplets_carry_the_slopes_of_the_abelian_route(model, T):
    """A cluster of two orbitals away from particle-hole symmetry with
    one, two (both steps) and three baths, truncated: the route on spin
    multiplets, which carries dH/dx by multiplet, gives the poles and the
    sensitivities of the abelian route (resolvents of W and of W r, never
    pole by pole), at T = 0 and T > 0, since the abelian cut keeps whole
    multiplets (measured 9e-15 to 1.1e-13 on raw poles at keep 120 to
    200). A second bath at zero coupling adds its first site with t = 0,
    the branch of a decoupled site. The slopes of the abelian route depend on the basis of a
    degenerate level by below 2e-15 omega_n there (slope_ambiguity). In
    the full suite one and two baths at keep 1000 and 800, binned in
    cells (measured 3.8e-13 and 4.5e-14, slope_ambiguity 1.2e-7)."""
    v, G, kw = MULTIPLET_MODELS[model]
    kw = dict(dict(bins_per_decade=None), **kw)
    st = _cluster(2, **v)
    out = {}
    for su2 in (False, "auto"):
        r = ns.impurity_poles(st, G, Lambda=2.5, D=1.0, z=0.3, T=T,
                              su2=su2, adaptive=True, **kw)
        assert r.su2 == (su2 == "auto")
        out[su2] = (np.array([_resolvents(r, name) for name in st.ops]), r)
    ab = out[False][1]
    assert np.any(ab.nkept[1:] < 4*ab.nkept[:-1]) # it does truncate
    assert np.any(np.abs(ab.sens - 1.0) > 0.1)
    assert ab.slopes["slope_ambiguity"] < 1e-6
    assert _close(out["auto"][0], out[False][0], 1e-12)


@pytest.mark.parametrize("T", [0.0, 2e-3])
def test_multiplets_take_the_seed_of_a_spin_cluster(T):
    """Two spins Kondo coupled to Wilson site 0 of a band with a tilted
    density, so the start shell carries the seed deps_0 N_0: the shell of
    nrgsu2 reads it on its highest-weight members, and its poles and
    sensitivities are those of the abelian shell (measured 1.6e-14)."""
    from dmrgpy import nrgsu2
    eps, t = wc.wilson_chain(20, Lambda=2.5, band=(-0.7, 1.0), dos=tilted,
                             z=0.3, mesh="zp")
    de, dt = wc.wilson_chain_dz(20, Lambda=2.5, band=(-0.7, 1.0),
                                dos=tilted, z=0.3, mesh="zp")
    assert abs(de[0]) > 1e-3 # the seed counts
    kw = dict(keep=200, T=T, bins_per_decade=None, adaptive=True,
              dz=(de[1:], dt), seed=[de[0]])
    sh = dict(ns=2, Js=0.2, JK=0.3, U=0.1, eps0=eps[0], omega=1.0)
    a = ns.spectral_poles(ns.spin_cluster_shell(**sh), eps[1:], t, **kw)
    b = nrgsu2.spectral_poles(nrgsu2.spin_cluster_shell(**sh), eps[1:], t,
                              **kw)
    assert b.su2 and np.any(a.nkept[1:] < 4*a.nkept[:-1])
    for name in a.by_operator:
        assert _close(_resolvents(b, name), _resolvents(a, name), 1e-12)


@pytest.mark.parametrize("K", [2, 3])
def test_the_curves_of_several_baths_on_multiplets(K):
    """impurity_didv(adaptive=True) with two and three baths on the
    interleaved step, two twists: the dI/dV on multiplets equals the
    abelian one, so the chains of each twist, their derivatives at the
    twists channel_twists(z, K) and the certificates agree."""
    es = np.concatenate([-np.geomspace(0.5, 1e-3, 30),
                         np.geomspace(1e-3, 0.5, 30)])
    v = dict(v=0, v2=1) if K == 2 else dict(v=0, v2=1, v3=0)
    G = (0.05, 0.03, 0.04)[:K]
    kw = dict(nz=2, b=0.3, n=5, Lambda=2.5, D=1.0, keep=120,
              step="interleaved", adaptive=True)
    A = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for su2 in (False, "auto"):
            _, A[su2], info = ns.impurity_didv(es, _cluster(2, **v), G, 0.0,
                                               su2=su2, **kw)
            assert info["su2"] == (su2 == "auto")
    for name in A[False]:
        assert _close(A["auto"][name], A[False][name], 1e-12), name


def test_multiplets_refuse_adaptive_on_the_mesh_of_a_gap():
    """The sensitivity in xi of a gapped bath is not built: on
    multiplets, the mesh of a gap runs without adaptive and is refused
    with it, before the forward pass."""
    from dmrgpy import nrgsu2
    eps, t = wc.wilson_chain(6, Lambda=2.5, mesh="zp")
    de, dt = wc.wilson_chain_dz(6, Lambda=2.5, mesh="zp")
    st = nrgsu2.spin_cluster_shell(ns=1, JK=0.3, eps0=eps[0])
    kw = dict(keep=40, gap=0.05, gap_bins=8)
    nrgsu2.spectral_poles(st, eps[1:], t, **kw)
    with pytest.raises(ValueError):
        nrgsu2.spectral_poles(st, eps[1:], t, adaptive=True,
                              dz=(de[1:], dt), seed=[de[0]], **kw)


def test_the_default_is_the_fixed_kernel_where_auto_cannot_certify():
    """adaptive="auto", the default of impurity_didv, gives the adaptive
    curve for every nz >= 2 on the built chain, an odd nz included (with
    a warning, since its comb has no halves), and the curve of the fixed
    kernel for one twist, silently, and for a chain given by hand without
    its derivative, which has no slopes, with a warning that names
    adaptive (phase 5 of the plan)."""
    es = -np.geomspace(0.3, 1e-3, 20)
    kw = dict(b=0.3, n=6, Lambda=2.5, D=1.0, keep=40, su2=False)
    eps, t = wc.wilson_chain(6, Lambda=2.5, band=(-1.0, 1.0), mesh="zp")
    cases = ((dict(nz=1), False, False), (dict(nz=2), True, False),
             (dict(nz=3), True, False),
             (dict(nz=2, wilson=(eps, t)), False, True))
    for extra, ad, warned in cases:
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            _, auto, info = ns.impurity_didv(es, _siam(), 0.01, 0.0, **kw,
                                             **extra)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _, ref, _ = ns.impurity_didv(es, _siam(), 0.01, 0.0, adaptive=ad,
                                         **kw, **extra)
        assert info["adaptive"] is ad
        assert any("adaptive" in str(w.message) for w in rec) == warned
        for k in ref:
            assert np.array_equal(auto[k], ref[k]), (extra, k)


def test_the_dmrg_head_takes_the_fixed_kernel_by_default():
    """On the DMRG head of nrgmps.get_stm_spectrum adaptive="auto" takes
    the fixed kernel at nz = 2, as cluster_didv does: the gate and the
    edge rule of TASK are measured on one chain and one head only, so the
    default there waits for production sizes. The default call equals
    adaptive=False to the bit, with the random start seeded the same."""
    from dmrgpy import nrgmps, ysr
    es = np.linspace(-0.5, 0.5, 21)
    out = []
    for ad in ("auto", False):
        fc = ysr.kondo_chain(6, J=0.3, Lambda=4.0, itensor_version="python")
        fc.maxm, fc.nsweeps = 16, 6
        np.random.seed(3)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(nrgmps.get_stm_spectrum(fc, es, head="dmrg", nz=2,
                                               nkry=20, keep=60,
                                               adaptive=ad)[1])
    assert np.array_equal(out[0], out[1])
