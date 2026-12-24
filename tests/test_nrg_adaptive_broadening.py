"""Adaptive broadening on the abelian NRG route (phase 2 of
docs/adaptive_broadening_plan.md): one log-Gaussian width per pole from
its sensitivity r, the poles binned in (frequency, r) cells, and the
curves of impurity_didv, stm_spectrum and the exact route of
ysr.get_stm_spectrum(submode="NRG"). The references are the kernel of
each pole alone, the bins of the fixed route, the raw poles, the
continuum spectrum of a resonant level and a twist average at eight times
the twists."""
import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral as ns
from dmrgpy import nrgthermo


def _orbital(ed=-0.05, U=0.1):
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    cu, cd = np.kron(a, I), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        ed*(nu + nd) + U*nu @ nd, [cu], [cd]))


def _siam(T=0.0, bins=None, **kw):
    """An Anderson level with U > 0, short and truncated, adaptive."""
    return ns.impurity_poles(_orbital(), 0.01, n=12, Lambda=2.5, D=1.0,
                             z=0.3, keep=60, T=T, bins_per_decade=bins,
                             su2=False, adaptive=True, **kw)


ES = np.concatenate([-np.geomspace(0.8, 1e-4, 80), [0.0],
                     np.geomspace(1e-4, 0.8, 80)])


@pytest.mark.parametrize("T", [0.0, 2e-3])
def test_one_width_per_pole_is_the_kernel_of_each_pole_alone(T):
    """The adaptive curve is the sum over the poles of the fixed kernel of
    each pole at its own width b_k (adaptive_widths), its crossover
    included: at T = 0 with the floor below the last shell and at w = 0,
    and at T > 0 through the Fermi function of the tip, below
    THERMAL_FAR*T, where the fixed kernel convolves too (above it see the
    pinned pole of the next test). With r = 1 for every pole it is the
    fixed curve."""
    r = _siam(T=T)
    w, W, s = r.omega, r.weight, r.sens
    keep = np.flatnonzero(W != 0.0)[::max(1, np.count_nonzero(W)//120)]
    w, W, s = w[keep], W[keep], s[keep]
    assert np.any(np.abs(s - 1.0) > 0.2) # some poles are not on the mesh
    wN, b = r.omega_n[-1], 0.3
    kw = dict(T=T, omega_N=wN, floor=ns.FLOOR*wN)
    w0 = wN if T == 0.0 else T/4.0
    bk = ns.adaptive_widths(b, s, w, w0)
    A = ns.curve(ES, w, W, b=b, sens=s, **kw)
    ref = sum(ns.curve(ES, w[k:k + 1], W[k:k + 1], b=bk[k], **kw)
              for k in range(len(w)))
    sel = np.abs(ES) < ns.THERMAL_FAR*T if T > 0.0 else np.ones(len(ES), bool)
    assert np.max(np.abs(A - ref)[sel]) < 1e-10*np.max(np.abs(ref))
    fixed = ns.curve(ES, w, W, b=b, **kw)
    ones = ns.curve(ES, w, W, b=b, sens=np.ones(len(w)), **kw)
    assert np.max(np.abs(ones - fixed)) < 1e-12*np.max(np.abs(fixed))
    # curves shares one kernel on the union of the pairs (omega, sens)
    s2 = np.where(np.arange(len(w)) % 2 == 0, s, 0.5*s)
    both = ns.curves(ES, {"a": (w, W, s), "b": (w, 2.0*W, s2)}, b=b, **kw)
    alone = ns.curve(ES, w, 2.0*W, b=b, sens=s2, **kw)
    assert np.max(np.abs(both["a"] - A)) < 1e-12*np.max(np.abs(A))
    assert np.max(np.abs(both["b"] - alone)) < 1e-12*np.max(np.abs(alone))


def test_a_pinned_pole_far_above_t_is_convolved_with_the_tip():
    """A pole pinned at 80 T (r = 1/64, so its width is b_min 80 T, about
    one T) changes faster than the fixed kernel the cut of thermal_didv
    assumes above 60 T: dI/dV around it is the brute-force convolution of
    the broadened pole with -f' of the tip."""
    T, b = 1e-3, 0.3
    w, W, s = np.array([80*T]), np.array([1.0]), np.array([1/64.])
    es = np.linspace(55*T, 105*T, 101)
    A = ns.thermal_didv(es, w, W, T, b=b, sens=s)
    g = np.linspace(20*T, 140*T, 48001)
    Ab = ns.broaden(g, w, W, b=b, omega0=T/4, sens=s)
    ref = np.array([np.trapezoid(Ab/(4*T*np.cosh((g - v)/(2*T))**2), g)
                    for v in es])
    assert np.max(np.abs(A - ref)) < 1e-4*np.max(ref)


def test_a_narrowed_pole_a_few_t_wide_is_convolved_with_the_tip():
    """A pole at 70 T narrowed to just above THERMAL_FAR b T (9.2 T at
    b = 0.15), the width the cut of the fixed kernel assumes: read without
    the tip it was high at its peak by about (pi^2/3)(T/w)^2, 4%, and
    dI/dV stepped at 60 T. It is narrow below NARROW_FLOOR T, so dI/dV is
    the brute-force convolution of the broadened pole with -f' of the tip,
    with no step at THERMAL_FAR T."""
    T, b = 1e-3, 0.15
    w, W = np.array([70*T]), np.array([1.0])
    s = np.array([1.02*ns.THERMAL_FAR*T/w[0]]) # b_k = 1.02 * 60 b T/|w|
    assert ns._narrow_poles(w, b, T/4, s, ns.B_MIN, T)[0]
    es = np.concatenate([np.linspace(55*T, 105*T, 101),
                         ns.THERMAL_FAR*T*np.array([1 - 1e-12, 1.0])])
    A = ns.thermal_didv(es, w, W, T, b=b, sens=s)
    g = np.linspace(10*T, 150*T, 56001)
    Ab = ns.broaden(g, w, W, b=b, omega0=T/4, sens=s)
    ref = np.array([np.trapezoid(Ab/(4*T*np.cosh((g - v)/(2*T))**2), g)
                    for v in es])
    peak = np.max(ref)
    assert np.max(np.abs(A - ref)) < 1e-4*peak
    assert abs(A[-1] - A[-2]) < 1e-6*peak # no step at THERMAL_FAR T


@pytest.mark.parametrize("b", [0.1, 0.6])
def test_wide_poles_on_a_coarser_grid_give_the_exact_convolution(b,
                                                                 monkeypatch):
    """In a large sum the convolution with -f' takes each pole on a grid
    that follows its width. dI/dV of poles from 0.5 T to 200 T is the
    integral over ln w, a quadrature that shares no point with those
    grids, to rounding, with one width and with one width per pole, and
    the wide poles did leave the finest grid."""
    monkeypatch.setattr(ns, "THERMAL_SPLIT", 0)
    T = 2e-3
    a = np.geomspace(0.5, 200.0, 20)*T
    w = np.concatenate([a, -1.1*a])
    W = 1.0 + 0.5*np.cos(np.arange(len(w)))
    es = np.linspace(-59.0, 59.0, 21)*T
    # the poles at |w| > omega0 = T/4 are log-Gaussians only
    u, du = np.linspace(-8.0, 8.0, 4001, retstep=True)
    for s in (None, np.geomspace(0.5, 1.0, len(w))):
        bk = np.full(len(w), b) if s is None else ns.adaptive_widths(
            b, s, w, T/4)
        ref = np.zeros(len(es))
        for wk, Wk, bb in zip(w, W, bk):
            x = np.abs(wk)*np.exp(u) # the kernel is a Gaussian in ln x
            K = np.exp(-(u/bb - bb/4.0)**2)/(bb*np.sqrt(np.pi))*du*Wk
            y = np.clip((np.sign(wk)*x[None, :] - es[:, None])/(2*T), -350, 350)
            ref += (1.0/(4*T*np.cosh(y)**2)) @ K
        A = ns.thermal_didv(es, w, W, T, b=b, sens=s)
        assert np.max(np.abs(A - ref)) < 1e-10*np.max(ref)
        kw = dict(b=b, omega0=T/4, sens=s, b_min=ns.B_MIN)
        level = ns._grid_levels(w, T/ns.THERMAL_POINTS, T, kw)
        assert np.max(level) == ns.GRID_LEVELS


def test_the_numba_sum_of_the_kernel_is_the_numpy_sum(monkeypatch):
    """The kernel with one width per pole is summed by the numba loop of
    ysrtk/sparsekernel at NUMBA_ENTRIES entries or more, and on NumPy
    below. The two make the same operations in the same order. So the
    curves of the poles of a truncated Anderson level agree on both to
    rounding, to the bit where NumPy and numba evaluate exp and log
    alike: dI/dV at T > 0 with two curves on the same poles, and A(w) with
    an omega0 that puts the low poles on the Gaussian part, with the
    poles in several chunks, and the density of the same poles in chunks
    smaller than one pole. The bound sees a wrong expression, mask or
    entry, not the order of the sum, which moves a curve by rounding
    only."""
    from dmrgpy.ysrtk import sparsekernel, zaverage
    T = 2e-3
    r = _siam(T=T)
    name = next(iter(r.by_operator))
    w, W = r.by_operator[name]
    s = r.sens_by_operator[name]
    W2 = np.stack([W, W*np.abs(w)], axis=1)
    es = np.concatenate([np.linspace(-0.3, 0.3, 61), ES])
    x = np.geomspace(1e-4, 1.0, 400) # about 100 points per pole
    top = np.argsort(-np.abs(W))[:200] # the NumPy route in chunks of 50
    # grows as the square of the number of poles
    bk = ns.adaptive_widths(0.15, s[top], w[top], 1e-3)
    calls, loop = [], sparsekernel.sparse_sum

    def spy(*args):
        calls.append(1)
        return loop(*args)
    monkeypatch.setattr(sparsekernel, "sparse_sum", spy)
    out = {}
    for route, at in (("numba", 0), ("numpy", np.inf)):
        monkeypatch.setattr(zaverage, "NUMBA_ENTRIES", at)
        n0 = len(calls)
        monkeypatch.setattr(zaverage, "SPARSE_ENTRIES", 5000)
        curves = [ns.thermal_didv(es, w, W2, T, b=0.15, sens=s),
                  ns.broaden(es, w, W2, b=0.15, omega0=0.05, sens=s)]
        monkeypatch.setattr(zaverage, "SPARSE_ENTRIES", 50)
        curves.append(zaverage._sparse_half_line_density(
            x, np.abs(w[top]), W2[top], bk, 1e-3))
        out[route] = curves
        assert (len(calls) > n0) == (route == "numba")
    for a, c in zip(out["numba"], out["numpy"]):
        for j in range(c.shape[1]): # each curve against its own peak
            assert np.max(np.abs(a[:, j] - c[:, j])) <= \
                1e-13*np.max(np.abs(c[:, j]))


def test_cells_summed_over_r_hold_the_bins_of_the_fixed_route():
    """The (frequency, r) cells of the raw poles, summed over r, hold the
    weight of every frequency bin of the fixed route; and the binned run
    keeps the total weight and the sum rule of the fixed one."""
    r = _siam()
    w_min, w_max = 1e-4*r.omega_n[-1], 2.0
    cells = ns._Collector(200, w_min, w_max, cells=True)
    fixed = ns._Collector(200, w_min, w_max)
    cells.add(r.omega, r.weight, r.sens)
    fixed.add(r.omega, r.weight)
    cells.cells.flush()
    f = cells.cells.keys//ns.R_BINS
    per_bin = np.bincount(f, weights=cells.cells.vals[0],
                          minlength=1 + 2*fixed.nb)
    old = np.zeros(1 + 2*fixed.nb)
    old[0], old[1::2], old[2::2] = fixed.zero, fixed.pos, fixed.neg
    assert len(set(cells.cells.keys % ns.R_BINS)) > 4 # several r per bin
    assert np.max(np.abs(per_bin - old)) < 1e-12*np.max(np.abs(old))
    a, b = _siam(bins=200), ns.impurity_poles(
        _orbital(), 0.01, n=12, Lambda=2.5, D=1.0, z=0.3, keep=60,
        su2=False)
    assert a.total == pytest.approx(b.total, rel=1e-12)
    assert a.sum_rule == pytest.approx(b.sum_rule, rel=1e-12)


def test_cells_at_finite_temperature_are_those_of_every_store():
    """At T > 0 the discarded pairs of the lean and disk stores are binned
    in the forward pass with the slopes of their shell; the cells and
    their sensitivities are those of the full store (resolvent of W and
    of W r)."""
    z = np.array([0.3 + 0.05j, -0.02 + 0.01j, 0.003 + 0.002j, 0.1 + 0.3j])
    out = {}
    for store in ("full", "lean", "disk"):
        r = _siam(T=2e-3, bins=200, store=store)
        out[store] = np.array([[np.sum(r.weight/(x - r.omega)),
                                np.sum(r.weight*r.sens/(x - r.omega))]
                               for x in z])
    for store in ("lean", "disk"):
        d = np.max(np.abs(out[store] - out["full"]))
        assert d < 1e-12*np.max(np.abs(out["full"]))


def test_cells_give_the_curve_of_the_raw_poles():
    """Binned, each (frequency, r) cell is one pole at the |W|-weighted
    mean of ln|w| and of ln r of its poles: the adaptive curve of the
    cells is that of the raw poles to 1e-2 of the peak (measured 5e-3 on
    the resonant level)."""
    kw = dict(n=24, Lambda=2.5, D=1.0, z=0.25, keep=128, su2=False,
              adaptive=True)
    st = _orbital(-0.05, 0.0)
    raw = ns.impurity_poles(st, 1e-3, bins_per_decade=None, **kw)
    cel = ns.impurity_poles(st, 1e-3, **kw)
    es = -np.geomspace(0.1, 0.02, 400)
    c = dict(omega_N=raw.omega_n[-1], b=np.log(2.5)/4)
    A = ns.curve(es, raw.omega, raw.weight, sens=raw.sens, **c)
    B = ns.curve(es, cel.omega, cel.weight, sens=cel.sens, **c)
    assert len(cel.omega) < len(raw.omega)/10
    assert np.max(np.abs(A - B)) < 1e-2*np.max(A)


@pytest.mark.parametrize("T", [0.0, 1e-2])
def test_the_route_on_multiplets_gives_the_adaptive_curve(T):
    """impurity_didv(adaptive=True) at the default su2 on a symmetric
    shell takes the route on multiplets, which carries the slopes by
    multiplet: its adaptive dI/dV is that of the abelian route to
    rounding (binned in cells, two twists, T = 0 and T > 0), and differs
    from the fixed one."""
    es = -np.geomspace(0.3, 1e-3, 40)
    kw = dict(nz=2, b=0.3, n=10, Lambda=2.5, D=1.0, keep=60, adaptive=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, auto, info = ns.impurity_didv(es, _orbital(), 0.01, T, **kw)
        _, ab, _ = ns.impurity_didv(es, _orbital(), 0.01, T, su2=False,
                                    **kw)
        _, fx, _ = ns.impurity_didv(es, _orbital(), 0.01, T, su2=False,
                                    **dict(kw, adaptive=False))
    assert info["su2"] is True
    for k in ab:
        assert np.max(np.abs(auto[k] - ab[k])) < 1e-12*np.max(np.abs(ab[k]))
        assert np.max(np.abs(ab[k] - fx[k])) > 1e-3*np.max(np.abs(fx[k]))


EPS_D, GAMMA = -0.05, 1e-3
WM = 2.0/1.004**np.arange(4000) # the mesh of NRG Ljubljana's benchmark
RW = np.sort(-WM[np.abs(-WM - EPS_D) < 6*GAMMA]) # within 6 Gamma of eps_d


def _continuum(w):
    """A(w) of the resonant level on the flat band of half width 1."""
    shift = GAMMA/np.pi*np.log(np.abs((1 + w)/(1 - w)))
    return GAMMA/np.pi/((w - EPS_D - shift)**2 + GAMMA**2)


@pytest.mark.parametrize("keep", [256, 1000], ids=["small", "full"])
def test_the_resonant_level_against_the_continuum(keep):
    """U = 0, eps_d = -0.05, Gamma = 1e-3 at Lambda = 2.5, nz = 4 and
    alpha = 1: the relative rms within 6 Gamma of eps_d against the
    continuum spectrum. At keep 256 adaptive is below 0.5 and below 0.65
    of the fixed kernel; at keep 1000 adaptive is below 0.12 and its peak
    within 15% of the exact one, while the fixed kernel stays above
    0.6."""
    kw = dict(nz=4, b=np.log(2.5)/4, n=30, Lambda=2.5, D=1.0, keep=keep,
              spin_factor=1.0, su2=False)
    ex = _continuum(RW)
    st = _orbital(EPS_D, 0.0)
    err, peak = {}, {}
    for ad in (False, True):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = ns.impurity_didv(RW, st, GAMMA, 0.0, adaptive=ad, **kw)[1]
        A = list(out.values())[0]
        err[ad] = np.linalg.norm(A - ex)/np.linalg.norm(ex)
        peak[ad] = np.max(A)/np.max(ex)
    if keep == 256:
        assert err[True] < 0.5 and err[True] < 0.65*err[False]
    else:
        assert err[True] < 0.12 and err[False] > 0.6
        assert peak[True] == pytest.approx(1.0, abs=0.15)


def _zeeman_peak(es, A):
    on = es > 0
    k = np.argmax(A[on])
    return es[on][k], A[on][k]


@pytest.mark.parametrize("keep", [100, 400], ids=["small", "full"])
def test_the_zeeman_peak_of_a_kondo_spin(keep):
    """One Kondo spin in a field B of 100 T_K (Wilson's T_K of the same
    chain from its thermodynamics): the spin-flip peak near B, adaptive
    at nz = 4 (the default for nz >= 2) against the fixed kernel at
    nz = 32 with b nz the same (alpha = 1), in position and height within
    10%, which the fixed kernel at nz = 4 misses in both."""
    ratios = (100.0,)
    Lam, J = 4.0, 0.3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        TK = nrgthermo.kondo_temperature(nrgthermo.kondo_nrg(
            70, J=J, Lambda=Lam, mesh="zp", keep=200))["T_K"]
    for ratio in ratios:
        B = ratio*TK
        es = np.concatenate([-np.geomspace(1.0, B/20, 300),
                             np.geomspace(B/20, 1.0, 300)])
        n = int(np.ceil(2*np.log(1e3/B)/np.log(Lam))) + 2
        kw = dict(ns=1, n=n, JK=J, B=B, Lambda=Lam, mesh="zp", keep=keep,
                  continuum_norm=False)
        b = np.log(Lam)/4
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ad = ns.stm_spectrum(es, nz=4, b=b, **kw)[1]
            fx = ns.stm_spectrum(es, nz=4, b=b, adaptive=False, **kw)[1]
            ref = ns.stm_spectrum(es, nz=32, b=b/8, adaptive=False, **kw)[1]
        (pa, ha), (pr, hr) = _zeeman_peak(es, ad), _zeeman_peak(es, ref)
        pf, hf = _zeeman_peak(es, fx)
        assert abs(np.log(pa/pr)) < 0.1, (ratio, pa/B, pr/B)
        assert ha == pytest.approx(hr, rel=0.1), (ratio, ha, hr)
        assert abs(np.log(pf/pr)) > 0.1 and abs(hf/hr - 1) > 0.1


def test_the_exact_route_of_ysr_is_that_of_stm_spectrum():
    """ysr.get_stm_spectrum(submode="NRG", head="exact") at nz = 2,
    which takes adaptive broadening by default, on a Kondo chain and
    nrgspectral.stm_spectrum(adaptive=True) on the same spin, chain and
    twists: two routes to one curve."""
    from dmrgpy import ysr
    n, Lam, J, nz = 14, 4.0, 0.3, 2
    es = np.concatenate([-np.geomspace(1.0, 1e-5, 60),
                         np.geomspace(1e-5, 1.0, 60)])
    fc = ysr.kondo_chain(n, J=J, Lambda=Lam, mesh="zp")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", nz=nz,
                                 b=0.4, keep=200, n_tail=n,
                                 stop_tol=None)[1]
        B = ns.stm_spectrum(es, ns=1, n=n, nz=nz, b=0.4, JK=J, Lambda=Lam,
                            mesh="zp", keep=200, continuum_norm=False,
                            adaptive=True)[1]
    assert np.max(np.abs(A - B)) < 1e-10*np.max(np.abs(B))


def test_adaptive_is_refused_where_no_slopes_are_carried():
    """A gapped bath of the exact route: its xi sensitivity is not built
    (the hand-over of a DMRG head carries its seed since phase 4,
    tests/test_nrg_adaptive_task.py)."""
    with pytest.raises(ValueError):
        from dmrgpy import wilsonchain as wc
        eps, t = wc.wilson_chain(6, Lambda=2.5, mesh="zp")
        de, dt = wc.wilson_chain_dz(6, Lambda=2.5, mesh="zp")
        st = ns.spin_cluster_shell(ns=1, JK=0.2, eps0=eps[0])
        ns.spectral_poles(st, eps[1:], t, keep=40, gap=0.05, gap_bins=8,
                          adaptive=True, dz=(de[1:], dt), seed=[de[0]])


def _checks(es, twists, T=0.0, b=0.3, tip_fermi=True):
    """_adaptive_checks of one curve A from twists, a list of (omega, r)
    of one pole of unit weight per twist, at omega_N = 1e-6."""
    poles = [dict(A=(np.array([w]), np.array([1.0]), np.array([r]), 1e-6))
             for w, r in twists]
    out = dict(A=np.mean([ns.curve(es, *p["A"][:2], T=T, omega_N=1e-6, b=b,
                                   tip_fermi=tip_fermi, sens=p["A"][2])
                          for p in poles], axis=0))
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        cert = ns._adaptive_checks(es, poles, out, T, b, None, 0.0,
                                   ns.B_MIN, tip_fermi, 1.0,
                                   [None]*len(poles), "test")
    return cert, [str(w.message) for w in rec]


def test_the_comb_sees_a_line_that_follows_the_mesh_at_small_b():
    """Four twists of one pole: a line that follows the mesh (r = 1),
    at w = 0.1 Lambda^z, at b = 0.05, gives a comb of its halves above
    COMB_TOL and warns; a line the physics pins (the same w, r = 0.05)
    has none; three twists have no halves and warn for an even nz."""
    es = np.geomspace(0.05, 0.4, 400)
    moving = [(0.1*2.0**z, 1.0) for z in np.arange(4)/4]
    cert, msg = _checks(es, moving, b=0.05)
    assert cert["comb"]["A"] > ns.COMB_TOL
    assert any("comb" in m for m in msg)
    cert, msg = _checks(es, [(0.1, 0.05)]*4, b=0.05)
    assert cert["comb"]["A"] < 1e-12 and not any("comb" in m for m in msg)
    cert, msg = _checks(es, moving[:3], b=0.05)
    assert cert["comb"]["A"] is None and any("even nz" in m for m in msg)


@pytest.mark.parametrize("r,counted", [(0.2, True), (0.8, False)])
def test_narrowest_reads_the_poles_narrowed_below_half_of_b(r, counted):
    """A pole at w = 1 narrowed to b r on a grid of spacing 0.065: at
    r = 0.2 (b_k = 0.06 < b/2) narrowest reads it and warns, at r = 0.8
    it has about the fixed width and is not read; an es of one point has
    no spacing to read."""
    es = np.array([0.935, 1.0, 1.065])
    cert, msg = _checks(es, [(1.0, r)]*2)
    assert (cert["narrowest"] is not None) == counted
    assert any("spacing" in m for m in msg) == counted
    cert, msg = _checks(np.array([1.0]), [(1.0, r)]*2)
    assert cert["narrowest"] is None and not any("spacing" in m for m in msg)


@pytest.mark.parametrize("tip_fermi", [True, False])
def test_narrowest_at_finite_temperature_reads_the_width_of_the_tip(
        tip_fermi):
    """The pole of b_k = 0.06 at w = 1 on the grid of spacing 0.065, at
    T = 0.02: with the tip no structure of dI/dV is narrower than the
    3.53 T of -f', 0.071, so it does not warn; without the tip the floor
    is omega0 = T and it warns."""
    es = np.array([0.935, 1.0, 1.065])
    cert, msg = _checks(es, [(1.0, 0.2)]*2, T=0.02, tip_fermi=tip_fermi)
    assert cert["narrowest"]["width"] == pytest.approx(
        ns.TIP_FWHM*0.02 if tip_fermi else 0.06)
    assert any("spacing" in m for m in msg) == (not tip_fermi)
