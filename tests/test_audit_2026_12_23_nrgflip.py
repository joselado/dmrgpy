"""Regressions of the NRG engine: the spin-flip average and the bath
orbital, the stop of the chain with a weakly coupled bath, the shared bins
of cross spectra, the default route of the spin chains, and poles narrower
than the grid of the thermal convolution. The references are dense
diagonalizations of the same discretized model, with their own
Jordan-Wigner operators, the abelian route, and closed forms."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral as ns, wilsonchain
from test_impurity_cluster_nrg import modes
from test_nrg_spin_correlations import dimer_shell

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

ZS = np.array([0.3+0.05j, -0.2+0.03j, 0.02+0.02j, 0.8+0.1j, -0.6+0.05j,
               0.1+0.03j])
S2 = np.sqrt(0.5)


def resolvent(w, W):
    return np.array([np.sum(W/(z - w)) for z in ZS])


def distance(r, ref):
    """The largest difference of the resolvents of the operators of ref,
    relative to each."""
    return max(np.max(np.abs(resolvent(*r.by_operator[k]) - x))
               /np.max(np.abs(x)) for k, x in ref.items())


def two_orbitals(cu, cd, b=0.0, Jz=0.0, U=1.0, hop=0.3):
    """Two orbitals at half filling with a hopping, a staggered field b
    and an Ising exchange Jz."""
    H, sz = 0.0, []
    for i, s in ((0, 1.0), (1, -1.0)):
        nu, nd = cu[i].T @ cu[i], cd[i].T @ cd[i]
        sz.append(0.5*(nu - nd))
        H = H + s*b*(nu - nd) + U*(nu @ nd) - 0.5*U*(nu + nd)
    for c in (cu, cd):
        h = c[0].T @ c[1]
        H = H + hop*(h + h.T)
    return H + Jz*(sz[0] @ sz[1])


def level(cu, cd, e=-0.2, U=0.5):
    nu, nd = cu[0].T @ cu[0], cd[0].T @ cd[0]
    return e*(nu + nd) + U*(nu @ nd)


def thermal(H, ops, T):
    """The resolvents of the anticommutator spectra of ops at T > 0."""
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T)
    p /= p.sum()
    w = (E[:, None] - E[None, :]).ravel()
    out = {}
    for name, X in ops.items():
        M = V.T @ X @ V
        out[name] = resolvent(w, (M*M*(p[:, None] + p[None, :])).ravel())
    return out


def dense(hcl, no, tips, baths, T):
    """The cluster hcl of no orbitals with the baths (v, tD, eps, t), each
    the orbital d = sum_i v_i c_i on its own chain, diagonalized whole:
    the spectra of c^dag_up of the orbitals tips."""
    c = modes(2*no + 2*sum(len(b[2]) for b in baths))
    H, off = hcl(c[0:2*no:2], c[1:2*no:2]), 2*no
    for v, tD, eps, t in baths:
        for s in (0, 1):
            f = c[off + s:off + 2*len(eps):2]
            last, hops = sum(x*c[2*i + s] for i, x in enumerate(v)), [tD]
            for fk, ek, tk in zip(f, eps, hops + list(t)):
                h = last.T @ fk
                H = H + ek*(fk.T @ fk) + tk*(h + h.T)
                last = fk
        off += 2*len(eps)
    return thermal(H, {k + "_up": c[2*i].T for k, i in tips.items()}, T)


def shell(hcl, no, tips, **kw):
    c = modes(2*no)
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        hcl(c[0::2], c[1::2]), c[0::2], c[1::2], tips=tips, **kw))


TIPS = {"a": 0, "b": 1}


def one_bath_error(st, hcl, v, T=0.03, Gamma=0.1, n=2):
    """The untruncated NRG of a cluster of two orbitals against ED."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=2.0, band=(-1.0, 1.0), z=0.3,
                                      mesh="zp")
    tD = ns.bath_hopping(Gamma, D=1.0, Lambda=2.0, mesh="zp")
    r = ns.impurity_poles(st, Gamma, n=n, Lambda=2.0, D=1.0, keep=None, T=T,
                          mesh="zp", wilson=(eps, t), bins_per_decade=None)
    return distance(r, dense(hcl, 2, TIPS, [(v, tD, eps, t)], T))


# ---------------------------------------------------------------------------
# the flip average
# ---------------------------------------------------------------------------

def test_a_staggered_field_with_the_bath_on_one_orbital():
    """In a staggered field the spectra of 2Sz and -2Sz of the bare cluster
    are equal, by the spin flip that also exchanges the two orbitals, but
    the bath sits on one of them. The average over the flip is then wrong
    at every later shell (0.96 of the resolvent off); it is switched off
    with a warning, and the untruncated run is ED."""
    def hcl(cu, cd):
        return two_orbitals(cu, cd, b=0.2)
    with pytest.warns(RuntimeWarning, match="flip=False"):
        st = shell(hcl, 2, TIPS, v=[0.0, 1.0])
    assert one_bath_error(st, hcl, [0.0, 1.0]) < 1e-10


@pytest.mark.parametrize("step", ["pair", "interleaved"])
def test_spins_in_a_staggered_field_with_a_bath_each(step):
    """Two spins in a staggered field, each on its own metal: the start
    shell has the flip only together with the exchange of the two baths,
    which the sites added one by one break. The untruncated poles are
    those of ED."""
    T, J, n = 0.03, 0.8, 2
    Hc, Sz, Sp, s2 = ns._heisenberg_cluster(2, 0.3, 0.0)
    Hc = Hc + 0.3*(Sz[0] - Sz[1])
    r = ns.channel_poles(Hc, s2, list(zip(Sz, Sp)), J, n=n, Lambda=2.0,
                         keep=None, T=T, step=step, bins_per_decade=None)
    c = modes(4*n)
    H, first = np.kron(Hc, np.eye(len(c[0]))), {}
    for a, (eps, t) in enumerate(r.chains):
        fu, fd = (c[2*n*a + s:2*n*(a + 1):2] for s in (0, 1))
        h = 0.0
        for f in (fu, fd):
            for k in range(n):
                h = h + eps[k]*(f[k].T @ f[k])
                if k:
                    x = f[k - 1].T @ f[k]
                    h = h + t[k - 1]*(x + x.T)
        H = H + np.kron(np.eye(4), h)
        sz = 0.5*(fu[0].T @ fu[0] - fd[0].T @ fd[0])
        sp = fu[0].T @ fd[0]
        H = H + J*(np.kron(Sz[a], sz) + 0.5*(np.kron(Sp[a], sp.T)
                                            + np.kron(Sp[a].T, sp)))
        first["f%d_up" % a] = np.kron(np.eye(4), fu[0].T)
    assert distance(r, thermal(H, first, T)) < 1e-10


@pytest.mark.parametrize("model,kw", [
    (dict(), dict(v=1)),
    (dict(hop=0.0), dict(v=1)), # degenerate levels
    (dict(Jz=0.4), dict(v=1)), # an anisotropic exchange
    (dict(b=0.2), dict(v=[S2, S2])), # the flip with the exchange
    (dict(Jz=0.4), dict(v=0, v2=1)),
    (dict(), dict(v=0, v2=1, v3=[0.6, 0.8])),
    (dict(Jz=0.4), dict(v=1, sublattice=[1, -1]))], # the frame of a gap
    ids=["su2", "degenerate", "xxz", "mirror", "two baths", "three baths",
         "gapped frame"])
def test_the_flip_average_is_kept_where_the_flip_is_a_symmetry(model, kw):
    """The average is what keeps roundoff from acting as a field on a long
    chain, so it stays, with no warning, wherever some spin flip is a
    symmetry of the cluster with all its bath orbitals: also a flip that
    exchanges two orbitals, when the bath orbital is their even
    combination. With one bath the untruncated run is ED."""
    def hcl(cu, cd):
        return two_orbitals(cu, cd, **model)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        st = shell(hcl, 2, TIPS, **kw)
    assert st.info["B"] == 0.0
    assert ns._flip_defect(st.E, ns._baths(st)) < 1e-11
    if set(kw) == {"v"}:
        v = kw["v"] if isinstance(kw["v"], list) else [0.0, 1.0]
        assert one_bath_error(st, hcl, v) < 1e-10


def test_two_baths_need_one_flip_for_both():
    """In a staggered field the even and the odd combination of the two
    orbitals are each symmetric under the flip with the exchange, but with
    opposite signs. A combination of the two, which an even and odd basis
    of the baths takes, is not symmetric."""
    c = modes(4)
    E, F, _ = ns.dense_cluster_blocks(
        two_orbitals(c[0::2], c[1::2], b=0.2), c[0::2], c[1::2],
        v=[S2, S2], v2=[S2, -S2])
    assert ns._flip_defect(E, [F[0]]) < 1e-11
    assert ns._flip_defect(E, [F[1]]) < 1e-11
    assert ns._flip_defect(E, list(F)) > 1e-3


# ---------------------------------------------------------------------------
# the stop of the chain
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("step,Gamma", [("pair", (0.05, 1e-8)),
                                        ("interleaved", (1e-8, 0.05))])
def test_a_weakly_coupled_bath_does_not_end_the_chain(step, Gamma):
    """The hopping to a weakly coupled bath, 8e-5, is below stop_omega =
    T/100 while the later hoppings of the chains are of order one. The
    chain has to go on: the untruncated poles are those of ED with all
    the sites, on both routes, and the binned run, whose mesh follows the
    last scale of the chain, agrees within its bins."""
    T = 0.02
    st = shell(level, 1, {"d": 0}, v=0, v2=0)
    kw = dict(n=2, Lambda=4.0, D=1.0, z=0.2, keep=None, T=T, step=step,
              stop_omega=T/100)
    r = ns.impurity_poles(st, Gamma, bins_per_decade=None, su2=False, **kw)
    assert min(r.tD) < T/100
    # the default mesh of impurity_poles is "zp", that of wilson_chain "mean"
    eps, t = wilsonchain.wilson_chain(2, Lambda=4.0, band=(-1.0, 1.0), z=0.2,
                                      mesh="zp")
    chains = [(eps, t)]*2 if step == "pair" else r.chains
    ref = dense(level, 1, {"d": 0},
                [([1.0], tD, e, h) for tD, (e, h) in zip(r.tD, chains)], T)
    assert distance(r, ref) < 1e-10
    m = ns.impurity_poles(st, Gamma, bins_per_decade=None, su2=True, **kw)
    assert distance(m, ref) < 1e-10
    for su2 in (False, True):
        b = ns.impurity_poles(st, Gamma, su2=su2, **kw)
        assert distance(b, ref) < 3e-2


# ---------------------------------------------------------------------------
# cross spectra, the route of the spin chains
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("B,su2", [(0.02, False), (0.0, True)])
def test_binned_cross_spectra_at_zero_temperature(B, su2):
    """S_all = S_o0 + S_o1 on a Hubbard dimer: the binned spectrum of
    S_all is those of o0 and o1 plus twice the cross spectrum of the two,
    whose bins are those of the operators, on a truncated chain."""
    pairs = [("o0_Sz", "o1_Sz"), ("o0_S+", "o1_S+")]
    r = ns.impurity_poles(dimer_shell(B=B), 0.05, n=8, Lambda=2.0, D=1.0,
                          keep=100, T=0.0, su2=su2, pairs=pairs)
    assert r.su2 is su2
    for comp, pair in (("Sz", pairs[0]), ("S+", pairs[1])):
        S = {x: resolvent(*r.by_operator["%s_%s" % (x, comp)])
             for x in ("o0", "o1", "all")}
        x = resolvent(*r.cross[pair])
        assert np.max(np.abs(S["all"] - S["o0"] - S["o1"] - 2*x)) \
            < 1e-12*np.max(np.abs(S["all"]))


@pytest.mark.parametrize("T", [0.0, 0.02])
def test_the_spin_chain_runs_on_multiplets_by_default(T):
    """chain_poles at zero field takes the spin multiplets by default and
    gives the spectrum of the abelian labels."""
    kw = dict(ns=2, n=8, Js=0.2, JK=0.4, U=0.1, Lambda=4.0, keep=120, T=T,
              bins_per_decade=None)
    r, ref = ns.chain_poles(**kw), ns.chain_poles(su2=False, **kw)
    assert r.su2 and not ref.su2
    a = resolvent(ref.omega, ref.weight)
    assert np.max(np.abs(resolvent(r.omega, r.weight) - a)) \
        < 1e-10*np.max(np.abs(a))


# ---------------------------------------------------------------------------
# lines narrower than the grid of the thermal convolution
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("omega0", [1e-2, 1e-3])
@pytest.mark.parametrize("sens", [None, 0.3])
def test_a_narrow_pole_through_the_fermi_function_of_the_tip(omega0, sens):
    """With omega0 far below T (here T = 1) a pole near the Fermi level is
    narrower than the grid of the convolution, and dI/dV is its weight
    times -f'(w - V). A wide pole next to it is still broadened: its
    reference is a quadrature on a grid 30 times finer. The two curves of
    a matrix of weights are those of each column."""
    def mdf(x):
        return 1.0/(4.0*np.cosh(0.5*x)**2)
    V = np.linspace(-6.0, 6.0, 25)
    w = np.array([0.0, 0.003, 0.01, -0.02, 2.0])
    W = np.array([0.2, 0.3, 0.25, 0.4, 0.5])
    r = None if sens is None else np.full(len(w), sens)
    x = (np.arange(20000) + 0.5)*5e-4
    A = ns.broaden(x, w[-1:], W[-1:], b=0.15, omega0=omega0,
                   sens=None if r is None else r[-1:])
    ref = mdf(V[:, None] - w[None, :-1]) @ W[:-1] \
        + mdf(V[:, None] - x[None, :]) @ A*5e-4
    kw = dict(b=0.15, omega0=omega0, sens=r)
    out = ns.thermal_didv(V, w, W, 1.0, **kw)
    assert np.max(np.abs(out - ref)) < 1e-3*np.max(ref)
    two = ns.thermal_didv(V, w, np.stack([W, W[::-1]], 1), 1.0, **kw)
    assert np.max(np.abs(two[:, 0] - out)) < 1e-12
    assert np.max(np.abs(two[:, 1] - ns.thermal_didv(V, w, W[::-1], 1.0,
                                                     **kw))) < 1e-12


@pytest.mark.parametrize("b,sens,w", [(1.0, None, 0.05), (0.6, 2.0, 0.04)])
def test_a_pole_with_a_wide_gaussian_share_is_not_a_line(b, sens, w):
    """At omega0 = T/4 (T = 1) a pole just below 0.05 with the width 1, or
    1.2 as adaptive broadening gives it at b = 0.6 and r = 2, has under
    10% of its weight in a log-Gaussian whose steep side is below the grid
    and the rest in a Gaussian of width T/4, reflected at w = 0, whose
    mean is 0.1 T away from the pole. dI/dV is then the convolution of
    the kernel, here by a quadrature 80 times finer than the grid; the
    line at the pole is 3.5% of the peak off."""
    def mdf(x):
        return 1.0/(4.0*np.cosh(0.5*x)**2)
    V = np.linspace(-6.0, 6.0, 25)
    r = None if sens is None else np.array([sens])
    x = (np.arange(50000) + 0.5)*2e-4
    A = ns.broaden(x, np.array([w]), np.array([1.0]), b=b, omega0=0.25,
                   sens=r)
    ref = mdf(V[:, None] - x[None, :]) @ A*2e-4
    out = ns.thermal_didv(V, np.array([w]), np.array([1.0]), 1.0, b=b,
                          sens=r)
    assert np.max(np.abs(out - ref)) < 5e-3*np.max(ref)
    line = mdf(V - w)
    assert np.max(np.abs(line - ref)) > 2e-2*np.max(ref)
