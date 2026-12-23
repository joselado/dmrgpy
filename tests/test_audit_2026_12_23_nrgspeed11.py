"""Three faster routes of the NRG spectra against the routes they replace:
the cells of adaptive broadening summed by a compiled loop, the
thermodynamics of a spin on one or two channels by spin multiplet, and the
broadening at one width summed within the cut of the kernel."""

import numpy as np
import pytest

from dmrgpy import nrgspectral as ns, nrgsu2
from dmrgpy.ysrtk import cellkernel, sparsekernel, zaverage

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning",
    "ignore::RuntimeWarning")

SZ, SP = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
SZ1 = np.diag([1.0, 0.0, -1.0])
SP1 = np.sqrt(2.0)*np.diag([1.0, 1.0], 1)


def _counted(monkeypatch, module, name):
    """Count the calls of the compiled loop name of module."""
    calls, loop = [], getattr(module, name)

    def spy(*args):
        calls.append(1)
        return loop(*args)
    monkeypatch.setattr(module, name, spy)
    return calls


def _level():
    """An Anderson level off particle-hole symmetry."""
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    cu, cd = np.kron(a, I), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        -0.05*(nu + nd) + 0.12*nu @ nd, [cu], [cd]))


# the cells of adaptive broadening

@pytest.mark.parametrize("T,kw", [
    (0.0, dict(su2="auto")), (2e-3, dict(su2="auto")),
    (0.0, dict(su2=False)), (2e-3, dict(su2=False, store="disk")),
    (2e-3, dict(su2=False, store="full"))],
    ids=["su2-T0", "su2-T", "abelian-T0", "disk-T", "full-T"])
def test_the_compiled_cells_are_the_numpy_cells(monkeypatch, T, kw):
    """The binned poles of a truncated Anderson level with adaptive
    broadening, their weights and their sensitivities (as resolvents), and
    the curve that is read from them, from the compiled loop and from
    the NumPy sums, on multiplets and on (Q, 2Sz), at T = 0 and T > 0,
    where the discarded pairs are binned on a mesh that grows."""
    calls = _counted(monkeypatch, cellkernel, "cell_sum")
    es = np.concatenate([-np.geomspace(0.3, 1e-4, 30),
                         np.geomspace(1e-4, 0.3, 30)])
    z = np.array([-0.05 + 0.01j, 1e-3 + 1e-3j, 0.07 + 0.02j])
    out = {}
    for loop in (True, False):
        monkeypatch.setattr(ns, "CELL_LOOP", loop)
        n0 = len(calls)
        r = ns.impurity_poles(_level(), 0.01, n=12, Lambda=2.5, D=1.0, z=0.3,
                              keep=60, T=T, adaptive=True, **kw)
        assert (len(calls) > n0) == loop
        assert r.su2 == (kw["su2"] == "auto")
        G = np.array([np.sum(W/(x - r.omega)) for x in z
                      for W in (r.weight, r.weight*r.sens)])
        A = ns.curve(es, r.omega, r.weight, T=T, omega_N=r.omega_n[-1],
                     b=0.3, sens=r.sens)
        out[loop] = (G, A, r.total)
    for a, b in zip(out[True][:2], out[False][:2]):
        assert np.max(np.abs(a - b)) < 1e-11*np.max(np.abs(b))
    assert out[True][2] == pytest.approx(out[False][2], rel=1e-12)


def test_cells_of_poles_far_apart():
    """Poles over thirty decades, of both signs and at w = 0, on a mesh that
    grows and then added to one with a top bin below some of them: every
    frequency bin holds the weight that the fixed mesh gives it."""
    rng = np.random.default_rng(2)
    w = 10.0**rng.uniform(-28, 2, 4000)*rng.choice([-1.0, 1.0], 4000)
    w[:5] = 0.0
    W, r = rng.normal(size=4000), 10.0**rng.uniform(-3, 1, 4000)
    W[::7] = 0.0
    grow = ns._Collector(200, 1e-25, None, cells=True)
    for part in (slice(0, 1500), slice(1500, None)):
        grow.add(w[part], W[part], r[part])
    top = ns._Collector(200, 1e-25, 1.0, cells=True)
    top.add(w, W, r)
    top.absorb(grow, 0.5)
    fixed = ns._Collector(200, 1e-25, 1.0)
    fixed.add(w, 1.5*W)
    top.cells.flush()
    got = np.bincount(top.cells.keys//ns.R_BINS, weights=top.cells.vals[0],
                      minlength=1 + 2*fixed.nb)
    ref = np.zeros(1 + 2*fixed.nb)
    ref[0], ref[1::2], ref[2::2] = fixed.zero, fixed.pos, fixed.neg
    assert np.max(np.abs(got - ref)) < 1e-12*np.max(np.abs(ref))


# the thermodynamics of a spin on one or two channels

def _dimer():
    Hc, Sz, Sp, s2 = ns._heisenberg_cluster(2, 0.1, 0.0)
    return Hc, s2, [(Sz[0], Sp[0]), (Sz[1], Sp[1])]


HALF = (np.zeros((2, 2)), [1, -1])


@pytest.mark.parametrize("imp,J,kw", [
    (HALF + ([(SZ, SP)],), [0.4], dict(Lambda=4.0)),
    (HALF + ([(SZ, SP)]*2,), [0.4, 0.38], dict(step="interleaved")),
    ((np.zeros((3, 3)), [2, 0, -2], [(SZ1, SP1)]*2), [0.4, 0.3], {}),
    (_dimer(), [0.4, 0.3], dict(step="interleaved"))],
    ids=["one", "interleaved", "spin1-pair", "dimer"])
def test_channel_thermo_on_multiplets_is_the_pass_on_sz(imp, J, kw):
    """S_imp, T chi_imp, the kept states and the levels of the last shell by
    (Q, 2Sz), under truncation, from the pass on spin multiplets (the
    default) and from the pass on the blocks of (Q, 2Sz)."""
    kw = dict(dict(n=10, keep=120, Lambda=8.0, beta_bar=1.5), **kw)
    a = ns.channel_thermo(*imp, J, **kw)
    b = ns.channel_thermo(*imp, J, su2=False, **kw)
    assert a["su2"] and not b["su2"]
    for k in ("S_imp", "Tchi_imp"):
        assert np.max(np.abs(a[k] - b[k])) < 1e-10
    assert np.array_equal(a["nkept"], b["nkept"])
    assert a["levels"].keys() == b["levels"].keys()
    for lab, e in b["levels"].items():
        assert np.allclose(a["levels"][lab], e, rtol=0, atol=1e-9)


def test_a_weak_field_on_a_free_moment_keeps_the_sz_pass():
    """A decoupled level with one electron, whose empty state lies at 5 D,
    in a field of 1e-9 D: its entropy is ln 2 far above the field and 0 far
    below it. The field is 2e-10 of the spread of the start shell, so the
    conversion to multiplets accepts the shell (it would keep ln 2)."""
    Sz, Sp = np.zeros((3, 3)), np.zeros((3, 3))
    Sz[:2, :2], Sp[:2, :2] = SZ, SP
    imp = (np.diag([5e-10, -5e-10, 5.0]), [(1, 1), (1, -1), (0, 0)],
           [(Sz, Sp)])
    nrgsu2.multiplets(ns.channel_spin_shell(*imp, [0.0], tips={}, _Splus=Sp))
    th = ns.channel_thermo(*imp, [0.0], n=40, keep=300, beta_bar=1.5)
    assert not th["su2"]
    T, S = th["T"], th["S_imp"]
    assert np.max(np.abs(S[(T < 1e-4) & (T > 1e-7)] - np.log(2.0))) < 0.03
    assert abs(S[-1]) < 0.03 and T[-1] < 1e-10


def test_a_weak_exchange_anisotropy_keeps_the_sz_pass():
    """A spin 1 with a transverse exchange 1e-9 larger than the longitudinal
    one conserves S^z and not the total spin, so it has no multiplets; the
    isotropic one has them."""
    for x, su2 in ((1.0, True), (1.0 + 1e-9, False)):
        th = ns.channel_thermo(np.zeros((3, 3)), [2, 0, -2], [(SZ1, x*SP1)],
                               [0.4], n=3, keep=100)
        assert th["su2"] == su2


# the broadening at one width

def test_one_width_within_the_cut_is_the_full_kernel(monkeypatch):
    """The density of poles at zero, far below, near and above omega0 at
    points of any order, for two sets of weights, and dI/dV at T > 0:
    the sum within the cut of the kernel against the full kernel."""
    calls = _counted(monkeypatch, sparsekernel, "window_sum")
    rng = np.random.default_rng(4)
    xp = np.concatenate([[0.0, 1e-3], 10.0**rng.uniform(-7, 0, 300)])
    W = rng.normal(size=(len(xp), 2))
    x = rng.permutation(np.concatenate([[0.0, -0.1],
                                        10.0**rng.uniform(-6, 0.5, 300)]))
    om = xp*rng.choice([-1.0, 1.0], len(xp))
    es, T = np.linspace(-0.3, 0.3, 41), 4e-3
    out = {}
    for loop, at in ((True, 0), (False, np.inf)):
        monkeypatch.setattr(zaverage, "NUMBA_ENTRIES", at)
        n0 = len(calls)
        out[loop] = [zaverage._half_line_density(x, xp, W, 0.5, 1e-3),
                     zaverage._half_line_density(x, xp, W[:, :1], 1.2, 1e-3),
                     ns.thermal_didv(es, om, W, T, b=0.4)]
        assert (len(calls) > n0) == loop
    for a, b in zip(out[True], out[False]):
        assert a.shape == b.shape
        assert np.max(np.abs(a - b)) < 1e-12*np.max(np.abs(b))
