"""Regressions of the 2026-12-23 hole hunt, NRG routes:

1. two channels whose short interleaved chains give every site to one of
   them;
2. the certificates of the truncation: the entropy that the discarded states
   hold (nrgthermo) and the separation of scales of a cut (nrgspectral);
3. a Josephson current averaged over meshes on the two sides of the 0-pi
   transition."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgpairing, nrgspectral, nrgthermo
from test_impurity_cluster_nrg import modes

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

R2 = np.sqrt(2.0)
SZ1, SP1 = np.diag([1.0, 0.0, -1.0]), np.diag([R2, R2], 1) # a spin 1


# ---------------------------------------------------------------------------
# 1. a channel with one site
# ---------------------------------------------------------------------------

def test_a_channel_left_with_one_site():
    """On two sites per channel this mesh gives the two merged sites to
    channel 1. With J0 = 0 the site of channel 0 is a spectator, so the
    impurity is that of one channel on the chain of channel 1: its entropy,
    its T chi and the spectrum of a tip on channel 1."""
    Hc, labels = np.diag([0.1, 0.0, 0.1]), [2, 0, -2]
    J, two = [0.0, 0.6], dict(n=2, Lambda=4.743, D=1.539, mesh="zp",
                              step="interleaved", keep=None)
    th = nrgspectral.channel_thermo(Hc, labels, [(SZ1, SP1)]*2, J,
                                    beta_bar=1.5, **two)
    assert [len(e) for e, _ in th["chains"]] == [1, 3]
    one = dict(n=3, wilson=th["chains"][1], keep=None, D=1.539,
               Lambda=4.743)
    ref = nrgspectral.channel_thermo(Hc, labels, [(SZ1, SP1)], J[1:],
                                     beta_bar=1.5, **one)
    for key in ("T", "S_imp", "Tchi_imp"):
        assert np.allclose(th[key], ref[key], rtol=1e-10, atol=1e-10)
    kw = dict(T=0.05, bins_per_decade=None)
    a = nrgspectral.channel_poles(
        Hc, labels, [(SZ1, SP1)]*2, J, **two, **kw,
        tips=nrgspectral.tunneling_tips([0.0, 0.7], [0.0, 0.4], SZ1, SP1))
    b = nrgspectral.channel_poles(
        Hc, labels, [(SZ1, SP1)], J[1:], **one, **kw,
        tips=nrgspectral.tunneling_tips([0.7], [0.4], SZ1, SP1))
    zs = np.linspace(-2.0, 2.0, 81) + 0.05j
    A, B = [np.sum(r.weight/(zs[:, None] - r.omega), axis=1) for r in (a, b)]
    assert np.max(np.abs(A - B)) < 1e-9*np.max(np.abs(B))


# ---------------------------------------------------------------------------
# 2. the truncation says when it is too hard
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("n,Lambda,D,z,mesh", [
    (21, 4.692, 1.464, 0.008, "mean"), # the first hoppings do not fall
    (21, 2.681, 1.165, 0.369, "mean"),
    (22, 4.077, 1.458, 0.117, "zp")])
def test_a_free_moment_that_loses_its_entropy_warns(n, Lambda, D, z, mesh):
    """A free moment has S = ln 2 and T chi = 1/4 at every temperature. On
    these meshes keep = 300 loses 0.06 to 0.4 of the entropy, and the
    entropy of the discarded states says so."""
    with pytest.warns(RuntimeWarning, match="raise keep"):
        r = nrgthermo.kondo_nrg(n, J=0.0, Lambda=Lambda, D=D, z=z, mesh=mesh,
                                keep=300)
    assert np.max(np.abs(r.S_imp - np.log(2.0))) > 0.03
    assert np.max(r.cut_entropy) > nrgthermo.CUT_ENTROPY_TOL


@pytest.mark.parametrize("B", [0.0, 1e-9]) # by multiplet and by S^z_tot
def test_a_converged_free_moment_is_quiet(B):
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = nrgthermo.kondo_nrg(12, J=0.0, Lambda=4.0, keep=300, B=B)
    assert np.max(np.abs(r.S_imp - np.log(2.0))) < 1e-4
    assert np.max(r.cut_entropy) < nrgthermo.CUT_ENTROPY_TOL


def level(e, B=0.0, **kw):
    """A level at e with U = 0 in a field B."""
    c = modes(2)
    n = [x.T @ x for x in c]
    H = e*(n[0] + n[1]) + 0.5*B*(n[0] - n[1])
    E, F, ops = nrgspectral.dense_cluster_blocks(
        H, c[0::2], c[1::2], v=[1.0], tips={"d": 0}, **kw)
    return nrgspectral.fermion_impurity_shell(E, F, ops,
                                              parity=bool(kw))


def test_a_cut_without_separation_of_scales_warns():
    """The spectrum of a free level against the one-body H of the same
    chain. With 16 states the cut is at the scale of the next hopping: the
    curve is wrong and the run warns. With 800 states the curve is right and
    nothing warns."""
    es = np.linspace(-0.6, 0.6, 61)

    def run(keep):
        r = nrgspectral.impurity_poles(level(0.02), 0.03, n=12, Lambda=3.0,
                                       D=0.5, keep=keep)
        h = np.diag(np.append(0.02, r.eps))
        t = np.append(r.tD, r.t)
        e, V = np.linalg.eigh(h + np.diag(t, 1) + np.diag(t, -1))
        kw = dict(b=0.6, omega0=0.01)
        ref = nrgspectral.broaden(es, e, V[0]**2, **kw)
        w, W = r.by_operator["d_up"]
        A = nrgspectral.broaden(es, w, W, **kw)
        return r.cut_ratio, np.max(np.abs(A - ref))/np.max(ref)
    with pytest.warns(RuntimeWarning, match="raise keep"):
        hard, wrong = run(16)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        soft, right = run(800)
    assert hard < nrgspectral.CUT_RATIO_MIN < soft
    assert right < 0.03 and wrong > 2.0*right


# ---------------------------------------------------------------------------
# 3. meshes on the two sides of the 0-pi transition
# ---------------------------------------------------------------------------

def bdg_in_a_field(e, B, info, Deltas):
    """The BdG matrix, in the basis (c_up, c^dag_dn), of a free level at e in
    the field B between the leads of info, which feel no field: its ground
    energy and whether its ground state is odd; and the field at which the
    first level crosses zero, where the ground state becomes odd."""
    ns = info["result"].nshells - 1 + 2 # the start shell has a site per lead
    chan, N = np.asarray(info["site_channels"][:ns]), 1 + ns
    h, last = np.zeros((N, N)), {}
    h[0, 0] = e
    for k in range(ns):
        h[1 + k, 1 + k] = info["eps"][k]
        j = last.get(chan[k], 0)
        h[1 + k, j] = h[j, 1 + k] = info["t"][k]
        last[chan[k]] = 1 + k
    D = np.diag(np.append(0.0, np.asarray(Deltas)[chan]))
    M = np.block([[h, D], [D.conj(), -h]])
    g = np.linalg.inv(M)[np.ix_([0, N], [0, N])]
    Bc = 2.0/np.max(np.abs(np.linalg.eigvalsh(g)))
    M[0, 0] += 0.5*B
    M[N, N] += 0.5*B
    E = np.linalg.eigvalsh(M)
    egs = np.sum(E[E < 0.0]) + np.trace(h) - 0.5*B
    return egs, int(np.sum(E < 0.0) - N) % 2, Bc


def test_the_mean_current_of_a_0_and_a_pi_junction_warns():
    """A field on a free level between two leads brings an Andreev level to
    zero, where the ground state changes parity. The crossing field is a
    little different on the two meshes, and a field between the two values
    makes one mesh a 0 and the other a pi junction. The current of each mesh
    is the phase derivative of its BdG ground energy, and the mean of the two
    warns. Without the field both ground states are even."""
    e, phi, Delta, G = 0.03, 1.0, 0.1, (0.02, 0.03)

    def shell(B):
        return level(e, B=B, v2=[1.0])

    def gaps(p):
        return Delta*np.exp(1j*np.array([0.0, p]))
    kw = dict(n=2, D=1.0, keep=None)
    infos = [nrgpairing.junction_poles(shell(0.0), gaps(phi), G, z=z,
                                       check=False, **kw)[2]
             for z in (0.0, 0.5)]
    Bc = [bdg_in_a_field(e, 0.0, x, gaps(phi))[2] for x in infos]
    assert abs(Bc[0] - Bc[1]) > 1e-3*Bc[0]
    B = 0.5*sum(Bc)
    odd = [bdg_in_a_field(e, B, x, gaps(phi))[1] for x in infos]
    assert sorted(odd) == [0, 1]
    ref = [(bdg_in_a_field(e, B, x, gaps(phi + 1e-5))[0]
            - bdg_in_a_field(e, B, x, gaps(phi - 1e-5))[0])/2e-5
           for x in infos]
    run = dict(kw, nz=2, info=True)
    with pytest.warns(RuntimeWarning, match="0-pi"):
        _, _, out = nrgpairing.josephson_current(
            shell(B), (Delta, Delta), G, [phi], **run)
    assert out["parity"][:, 0].tolist() == odd
    assert out["crossing"].all() and not out["converged"]
    assert np.allclose(out["I_z"][:, 0], ref, rtol=0.0, atol=1e-7)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # short chains
        _, _, out = nrgpairing.josephson_current(
            shell(0.0), (Delta, Delta), G, [phi], **run)
    assert not out["crossing"].any() and not out["parity"].any()
