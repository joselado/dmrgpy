"""The joined hand-over basis (nrgmps._joined_basis) takes two of the four
blocks of an operator from the others (JOINED_FLIP_SHORTCUT). R = (x)u is
real orthogonal, so <Ra|O|Rb> = <a|R^T O R|b>, the block of the image
R^T O R: N and the block H at B = 0 unchanged, -S^z, f_up -> -f_dn,
f_dn -> f_up, the tip vertices X^dag_s alike, and their anticommutators
to each other. For a real symmetric O, <Ra|O|b> = <a|O|Rb>^T. Each image
and each symmetry is checked first on a random probe basis
(JOINED_FLIP_TOL), and a wrong one falls back to the full contraction
with a warning. JOINED_FLIP_SHORTCUT = False is the reference, every
block contracted.

The heads: one spin on 7 Wilson sites (2Sz = 0, truncated at maxm 64, as
in test_sector_graded_bonds.py), 3 spins on 4 Wilson sites with the metal
under the middle one (2Sz = 1, as in test_nrgmps.py), and the dimer
cluster head of test_audit_2026_12_13_handover.py (2Sz = 0, maxm 32)."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgmps, ysr

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

U = 0.1
_HEADS = {}


def spin_head(kind, version):
    """(c, k0) of a solved spin head: "even" has 2Sz = 0, "odd" 2Sz = 1."""
    key = (kind, version)
    if key not in _HEADS:
        np.random.seed(0)
        if kind == "even":
            fc = ysr.spin_chain_on_metal(1, 7, JK=0.4*ysr.lambda_factor(4.0),
                                         Lambda=4.0, itensor_version=version)
            k0 = 2
        else:
            fc = ysr.spin_chain_on_metal(3, 4, site=1, JK=0.4, Js=0.3,
                                         Lambda=4.0, itensor_version=version)
            k0 = 1
        fc.maxm, fc.nsweeps = 64, 20
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c, _ = nrgmps.head_state(fc)
        assert c.head_sector["Sz"] == (0 if kind == "even" else 1)
        _HEADS[key] = (c, k0)
    return _HEADS[key]


def cluster_head(version):
    """(c, k0, tips, wilson, keep) of the dimer cluster head."""
    key = ("cluster", version)
    if key not in _HEADS:
        from test_audit_2026_12_13_handover import _head
        np.random.seed(0)
        _HEADS[key] = _head(version)
        assert _HEADS[key][0].head_sector["Sz"] == 0
    return _HEADS[key]


def spin_ops(c, k0):
    """p, the operators handover_shell reads (name, op, symmetric) and
    their images under the flip, as handover_shell gives them."""
    ns = nrgmps._layout(c)[0]
    p = ns + k0
    hb, fu, fd = nrgmps.block_hamiltonian(c, p), c.Cup[p], c.Cdn[p]
    Xs = ysr.tunneling_operators(c, U=U, site=ns)
    antis = [X*X.get_dagger() + X.get_dagger()*X for X in Xs]
    ops = [("H", hb, True), ("f_up", fu, False), ("f_dn", fd, False),
           ("X_up", Xs[0], False), ("X_dn", Xs[1], False),
           ("A_up", antis[0], True), ("A_dn", antis[1], True)]
    flips = [(hb, 1.0), (fu, (fd, -1.0)), (fd, (fu, 1.0)),
             (Xs[0], (Xs[1], -1.0)), (Xs[1], (Xs[0], 1.0)),
             (antis[0], (antis[1], 1.0)), (antis[1], (antis[0], 1.0))]
    return p, ops, flips


def cluster_ops(c, k0, tips):
    """The same for the cluster head, with the tip a^dag_up of the tip
    orbital (R^T a^dag_up R = -a^dag_dn)."""
    p = len(c.impurity) + k0
    hb, fu, fd = nrgmps.block_hamiltonian(c, p), c.Cup[p], c.Cdn[p]
    s = c.orbital_pos[list(tips.values())[0]]
    tu, td = c.Cdagup[s], c.Cdagdn[s]
    ops = [("H", hb, True), ("f_up", fu, False), ("f_dn", fd, False),
           ("tip_up", tu, False), ("tip_dn", td, False)]
    flips = [(hb, 1.0), (fu, (fd, -1.0)), (fd, (fu, 1.0)),
             (tu, (td, -1.0)), (td, (tu, 1.0))]
    return p, ops, flips


def heads(version, cluster=True):
    """(name, c, ex, p, ops, flips) for the two spin heads, and the cluster
    head with cluster=True."""
    out = []
    for kind in ("even", "odd"):
        c, k0 = spin_head(kind, version)
        out.append((kind, c, nrgmps.Export(c)) + spin_ops(c, k0))
    if not cluster:
        return out
    c, k0, tips, _, _ = cluster_head(version)
    out.append(("cluster", c, nrgmps.Export(c)) + cluster_ops(c, k0, tips))
    return out


@pytest.mark.parametrize("version", ["python"])
@pytest.mark.parametrize("cluster", [False, True], ids=["spin", "cluster"])
def test_the_blocks_of_the_joined_basis_are_those_without_the_shortcut(
        version, cluster, monkeypatch):
    """Every block matrix of the joined basis in [left basis, its flip]
    (N, S^z, H, f_up, f_dn, the tip vertices and their anticommutators,
    or the tip operators of the cluster) is the one contracted block by
    block, to 1e-12 of its largest entry (the relations hold to 2.3e-15
    on a spin head), with no fallback warning, at 2Sz = 0 and 2Sz = 1;
    the labels are the same, and so is the matrix in the joined basis,
    to 1e-9. The case "spin" takes the two spin heads only, and the case
    "cluster" (full suite) adds the cluster head."""
    for name, c, ex, p, ops, flips in heads(version, cluster):
        Nop, Szop = nrgmps.block_charges(c, p)
        cases = [("N", Nop, True), ("Sz", Szop, True)] + ops
        got = {}
        for on in (True, False):
            monkeypatch.setattr(nrgmps, "JOINED_FLIP_SHORTCUT", on)
            with warnings.catch_warnings():
                warnings.filterwarnings("error", message="_joined_basis")
                bm, labels = nrgmps._joined_basis(c, ex, p, Nop, Szop,
                                                  flips=flips)
                got[on] = (labels, {k: (bm.blocks(op, sym), bm(op, sym))
                                    for k, op, sym in cases})
        assert list(got[True][0]) == list(got[False][0])
        for k, _, _ in cases:
            # the blocks to rounding; the joined basis divides by the
            # square root of weights down to JOIN_TOL^2, so its matrix to
            # 1e-9 (as the graded levels of test_audit_2026_12_13_union.py)
            for a, b, tol in zip(got[True][1][k], got[False][1][k],
                                 (1e-12, 1e-9)):
                dev = np.max(np.abs(a - b))/np.max(np.abs(b))
                print(version, name, k, a.shape, dev)
                assert dev < tol, (name, k)


@pytest.mark.parametrize("version", ["python"])
def test_a_wrong_image_falls_back_to_the_full_contraction(version,
                                                          monkeypatch):
    """An operator given the wrong image (H with R^T H R = -H, f_up with
    +f_dn) or called symmetric when it is not (f_up) fails the probe
    check: the joined basis warns and contracts its blocks in full, so
    the matrix is the one without the shortcut."""
    c, k0 = spin_head("odd", version)
    ex = nrgmps.Export(c)
    p, ops, _ = spin_ops(c, k0)
    hb, fu, fd = ops[0][1], ops[1][1], ops[2][1]
    Nop, Szop = nrgmps.block_charges(c, p)
    monkeypatch.setattr(nrgmps, "JOINED_FLIP_SHORTCUT", False)
    ref, _ = nrgmps._joined_basis(c, ex, p, Nop, Szop)
    monkeypatch.setattr(nrgmps, "JOINED_FLIP_SHORTCUT", True)
    bm, _ = nrgmps._joined_basis(c, ex, p, Nop, Szop,
                                 flips=[(hb, -1.0), (fu, (fd, 1.0))])
    for op, sym in ((hb, True), (fu, False)):
        with pytest.warns(RuntimeWarning, match="contracted in full"):
            a = bm.blocks(op, sym)
        b = ref.blocks(op, sym)
        assert np.max(np.abs(a - b)) < 1e-12*np.max(np.abs(b))
    bm, _ = nrgmps._joined_basis(c, ex, p, Nop, Szop)
    with pytest.warns(RuntimeWarning, match="contracted in full"):
        a = bm.blocks(fu, True)
    b = ref.blocks(fu, False)
    assert np.max(np.abs(a - b)) < 1e-12*np.max(np.abs(b))
