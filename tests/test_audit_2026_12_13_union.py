"""Regression of finding 12 of docs/audit_2026_12_13_hole_hunt.md: the
union of the hand-over (nrgclustermps._union_basis) takes the blocks
between two flip images from blocks it computes anyway,
<R g|O|R h> = <g|R^T O R|h>, with R^T O R = O for the Gram matrix, N and
the block H at B = 0, -S^z for S^z, -f_dn for f_up and f_up for f_dn, and
the enriched generators a R|g> = R (R^T a R)|g> (R^T a_up R = -a_dn,
R^T a_dn R = a_up, the daggers alike). The tips are contracted in full.

The head is the dimer of test_nrgclustermps.py on 4 Wilson sites at
maxm 32 and T > 0, so the scan states, the spin state and the members of
the head join the union. UNION_FLIP_SHORTCUT = False is the reference,
every block contracted."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps
from test_impurity_cluster_nrg import CLUSTERS, resolvent
from test_nrgclustermps import TD, hcluster, wilson

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])
T = 0.03
K0 = 1
TIPS = {"o1": 1}
_HEADS = {}


def head(version):
    """The scanned head of the dimer and the states that join it at T,
    solved once per backend."""
    if version not in _HEADS:
        np.random.seed(0)
        eps, t = wilson(4)
        fc = nrgclustermps.cluster_head_chain(
            hcluster(CLUSTERS["dimer"]), [0.6, 0.8], TD, eps, t,
            itensor_version=version, maxm=32)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c, _, _ = nrgclustermps.charge_scan(fc)
            states = nrgclustermps._auto_states(c, T, "auto", "test")
        _HEADS[version] = (c, states)
    return _HEADS[version]


def unions(c, states, enrich, monkeypatch):
    """The union of handover_shell at K0 with and without the shortcut,
    on the same exports, and the operators handover_shell reads."""
    p = len(c.impurity) + K0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exports, _ = nrgclustermps._su2_exports(c, nrgmps.Export(c), None,
                                                states, "test")
    hb, fu, fd = nrgmps.block_hamiltonian(c, p), c.Cup[p], c.Cdn[p]
    tip = c.Cdagup[c.orbital_pos[TIPS["o1"]]]
    flips = [(fu, (fd, -1.0)), (fd, (fu, 1.0)), (hb, 1.0)]
    out = {}
    for on in (True, False):
        monkeypatch.setattr(nrgclustermps, "UNION_FLIP_SHORTCUT", on)
        with warnings.catch_warnings():
            warnings.filterwarnings("error", message="_union_basis")
            out[on] = nrgclustermps._union_basis(
                c, exports, p, TIPS, flip=True, enrich=enrich,
                tol=nrgclustermps.ENRICH_TOL, flips=flips)
    return out, hb, fu, fd, tip


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("enrich", [False, True])
def test_the_blocks_of_the_union_are_those_without_the_shortcut(
        version, enrich, monkeypatch):
    """Every block matrix of the union in its generators (G, N, S^z, H
    with symmetric=True and False, f_up, f_dn and the tip) is the one
    contracted block by block, to 1e-12 of its largest entry (the
    relations hold to 1.5e-15 on the trimer of the finding), with no
    fallback warning; the labels and the size of the union are the same,
    and so are the levels of H in the graded basis, to the rounding the
    Gram cut amplifies (1e-9, as in test_nrgclustermps_task_stop.py)."""
    c, states = head(version)
    out, hb, fu, fd, tip = unions(c, states, enrich, monkeypatch)
    (bm1, lab1, n1), (bm0, lab0, n0) = out[True], out[False]
    assert n1 == n0
    assert list(lab1) == list(lab0)
    cases = [("G", None, None, True),
             ("N", bm1.charges[0], bm0.charges[0], True),
             ("Sz", bm1.charges[1], bm0.charges[1], True),
             ("H sym", hb, hb, True), ("H", hb, hb, False),
             ("f_up", fu, fu, False), ("f_dn", fd, fd, False),
             ("tip", tip, tip, False)]
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message="_union_basis")
        for name, op1, op0, sym in cases:
            a, b = bm1.blocks(op1, sym), bm0.blocks(op0, sym)
            dev = np.max(np.abs(a - b))/np.max(np.abs(b))
            print(version, enrich, name, a.shape, dev)
            assert dev < 1e-12, name
        h1, h0 = bm1(hb, True), bm0(hb, True)
    e1 = np.linalg.eigvalsh(0.5*(h1 + h1.T))
    e0 = np.linalg.eigvalsh(0.5*(h0 + h0.T))
    assert np.max(np.abs(e1 - e0)) < 1e-9*np.max(np.abs(e0))


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("basis", ["joined", "enriched"])
def test_the_tail_poles_are_those_without_the_shortcut(version, basis,
                                                       monkeypatch):
    """tail_poles at T > 0 with and without the shortcut: the resolvent
    of the poles of the tip agrees to 1e-10 of its largest value. A first
    call solves and caches what the two compared calls share."""
    c, states = head(version)
    kw = dict(keep=None, T=T, basis=basis, states=states)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nrgclustermps.tail_poles(c, K0, TIPS, **kw)
        r = {}
        for on in (True, False):
            monkeypatch.setattr(nrgclustermps, "UNION_FLIP_SHORTCUT", on)
            with warnings.catch_warnings():
                warnings.filterwarnings("error", message="_union_basis")
                r[on] = nrgclustermps.tail_poles(c, K0, TIPS, **kw)
    assert r[True].chi == r[False].chi
    for k in r[False].by_operator:
        a = resolvent(*r[True].by_operator[k])
        b = resolvent(*r[False].by_operator[k])
        dev = np.max(np.abs(a - b))/np.max(np.abs(b))
        print(version, basis, k, r[False].chi, dev)
        assert dev < 1e-10


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("basis", ["joined", "enriched"])
def test_the_shortcut_skips_the_blocks_between_flip_images(version, basis,
                                                           monkeypatch):
    """handover_shell contracts fewer blocks by the pairs of two flip
    images, less two checked in full per operator: with m images among
    n = 2m generators, m(m+1)/2 - 2 for each of G, N, S^z and H (the
    blocks j >= i) and m^2 - 2 for each of f_up and f_dn (whose blocks
    between generators that are not images serve each other); the tip
    is contracted in full. A first call solves and caches what the two
    counted calls share (the multiplet of the head)."""
    c, states = head(version)
    counts = {}
    real_bm, real_ov = nrgmps.Export.block_matrix, nrgmps.Export.overlap

    def count(f):
        def g(self, *a, **k):
            counts["n"] += 1
            return f(self, *a, **k)
        return g
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nrgclustermps.handover_shell(c, K0, TIPS, basis=basis,
                                     states=states)
        n = {}
        monkeypatch.setattr(nrgmps.Export, "block_matrix", count(real_bm))
        monkeypatch.setattr(nrgmps.Export, "overlap", count(real_ov))
        for on in (True, False):
            monkeypatch.setattr(nrgclustermps, "UNION_FLIP_SHORTCUT", on)
            counts["n"] = 0
            nrgclustermps.handover_shell(c, K0, TIPS, basis=basis,
                                         states=states)
            n[on] = counts["n"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exports, _ = nrgclustermps._su2_exports(c, nrgmps.Export(c), None,
                                                states, "test")
    # the generators: every export and its image, times 1 + 4 per tip
    # orbital when enriched; half of them are images
    m = len(exports)*(1 + 4*len(set(TIPS.values()))
                      if basis == "enriched" else 1)
    spot = 2 if m > 1 else 1
    saved = 4*(m*(m + 1)//2 - spot) + 2*(m*m - spot)
    print(version, basis, m, n[False], n[True], saved)
    assert m > 1
    assert n[False] - n[True] == saved
    # the pairs of two images are a share of the union alone (27% of the
    # contraction time on the trimer of the finding)
    n_gen = 2*m
    union = 4*(n_gen*(n_gen + 1)//2) + (2 + len(TIPS))*n_gen**2
    assert saved/union > 0.1


@pytest.mark.parametrize("version", VERSIONS)
def test_a_wrong_image_falls_back_to_the_full_contraction(version,
                                                          monkeypatch):
    """An operator given the wrong image (H with R^T H R = -H, as a field
    would make it wrong) fails the check of two blocks contracted in full:
    the union warns and contracts its blocks in full, so the matrix is the
    one without the shortcut."""
    c, states = head(version)
    p = len(c.impurity) + K0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exports, _ = nrgclustermps._su2_exports(c, nrgmps.Export(c), None,
                                                states, "test")
    hb = nrgmps.block_hamiltonian(c, p)
    monkeypatch.setattr(nrgclustermps, "UNION_FLIP_SHORTCUT", True)
    bm, _, _ = nrgclustermps._union_basis(
        c, exports, p, TIPS, flip=True, enrich=False,
        tol=nrgclustermps.ENRICH_TOL, flips=[(hb, -1.0)])
    with pytest.warns(RuntimeWarning, match="contracted in full"):
        a = bm.blocks(hb, True)
    monkeypatch.setattr(nrgclustermps, "UNION_FLIP_SHORTCUT", False)
    bm0, _, _ = nrgclustermps._union_basis(
        c, exports, p, TIPS, flip=True, enrich=False,
        tol=nrgclustermps.ENRICH_TOL)
    b = bm0.blocks(hb, True)
    assert np.max(np.abs(a - b)) < 1e-12*np.max(np.abs(b))
