"""Regression of the hand-over basis of a cluster head with 2Sz = 0
(docs/audit_2026_12_13_hole_hunt.md): a truncated head with 2Sz = 0 is not
an eigenstate of the flip of all spins R = exp(-i pi S^y_tot), so two
starts of one sector can give |GS> and R|GS> at the same energy, and the
plain left basis of each hands over the up or the down spectrum. On the
dimer of test_nrgclustermps_api.py at maxm 32 that gave two curves 4.3e-2
of the peak apart, chosen by the start. The joined basis is closed under
R for every 2Sz, so the tail of R|GS> is the tail of |GS> up to the cut
of the flipped directions at JOIN_TOL."""

import functools
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import GAMMA, KW, MODEL, TIPS, V, Z

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])


def _head(version):
    """The head of cluster_poles on the dimer at maxm 32, task=False,
    with the arguments its tail gets."""
    got = []
    real = nrgclustermps.head_tail_poles

    @functools.wraps(real) # keeps the signature that cluster_poles checks
    def grab(c, k0, tips, **k):
        got.append((c, k0, dict(tips), k["wilson"], k["keep"]))
        return real(c, k0, tips, **k)

    kw = dict(KW, z=Z, nkry=20, maxm=32, keep=200, task=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nrgclustermps.head_tail_poles = grab
        try:
            nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                                        itensor_version=version, **kw)
        finally:
            nrgclustermps.head_tail_poles = real
    return got[0]


def _weights(c, k0, tips, wil, keep, basis):
    """The tail weight of the tip from the head and from its flip R|GS>."""
    ex = nrgmps.Export(c)
    exr = ex.flipped(nrgmps.spin_flip_matrix(c, ex))
    out = []
    for e in (ex, exr):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            t = nrgclustermps.tail_poles(c, k0, tips, wilson=wil, keep=keep,
                                         T=0.0, export=e, basis=basis)
        out.append(float(np.sum(t.by_operator["o0_up"][1])))
    return out, t.chi


@pytest.mark.parametrize("version", VERSIONS)
def test_the_tail_of_a_flipped_head_is_the_tail_of_the_head(version):
    """With the joined basis (the default) the tail of R|GS> is that of
    |GS> up to the JOIN_TOL cut, for a head with 2Sz = 0. With the plain basis
    the two differ whenever the truncated head is not closed under R
    (2.2e-3 of the tail weight measured on v3), which is what made the
    route give two outcomes."""
    c, k0, tips, wil, keep = _head(version)
    assert c.head_sector["Sz"] == 0
    assert nrgclustermps.DEFAULT_BASIS == "joined"
    (w, wr), chi = _weights(c, k0, tips, wil, keep, "joined")
    # measured over three heads per backend: joined 1.8e-6 to 5.4e-5 of
    # the weight alone and 1.8e-4 on v3 after the other cluster tests (the
    # JOIN_TOL cut of the flipped directions is not symmetric between |GS>
    # and R|GS>), plain 9.3e-4 to 3.1e-3; the bound is below every plain
    # value measured
    assert abs(w - wr) <= 5e-4*abs(w)
    # the plain basis is the one left open under R; how far it moves
    # depends on the start, so only its size against the joined one
    _, chi_plain = _weights(c, k0, tips, wil, keep, "plain")
    assert chi >= chi_plain
