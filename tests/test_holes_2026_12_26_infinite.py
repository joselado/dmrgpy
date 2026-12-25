"""Holes filled on 2026-12-26 for infinite chains. References: exact limits."""

import numpy as np
import pytest

from test_holes_2026_12_25_infnh import VERSIONS, _chain


def _cluster(g):
    """-sx sz sx - g sz, free fermions with the band 2|g - e^{2ik}|."""
    return [(-8.0, [("Sx", 0), ("Sz", 1), ("Sx", 2)]), (-2 * g, [("Sz", 0)])]


def _cluster_band(g, k):
    return 2 * np.abs(g - np.exp(2j * np.asarray(k)))


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("method,n_uc", [("vumps", 1), ("vumps", 3),
                                         ("idmrg", 1), ("idmrg", 2)])
def test_cluster_ising_chain(version, method, n_uc):
    """A three-site term in a phase with edge modes: the energy and, from the
    state on a cell of one site, the band and the gap."""
    g = 0.3
    terms = [(c, [(a, s + i) for a, s in f]) for i in range(n_uc)
             for c, f in _cluster(g)]
    ic = _chain([2] * n_uc, terms, version, 12, method)
    k = 2 * np.pi * np.arange(400) / 400
    assert ic.gs_energy() == pytest.approx(-_cluster_band(g, k).mean() / 2,
                                           abs=1e-6)
    if method == "vumps" and n_uc == 1:
        for q in (0.3, 2.0):
            assert ic.excitation_energies(q)[0].real == pytest.approx(
                _cluster_band(g, q), abs=1e-3)
