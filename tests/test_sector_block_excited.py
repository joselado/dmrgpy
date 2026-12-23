"""The block-sparse excited states of a conserved sector on
itensor_version="python" (pyitensor/qndmrg.sector_excited) against ED
restricted to the sector, over several starts."""

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import qndmrg


def _spins():
    """A Dzyaloshinskii-Moriya term makes H complex, which tells a wrong
    conjugation of the overlap penalty."""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.SS(i, i + 1) + 0.3*(-1)**i*sc.Sz[i]
        h = h + 0.4*(sc.Sx[i]*sc.Sy[i + 1] - sc.Sy[i]*sc.Sx[i + 1])
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    return sc


def _fermions():
    n = 7
    f = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - f.Cdag[i]*f.C[i + 1] - f.Cdag[i + 1]*f.C[i]
        h = h + 2*f.N[i]*f.N[i + 1] + 0.1*i*f.N[i]
    f.set_hamiltonian(h)
    f.set_conserved_sector(Nf=3)
    return f


@pytest.mark.parametrize("model", [_spins, _fermions])
def test_levels_of_a_sector_against_ed(model, monkeypatch):
    solves = []
    solve = qndmrg.SectorExcited.solve
    monkeypatch.setattr(qndmrg.SectorExcited, "solve",
                        lambda self, *a: (solves.append(1), solve(self, *a))[1])
    ref = model().get_excited(n=5, mode="ED")
    for seed in range(3):
        np.random.seed(seed)
        es, wfs = model().get_excited_states(n=5, purify=False)
        assert es == pytest.approx(ref, abs=1e-6)
        S = np.array([[a.dot(b) for a in wfs] for b in wfs])
        assert np.abs(S - np.eye(5)).max() < 1e-5
    assert len(solves) >= 12
