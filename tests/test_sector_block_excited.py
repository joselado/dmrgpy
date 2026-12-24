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


def test_levels_where_every_hopping_skips_a_site():
    """Up and down modes on alternate sites, at fixed Nf and Sz: the sweeps
    open a missing charge only by the part of H|psi> in the first splits.
    The native chain, one site per orbital, is the reference."""
    n, out = 8, []
    for cls in (fermionchain.Spinful_Fermionic_Chain_Native,
                fermionchain.Spinful_Fermionic_Chain):
        for seed in range(1 if out == [] else 3):
            np.random.seed(seed)
            f = cls(n, itensor_version="python")
            h = 0
            for i in range(n - 1):
                for c, cd in ((f.Cup, f.Cdagup), (f.Cdn, f.Cdagdn)):
                    h = h - cd[i]*c[i + 1] - cd[i + 1]*c[i]
            for i in range(n):
                h = h + 4*f.Nup[i]*f.Ndn[i] + 0.13*i*f.Nup[i]
            f.set_hamiltonian(h)
            f.maxm, f.nsweeps = 80, 15
            f.set_conserved_sector(Nf=n, Sz=0)
            out.append(np.sort(np.real(f.get_excited(n=3))))
    for es in out[1:]:
        assert es == pytest.approx(out[0], abs=1e-4)


def test_a_start_without_blocks_takes_the_dense_route(monkeypatch):
    """The second level comes from the blocks, and the next ones from the
    dense sweeps next to it."""
    solve, calls = qndmrg.SectorExcited.solve, []

    def refuse(self, *args):
        calls.append(1)
        if len(calls) > 1:
            raise qndmrg.NotBlockable("a start outside the sector")
        return solve(self, *args)
    monkeypatch.setattr(qndmrg.SectorExcited, "solve", refuse)
    ref = _fermions().get_excited(n=4, mode="ED")
    es = _fermions().get_excited_states(n=4, purify=False)[0]
    assert len(calls) == 2
    assert es == pytest.approx(ref, abs=1e-6)
