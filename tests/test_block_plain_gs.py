"""The late sweeps of a plain ground state on charge blocks
(pyitensor/qndmrg.plain_sweeps) against the dense sweeps."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import qndmrg


def _mixed_spins():
    r = np.random.default_rng(3)
    sc = spinchain.Spin_Chain(["1/2", "1", "3/2", "1/2", "1", "1/2"]*2,
                              itensor_version="python")
    h = sum(r.uniform(0.3, 1.5)*sc.SS(i, i + 1) for i in range(11))
    return sc, h + sum(0.3*r.normal()*sc.Sz[i] for i in range(12))


def _next_neighbor_hopping():
    fc = fermionchain.Fermionic_Chain(16, itensor_version="python")
    h = 0
    for i in range(15):
        h = h - fc.Cdag[i]*fc.C[i+1] - fc.Cdag[i+1]*fc.C[i] + fc.N[i]*fc.N[i+1]
    for i in range(14):
        h = h + 0.3*(fc.Cdag[i]*fc.C[i+2] + fc.Cdag[i+2]*fc.C[i])
    return fc, h - sum((0.4 + 0.05*i)*fc.N[i] for i in range(16))


def _hubbard(cls, n):
    fc = cls(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h - cd[i]*c[i+1] - cd[i+1]*c[i]
    return fc, h + sum(4*(fc.Nup[i] - .5)*(fc.Ndn[i] - .5) for i in range(n))


def _solve(make, mode, monkeypatch, maxm=40):
    used = []
    solve = qndmrg.plain_sweeps

    def spy(*args):
        out = solve(*args)
        used.append(out is not None)
        return out
    with monkeypatch.context() as m:
        m.setattr(qndmrg, "PLAIN", mode)
        m.setattr(qndmrg, "plain_sweeps", spy)
        np.random.seed(1)
        chain, h = make()
        chain.set_hamiltonian(h)
        chain.maxm, chain.nsweeps = maxm, 14
        return chain.gs_energy(), chain, any(used)


@pytest.mark.parametrize("make", [
    _mixed_spins, _next_neighbor_hopping,
    lambda: _hubbard(fermionchain.Spinful_Fermionic_Chain_Native, 8)],
    ids=["mixed spins", "next neighbor hopping", "hubbard"])
def test_block_sweeps_give_the_dense_ground_state(make, monkeypatch):
    e0, _, _ = _solve(make, False, monkeypatch)
    e1, chain, used = _solve(make, "always", monkeypatch)
    assert used
    assert e1 == pytest.approx(e0, abs=1e-9)
    # the state handed back is dense and gives the same energy
    assert chain.vev(chain.hamiltonian).real == pytest.approx(e1, abs=1e-9)


def test_a_chain_whose_hoppings_all_skip_a_site(monkeypatch):
    """Up and down modes on alternate sites: no update opens a charge that
    is missing, and the block sweeps ended 2e-5 too high at maxm=60."""
    make = lambda: _hubbard(fermionchain.Spinful_Fermionic_Chain, 10)
    e0, _, _ = _solve(make, False, monkeypatch, maxm=60)
    e1, _, used = _solve(make, "always", monkeypatch, maxm=60)
    assert not used
    assert e1 == pytest.approx(e0, abs=1e-9)
