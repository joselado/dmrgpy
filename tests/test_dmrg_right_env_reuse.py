"""pyitensor's dmrg() hands the right environments the backward half-sweep
built to the next sweep instead of building them again. They are the same
contractions on the same tensors, so a solve must be bit-identical to one
that rebuilds them at every sweep, with and without a sector penalty."""

import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.pyitensor import dmrg as dm


def _solve(sector):
    n = 10
    sc = spinchain.Spin_Chain(["1/2"] * n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.SS(i, i + 1) + 0.3 * sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 16, 5
    if sector:
        sc.set_conserved_sector(Sz=0)
    np.random.seed(3)
    e = sc.gs_energy(mode="DMRG")
    rec = [r["energy"] for r in sc._session.gs_sweep_record()]
    return e, rec


@pytest.mark.parametrize("sector", [False, True])
def test_reused_environments_give_the_same_solve_bit_for_bit(monkeypatch,
                                                             sector):
    if sector:  # the dense sweep in a sector, not the block route
        from dmrgpy.pyitensor import qndmrg
        monkeypatch.setattr(qndmrg, "ENABLED", False)
    built = []
    sweep = dm._dmrg_one_sweep

    def counting(*args, **kwargs):
        built.append(kwargs.get("envs") is not None and "right" in kwargs["envs"])
        return sweep(*args, **kwargs)

    monkeypatch.setattr(dm, "_dmrg_one_sweep", counting)
    e_new, rec_new = _solve(sector)
    assert built[0] is False and built.count(True) >= 4

    def rebuilding(*args, **kwargs):
        kwargs["envs"] = None
        return sweep(*args, **kwargs)

    monkeypatch.setattr(dm, "_dmrg_one_sweep", rebuilding)
    e_ref, rec_ref = _solve(sector)
    assert e_new == e_ref
    assert rec_new == rec_ref
