"""The sweeps of the correction vector on charge blocks
(pyitensor/blockresolvent.py) against ED and against the dense sweeps."""
import numpy as np
import pytest

from dmrgpy.pyitensor import blockresolvent
from test_block_kpm import _hubbard, _spins


def _ladder(c):
    return c.Sx[2] - 1j*c.Sy[2], c.Sx[3] + 1j*c.Sy[3]


def _far():
    """A chain with a hopping to the second neighbour: the start of its
    dense sweeps is expanded."""
    c = _spins()
    c.set_hamiltonian(c.hamiltonian + 0.4*sum(c.SS(i, i + 2)
                                              for i in range(6)))
    return c


CASES = {
    "local": (_spins, lambda c: (c.Sz[3], c.Sz[3])),
    "pair": (_spins, lambda c: (c.Sz[2], c.Sz[5])),
    "complex H": (lambda: _spins(dm=0.4), lambda c: (c.Sz[2], c.Sz[5])),
    "ladder operators": (lambda: _spins(dm=0.4), _ladder),
    "second neighbour": (_far, lambda c: (c.Sz[3], c.Sz[3])),
    "hubbard": (_hubbard, lambda c: (c.Cup[1], c.Cdagup[2])),
}


def _spy(monkeypatch, mode):
    taken = []
    start = blockresolvent.start

    def spy(*args, **kwargs):
        out = start(*args, **kwargs)
        taken.append(out is not None)
        return out
    monkeypatch.setattr(blockresolvent, "ENABLED", mode)
    monkeypatch.setattr(blockresolvent, "start", spy)
    return taken


def _curve(c, ops, es, mode="DMRG", submode="CVM_explicit"):
    return c.get_dynamical_correlator(mode=mode, submode=submode, name=ops(c),
                                      es=es, delta=0.2)[1]


@pytest.mark.parametrize("case", list(CASES))
def test_curve_against_ed(case, monkeypatch):
    make, ops = CASES[case]
    taken = _spy(monkeypatch, "always")
    c = make()
    c.maxm = c.cvm_maxm = 40
    c.nsweeps = 14
    es = np.linspace(0.3, 3, 5)
    ed = _curve(c, ops, es, "ED", "INV")
    y = _curve(c, ops, es)
    assert any(taken)
    assert np.max(np.abs(y - ed)) < 1e-6*np.max(np.abs(ed))


def test_a_vector_that_mixes_charges_stays_dense(monkeypatch):
    taken = _spy(monkeypatch, "always")
    c = _spins()
    ops = lambda c: (c.Sx[3], c.Sx[3])
    es = np.array([1.0])
    y = _curve(c, ops, es)
    assert taken and not any(taken)
    assert y == pytest.approx(_curve(c, ops, es, "ED", "INV"), abs=1e-6)


def test_truncated_solve_against_the_dense_one(monkeypatch):
    """14 sites at a bond dimension that truncates the vector."""
    c = _spins(14)
    c.maxm, c.nsweeps = 60, 14
    c.get_gs()
    es = np.array([0.6, 1.4])
    ops = lambda c: (c.Sz[7], c.Sz[7])

    def curve(mode, m):
        monkeypatch.setattr(blockresolvent, "ENABLED", mode)
        c.cvm_maxm = m
        return _curve(c, ops, es)
    ref = curve(False, 80)
    block, dense = (np.max(np.abs(curve(m, 24) - ref)) for m in ("always", False))
    assert block < 2*dense + 1e-8*np.max(np.abs(ref))
