"""TASK enlarges its tangent space by itself where the curve is in doubt
(pyitensor/task.py, _remedy). On a weakly entangled state the one-site
space misses part of the excitation, with no spread above the broadening."""
import warnings

import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.pyitensor import task
from dmrgpy.taskdmrg import TaskPoleWarning


def _caught(f):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = f()
    return out, [x for x in w if issubclass(x.category, RuntimeWarning)]


def _lorentz(es, e, p, delta):
    return (delta/np.pi/((es[:, None] - e)**2 + delta**2)) @ p


def _one_magnon(version, seed=1, delta=0.3):
    """5 spins with one magnon, and the curve of Sx_1 on that state"""
    n, r = 5, np.random.default_rng(seed)
    J, b = 0.6 + r.random(n), r.normal(size=n)*0.5
    es = np.linspace(-6, 6, 61)
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm, c.nsweeps = 40, 14
    c.set_hamiltonian(sum(J[i]*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                                + 0.7*c.Sz[i]*c.Sz[i+1]) for i in range(n-1))
                      + sum(b[i]*c.Sz[i] for i in range(n)))
    ed = c.get_ED_obj()
    D = lambda O: ed.get_operator(O).toarray()
    H, m = D(c.hamiltonian), np.real(np.diag(D(sum(c.Sz))))
    k = np.nonzero(abs(m + 1.5) < 1e-9)[0]
    e, u = np.linalg.eigh(H[np.ix_(k, k)])
    x = np.zeros(2**n, complex)
    x[k] = u[:, 0]
    f, U = np.linalg.eigh(H)
    ref = _lorentz(es, f - e[0], abs(U.conj().T @ D(c.Sx[1]) @ x)**2, delta)
    c.set_conserved_sector(Sz=-3)
    call = lambda: c.get_dynamical_correlator(
        name=(c.Sx[1], c.Sx[1]), es=es, delta=delta, submode="TASK")[1]
    return call, ref


@pytest.mark.parametrize("version", ["python", 3])
def test_task_on_one_magnon(version):
    """the one-site tangent space alone is 12 percent off here"""
    call, ref = _one_magnon(version)
    y, w = _caught(call)
    assert np.max(abs(y - ref)) < 1e-3*ref.max()
    assert not w


@pytest.mark.parametrize("seed,delta", [(1, 0.3), (6, 0.8)])
def test_task_without_room_for_the_rounds_warns(monkeypatch, seed, delta):
    """the second curve is 15 percent off with a bound of the error below
    0.1"""
    monkeypatch.setattr(task, "AUTO_WORK", 0.0)
    monkeypatch.setattr(task, "AUTO_FACTOR", 0.0)
    call, ref = _one_magnon("python", seed, delta)
    y, w = _caught(call)
    assert np.max(abs(y - ref)) > 0.05*ref.max()
    assert any(issubclass(x.category, TaskPoleWarning) for x in w)
