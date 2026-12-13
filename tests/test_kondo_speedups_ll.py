"""The memory warning of the leading-log flow on the CPU (item 13 of
docs/kondo_speedup_plan.md): a flow with mem_gb=None that the model puts
above what the process can still take warns and names mem_gb."""

import warnings

import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.kondospectrumtk import edkondo, leadinglog


def _chain(n=3, field_y=False):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n - 1):
        h = h + 1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n):
        h = h + 0.3e-3*sc.Sz[i] + 0.1e-3*(sc.Sy[i] if field_y else sc.Sx[i])
    sc.set_hamiltonian(h)
    return sc


def test_a_flow_above_the_usable_memory_warns(monkeypatch):
    sc = _chain()
    ks = edkondo.KondoSpectrum(sc, 0, 0.)
    eV = np.linspace(-3e-3, 3e-3, 11) + 1e-5
    monkeypatch.setattr(leadinglog, "usable_memory", lambda: 1e3)
    with pytest.warns(RuntimeWarning, match="mem_gb"):
        ref = leadinglog.leading_log_dIdV(ks, eV, -0.05, U=0.2)
    for usable, kw in ((lambda: 1e3, dict(mem_gb=1.)), (lambda: None, {}),
                       (lambda: 1e15, {})):
        monkeypatch.setattr(leadinglog, "usable_memory", usable)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            got = leadinglog.leading_log_dIdV(ks, eV, -0.05, U=0.2, **kw)
        assert not any("can still take" in str(x.message) for x in w)
        assert np.max(np.abs(got - ref)) <= 1e-12*np.max(np.abs(ref))
