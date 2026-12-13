"""The second hole hunt of 2026-12-06: the certificate of submode="CVMimag".

What is pinned: the leave-one-out spread of the continuation does not see
the bias of a grid 40 delta above the axis (with exact inputs, an 8-site
Heisenberg chain at delta=0.1 is 0.16 of the peak off with a spread of
0.013, and the call was silent), so every call also continues through a
second grid at 20 delta and warns on the distance between the two
curves, info["bias"]; it stays silent where the curve is close to ED."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, cvm, spinchain


def _backend(version):
    marks = ()
    if version == 3:
        marks = pytest.mark.skipif(not cppext.available(3),
            reason="needs the compiled itensor_version=3 extension")
    return pytest.param(version, id="v3" if version == 3 else str(version),
                        marks=marks)


def _heisenberg(version, n):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 64, 12
    return sc


def _exact_inputs(c, A, B):
    """_continuation_inputs replaced by the exact resolvent
    <GS|A (z-H)^-1 B|GS> of the dense Hamiltonian"""
    td = lambda m: m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    ed = c.get_ED_obj()
    ev, U = np.linalg.eigh(td(ed.MO2matrix(c.hamiltonian)))
    g = U[:, 0]
    M = (g.conj() @ td(ed.MO2matrix(A)) @ U)*(U.conj().T @ td(ed.MO2matrix(B)) @ g)
    def inputs(self, X, Y, wf, zs, rep):
        zs = np.asarray(zs)
        return np.sum(M[None, :]/(zs[:, None]-ev[None, :]), axis=1)
    return inputs


def _run(c, name, es, delta):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        _, y, rep = c.get_dynamical_correlator(submode="CVMimag", name=name,
                                               es=es, delta=delta, info=True)
    warned = any("ill conditioned" in str(w.message) for w in wl)
    _, ref = c.get_dynamical_correlator(mode="ED", submode="ED", name=name,
                                        es=es, delta=delta)
    y, ref = np.asarray(y), np.asarray(ref)
    return np.max(np.abs(y-ref))/np.max(np.abs(ref)), rep, warned


@pytest.mark.parametrize("version", [_backend("python")])
def test_cvmimag_bias_is_seen_with_exact_inputs(version, monkeypatch):
    """no noise at all, so the error is the bias of the grid alone"""
    sc = _heisenberg(version, 8)
    name = (sc.Sz[0], sc.Sz[0])
    monkeypatch.setattr(cvm, "_continuation_inputs", _exact_inputs(sc, *name))
    err, rep, warned = _run(sc, name, np.linspace(0, 5, 300), 0.1)
    assert err > 0.1 # 0.155
    # the old certificate alone was silent here (spread 0.013 on "python");
    # on v3 the spread follows the random start of the ground state and
    # reached 0.106 in one run of two, so it is read on "python" only
    if version == "python":
        assert rep["spread"] < cvm.CONTINUATION_SPREAD
    assert warned and rep["bias"] > cvm.CONTINUATION_SPREAD
    assert 0.5*err < rep["bias"] < 2*err # 0.17 here
    assert rep["solves"] == 2*cvm.CONTINUATION_POINTS


@pytest.mark.parametrize("version", [_backend("python")])
def test_cvmimag_bias_stays_silent_where_the_curve_is_close(version,
                                                           monkeypatch):
    """6 sites at delta=0.05: exact inputs below the bound, and the bias
    says how far. The Pade fit amplifies rounding: a DMRG e0 4e-15 off the
    exact one moves the curve from 0.006 to 0.083 of the peak off ED,
    depending on the random start (3 seeds of 12 on "python"), and the bias
    reads the error to 1e-4 on every seed, so it is checked against the
    error and not against a fixed value"""
    sc = _heisenberg(version, 6)
    name = (sc.Sz[0], sc.Sz[0])
    with monkeypatch.context() as m:
        m.setattr(cvm, "_continuation_inputs", _exact_inputs(sc, *name))
        err, rep, warned = _run(sc, name, np.linspace(0, 5, 300), 0.05)
    assert err < cvm.CONTINUATION_SPREAD and not warned
    assert abs(rep["bias"]-err) < 5e-3
