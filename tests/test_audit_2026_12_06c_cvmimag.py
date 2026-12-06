"""The third hole hunt of 2026-12-06: what the certificates of
submode="CVMimag" do not see.

What is pinned: a correction vector truncated by cvm_maxm biases both
grids of the continuation the same way, so the spread and the bias stay
below 0.1 while the curve is far from ED (10-site XXZ chain, Jz=2,
(Sz0,Sz0), delta=0.2: 0.23 of the peak off at cvm_maxm=4 and 0.66 at 3,
silent). CVMimag now reads the truncation certificate of its inputs, by
the rule of CVM_explicit (above cvm_weight_tol), warns naming cvm_maxm and
returns it in info. An es grid of zero width gave a NaN curve with spread
and bias 0.0; it is refused before any solve, and a non-finite curve
never reads 0.0 in its certificates."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, cvm, groundstate, spinchain


def _backend(version):
    marks = ()
    if version == 3:
        marks = pytest.mark.skipif(not cppext.available(3),
            reason="needs the compiled itensor_version=3 extension")
    return pytest.param(version, id="v3" if version == 3 else str(version),
                        marks=marks)


BACKENDS = [_backend("python"), _backend(3)]


def _xxz(version, n, jz=1.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
              + jz*sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 64, 20
    return sc


def _call(c, es, delta, name=None):
    name = (c.Sz[0], c.Sz[0]) if name is None else name
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        _, y, rep = c.get_dynamical_correlator(submode="CVMimag", name=name,
                                               es=es, delta=delta, info=True)
    msgs = [str(w.message) for w in wl if "CVMimag" in str(w.message)]
    return np.asarray(y), rep, msgs


def _truncation_warned(msgs):
    return any("cvm_maxm" in m for m in msgs)


@pytest.mark.parametrize("version", BACKENDS)
def test_cvmimag_warns_on_truncated_inputs(version):
    """cvm_maxm=4 on 10 sites: the inputs carry an estimate of 0.56, far
    above cvm_weight_tol=1e-2, and the curve was 0.23 of the peak off ED
    with spread and bias below 0.1 and no warning"""
    sc = _xxz(version, 10, jz=2.0)
    sc.cvm_maxm = 4
    es = np.linspace(0, 5, 100)
    y, rep, msgs = _call(sc, es, 0.2)
    assert rep["route"] == "sweeps"
    assert max(rep["estimated_error"]) > sc.cvm_weight_tol # 0.56
    assert _truncation_warned(msgs) # silent before
    assert rep["truncation"] == max(rep["estimated_error"])
    assert rep["cvm_maxm"] == 4 and rep["cvm_weight_tol"] == sc.cvm_weight_tol


@pytest.mark.parametrize("version", BACKENDS)
def test_cvmimag_untruncated_inputs_do_not_warn_on_cvm_maxm(version):
    """the 6-site chain at maxm=64 truncates nothing (about 2e-10)"""
    sc = _xxz(version, 6)
    y, rep, msgs = _call(sc, np.linspace(0, 5, 100), 0.05)
    assert max(rep["estimated_error"]) < 1e-6
    assert not _truncation_warned(msgs)
    assert rep["truncation"] == max(rep["estimated_error"])


def _fake_inputs(est, value=None):
    """exact-looking inputs with a chosen truncation certificate"""
    def inputs(self, X, Y, wf, zs, rep):
        zs = np.asarray(zs)
        rep["route"] = "sweeps"
        for z in zs:
            rep["z"].append(complex(z))
            rep["change"].append(0.0)
            rep["estimated_error"].append(est)
        if value is not None: return np.full(len(zs), value, dtype=complex)
        return 0.3/(zs+0.5) + 0.1/(zs-1.0)
    return inputs


def test_cvmimag_truncation_rule_is_the_one_of_cvm_explicit(monkeypatch):
    """the threshold is cvm_weight_tol, as for CVM_explicit"""
    sc = _xxz("python", 4)
    monkeypatch.setattr(cvm, "_continuation_inputs", _fake_inputs(0.05))
    es = np.linspace(0, 4, 50)
    _, rep, msgs = _call(sc, es, 0.1)
    assert rep["truncation"] == 0.05 and _truncation_warned(msgs)
    sc.cvm_weight_tol = 0.1
    _, rep, msgs = _call(sc, es, 0.1)
    assert not _truncation_warned(msgs)
    sc.cvm_weight_tol = 0.0
    with pytest.raises(ValueError, match="cvm_weight_tol"):
        _call(sc, es, 0.1)


@pytest.mark.parametrize("es", [np.array([1.0]), np.full(5, 1.0)])
def test_cvmimag_refuses_an_es_grid_of_zero_width(es, monkeypatch):
    """the fit needs a range of es: 20 equal points gave 0/0, a NaN curve
    with spread 0.0 and bias 0.0 (ED gives 0.2255 at w=1, delta=0.1)"""
    sc = _xxz("python", 6)
    def no_solve(*a, **k): raise AssertionError("solved before the check")
    monkeypatch.setattr(sc, "get_gs", no_solve)
    monkeypatch.setattr(groundstate, "ground_state_on_session", no_solve)
    monkeypatch.setattr(cvm, "_continuation_inputs", no_solve)
    with pytest.raises(ValueError, match="es"):
        sc.get_dynamical_correlator(submode="CVMimag", es=es, delta=0.1,
                                    name=(sc.Sz[0], sc.Sz[0]))
    with pytest.raises(ValueError, match="es"):
        cvm.dynamical_correlator_analytic_continuation(sc, es=es, delta=0.1,
                name=(sc.Sz[0], sc.Sz[0]))


def test_cvmimag_certificates_of_a_non_finite_curve(monkeypatch):
    """a NaN curve has NaN certificates and warns, never 0.0"""
    sc = _xxz("python", 4)
    monkeypatch.setattr(cvm, "_continuation_inputs",
                        _fake_inputs(0.0, value=np.nan))
    with np.errstate(all="ignore"):
        y, rep, msgs = _call(sc, np.linspace(0, 4, 50), 0.1)
    assert not np.all(np.isfinite(y))
    assert np.isnan(rep["spread"]) and np.isnan(rep["bias"])
    assert any("ill conditioned" in m for m in msgs)
