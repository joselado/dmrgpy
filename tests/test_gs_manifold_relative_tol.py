"""get_gs_manifold(tol=) takes the window of get_gs_degeneracy(tol=):
w = max(tol*s, a), with s the energy scale per site of H and a the
accuracy of the levels, so the manifold does not change when H is
multiplied by a number. Its tol was an absolute energy before
2026-12-06, and the 6-site ferromagnet scaled by 1e-3 put its lowest
excitations inside the window of 1e-3.

Three manifolds on 6 sites, on ED and on both MPS backends: the
ferromagnet -S.S (the 7 states of S=3), the XX chain at even N (one
state) and the Ising chain -SzSz - 0.1 Sx in its ordered phase (two
states split by 3e-5, gap 0.42).
"""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain

VERSIONS = [
    pytest.param("ED", id="ED"),
    pytest.param("python", id="python"),
    pytest.param(3, id="v3", marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
]


def _case(*first, version):
    """One case of a stacked parametrization: the values, then
    VERSIONS[version], the id the values joined by - as pytest writes them"""
    p = VERSIONS[version]
    return pytest.param(*first, *p.values, marks=p.marks,
                        id="-".join([str(v) for v in first] + [p.id]))


N = 6


def _chain(version):
    sc = spinchain.Spin_Chain(["S=1/2"] * N)
    if version == "ED":
        sc.mode = "ED"
    elif version == "python":
        sc.setup_python()
    else:
        sc.setup_cpp(version=version)
    return sc


def _hamiltonian(sc, model):
    b = range(N - 1)
    if model == "ferromagnet":
        return -sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                    + sc.Sz[i] * sc.Sz[i + 1] for i in b)
    if model == "xx":
        return sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] for i in b)
    return -sum(sc.Sz[i] * sc.Sz[i + 1] for i in b) - 0.1 * sum(sc.Sx)


SIZE = {"ferromagnet": 7, "xx": 1, "ising": 2}


def _manifold(version, model, scale):
    sc = _chain(version)
    sc.set_hamiltonian(scale * _hamiltonian(sc, model))
    mode = "ED" if version == "ED" else "DMRG"
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        wfs = sc.get_gs_manifold(mode=mode)
    edge = [w for w in W if "get_gs_manifold" in str(w.message)]
    return sc, mode, wfs, edge


@pytest.mark.parametrize("scale,model,version", [
    _case(1e-3, "ferromagnet", version=1), _case(1e3, "ising", version=2),
    _case(1e-3, "xx", version=0)])
def test_the_manifold_does_not_change_when_h_is_scaled(version, model, scale):
    sc, mode, wfs, edge = _manifold(version, model, scale)
    assert len(wfs) == SIZE[model]
    assert edge == []
    e0 = sc.gs_energy(mode=mode)
    for w in wfs:
        e = sc.vev(sc.hamiltonian, wf=w, mode=mode).real
        assert abs(e - e0) <= 1e-4 * scale # the Ising pair is split by 3e-5


@pytest.mark.parametrize("model,version", [
    _case("ising", version=0), _case("ising", version=2),
    _case("ferromagnet", version=2)])
def test_the_manifold_counts_what_get_gs_degeneracy_counts(version, model):
    sc, mode, wfs, edge = _manifold(version, model, 1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        g = sc.get_gs_degeneracy(mode=mode)
    assert len(wfs) == round(float(g))


def test_a_level_at_the_edge_of_the_window_warns_naming_tol():
    """The Ising pair at g=0.2 is split by 1.7e-3, about the window
    1.03e-3 of tol=1e-3."""
    sc = _chain("ED")
    sc.set_hamiltonian(-sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(N - 1))
                       - 0.2 * sum(sc.Sx))
    with pytest.warns(RuntimeWarning, match="tol"):
        sc.get_gs_manifold(mode="ED")
    assert len(sc.get_gs_manifold(mode="ED", tol=1e-2)) == 2
    assert len(sc.get_gs_manifold(mode="ED", tol=1e-4)) == 1
