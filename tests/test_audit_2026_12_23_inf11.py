"""Infinite chains: the background of the connected window correlator in a
state of period 2 against ED, and VUMPS in float64 for a real Hamiltonian
against free fermions and the complex route, with a ground state that breaks
complex conjugation."""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.integrate import quad
from scipy.sparse.linalg import eigsh

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import idmrg, idmrg_window, vumps, vumps_ms

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="mpscpp3 extension not compiled"))]
ComplexWarning = getattr(np, "exceptions", np).ComplexWarning


# -- the connected correlator of a Neel state on a one-site cell -------------

DZ, DM, HX = 3.0, 0.5, 0.5


def _connected_by_ed(xs, L=12):
    """<Sz_c Sz_c+x> - <Sz_c><Sz_c+x> at the middle of an open chain."""
    sx = sp.csr_matrix([[0, 0.5], [0.5, 0]])
    sz = sp.csr_matrix([[0.5, 0], [0, -0.5]])

    def site(o, i):
        return sp.kron(sp.kron(sp.identity(2 ** i), o),
                       sp.identity(2 ** (L - 1 - i)), "csr")
    X = [site(sx, i) for i in range(L)]
    Z = [site(sz, i) for i in range(L)]
    H = sum(DZ * Z[i] @ Z[i + 1] + DM * (Z[i] @ X[i + 1] - X[i] @ Z[i + 1])
            for i in range(L - 1)) - HX * sum(X)
    w, v = eigsh(H, k=2, which="SA")
    g = v[:, np.argmin(w)]
    m = np.array([g @ (z @ g) for z in Z])
    c = L // 2 - 1
    assert abs(m[c]) > 0.45 and m[c] * m[c + 1] < 0
    return np.array([g @ (Z[c] @ (Z[c + x] @ g)) - m[c] * m[c + x] for x in xs])


@pytest.mark.parametrize("version", BACKENDS)
def test_connected_window_correlator_of_a_neel_state(version):
    """The two sites of the tiled cell have opposite <Sz>: with the value of
    one of them for every x, each odd x keeps 2 m^2 = 0.48."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.gs_method, ic.maxm, ic.maxiter = "idmrg", 12, 60
    ic.set_hamiltonian(DZ * ic.SzC[0] * ic.SzR[0] - HX * ic.SxC[0]
                       + DM * (ic.SzC[0] * ic.SxR[0] - ic.SxC[0] * ic.SzR[0]))
    ic.gs_energy()
    xs = [-2, -1, 0, 1, 2]
    if version == "python":
        S = idmrg_window.dynamical_correlator_td(
            ic._result, 8, "Sz", "Sz", 0.1, 1, 1e-10, 16, x_values=xs)[2]
    else:
        S = ic._session3.td_dynamical_correlator_window(
            8, "Sz", "Sz", 0.1, 1, xs, 16, 1e-10, 50, True, 0)[2]
    assert np.asarray(S)[0] == pytest.approx(_connected_by_ed(xs), abs=2e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_a_neel_state_on_a_one_site_cell_warns(version):
    """vev and correlator read the first of two inequivalent sites; the
    Schmidt spectra of the two bonds are equal here and do not show it."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.gs_method, ic.maxm, ic.maxiter = "idmrg", 12, 60
    ic.set_hamiltonian(DZ * ic.SzC[0] * ic.SzR[0] - HX * ic.SxC[0]
                       + DM * (ic.SzC[0] * ic.SxR[0] - ic.SxC[0] * ic.SzR[0]))
    ic.gs_energy()
    with pytest.warns(RuntimeWarning, match="n_uc=2"):
        m = ic.vev("Sz", 0)
    assert abs(m) > 0.45
    with pytest.warns(RuntimeWarning, match="n_uc=2"):
        ic.correlator("Sz", 0, "Sz", 2)


# -- the automaton with the phases of its factors moved ----------------------

def test_periodic_mpo_is_the_hamiltonian():
    """A purely imaginary factor gives its phase to the coefficient: the
    operator of four sites is the same, and the MPO of a real H is real."""
    S = {}
    n = 4

    def build(terms, field):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
        H = 0
        for a, b, c in terms:
            H = H + c * ic.get_operator(a, 0) * ic.get_operator(b, 0, group="R")
        if field:
            H = H + field * ic.SyC[0]
        ic.set_hamiltonian(H)
        sites, W = idmrg._build_automaton(ic._h_intra.op, ic._h_inter.op,
                                          ic.site_types, 1)
        for name in ("Sx", "Sy", "Sz"):
            S[name] = sites.site_type(1).matrix(name)
        W = W[0].array
        T = W[0]                                   # from "nothing yet"
        for _ in range(n - 1):
            T = np.einsum("abm,mcdr->acbdr", T, W)
            T = T.reshape(T.shape[0] * 2, T.shape[2] * 2, -1)
        return W, T[:, :, 1]                       # to "all terms done"

    def dense(terms, field):
        out = np.zeros((2 ** n, 2 ** n), dtype=complex)
        for i in range(n):
            out += field * np.kron(np.kron(np.eye(2 ** i), S["Sy"]),
                                   np.eye(2 ** (n - 1 - i)))
        for i in range(n - 1):
            for a, b, c in terms:
                out += c * np.kron(np.kron(np.eye(2 ** i), np.kron(S[a], S[b])),
                                   np.eye(2 ** (n - 2 - i)))
        return out

    real = [("Sx", "Sx", 0.7), ("Sy", "Sy", 1.1), ("Sz", "Sz", 0.3)]
    W, H = build(real, 0.0)
    assert np.allclose(H, dense(real, 0.0), atol=1e-14)
    assert not np.any(W.imag)
    chiral = real + [("Sx", "Sy", 0.4), ("Sy", "Sx", -0.4)]
    W, H = build(chiral, 0.2)
    assert np.allclose(H, dense(chiral, 0.2), atol=1e-14)


# -- VUMPS in float64 --------------------------------------------------------

def _xy_energy(h, gamma):
    """Energy per site of -sum (1+g)/2 XX + (1-g)/2 YY + h Z (Pauli)."""
    return -quad(lambda k: np.sqrt((h + np.cos(k)) ** 2
                                   + (gamma * np.sin(k)) ** 2), 0, np.pi)[0] / np.pi


def _solve(n, D, jx, jy, field, monkeypatch, min_d, check_d):
    """The solved chain -4 (jx Sx Sx + jy Sy Sy) - 2 field.S, its energy, and
    the set of (bond dimension, solved in float64) of its runs."""
    monkeypatch.setattr(vumps, "_REAL_MIN_D", min_d)
    monkeypatch.setattr(vumps, "_REAL_CHECK_D", check_d)
    seen = set()
    grouped, sequential = vumps._vumps_single_run, vumps_ms.single_run

    def spy_grouped(*a, **k):
        res = grouped(*a, **k)
        seen.add((a[2], res.AC.dtype == np.float64))
        return res

    def spy_sequential(*a, **k):
        res = sequential(*a, **k)
        seen.add((a[2], res["AC"][0].dtype == np.float64))
        return res
    monkeypatch.setattr(vumps, "_vumps_single_run", spy_grouped)
    monkeypatch.setattr(vumps_ms, "single_run", spy_sequential)
    ic = infinitechain.Infinite_Spin_Chain(["1/2"] * n, itensor_version="python")
    ic.gs_method, ic.maxm, ic.vumps_nrestarts = "vumps", D, 2
    H = 0
    for i in range(n):
        for name, J in (("Sx", jx), ("Sy", jy)):
            if J:
                H = H - 4 * J * (ic.get_operator(name, i)
                                 * ic.get_operator(name, (i + 1) % n,
                                                   group=(i + 1) // n))
        for name, h in field.items():
            H = H - 2 * h * ic.get_operator(name, i)
    ic.set_hamiltonian(H)
    with warnings.catch_warnings():
        # a complex value written into a real store
        warnings.simplefilter("error", ComplexWarning)
        e = ic.gs_energy()
    monkeypatch.undo()
    return ic, e, seen


@pytest.mark.parametrize("n,D,check_d", [(1, 10, 4), (3, 8, 2)])
def test_real_route_equals_the_complex_one(n, D, check_d, monkeypatch):
    """A gapped XY chain in a field, on the grouped and on the sequential
    solver. D=10 is above the size of the dense environment solves."""
    kw = dict(jx=0.75, jy=0.25, field={"Sz": 1.7}, monkeypatch=monkeypatch)
    real, e_real, seen = _solve(n, D, min_d=8, check_d=check_d, **kw)
    assert {r for d, r in seen if d == D} == {True}
    comp, e_comp, seen = _solve(n, D, min_d=10 ** 6, check_d=check_d, **kw)
    assert {r for _d, r in seen} == {False}
    for e in (e_real, e_comp):
        assert e == pytest.approx(_xy_energy(1.7, 0.5), abs=1e-7)
    assert real.vev("Sz", 0) == pytest.approx(comp.vev("Sz", 0), abs=1e-6)
    for name in ("Sx", "Sy", "Sz"):
        for r in (1, 3):
            assert real.correlator(name, 0, name, r) == pytest.approx(
                comp.correlator(name, 0, name, r), abs=1e-6)


@pytest.mark.parametrize("n", [1, 3])
def test_order_along_y_stays_on_the_complex_route(n, monkeypatch):
    """Order along y breaks complex conjugation: a real state of a real H can
    only be the mixture of the two ordered states, with <Sy> = 0. The exact
    order parameter is (1-g^2)^(1/8)/2."""
    g = 0.5
    ic, e, seen = _solve(n, 4, 0.0, 1.0, {"Sz": g}, monkeypatch, 4, 2)
    assert {r for d, r in seen if d == 4} == {False}
    assert e == pytest.approx(_xy_energy(g, 1.0), abs=1e-5)
    assert abs(ic.vev("Sy", 0)) == pytest.approx((1 - g ** 2) ** 0.125 / 2,
                                                 abs=1e-3)


def test_a_field_along_y_keeps_the_complex_route(monkeypatch):
    """The transverse-field chain with its field along y: the MPO is complex,
    and <Sy> = -(1/2) de/dg is out of reach of a real state."""
    g, d = 1.5, 1e-4
    ic, e, seen = _solve(1, 4, 1.0, 0.0, {"Sy": g}, monkeypatch, 4, 2)
    assert {r for _d, r in seen} == {False}
    assert e == pytest.approx(_xy_energy(g, 1.0), abs=1e-5)
    slope = (_xy_energy(g + d, 1.0) - _xy_energy(g - d, 1.0)) / (2 * d)
    assert ic.vev("Sy", 0) == pytest.approx(-slope / 2, abs=1e-3)
