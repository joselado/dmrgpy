"""Infinite chains: superpositions of ordered states, couplings far beyond the
neighboring sites in time evolutions and thermal states, structure factors,
reduced density matrices and the filling, against free fermions, exact
solutions and ED."""
import warnings

import numpy as np
import pytest

from dmrgpy import infinitechain
from dmrgpy.pyitensor import itebd
from test_holes_2026_12_25_infnh import VERSIONS, _chain
from test_holes_2026_12_26_infinite import _bdg_window, _raw_window

METHODS = ["vumps", "idmrg"]


def _ising(g, n_uc, version, method, maxm=8, h=0.0):
    """-sx sx - g sz - h sx, ordered along x for g < 1"""
    terms = []
    for i in range(n_uc):
        terms += [(-4.0, [("Sx", i), ("Sx", i + 1)]), (-2 * g, [("Sz", i)]),
                  (-2 * h, [("Sx", i)])]
    return _chain([2] * n_uc, terms, version, maxm, method)


def _hoppings(n, reach, seed, far=1.0):
    """Random complex hoppings to every neighbor up to `reach`, `far` times
    smaller beyond the first one, and random levels on a cell of n sites, as
    terms and as h(k)."""
    rng = np.random.default_rng(seed)
    t = [(i, i + r, (rng.normal() + 1j * rng.normal()) / (2 * r)
          * (far if r > 1 else 1.0))
         for i in range(n) for r in range(1, reach + 1)]
    mu = rng.normal(size=n) / 2

    def bloch(k):
        H = np.diag(mu).astype(complex)
        for i, j, a in t:
            H[i, j % n] += a * np.exp(1j * k * (j // n))
            H[j % n, i] += np.conj(a) * np.exp(-1j * k * (j // n))
        return H
    return t, mu, bloch


def _fermions(t, mu, spins=("",)):
    out = []
    for s in spins:
        out += [(m, [("N" + s, i)]) for i, m in enumerate(mu)]
        for i, j, a in t:
            out += [(a, [("Cdag" + s, i), ("C" + s, j)]),
                    (np.conj(a), [("Cdag" + s, j), ("C" + s, i)])]
    return out


def _occupation(H, T):
    """<c_b^dagger c_a> of the matrix H"""
    e, V = np.linalg.eigh(H)
    f = 1 / (1 + np.exp(e / T)) if T > 0 else (e < 0).astype(float)
    return (V * f) @ V.conj().T


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("n_uc", [1, 2])
def test_ordered_ising_chain_under_idmrg(version, n_uc):
    """iDMRG gives the superposition of the two ordered states. Its averages
    are the means over the two, and its correlation length is theirs."""
    g = 0.8
    ic = _ising(g, n_uc, version, "idmrg", 12)
    one = _ising(g, n_uc, version, "vumps", 6)    # half for each state
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert ic.vev("Sz", 0) == pytest.approx(one.vev("Sz", 0), abs=1e-5)
        assert abs(ic.vev("Sx", 0)) < 1e-5
        m2 = (1 - g**2)**0.25                # Pfeuty, the square of <sx>
        assert 4 * ic.correlator("Sx", 0, "Sx", 40).real == pytest.approx(
            m2, abs=1e-5)
        assert ic.get_correlation_length() == pytest.approx(
            one.get_correlation_length(), rel=0.05)
        assert ic.get_bond_entropy(n_uc - 1) == pytest.approx(
            one.get_bond_entropy(n_uc - 1) + np.log(2), abs=1e-4)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("method", METHODS)
def test_superposition_of_ordered_states(version, method):
    """sqrt(1/4)|up> + sqrt(3/4)|down>, and with a third state: every reader
    gives the weighted mean."""
    up = _ising(0.5, 1, version, method, h=0.02)
    dn = _ising(0.5, 1, version, method, h=-0.02)
    para = _ising(1.5, 1, version, method)
    cat = up.summps(dn, weights=(1, 3))
    three = cat.summps(para)
    bond = up.get_operator("Sx", 0) * up.get_operator("Sx", 0, group=1)
    readers = [lambda c: c.vev("Sx", 0), lambda c: c.vev("Sz", 0),
               lambda c: c.vev(bond), lambda c: c.correlator("Sx", 0, "Sx", 3),
               lambda c: c.evolve_and_measure(
                   [up.get_operator("Sx", 0), bond], nt=3, dt=0.2,
                   h=2 * up.get_operator("Sy", 0))[1]]
    for read in readers:
        a, b, p = read(up), read(dn), read(para)
        mean = (a + 3 * b) / 4
        assert np.abs(read(cat) - mean).max() < 1e-5
        assert np.abs(read(three) - (mean + p) / 2).max() < 1e-5
    s = [c.get_bond_entropy(0) for c in (up, dn)]
    assert cat.get_bond_entropy(0) == pytest.approx(
        (s[0] + 3 * s[1]) / 4 - 0.25 * np.log(0.25) - 0.75 * np.log(0.75),
        abs=1e-6)
    assert up.summps(up).get_bond_entropy(0) == pytest.approx(s[0], abs=1e-6)


@pytest.mark.parametrize("n,reach,spins,near,far,T,dt,maxm,tol", [
    (1, 2, ("",), 2, 1.0, 2.0, 0.15, 40, 1e-4),
    (2, 2, ("",), 2, 1.0, 2.0, 0.15, 40, 1e-4),
    (1, 3, ("",), 2, 1.0, 2.0, 0.15, 40, 1e-4),
    (1, 2, ("up", "dn"), 4, 1.0, 10.0, 0.02, 24, 1e-3),
    (1, 5, ("",), 16, 0.05, 2.0, 0.15, 40, 1e-3)])
def test_long_hoppings_at_finite_temperature_and_in_time(
        n, reach, spins, near, far, T, dt, maxm, tol, monkeypatch):
    """The densities and the farthest hopping after a quench from a thermal
    state, with complex hoppings to far neighbors (`far` times the others)
    before and after it, on blocks that change places. The last two are
    cut by `maxm`."""
    monkeypatch.setattr(itebd, "NEAR_BLOCK_DIM", near)
    t0, m0, h0 = _hoppings(n, reach, 3, far)
    t1, m1, h1 = _hoppings(n, reach, 13, far)
    ic = _chain([len(spins) - 1] * n, _fermions(t0, m0, spins), "python", maxm)
    ic.cutoff = 1e-10
    other = _chain([len(spins) - 1] * n, _fermions(t1, m1, spins), "python", 2)
    ops = [ic.get_operator("N" + spins[0], i) for i in range(n)]
    ops.append(ic.get_operator("Cdag" + spins[0], 0)
               * ic.get_operator("C" + spins[0], reach % n, group=reach // n))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ts, values = ic.evolve_and_measure(ops, nt=2, dt=dt, T=T,
                                           h=other.hamiltonian)
    ks = 2 * np.pi * (np.arange(200) + 0.5) / 200
    for it, time in enumerate(ts):
        G, last = np.zeros((n, n), complex), 0.0
        for k in ks:
            e, V = np.linalg.eigh(h1(k))
            U = (V * np.exp(-1j * e * time)) @ V.conj().T
            g = U @ _occupation(h0(k), T) @ U.conj().T / len(ks)
            G += g
            last += g[reach % n, 0] * np.exp(1j * k * (reach // n))
        exact = np.append(np.diag(G), last)
        assert np.abs(values[:, it] - exact).max() < tol


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("method", METHODS)
def test_window_of_a_topological_superconductor(version, method):
    """The Green function in time of the Kitaev chain in its topological
    phase, where iDMRG keeps the state of definite fermion parity."""
    h = [(-1.0, [("Cdag", 0), ("C", 1)]), (-1.0, [("Cdag", 1), ("C", 0)]),
         (0.7, [("Cdag", 0), ("Cdag", 1)]), (0.7, [("C", 1), ("C", 0)]),
         (-1.0, [("N", 0)])]
    ic = _chain([0], h, version, 14, method)
    for A, B in (("C", "Cdag"), ("Cdag", "C")):
        assert np.abs(_raw_window(ic, A, B, 12, 0)
                      - _bdg_window(h, 1, A, 0)).max() < 1e-4


@pytest.mark.parametrize("version", VERSIONS)
def test_order_far_below_the_gap(version):
    """The classical Ising chain in a field has
    <sx> = sinh(h/T) / sqrt(sinh(h/T)^2 + exp(-4/T)): no order without the
    field at any T, and full polarization by a small one at low T."""
    for T in (0.3, 0.05):
        for h in (0.0, 1e-6, 1e-2):
            ic = _ising(0.0, 1, version, "vumps", 4, h)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                m = 2 * ic.vev("Sx", 0, T=T).real
            x = np.sinh(h / T)
            assert m == pytest.approx(
                x / np.sqrt(x**2 + np.exp(-4 / T)), abs=1e-5)


def _power(F, n):
    out = np.eye(1)
    for _ in range(n):
        out = np.kron(out, F)
    return out
