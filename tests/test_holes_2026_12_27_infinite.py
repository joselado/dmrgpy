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
               lambda c: c.get_rdm(0, 2), lambda c: c.evolve_and_measure(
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


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("n,T,method", [
    (3, 0.7, "vumps"), (2, 0.0, "vumps"), (2, 0.0, "idmrg")])
def test_structure_factor_and_density_matrix(version, n, T, method):
    """S(q) of Cdag is 1-n(q), S(q) of N follows from Wick's theorem, and the
    density matrix of three sites holds their correlators, with complex
    hoppings."""
    t, mu, bloch = _hoppings(n, 1, 5 + n)
    if T == 0:
        mu[:] = -3.0, 3.0               # a gap, in the matrix of bloch too
    ic = _chain([0] * n, _fermions(t, mu), version, 40 if T else 8,
                method)
    ic.cutoff = 1e-12
    ks, qs = 2 * np.pi * np.arange(60) / 60 / n, np.array([0.3, -1.7, 2.9])
    site = np.arange(n)

    def G(q):                           # <c_b^dagger c_a>, phases by site
        U = np.exp(1j * q * site)
        return U.conj()[:, None] * _occupation(bloch(q * n), T) * U
    occupied = [G(q).sum().real / n for q in qs]
    assert ic.get_structure_factor("Cdag", qs, T=T) == pytest.approx(
        1 - np.array(occupied), abs=1e-5)
    assert ic.get_structure_factor("C", -qs, T=T) == pytest.approx(
        occupied, abs=1e-5)
    # <N_-q N_q>: a particle at k, a hole at k+q
    wick = [np.mean([np.sum(G(k) * (np.eye(n) - G(k + q)).T).real
                     for k in ks]) / n for q in qs]
    assert ic.get_structure_factor("N", qs, T=T) == pytest.approx(
        wick, abs=1e-5)
    rho = ic.get_rdm(1, 3, T=T)
    c, F, one = np.array([[0, 1], [0, 0]]), np.diag([1, -1]), np.eye(2)
    ops = [np.kron(np.kron(c, one), one), np.kron(np.kron(F, c), one),
           np.kron(np.kron(F, F), c)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        assert np.trace(rho @ ops[i].T @ ops[j]) == pytest.approx(
            ic.correlator("Cdag", (1 + i) % n, "C", j - i, T=T), abs=1e-6)


def test_filling_of_a_chain():
    """The chemical potential for a given filling: free fermions at T > 0, and
    U/2 for the half-filled Hubbard chain."""
    t, mu, bloch = _hoppings(2, 1, 4)
    ic = _chain([0, 0], _fermions(t, mu), "python", 24)
    m = ic.set_filling(0.7, T=0.5)
    ks = 2 * np.pi * np.arange(200) / 200
    exact = np.mean([np.trace(_occupation(bloch(k) - m * np.eye(2), 0.5)).real
                     for k in ks]) / 2
    assert exact == pytest.approx(0.7, abs=2e-4)
    hubbard = [(4.0, [("Nup", 0), ("Ndn", 0)])]
    hubbard += _fermions([(0, 1, -1.0)], [0.0], ("up", "dn"))
    ic = _chain([1], hubbard, "python", 30)
    assert ic.set_filling(1.0, T=1.0) == pytest.approx(2.0, abs=1e-2)


@pytest.mark.parametrize("T", [0.0, 0.8])
def test_spectral_function_of_a_two_site_cell(T):
    """A(k,w) of free fermions with complex hoppings: the Lorentzians of the
    bands with the weight |sum_a e^{-ika} u_a|^2/2 at each momentum."""
    t, mu, bloch = _hoppings(2, 1, 6)
    mu[:] = -1.5, 1.5
    t = [(i, j, 0.4 * a / abs(a)) for i, j, a in t]
    ic = _chain([0, 0], _fermions(t, mu), "python", 16)
    ic.cutoff = 1e-9
    delta, ks, es = 1.2, np.array([-1.9, 0.4, 2.2]), np.linspace(-3, 3, 31)
    _, _, A = ic.get_spectral_function(ks=ks, es=es, delta=delta, T=T)
    for k, row in zip(ks, A):
        H = np.diag(mu).astype(complex)
        for i, j, a in t:                      # phases by site
            H[i, j % 2] += a * np.exp(1j * k * (j - i))
            H[j % 2, i] += np.conj(a) * np.exp(-1j * k * (j - i))
        e, V = np.linalg.eigh(H)
        w = np.abs(V.sum(axis=0))**2 / 2
        exact = np.sum(w * delta / np.pi / ((es[:, None] - e)**2 + delta**2),
                       axis=1)
        assert np.abs(row - exact).max() < 3e-3


@pytest.mark.parametrize("version", VERSIONS)
def test_free_energy(version):
    """-T log Z per site of the Ising chain in a field and of free fermions"""
    T, g = 0.6, 0.8
    ic = _ising(g, 2, version, "vumps", 20)
    k = np.pi * (np.arange(400) + 0.5) / 400
    e = 2 * np.sqrt(1 + g**2 - 2 * g * np.cos(k))
    assert ic.get_free_energy(T) == pytest.approx(
        -T * np.mean(np.log(2 * np.cosh(e / 2 / T))), abs=1e-6)
    t, mu, bloch = _hoppings(2, 2, 9)
    ic = _chain([0, 0], _fermions(t, mu), version, 40)
    levels = [np.linalg.eigvalsh(bloch(k)) for k in 2 * np.pi
              * np.arange(200) / 200]
    assert ic.get_free_energy(1.0) == pytest.approx(
        -np.mean(np.log(1 + np.exp(-np.array(levels)))), abs=1e-5)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("T", [0.0, 0.7])
def test_counting_statistics_of_free_fermions(version, T):
    """The number of particles on 6 sites: <e^{i a N}> is the determinant of
    1 + (e^{ia} - 1) G on the block (Levitov and Lesovik)."""
    t, mu, bloch = _hoppings(2, 1, 11)
    mu[:] = -2.0, 2.0
    ic = _chain([0, 0], _fermions(t, mu), version, 40 if T else 8)
    ic.cutoff = 1e-12
    m, P = ic.get_counting_statistics("N", 6, i=1, T=T)
    ks = 2 * np.pi * np.arange(100) / 100
    occ = [_occupation(bloch(k), T) for k in ks]
    G = np.array([[np.mean([o[i % 2, j % 2] * np.exp(1j * k * (i//2 - j//2))
                            for k, o in zip(ks, occ)])
                   for j in range(1, 7)] for i in range(1, 7)])
    for a in (0.4, 1.7, 3.0):
        assert np.sum(P * np.exp(1j * a * m)) == pytest.approx(
            np.linalg.det(np.eye(6) + (np.exp(1j * a) - 1) * G), abs=1e-5)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("n_uc", [1, 2])
def test_non_hermitian_ising_chain(version, n_uc):
    """A complex transverse field: every pair of modes k, -k is in the right
    eigenvector of its 2x2 matrix with the lowest real part."""
    g = 1.6 + 0.7j
    ic = _ising(g, n_uc, version, "vumps", 24)
    e, mz = [], []
    for k in np.pi * (np.arange(400) + 0.5) / 400:
        h = -2 * np.array([[g - np.cos(k), np.sin(k)],
                           [np.sin(k), np.cos(k) - g]])
        w, V = np.linalg.eig(h)
        r = V[:, np.argmin(w.real)]
        e.append(w[np.argmin(w.real)] / 2)
        mz.append(np.vdot(r, [r[0], -r[1]]).real / np.vdot(r, r).real)
    assert ic.gs_energy() == pytest.approx(np.mean(e), abs=1e-6)
    assert 2 * ic.vev("Sz", 0) == pytest.approx(np.mean(mz), abs=1e-6)


def test_non_hermitian_fermions_are_those_of_a_ring():
    """Interacting fermions with unequal hoppings to the left and to the
    right and a complex potential, against a ring of 8 sites."""
    terms = []
    for i in range(2):
        terms += [(-0.7, [("Cdag", i), ("C", i + 1)]),
                  (-0.3, [("Cdag", i + 1), ("C", i)]),
                  (0.8, [("N", i), ("N", i + 1)]),
                  ((-1)**i * 2.5 - 0.8 - 0.3j * i, [("N", i)])]
    ic = _chain([0, 0], terms, "python", 24)
    N = 8
    c, F = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])
    C = [np.kron(np.kron(_power(F, i), c), np.eye(2**(N - i - 1)))
         for i in range(N)]
    ops = {"C": C, "Cdag": [x.T for x in C], "N": [x.T @ x for x in C]}
    H = 0
    for a, factors in terms:
        for cell in range(N // 2):
            x = np.eye(2**N)
            for name, i in factors:
                x = x @ ops[name][(i + 2 * cell) % N]
            # an even number of particles needs a sign to close the shell
            around = max(i for _, i in factors) + 2 * cell >= N
            H = H + (-a if around and factors[0][0] != "N" else a) * x
    w, V = np.linalg.eig(H)
    n = np.argmin(w.real)
    r = V[:, n] / np.linalg.norm(V[:, n])
    assert round(np.vdot(r, sum(ops["N"]) @ r).real) == N // 2
    assert ic.gs_energy() == pytest.approx(w[n] / N, abs=1e-4)
    for i in (0, 1):
        assert ic.vev("N", i) == pytest.approx(
            np.vdot(r, ops["N"][i] @ r), abs=1e-4)
        assert ic.correlator("Cdag", i, "C", 1) == pytest.approx(
            np.vdot(r, ops["Cdag"][i] @ ops["C"][i + 1] @ r), abs=1e-4)


def _power(F, n):
    out = np.eye(1)
    for _ in range(n):
        out = np.kron(out, F)
    return out


@pytest.mark.parametrize("version", [3, "python"])
def test_non_hermitian_ground_state_is_not_the_false_vacuum(version):
    """The Ising chain of two ordered states whose energies differ by 2e-3 in
    the real part, against a ring of 10 sites. Half of the random starts end in
    the higher one."""
    g, h, n = 0.5, -1e-3 + 0.2j, 10
    sx, sz = np.array([[0, 1.], [1, 0]]), np.diag([1., -1.])

    def op(m, i):
        return np.kron(np.kron(np.eye(2**i), m), np.eye(2**(n-i-1)))
    X = [op(sx, i) for i in range(n)]
    ring = -sum(X[i]@X[(i+1) % n] + h*X[i] + g*op(sz, i) for i in range(n))
    e = np.linalg.eigvals(ring)/n
    e = e[np.argmin(e.real)]
    for _ in range(2):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
        ic.maxm = 10
        ic.set_hamiltonian(-4*ic.SxC[0]*ic.SxR[0] - 2*g*ic.SzC[0]
                           - 2*h*ic.SxC[0])
        assert abs(ic.gs_energy() - e) < 3e-4
        assert (2*ic.vev("Sx", 0)).real < -0.9
