"""Infinite chains: a state whose period is longer than the cell, sums of two
states that are close to each other, the light cone of the window, and the
entropies and strings of two sites, against free fermions, exact states and a
cell written twice as long."""
import warnings

import numpy as np
import pytest

from dmrgpy import infinitechain
from test_holes_2026_12_25_infnh import VERSIONS, _chain

METHODS = ["vumps", "idmrg"]


def _repeat(terms, n):
    """The terms of a cell of one site written on a cell of n sites."""
    return [(c, [(name, site + i) for name, site in factors])
            for i in range(n) for c, factors in terms]


# -- the entropies and strings of two sites ---------------------------------

T1, PAIR, MU = np.exp(0.4j), 0.5, (0.9, 1.7)


def _superconductor():
    out = []
    for i in range(2):
        out += [(T1, [("Cdag", i), ("C", i + 1)]),
                (np.conj(T1), [("Cdag", i + 1), ("C", i)]),
                (PAIR, [("C", i), ("C", i + 1)]),
                (PAIR, [("Cdag", i + 1), ("Cdag", i)]), (MU[i], [("N", i)])]
    return out


def _nambu(T, L=60):
    """<Psi_a^+ Psi_b> of the same chain on an antiperiodic ring, with
    Psi = (c, c^+)"""
    A, B = np.zeros((L, L), complex), np.zeros((L, L), complex)
    for i in range(L):
        j, s = (i + 1) % L, -1 if i == L - 1 else 1
        A[i, i] = MU[i % 2]
        A[i, j] += s * T1
        A[j, i] += s * np.conj(T1)
        B[j, i] += s * PAIR
        B[i, j] -= s * PAIR
    e, V = np.linalg.eigh(np.block([[A, B], [-B.conj(), -A.conj()]]))
    f = (e < 0).astype(float) if T == 0 else 1 / (np.exp(e / T) + 1)
    return ((V * f) @ V.conj().T).T


def _entropy(G, sites):
    idx = [i + k * (len(G) // 2) for k in range(2) for i in sites]
    w = np.clip(np.linalg.eigvalsh(G[np.ix_(idx, idx)]), 1e-300, 1)
    return -np.sum(w * np.log(w))


@pytest.mark.parametrize("T", [0.0, 0.6])
@pytest.mark.parametrize("version,method", [("python", "vumps")] + [
    pytest.param(3, "idmrg", marks=VERSIONS[1].marks)])
def test_pair_entropies_of_free_fermions(version, method, T):
    """The entropy of two sites at any distance, whose off-diagonal elements
    carry the Jordan-Wigner string, and the parity of the sites between them,
    for complex hoppings and pairing."""
    ic, G = _chain([0, 0], _superconductor(), version, 24, method), _nambu(T)
    assert ic.get_site_entropy(1, T=T) == pytest.approx(_entropy(G, [1]),
                                                        abs=1e-6)
    for i, j in ((0, 1), (0, 2), (1, 4)):
        both = _entropy(G, [i, j])
        assert ic.get_pair_entropy(i, j, T=T) == pytest.approx(both, abs=1e-6)
        assert ic.get_mutual_information(j, i, T=T) == pytest.approx(
            _entropy(G, [i]) + _entropy(G, [j]) - both, abs=1e-6)
    idx = [k + a * 60 for a in range(2) for k in (2, 3, 4)]
    parity = np.sqrt(abs(np.linalg.det(np.eye(6) - 2 * G[np.ix_(idx, idx)])))
    assert abs(ic.get_string_correlator("Id", 1, "Id", 4, string="N", T=T)
               ) == pytest.approx(parity, abs=1e-6)
    assert ic.get_string_correlator("Cdag", 0, "C", 3, string="N", angle=0,
                                    T=T) == pytest.approx(
        ic.correlator("Cdag", 0, "C", 3, T=T), abs=1e-8)


@pytest.mark.parametrize("version", VERSIONS)
def test_string_order_of_the_aklt_chain(version):
    """The string order is -4/9 at every distance and along every axis."""
    bond = [(1.0, [(a, 0), (a, 1)]) for a in ("Sx", "Sy", "Sz")]
    square = [(1 / 3., [(a, 0), (a, 1), (b, 0), (b, 1)])
              for a in ("Sx", "Sy", "Sz") for b in ("Sx", "Sy", "Sz")]
    ic = _chain([3], bond + square, version, 2)
    for r in (1, 2, 20):
        for a in ("Sx", "Sz"):
            assert ic.get_string_correlator(a, 0, a, r, string=a
                                            ) == pytest.approx(-4 / 9, abs=1e-7)


def test_density_matrix_of_a_topological_superconductor():
    """The state of the MPS breaks the fermion parity, the density matrix of
    the fermions does not."""
    terms = [(-1.0, [("Cdag", 0), ("C", 1)]), (-1.0, [("Cdag", 1), ("C", 0)]),
             (0.7, [("C", 0), ("C", 1)]), (0.7, [("Cdag", 1), ("Cdag", 0)]),
             (-0.4, [("N", 0)])]
    ic = _chain([0], terms, "python", 8)
    n = ic.vev("N", 0).real
    assert ic.get_rdm(0, 1) == pytest.approx(np.diag([1 - n, n]), abs=1e-8)


# -- a sum of two states that are close to each other -----------------------

def _tilted_ising(g, n_uc=1):
    return _repeat([(-4.0, [("Sx", 0), ("Sx", 1)]), (-2 * g, [("Sz", 0)]),
                    (0.5, [("Sx", 0), ("Sy", 1)]),
                    (-0.5, [("Sy", 0), ("Sx", 1)])], n_uc)


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("version", VERSIONS)
def test_sum_of_two_close_states(version, method):
    """The average in the sum is the weighted mean, however close the two
    states are."""
    a = _chain([2], _tilted_ising(1.5), version, 8, method)
    for g in (1.5001, 1.51):
        b = _chain([2], _tilted_ising(g), version, 8, method)
        x, y = a.vev("Sz", 0).real, b.vev("Sz", 0).real
        assert abs(x - y) > 1e-6
        cat = a.summps(b, weights=(1, 3))
        for ic in (cat, cat.apply_operator(cat.get_operator("Id", 0))):
            assert ic.vev("Sz", 0).real == pytest.approx((x + 3 * y) / 4,
                                                         abs=1e-8)
            assert ic.vev(ic.get_operator("Sz", 0)).real == pytest.approx(
                (x + 3 * y) / 4, abs=1e-8)
    same = a.summps(_chain([2], _tilted_ising(1.5), version, 8, method))
    assert same.get_bond_entropy() == pytest.approx(a.get_bond_entropy(),
                                                    abs=1e-6)


# -- an operator that leaves a superposition --------------------------------

@pytest.mark.parametrize("n_uc", [1, 2])
@pytest.mark.parametrize("version,method", [("python", "idmrg")] + [
    pytest.param(3, "vumps", marks=VERSIONS[1].marks)])
def test_projected_aklt_chain_is_a_neel_state(version, method, n_uc):
    """Sz^2 on every site of the AKLT state leaves its two Neel states, each
    with the weight 1/2. The norm falls by 2/3 per site."""
    bond = [(1.0, [(a, 0), (a, 1)]) for a in ("Sx", "Sy", "Sz")]
    square = [(1 / 3., [(a, 0), (a, 1), (b, 0), (b, 1)])
              for a in ("Sx", "Sy", "Sz") for b in ("Sx", "Sy", "Sz")]
    ic = _chain([3] * n_uc, _repeat(bond + square, n_uc), version, 2, method)
    P = 1
    for i in range(n_uc):
        P = P * ic.get_operator("Sz", i) * ic.get_operator("Sz", i)
    neel = ic.apply_operator(P)
    assert neel.eta**(1 / n_uc) == pytest.approx(2 / 3, abs=1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert neel.vev(neel.get_operator("Sz", 0)) == pytest.approx(
            0.0, abs=1e-6)
        for r in (1, 2, 5):
            assert neel.correlator("Sz", 0, "Sz", r) == pytest.approx(
                (-1)**r, abs=1e-6)
        assert neel.get_correlation_length() < 0.1


# -- a period longer than the cell ------------------------------------------

WAVES = {
    "neel": (2, [(4.0, [("Sx", 0), ("Sx", 1)]), (-1.0, [("Sz", 0)]),
                 (0.3, [("Sx", 0), ("Sy", 1)]),
                 (-0.3, [("Sy", 0), ("Sx", 1)])], ("Sx", "Sx", "Sx")),
    "charge": (0, [(0.6 * np.exp(0.5j), [("Cdag", 0), ("C", 1)]),
                   (0.6 * np.exp(-0.5j), [("Cdag", 1), ("C", 0)]),
                   (4.0, [("N", 0), ("N", 1)]), (-4.0, [("N", 0)])],
               ("N", "C", "Cdag"))}


@pytest.mark.parametrize("version,wave", [("python", "neel")] + [
    pytest.param(3, "charge", marks=VERSIONS[1].marks)])
def test_order_with_a_period_of_two_cells(version, wave):
    """An antiferromagnet and a charge density wave on a cell of one site: the
    solve converges, and the averages, levels, weights and the dynamical
    correlator are the means over the two cells of a cell twice as long. The
    two are separate solves, which agree to the error of this maxm."""
    kind, terms, (even, a, b) = WAVES[wave]
    long = _chain([kind] * 2, _repeat(terms, 2), version, 4)
    ic = _chain([kind], terms, version, 4)
    long.gs_energy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert ic.gs_energy() == pytest.approx(long.e0, abs=1e-5)
        assert ic.converged
        assert ic.vev(even, 0) == pytest.approx(
            np.mean([long.vev(even, i) for i in (0, 1)]), abs=1e-4)
        assert ic.correlator(b, 0, a, 3) == pytest.approx(
            np.mean([long.correlator(b, i, a, 3) for i in (0, 1)]), abs=1e-4)
        assert ic.excitation_energies(0.7, n=2) == pytest.approx(
            long.excitation_energies(1.4, n=2), abs=1e-3)
        for op, q in ((even, 0.7), (b, 0.7)):
            total = ic.spectral_weights(op, 0.7, return_total=True)[2]
            assert total == pytest.approx(ic.get_structure_factor(op, q),
                                          abs=1e-4)
        kw = dict(dt=0.1, nt=8, maxdim=20, delta=4.0, ks=[0.3, 2.0],
                  es=[1.0, 3.0], x_values=range(-2, 3))
        S = ic.td_dynamical_correlator(a, 0, b, 8, **kw)[2]
        assert S == pytest.approx(np.mean(
            [long.td_dynamical_correlator(a, i, b, 4, **kw)[2]
             for i in (0, 1)], axis=0), abs=1e-3)


@pytest.mark.parametrize("version", VERSIONS)
def test_operator_on_a_superposition_of_translates(version):
    """1 + 0.7 n on every site of a charge density wave, whose two states need
    up to maxm directions each, against the cell of two sites."""
    t = 0.7 * np.exp(0.9j)
    terms = [(t, [("Cdag", 0), ("C", 1)]), (np.conj(t), [("Cdag", 1), ("C", 0)]),
             (4.0, [("N", 0), ("N", 1)]), (-4.0, [("N", 0)])]
    out = []
    for n in (1, 2):
        ic, P = _chain([0] * n, _repeat(terms, n), version, 6), 1
        for i in range(n):
            P = P * (ic.get_operator("Id", i) + 0.7 * ic.get_operator("N", i))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            new = ic.apply_operator(P)
            out.append([new.eta**(1 / n)] + [np.mean([
                new.correlator(a, i, b, r) for i in range(n)])
                for a, b, r in (("Cdag", "C", 1), ("N", "N", 1), ("N", "N", 2))])
    assert out[0] == pytest.approx(out[1], abs=1e-5)


def test_excitations_leave_the_ground_state_as_it_is():
    """VUMPS converges on a superposition of two states in a Heisenberg chain with
    one site per cell, and the longer cell of its excitations has a lower
    energy at the same maxm. The averages stay those of the stored state."""
    ic = _chain([2], [(1.0, [(a, 0), (a, 1)]) for a in ("Sx", "Sy", "Sz")],
                "python", 8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        e0 = ic.gs_energy()
        szsz = ic.correlator("Sz", 0, "Sz", 1)
        # des Cloizeaux-Pearson: the lower edge is pi/2 |sin k|
        assert ic.excitation_energies(np.pi / 2)[0] == pytest.approx(
            np.pi / 2, rel=0.05)
        assert ic.e0 == e0 and ic.correlator("Sz", 0, "Sz", 1) == szsz


def test_longer_cell_is_tried_only_once(monkeypatch):
    """A metal at an incommensurate filling does not converge on any cell. The
    longer cells doubled without an end, up to 256 sites."""
    solve, cells = infinitechain.Infinite_Many_Body_Chain.gs_energy, []

    def count(self):
        cells.append(self.n_uc)
        assert len(cells) < 3
        return solve(self)
    monkeypatch.setattr(infinitechain.Infinite_Many_Body_Chain, "gs_energy",
                        count)
    t = np.exp(0.3j)
    ic = _chain([0], [(t, [("Cdag", 0), ("C", 1)]),
                      (np.conj(t), [("Cdag", 1), ("C", 0)]),
                      (-0.7, [("N", 0)])], "python", 8)
    ic.maxiter = 20
    with pytest.warns(RuntimeWarning):
        ic.gs_energy()
    assert cells[0] == 1


# -- the correlation length of a state that did not converge ----------------

@pytest.mark.parametrize("version", VERSIONS)
def test_correlation_length_of_an_unconverged_idmrg_state(version):
    """A band insulator with a complex hopping: xi = 1/arcsinh(1/4) comes
    without a warning from the converged state, and with one after 10 steps."""
    terms = []
    for i in range(2):
        terms += [(np.exp(0.7j), [("Cdag", i), ("C", i + 1)]),
                  (np.exp(-0.7j), [("Cdag", i + 1), ("C", i)]),
                  (0.5 * (-1)**i, [("N", i)])]
    ic = _chain([0, 0], terms, version, 24, "idmrg")
    ic.gs_energy()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert ic.get_correlation_length() == pytest.approx(
            1 / np.arcsinh(0.25), rel=0.1)
    ic = _chain([0, 0], terms, version, 24, "idmrg")
    ic.maxiter = 10
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ic.gs_energy()
    with pytest.warns(RuntimeWarning):
        ic.get_correlation_length()


# -- the light cone of the window -------------------------------------------

@pytest.mark.parametrize("version,method", [("python", "vumps")] + [
    pytest.param(3, "idmrg", marks=VERSIONS[1].marks)])
def test_window_smaller_than_the_light_cone_warns(version, method):
    """The spectrum of a free-fermion band is right when no warning comes, and a
    window or a range of distances that the signal leaves gives one."""
    pair, mu, delta = 0.8, -1.5, 0.6
    terms = []
    for i in range(2):
        terms += [(-0.5, [("Cdag", i), ("C", i + 1)]),
                  (-0.5, [("Cdag", i + 1), ("C", i)]),
                  (pair / 2, [("C", i), ("C", i + 1)]),
                  (pair / 2, [("Cdag", i + 1), ("Cdag", i)]),
                  (-mu, [("N", i)])]
    ic = _chain([0, 0], terms, version, 12, method)
    ic.etol = 1e-7
    ic.gs_energy()
    ks, es = np.linspace(0, np.pi, 5), np.linspace(0, 4, 41)
    xi = -np.cos(ks) - mu
    E = np.sqrt(xi**2 + (pair * np.sin(ks))**2)
    exact = ((1 + xi / E) / 2)[:, None] * (delta / np.pi) / (
        (es[None] - E[:, None])**2 + delta**2)
    kw = dict(dt=0.1, ks=ks, es=es, delta=delta, maxdim=16)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        S = ic.td_dynamical_correlator("C", 0, "Cdag", 10,
                                       x_values=range(-9, 10), **kw)[2]
    assert np.abs(S.real - exact).max() < 0.03 * exact.max()
    with pytest.warns(RuntimeWarning):
        ic.td_dynamical_correlator("C", 0, "Cdag", 3, **kw)


# -- cells with sites of different kinds ------------------------------------

@pytest.mark.parametrize("version,method,T", [("python", "vumps", 0.8)] + [
    pytest.param(3, "idmrg", 0.0, marks=VERSIONS[1].marks)])
def test_electrons_next_to_spins(version, method, T):
    """A superconducting band with a spin between two of its sites, which a
    field aligns and which shifts the level by J/2: the density, S(q), the
    counting statistics, the string and A(k,w) are those of the band, with
    one electron site every two sites."""
    t, D, J, mu = 0.7, 0.6, 0.8, 1.5
    terms = [(-t, [("Cdag", 1), ("C", 3)]), (-t, [("Cdag", 3), ("C", 1)]),
             (D, [("C", 1), ("C", 3)]), (D, [("Cdag", 3), ("Cdag", 1)]),
             (mu, [("N", 1)]), (J, [("Sz", 0), ("N", 1)]), (-40.0, [("Sz", 0)])]
    ic = _chain([2, 0], terms, version, 16, method)

    def band(q):
        xi, gap = mu + J / 2 - 2 * t * np.cos(q), 2 * D * np.sin(q)
        E = np.sqrt(xi**2 + gap**2)
        th = np.tanh(E / (2 * T)) if T > 0 else 1.0
        return xi, E, (1 - xi / E * th) / 2, gap / (2 * E) * th
    k = 2 * np.pi * (np.arange(400) + 0.5) / 400
    _xi, _E, occ, pair = band(k)
    n, g, f = np.mean(occ), np.mean(occ * np.cos(k)), np.mean(pair * np.sin(k))
    both = n**2 - g**2 + f**2
    parity = 1 - 4 * n + 4 * both
    tol = 1e-4
    assert ic.get_density(T=T) == pytest.approx([0, n], abs=tol)
    assert ic.get_magnetization(T=T)[2] == pytest.approx([0.5, 0], abs=tol)
    qs = np.array([0.2, 0.9, 1.4])
    assert ic.get_structure_factor("C", qs, T=T) == pytest.approx(
        band(2 * qs)[2], abs=1e-3)
    P = ic.get_counting_statistics("N", 4, T=T)[1]
    assert P == pytest.approx([1 - 2 * n + both, 2 * n - 2 * both, both],
                              abs=tol)
    string = ic.get_string_correlator("Sz", 0, "Sz", 4, string="N", T=T)
    assert 4 * string == pytest.approx(parity, abs=tol)
    delta, es = 4.0, np.array([-1.0, 1.0, 3.0])
    A = ic.get_spectral_function(ks=qs, es=es, delta=delta, maxdim=16, T=T)[2]
    xi, E, _n, _f = band(2 * qs)
    exact = sum(((1 + s * xi / E) / 2)[:, None] * delta / np.pi / (
        (es[None] - s * E[:, None])**2 + delta**2) for s in (1, -1))
    assert A == pytest.approx(exact, abs=0.03 * exact.max())


def test_spectral_function_without_a_hopping():
    """A level in a cell of two kinds of sites, with no coupling between the
    cells. The sum over the spins of one site would leave out the other."""
    ic = _chain([1, 0], [(0.5, [("Nup", 0)]), (-0.5, [("Ndn", 0)]),
                         (-0.8, [("N", 1)])], "python", 4)
    es, delta = np.array([-1.0, 0.5, 2.0]), 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        A = ic.get_spectral_function(ks=[0.4], es=es, delta=delta,
                                     name="Cup")[2]
    assert A[0] == pytest.approx(
        delta / np.pi / ((es - 0.5)**2 + delta**2), abs=5e-3)
    with pytest.raises(ValueError):
        ic.get_spectral_function(ks=[0.4], es=es, delta=delta)


@pytest.mark.parametrize("version", VERSIONS)
def test_sum_of_two_loose_solves_is_one_state(version):
    """Two solves of one state that stop at a gauge mismatch of 1e-5 are taken
    once, and the entropy has no log(2) of a sum of two states."""
    a, b = (_chain([2], _tilted_ising(1.05), version, 12) for _ in range(2))
    a.etol = b.etol = 1e-5
    assert a.summps(b).get_bond_entropy() == pytest.approx(
        a.get_bond_entropy(), abs=1e-4)


def test_maxdim_of_an_operator_that_leaves_two_states():
    """Sz^2 on a spin-1 chain between the AKLT and the Heisenberg point leaves
    two Neel states with three directions each. `maxdim` holds for each one, and
    a cut that is too strong is refused as in any other state."""
    terms = [(1.0, [(a, 0), (a, 1)]) for a in ("Sx", "Sy", "Sz")]
    terms += [(0.2, [(a, 0), (a, 1), (b, 0), (b, 1)])
              for a in ("Sx", "Sy", "Sz") for b in ("Sx", "Sy", "Sz")]
    ic = _chain([3], terms, "python", 12, "idmrg")
    P = ic.get_operator("Sz", 0) * ic.get_operator("Sz", 0)
    neel = ic.apply_operator(P, maxdim=3)
    assert np.sum(neel.get_entanglement_spectrum() > 1e-14) == 6
    with pytest.raises(RuntimeError):
        ic.apply_operator(P, maxdim=2)


def test_window_without_a_damping():
    """At delta=0 the transform is the plain sum over the 200 default steps: a
    spin flip of energy h in a field gives |sum_t exp(i (w-h) t)| dt / (4 pi)."""
    ic = _chain([2], [(-1.5, [("Sz", 0)])], "python", 2)
    es = np.array([0.7, 1.0, 1.4])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        S = ic.td_dynamical_correlator("Sx", 0, "Sx", 4, dt=0.1, ks=[0.0],
                                       es=es, delta=0.0, maxdim=4)[2]
    t = 0.1 * np.arange(200)
    exact = np.abs(np.exp(1j * np.outer(es - 1.5, t)).sum(1)) * 0.1 / (4 * np.pi)
    # the first and the last time can count by one half, 4e-3 each
    assert np.abs(S[0]) == pytest.approx(exact, abs=8e-3)
