"""Infinite chains: terms on three sites, both ground-state solvers under
every reader, and the correlators in real time at T > 0, against exact
solutions and ED."""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as ssl

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import idmrg, idmrg_window
from test_holes_2026_12_25_infnh import VERSIONS, _at, _cell, _chain, _tiled

TS = 0.1 * np.arange(4)
XS = [-1, 0, 1, 2]


def _cluster(g):
    """-sx sz sx - g sz, free fermions with the band 2|g - e^{2ik}|."""
    return [(-8.0, [("Sx", 0), ("Sz", 1), ("Sx", 2)]), (-2 * g, [("Sz", 0)])]


def _cluster_band(g, k):
    return 2 * np.abs(g - np.exp(2j * np.asarray(k)))


def _assisted_hopping():
    """Two sites per cell, hoppings with a phase and a hopping over a site
    that depends on its density."""
    t, h = np.exp(0.3j), [(5.0, [("N", 0)]), (-5.0, [("N", 1)])]
    for i in range(2):
        h += [(t, [("Cdag", i), ("C", i + 1)]),
              (np.conj(t), [("Cdag", i + 1), ("C", i)]),
              (0.9j, [("Cdag", i), ("N", i + 1), ("C", i + 2)]),
              (-0.9j, [("Cdag", i + 2), ("N", i + 1), ("C", i)])]
    return h


def _chiral():
    """Two spins per cell in a staggered field, exchange and chirality."""
    h = [(-3.0, [("Sz", 0)]), (3.0, [("Sz", 1)])]
    for i in range(2):
        h += [(1.0, [(a, i), (a, i + 1)]) for a in ("Sx", "Sy", "Sz")]
        for s, a, b, c in ((1, "x", "y", "z"), (1, "y", "z", "x"),
                           (1, "z", "x", "y"), (-1, "x", "z", "y"),
                           (-1, "z", "y", "x"), (-1, "y", "x", "z")):
            h.append((0.8 * s, [("S" + a, i), ("S" + b, i + 1),
                                ("S" + c, i + 2)]))
    return h


def _raw_window(ic, A, B, n_window, p, T=0.0, maxdim=30):
    """S(x,t) = <A_x(t) B_0> as td_dynamical_correlator computes it before
    its Fourier transform."""
    args = (n_window, A, B, TS[1], len(TS))
    if T == 0 and ic.gs_method == "idmrg" and ic.itensor_version == 3:
        ic._ensure_ground_state()
        return ic._session3.td_dynamical_correlator_window(
            *args, XS, maxdim, 1e-10, 30, False, p)[2]
    if T > 0:
        state = idmrg_window.from_thermal(
            ic._itebd_thermal(T, ic.maxm, ic.cutoff), ic._h_intra.op,
            ic._h_inter.op, ic._pyitensor_sites(), ic.n_uc)
    elif ic.gs_method == "vumps":
        state = ic._mixed_gauge_state("test")
    else:
        ic._ensure_ground_state()
        state = ic._result
    return idmrg_window.dynamical_correlator_td(
        state, *args, 1e-10, maxdim, x_values=XS, connected=False, p_i=p)[2]


def _exact_window(kind, h, A, B, p, L=12):
    """The same from ED of an open chain of L sites, two per cell."""
    fc = (fermionchain.Fermionic_Chain(L) if kind == 0
          else spinchain.Spin_Chain(["1/2"] * L))
    H = _tiled(h, 2, L // 2)
    fc.set_hamiltonian(H)
    ed = fc.get_ED_obj()
    H = ed.get_operator(H)
    w, v = ssl.eigsh(H, k=1, which="SA")
    H, v = H - w[0] * sp.identity(H.shape[0]), v[:, 0]

    def one(name, site):
        return ed.get_operator(_at([(1.0, [(name, site)])], 2, 0))
    c = 2 * (L // 4) + p
    b, out = one(B, c) @ v, []
    for t in TS:
        bt = ssl.expm_multiply(-1j * t * H, b) if t else b
        out.append([np.vdot(v, one(A, c + x) @ bt) for x in XS])
    return np.array(out)


def _bdg_window(h, n, A, p, T=0.0, cells=60):
    """The same for (C, Cdag) or (Cdag, C) of a quadratic fermion H."""
    N = n * cells
    K, D = np.zeros((N, N), complex), np.zeros((N, N), complex)
    for c, factors in _tiled_factors(h, n, cells):
        names, sites = zip(*factors)
        if names == ("N",):
            K[sites * 2] += c
        elif names == ("Cdag", "C"):
            K[sites] += c
        elif names == ("Cdag", "Cdag"):
            D[sites] += c
            D[sites[::-1]] -= c
    e, V = np.linalg.eigh(np.block([[K, D], [D.conj().T, -K.T]]))
    occ = (e < 0).astype(float) if T == 0 else 1 / (1 + np.exp(e / T))
    i = n * (cells // 2) + p + (0 if A == "C" else N)
    return np.array([[(V[i + x] * np.exp(-1j * e * t) * (1 - occ))
                      @ V[i].conj() for x in XS] for t in TS])


def _tiled_factors(h, n, cells):
    return [(c, [(a, s + k * n) for a, s in f]) for c, f in h
            for k in range(cells) if max(s for _, s in f) + k * n < n * cells]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("method,n_uc", [("vumps", 1), ("vumps", 3),
                                         ("idmrg", 1), ("idmrg", 2)])
def test_cluster_ising_chain(version, method, n_uc):
    """A three-site term in a phase with edge modes: the energy and, from the
    state on a cell of one site, the band and the gap."""
    g = 0.3
    terms = [(c, [(a, s + i) for a, s in f]) for i in range(n_uc)
             for c, f in _cluster(g)]
    ic = _chain([2] * n_uc, terms, version, 12, method)
    k = 2 * np.pi * np.arange(400) / 400
    assert ic.gs_energy() == pytest.approx(-_cluster_band(g, k).mean() / 2,
                                           abs=1e-6)
    if method == "vumps" and n_uc == 1:
        for q in (0.3, 2.0):
            assert ic.excitation_energies(q)[0].real == pytest.approx(
                _cluster_band(g, q), abs=1e-3)


@pytest.mark.parametrize("sites", [[2], [0, 0]])
def test_fidelity_of_states_of_different_solvers(sites):
    """Two Ising chains and two dimerized chains of fermions, solved by any
    backend and solver: the fidelity per site is the product of the cosines of
    half the angle between the two pseudospins at every k."""
    k = 2 * np.pi * (np.arange(2000) + 0.5) / 2000
    n = len(sites)

    def terms(x):
        if n == 1:
            return [(-4.0, [("Sx", 0), ("Sx", 1)]), (-2 * x, [("Sz", 0)])]
        return [(t, [("Cdag", a), ("C", b)]) for t, i in ((1.0, 0), (x, 1))
                for a, b in ((i, i + 1), (i + 1, i))]

    def angle(x):
        return np.angle(x - np.exp(1j * k) if n == 1
                        else 1 + x * np.exp(1j * k))
    exact = np.exp(np.mean(np.log(np.abs(
        np.cos((angle(1.5) - angle(2.5)) / 2)))) / 2)
    chains = []
    for version, method in (("python", "vumps"), ("python", "idmrg"),
                            (3, "vumps"), (3, "idmrg")):
        if version in VERSIONS:
            ic = _chain(sites, terms(1.5), version, 24)
            ic.gs_method = method
            chains.append(ic)
    other = _chain(sites, terms(2.5), "python", 24)
    # an error of the state is quadratic in the first line, linear in the others
    for ic in chains:
        assert ic.overlap(chains[0]) == pytest.approx(1.0, abs=1e-7)
        assert ic.overlap(other) == pytest.approx(exact, abs=1e-6)
        assert other.overlap(ic) == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("reach", [1, 2])
def test_one_start_at_a_bond_dimension_above_that_of_the_state(version, reach):
    """A nearly full band with a weak pairing needs few bond states, and the
    only start asked for has directions of zero weight at maxm = 8. The
    second-neighbor hopping 0.2i is odd in k and leaves the energy."""
    terms = [(-3.0, [("N", 0)]), (0.5, [("Cdag", 0), ("C", 1)]),
             (0.5, [("Cdag", 1), ("C", 0)]), (0.3, [("Cdag", 0), ("Cdag", 1)]),
             (0.3, [("C", 1), ("C", 0)])]
    if reach == 2:
        terms += [(0.2j, [("Cdag", 0), ("C", 2)]),
                  (-0.2j, [("Cdag", 2), ("C", 0)])]
    ic = _chain([0], terms, version, 8)
    ic.vumps_nrestarts = 1
    k = 2 * np.pi * np.arange(400) / 400
    band = np.cos(k) - 3
    assert ic.gs_energy() == pytest.approx(
        np.mean(band - np.hypot(band, 0.6 * np.sin(k))) / 2, abs=1e-8)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("method", ["vumps", "idmrg"])
def test_three_site_terms_in_real_time(version, method):
    """The ground state and the time evolution under a density-assisted
    hopping and under a chirality, both with a complex Hamiltonian."""
    for kind, h, A, B in ((0, _assisted_hopping(), "Cdag", "C"),
                          (2, _chiral(), "Sy", "Sx")):
        ic = _chain([kind] * 2, h, version, 14, method)
        exact = _exact_window(kind, h, A, B, 1)
        assert np.abs(_raw_window(ic, A, B, 5, 1) - exact).max() < 1e-4


@pytest.mark.parametrize("version", VERSIONS)
def test_window_of_a_vumps_state(version):
    """A cell of three sites, which iDMRG does not take: its Green function in
    time, and the switch of solver when iDMRG is asked for."""
    t = np.exp(0.4j)
    h = [(4.0, [("N", 0)]), (-4.0, [("N", 1)]), (1.0, [("N", 2)])]
    for i in range(3):
        h += [(t, [("Cdag", i), ("C", i + 1)]),
              (np.conj(t), [("Cdag", i + 1), ("C", i)])]
    with pytest.warns(RuntimeWarning, match="vumps"):
        ic = _chain([0] * 3, h, version, 12, "idmrg")
    for A, B in (("C", "Cdag"), ("Cdag", "C")):
        assert np.abs(_raw_window(ic, A, B, 4, 1)
                      - _bdg_window(h, 3, A, 1)).max() < 1e-4


@pytest.mark.parametrize("version", VERSIONS)
def test_excitations_and_local_gap_under_both_solvers(version):
    """The Ising chain in its paramagnet: the band under iDMRG, and the local
    gap of a VUMPS state, which goes to the gap 2(g-1) from above."""
    g = 2.5
    h = [(-4.0, [("Sx", 0), ("Sx", 1)]), (-2 * g, [("Sz", 0)])]
    ic = _chain([2], h, version, 6, "idmrg")
    with pytest.warns(RuntimeWarning, match="vumps"):
        assert ic.excitation_energies(0.0)[0].real == pytest.approx(
            2 * (g - 1), abs=1e-5)
    grown = [ic.local_excitation_gap(window=w) for w in (0, 2)]
    ic.gs_method = "vumps"
    fixed = [ic.local_excitation_gap(window=w) for w in (0, 2)]
    # the two blocks differ by the bond states that each solver keeps
    assert fixed == pytest.approx(grown, abs=3e-3)
    assert 2 * (g - 1) < fixed[1] < fixed[0]


@pytest.mark.parametrize("version", VERSIONS)
def test_thermal_green_function(version):
    """<A_x(t) B_0> at T > 0 of a chain with pairing, both orders."""
    h = [(-1.0, [("Cdag", 0), ("C", 1)]), (-1.0, [("Cdag", 1), ("C", 0)]),
         (0.7, [("Cdag", 0), ("Cdag", 1)]), (0.7, [("C", 1), ("C", 0)]),
         (-1.0, [("N", 0)])]
    ic = _chain([0], h, version, 30)
    for A, B in (("C", "Cdag"), ("Cdag", "C")):
        assert np.abs(_raw_window(ic, A, B, 8, 0, T=1.0)
                      - _bdg_window(h, 1, A, 0, T=1.0)).max() < 1e-4


def test_window_of_a_chain_that_orders_at_zero_temperature():
    """Just above T = 0 an Ising chain has two leading eigenvalues of its
    transfer matrix that are equal to rounding. There is no order, <Sx> = 0,
    and at t = 0 the window gives the static correlator."""
    T = 0.1
    ic = _chain([2], [(-4.0, [("Sx", 0), ("Sx", 1)]), (-0.6, [("Sz", 0)])],
                "python", 16)
    state = idmrg_window.from_thermal(
        ic._itebd_thermal(T, ic.maxm, ic.cutoff), ic._h_intra.op,
        ic._h_inter.op, ic._pyitensor_sites(), 1)
    assert abs(idmrg.onsite_expectation(state, "Sx", 0)) < 1e-6
    S = idmrg_window.dynamical_correlator_td(
        state, 4, "Sx", "Sx", 0.1, 1, 1e-10, 16, x_values=[1, 3])[2]
    assert S[0] == pytest.approx(
        [ic.correlator("Sx", 0, "Sx", r, T=T) for r in (1, 3)], abs=1e-6)


def test_thermal_spin_correlator():
    """The same for spins with a Dzyaloshinskii-Moriya term in a field, against
    ED of a ring."""
    T, L = 2.0, 8
    h = [(1.0, [(a, 0), (a, 1)]) for a in ("Sx", "Sy", "Sz")]
    h += [(0.5, [("Sx", 0), ("Sy", 1)]), (-0.5, [("Sy", 0), ("Sx", 1)]),
          (0.4, [("Sz", 0)])]
    sc = spinchain.Spin_Chain(["1/2"] * L)
    ops = dict(Sx=sc.Sx, Sy=sc.Sy, Sz=sc.Sz)
    H = 0
    for i in range(L):
        for c, factors in h:
            for name, s in factors:
                c = c * ops[name][(s + i) % L]
            H = H + c
    sc.set_hamiltonian(H)
    ed = sc.get_ED_obj()
    w, V = np.linalg.eigh(ed.get_operator(H).todense())
    V = np.asarray(V)
    rho = np.exp(-(w - w[0]) / T)
    rho /= rho.sum()

    def dense(name, site):
        return V.conj().T @ (ed.get_operator(ops[name][site % L]) @ V)
    B, exact = dense("Sx", 0), []
    for t in TS:
        U = np.exp(1j * np.subtract.outer(w, w) * t)
        exact.append([np.einsum("a,ab,ba->", rho, U * dense("Sy", x), B)
                      for x in XS])
    ic = _chain([2], h, "python", 30)
    assert np.abs(_raw_window(ic, "Sy", "Sx", 8, 0, T=T)
                  - np.array(exact)).max() < 3e-4
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _, _, S = ic.td_dynamical_correlator(
            "Sz", 0, "Sz", 6, dt=0.1, nt=6, T=T, x_values=range(-2, 3), delta=10.0,
            ks=[0.5], es=[0.0], maxdim=20)
    assert S[0, 0].real > 0


def test_thermal_average_with_a_long_coupling():
    """Fermions with a third-neighbor hopping evolve in blocks of three sites,
    whose matrices are much larger than maxm, against the Fermi function."""
    T = 2.0
    h = [(-0.4, [("N", 0)])]
    for t, r in ((1.0, 1), (0.5, 3)):
        h += [(t, [("Cdag", 0), ("C", r)]), (t, [("Cdag", r), ("C", 0)])]
    k = 2 * np.pi * np.arange(400) / 400
    fermi = 1 / (np.exp((2 * np.cos(k) + np.cos(3 * k) - 0.4) / T) + 1)
    ic = _chain([0], h, "python", 20)
    assert [ic.correlator("Cdag", 0, "C", r, T=T).real for r in (1, 2, 3)] == (
        pytest.approx([np.mean(fermi * np.cos(r * k)) for r in (1, 2, 3)],
                      abs=1e-4))


def test_thermal_correlation_length():
    """Free fermions: the poles of the Fermi function, cos k = (mu + i pi T)/2t
    for the band 2t cos k - mu, set the decay of <c^dag c>. Ising chain in its
    ordered phase: 1/xi is minus the average of log tanh(e_k/2T)."""
    for T, mu in ((0.5, 0.4), (2.0, 0.4), (0.5, 3.0)):
        hop = [(1.0, [("Cdag", 0), ("C", 1)]), (1.0, [("Cdag", 1), ("C", 0)]),
               (-mu, [("N", 0)])]
        exact = 1 / abs(np.arccos((mu + 1j * np.pi * T) / 2).imag)
        assert _chain([0], hop, "python", 40).get_correlation_length(
            T=T) == pytest.approx(exact, rel=1e-3)
    T, g = 0.8, 0.6
    e = 2 * np.abs(1 - g * np.exp(1j * np.pi * (np.arange(4000) + 0.5) / 4000))
    ising = [t for i in range(2) for t in (
        (-4.0, [("Sx", i), ("Sx", i + 1)]), (-2 * g, [("Sz", i)]))]
    assert _chain([2, 2], ising, "python", 30).get_correlation_length(
        T=T) == pytest.approx(-1 / np.log(np.tanh(e / 2 / T)).mean(),
                              rel=1e-3)


def _ising_field(g, hx):
    return _chain([2], [(-4.0, [("Sx", 0), ("Sx", 1)]), (-2 * g, [("Sz", 0)]),
                        (-hx, [("Sx", 0)])], "python", 24)


def test_order_parameter_at_low_temperature():
    """An Ising chain has no order at T > 0. In a small field its domain walls
    give m = m0 x / sqrt(1 + x^2) with x = 2 hx xi m0 / T. Where the
    correlation length is beyond rounding (1e11 here), <Sx> is not reliable
    and says so, and the correlator still gives m0^2."""
    g, T, hx = 0.7, 0.1, 1e-6
    m0 = (1 - g**2)**0.125 / 2
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        x = 2 * hx * m0 / T * _ising_field(g, 0.0).get_correlation_length(T=T)
        m = _ising_field(g, hx).vev("Sx", 0, T=T).real
        assert abs(_ising_field(g, 0.0).vev("Sx", 0, T=T)) < 1e-8
    assert m == pytest.approx(m0 * x / np.sqrt(1 + x**2), rel=2e-3)
    ic = _ising_field(0.4, 0.0)
    with pytest.warns(RuntimeWarning):
        ic.vev("Sx", 0, T=0.05)
    with pytest.warns(RuntimeWarning):
        c = ic.correlator("Sx", 0, "Sx", 20, T=0.05).real
    assert c == pytest.approx((1 - 0.4**2)**0.25 / 4, abs=1e-6)


@pytest.mark.parametrize("n_uc", [1, 3, 5])
def test_correlation_length_at_high_temperature(n_uc):
    """The correlation length does not depend on the cell that the chain is
    written on, also when it is far shorter than the cell: the classical Ising
    chain in a field, by its transfer matrix."""
    h = [t for i in range(n_uc) for t in (
        (1.0, [("Sz", i), ("Sz", i + 1)]), (0.3, [("Sz", i)]))]
    ic, s = _chain([2] * n_uc, h, "python", 10), np.array([0.5, -0.5])
    for T in (2.0, 20.0, 200.0):
        w = np.linalg.eigvalsh(np.exp(
            -(np.outer(s, s) + 0.15 * np.add.outer(s, s)) / T))
        assert ic.get_correlation_length(T=T) == pytest.approx(
            1 / np.log(w[1] / abs(w[0])), rel=1e-6)


def _band_density(cell, T, quench=None, t=0.0, nk=400):
    """<n_i> of free fermions with the Bloch matrix cell(k), at the time t
    after a change of it to quench(k)."""
    out = 0.0
    for k in 2 * np.pi * np.arange(nk) / nk:
        w, v = np.linalg.eigh(cell(k))
        G = (v / (np.exp(w / T) + 1)) @ v.conj().T
        if quench is not None:
            w, v = np.linalg.eigh(quench(k))
            U = (v * np.exp(-1j * w * t)) @ v.conj().T
            G = U @ G @ U.conj().T
        out = out + np.real(np.diag(G)) / nk
    return out


def test_thermal_state_and_quench_of_a_large_cell():
    """Four spinful sites per cell, 256 states, against free fermions: blocks
    of one site are enough for a first-neighbor hopping."""
    T, onsite = 1.0, np.array([0.5, -0.8, 0.2, -0.3])

    def bloch(shift):
        def matrix(k):
            h = np.diag(onsite + shift).astype(complex)
            for i in range(4):
                phase = np.exp(1j * k) if i == 3 else 1.0
                h[i, (i + 1) % 4] += phase
                h[(i + 1) % 4, i] += np.conj(phase)
            return h
        return matrix

    def terms(shift):
        out = []
        for i in range(4):
            for u in ("up", "dn"):
                out += [(1.0, [("Cdag" + u, i), ("C" + u, i + 1)]),
                        (1.0, [("Cdag" + u, i + 1), ("C" + u, i)]),
                        ((onsite + shift)[i], [("N" + u, i)])]
        return out
    change = np.array([0.0, 1.0, 0.0, -1.0])
    ic = _chain([1] * 4, terms(0), "python", 20)
    exact = _band_density(bloch(0), T)
    assert ic.vev("Nup", 1, T=T).real == pytest.approx(exact[1], abs=1e-4)
    _, n = ic.evolve_and_measure(
        [ic.get_operator("Ndn", i) for i in range(4)], T=T, nt=2, dt=0.3,
        h=_cell(ic, terms(change)))
    assert np.abs(n[:, 1] - _band_density(bloch(0), T, bloch(change), 0.3)
                  ).max() < 1e-4


def test_a_long_coupling_from_one_site_of_the_cell():
    """A hopping from the first site of a cell of four to the last one of the
    next cell fits on two cells: blocks of 4 sites, and not of the 7 that it
    spans, whose 128 states are refused. The quench has another reach than H
    and starts from the thermal state that vev() kept. Free fermions."""
    T, onsite = 2.0, np.array([0.5, -0.8, 0.2, -0.3])

    def bloch(shift, long):
        def matrix(k):
            h = np.diag(onsite + shift).astype(complex)
            bonds = [(i, i + 1, 1.0) for i in range(4)]
            for i, j, t in bonds + [(0, 7, long), (0, 3, 0.5 - long)]:
                phase = t * np.exp(1j * k * (j // 4))
                h[i, j % 4] += phase
                h[j % 4, i] += np.conj(phase)
            return h
        return matrix

    def terms(shift, long):
        out = [((onsite + shift)[i], [("N", i)]) for i in range(4)]
        bonds = [(i, i + 1, 1.0) for i in range(4)]
        for i, j, t in bonds + [(0, 7, long), (0, 3, 0.5 - long)]:
            out += [(t, [("Cdag", i), ("C", j)]), (t, [("Cdag", j), ("C", i)])]
        return out
    change = np.array([0.0, 1.0, 0.0, -1.0])
    n = None
    for before, after in ((0.5, 0.0), (0.0, 0.5)):
        ic = _chain([0] * 4, terms(0, before), "python", 14)
        h0, h1 = bloch(0, before), bloch(change, after)
        assert ic.vev("N", 0, T=T).real == pytest.approx(
            _band_density(h0, T)[0], abs=1e-4)
        _, n = ic.evolve_and_measure(
            [ic.get_operator("N", i) for i in range(4)], T=T, nt=2, dt=0.3,
            h=_cell(ic, terms(change, after)))
        assert np.abs(n[:, 1] - _band_density(h0, T, h1, 0.3)).max() < 1e-4
        assert ic._thermal_state[1].blocks.w == 4
