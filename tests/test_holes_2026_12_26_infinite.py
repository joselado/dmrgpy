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
from test_holes_2026_12_25_infnh import VERSIONS, _at, _chain, _tiled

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
