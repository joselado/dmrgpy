"""Readers of an infinite chain (magnetization, density, entanglement of a
cut, correlation length), the iMPS algebra and the windowed local gap on both
backends, against exact limits and against each other."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, infinitechain, spinchain

VERSIONS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="requires mpscpp3")), "python"]
METHODS = ["vumps", "idmrg"]


def _chain(kinds, terms, version, gs_method="vumps", maxm=8, **kw):
    """`terms(g, i, j, c)` is the Hamiltonian of site i and of its bond to
    site j of cell c, with g = get_operator."""
    make = (infinitechain.Infinite_Spin_Chain if isinstance(kinds[0], str)
            else infinitechain.Infinite_Many_Body_Chain)
    ic = make(kinds, itensor_version=version)
    ic.gs_method = gs_method
    ic.maxm, ic.maxiter, ic.etol = maxm, 400, 1e-10
    for key, value in kw.items():
        setattr(ic, key, value)
    n, h = len(kinds), 0
    for i in range(n):
        h = h + terms(ic.get_operator, i, (i + 1) % n, (i + 1) // n)
    ic.set_hamiltonian(h)
    return ic


def _aklt(g, i, j, c):
    S = ("Sx", "Sy", "Sz")
    bond = [(g(a, i), g(a, j, group=c)) for a in S]
    h = 0
    for a, b in bond:
        h = h + a * b
        for a2, b2 in bond:
            h = h + (a * a2) * (b * b2) / 3.0
    return h


def _tfim(field):
    return lambda g, i, j, c: (-4.0 * g("Sx", i) * g("Sx", j, group=c)
                               - 2.0 * field * g("Sz", i))


@pytest.mark.parametrize("gs_method", METHODS)
@pytest.mark.parametrize("version", VERSIONS)
def test_aklt_entanglement_and_correlation_length(version, gs_method):
    """The AKLT state: two equal Schmidt weights and xi = 1/log(3)."""
    ic = _chain(["1"], _aklt, version, gs_method, maxm=2)
    assert ic.gs_energy() == pytest.approx(-2.0 / 3.0, abs=1e-8)
    # etol is on the energy, so the weights carry its square root
    assert ic.get_entanglement_spectrum() == pytest.approx([0.5, 0.5], abs=1e-5)
    assert ic.get_bond_entropy() == pytest.approx(np.log(2), abs=1e-6)
    assert ic.get_correlation_length() == pytest.approx(1 / np.log(3), abs=1e-5)


@pytest.mark.parametrize("version", VERSIONS)
def test_magnetization_and_density_of_a_product_cell(version):
    """Two spins in two fields, and free levels at different energies."""
    ic = _chain(["1/2", "1"], lambda g, i, j, c: (
        -g("Sx", i) if i == 0 else 2.0 * g("Sz", i)), version, maxm=1)
    assert ic.get_magnetization() == pytest.approx(
        np.array([[0.5, 0.0], [0.0, 0.0], [0.0, -1.0]]), abs=1e-6)
    assert ic.get_correlation_length() == pytest.approx(0.0, abs=0.1)
    fc = _chain([0, 1], lambda g, i, j, c: (
        g("N", i) if i == 0 else -1.0 * g("Ntot", i)), version, maxm=1)
    assert fc.get_density() == pytest.approx([0.0, 2.0], abs=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
def test_cuts_and_profile_of_a_cell_against_a_long_chain(version):
    """A cell of two sites with bonds and fields of its own: both cuts and
    the magnetization, against the middle of a finite chain of 24 sites."""
    J, B = (1.0, 0.6), ((0.3, -0.2), (0.1, 0.5))

    def bond(g, i, j, c):
        h = B[i][0] * g("Sx", i) + B[i][1] * g("Sz", i)
        for a in ("Sx", "Sy", "Sz"):
            h = h + J[i] * g(a, i) * g(a, j, group=c)
        return h
    ic = _chain(["1/2"] * 2, bond, version, maxm=16)
    sc = spinchain.Spin_Chain(["1/2"] * 24, itensor_version="python")
    ops = {"Sx": sc.Sx, "Sy": sc.Sy, "Sz": sc.Sz}
    h = 0
    for i in range(24):
        h = h + B[i % 2][0] * sc.Sx[i] + B[i % 2][1] * sc.Sz[i]
        if i < 23:
            for a in ops:
                h = h + J[i % 2] * ops[a][i] * ops[a][i + 1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 32, 10
    wf = sc.get_gs()
    for p in range(2):
        assert ic.get_bond_entropy(p) == pytest.approx(
            wf.get_bond_entropy(12 + p, 13 + p), abs=2e-4)
        for a, row in zip(("Sx", "Sz"), ic.get_magnetization()[[0, 2]]):
            assert row[p] == pytest.approx(
                sc.vev(ops[a][12 + p]).real, abs=2e-4)


@pytest.mark.parametrize("version", VERSIONS)
def test_correlation_length_is_the_decay_of_the_correlator(version):
    """TFIM in the paramagnet: <Sx Sx> decays with the xi of the state, and
    xi goes to 1/log(field) from below."""
    ic = _chain(["1/2"], _tfim(2.0), version, maxm=10)
    xi = ic.get_correlation_length()
    a, b = (complex(ic.correlator("Sx", 0, "Sx", r)).real for r in (20, 21))
    assert -1 / np.log(b / a) == pytest.approx(xi, rel=5e-3)
    assert 0.85 / np.log(2.0) < xi < 1.001 / np.log(2.0)


@pytest.mark.parametrize("version", VERSIONS)
def test_topological_superconductor_warns_about_the_parity(version):
    """Kitaev chain at its exact point: the solver holds one of the two
    states that the parity exchanges, a product of the Jordan-Wigner spins."""
    ic = _chain([0], lambda g, i, j, c: (
        -1.0 * (g("Cdag", i) * g("C", j, group=c)
                + g("Cdag", j, group=c) * g("C", i))
        + g("C", i) * g("C", j, group=c)
        + g("Cdag", j, group=c) * g("Cdag", i)), version, maxm=2)
    with pytest.warns(RuntimeWarning, match="parity"):
        s = ic.get_bond_entropy()
    assert s == pytest.approx(0.0, abs=1e-5)


@pytest.mark.parametrize("version", VERSIONS)
def test_superconductor_that_needs_two_cells(version):
    """Positive hopping, topological: the two parity-broken states alternate
    from site to site. One site per cell is solved on two and holds their
    superposition, a state of definite parity, with an entropy larger by
    log(2) and the same averages."""
    t, d, mu = 1.0, 0.7, 0.4

    def bond(g, i, j, c):
        up, dn = g("Cdag", j, group=c), g("C", j, group=c)
        return (t * (g("Cdag", i) * dn + up * g("C", i))
                + d * (g("C", i) * dn + up * g("Cdag", i)) - mu * g("N", i))
    k = (np.arange(2000) + 0.5) / 2000 * 2 * np.pi
    xi = 2 * t * np.cos(k) - mu
    exact = 0.5 * np.mean(xi - np.sqrt(xi**2 + (2 * d * np.sin(k))**2))
    one = _chain([0], bond, version, maxm=2, maxiter=20)
    with pytest.warns(RuntimeWarning, match="topological"):
        assert one.gs_energy() == pytest.approx(exact, abs=1e-5)
    assert one.converged
    two = _chain([0] * 2, bond, version, maxm=6, maxiter=60)
    assert two.gs_energy() == pytest.approx(exact, abs=1e-6)
    hop = np.mean(0.5 * (1 - xi / np.sqrt(xi**2 + (2 * d * np.sin(k))**2))
                  * np.cos(k))
    for ic in (one, two):
        assert ic.correlator("Cdag", 0, "C", 1) == pytest.approx(hop, abs=1e-4)
    with pytest.warns(RuntimeWarning, match="definite parity"):
        s1, s2 = one.get_bond_entropy(), two.get_bond_entropy()
    assert s1 - s2 == pytest.approx(np.log(2), abs=1e-3)


@pytest.mark.skipif(not cppext.available(3), reason="requires mpscpp3")
def test_v3_idmrg_algebra_against_python():
    """apply_operator and overlap on the cell of the iDMRG of v3."""
    out, xi = {}, {}
    for version in (3, "python"):
        ic = _chain(["1/2"], _tfim(1.5), version, "idmrg", maxm=6)
        other = _chain(["1/2"], _tfim(1.7), version, "idmrg", maxm=6)
        kicked = ic.apply_operator(ic.SzC[0] + 0.3 * ic.SxC[0])
        flipped = ic.apply_operator(2 * ic.SxC[0])
        out[version] = [abs(ic.overlap(other)), kicked.eta,
                        kicked.vev("Sz", 0), flipped.vev("Sz", 0),
                        flipped.correlator("Sz", 0, "Sz", 3)]
        xi[version] = ic.get_correlation_length()
        assert flipped.vev("Sz", 0) == pytest.approx(-ic.vev("Sz", 0), abs=1e-7)
    assert np.abs(out[3]) == pytest.approx(np.abs(out["python"]), abs=1e-5)
    assert xi[3] == pytest.approx(xi["python"], rel=1e-3)


@pytest.mark.parametrize("version", VERSIONS)
def test_windowed_local_gap(version):
    """The gap of the superblock with free sites around it. One site per
    cell: the polarized XX chain, gap 2h-J. Two sites: a dimerized chain
    against the ED gap of a finite one, with the window rounded to a cell."""
    ic = _chain(["1/2"], lambda g, i, j, c: (
        g("Sx", i) * g("Sx", j, group=c) + g("Sy", i) * g("Sy", j, group=c)
        - 3.0 * g("Sz", i)), version, "idmrg", maxm=4)
    # one spin flip in a box of L sites: 3 + cos(pi n/(L+1))
    for window in (1, 3):
        L = 2 * window + 2
        assert ic.local_excitation_gap(window=window) == pytest.approx(
            3.0 - np.cos(np.pi / (L + 1)), abs=1e-6)
    J = (1.0, 0.4)

    def bond(g, i, j, c):
        return sum((J[i] * g(a, i) * g(a, j, group=c)
                    for a in ("Sx", "Sy", "Sz")), 0)
    ic = _chain(["1/2"] * 2, bond, version, "idmrg", maxm=24)
    with pytest.warns(UserWarning, match="window=2"):
        gap = ic.local_excitation_gap(window=1)
    sc = spinchain.Spin_Chain(["1/2"] * 14)
    h = 0
    for i in range(13):
        for S in (sc.Sx, sc.Sy, sc.Sz):
            h = h + J[i % 2] * S[i] * S[i + 1]
    sc.set_hamiltonian(h)
    assert gap == pytest.approx(sc.get_gap(mode="ED"), abs=0.03)


@pytest.mark.parametrize("cell,maxm", [(1, 12), (3, 12)])
@pytest.mark.parametrize("version", VERSIONS)
def test_vumps_converges_when_maxm_cuts_a_multiplet(version, cell, maxm):
    """A Kitaev chain, whose Schmidt values come in pairs. A bond dimension
    that cuts one leaves a slow rotation of AL and AR, and VUMPS stayed at a
    mismatch of 1e-8 without end. Both solvers, against the exact energy."""
    t, delta, mu = -1.0, 0.7, 0.4

    def kitaev(g, i, j, c):
        up, dn = g("Cdag", j, group=c), g("C", j, group=c)
        return (t * (g("Cdag", i) * dn + up * g("C", i))
                + delta * (g("C", i) * dn + up * g("Cdag", i))
                - mu * g("N", i))
    ic = _chain([0] * cell, kitaev, version, maxm=maxm, maxiter=120)
    k = 2 * np.pi * (np.arange(400) + 0.5) / 400
    xi = 2 * t * np.cos(k) - mu
    exact = np.mean(xi - np.sqrt(xi**2 + (2 * delta * np.sin(k))**2)) / 2
    assert ic.gs_energy() == pytest.approx(exact, abs=1e-10)
    assert ic.converged
