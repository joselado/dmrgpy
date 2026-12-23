"""VUMPS with inner solves that follow the gauge mismatch, and rungs of the
bond-dimension ramp that end once two attempts agree: the energies against
the Bethe ansatz and free fermions, and the stationarity of the state."""
import numpy as np
import pytest
from scipy.integrate import quad

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import idmrg_excitations, vumps

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="mpscpp3 extension not compiled"))]


def _chain(n, version, D, J=(1, 1, 1), h=0.0, dimer=0.0):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"] * n, itensor_version=version)

    def op(name, i):
        return ic.get_operator(name, i % n, group=i // n)
    H = 0
    for i in range(n):
        for name, Ji in zip(("Sx", "Sy", "Sz"), J):
            H = H + Ji * (1 + dimer * (-1) ** i) * op(name, i) * op(name, i + 1)
        if h:
            H = H + h * op("Sz", i)
    ic.set_hamiltonian(H)
    ic.maxm = D
    return ic


def _tfim_energy(g):
    """Free-fermion energy per site of 4 Sx Sx + 2 g Sz."""
    return -quad(lambda k: np.sqrt(1 + g ** 2 - 2 * g * np.cos(k)),
                 0, np.pi)[0] / np.pi


def _easy_axis_energy(delta):
    """Bethe ansatz energy per site of the XXZ chain at delta > 1."""
    lam = np.arccosh(delta)
    s = sum(1 / (np.exp(2 * lam * n) + 1) for n in range(1, 40))
    return delta / 4 - np.sinh(lam) * (0.5 + 2 * s)


@pytest.mark.parametrize("version", BACKENDS)
def test_easy_axis_chain_is_not_left_at_a_saddle(version):
    """At D=4 the warm start of the ramp converges to a saddle 4.9e-4 above
    the exact energy, and the minimum is 1.9e-4 above it: a rung may not end
    at its first converged attempt."""
    np.random.seed(1)
    e = _chain(2, version, 4, J=(1, 1, 2.0)).gs_energy()
    assert 0 < e - _easy_axis_energy(2.0) < 2.5e-4


@pytest.mark.parametrize("version", BACKENDS)
def test_gapped_ising_chain_converges_to_free_fermions(version):
    """D=12 is above the size where the environments are solved densely."""
    np.random.seed(2)
    ic = _chain(1, version, 12, J=(4.0, 0, 0), h=3.0)
    assert ic.gs_energy() == pytest.approx(_tfim_energy(1.5), abs=1e-9)
    assert ic.converged


@pytest.mark.parametrize("version", BACKENDS)
def test_sequential_solver_gives_the_free_fermion_energy(version):
    """A cell of three sites takes the sequential solver."""
    np.random.seed(3)
    ic = _chain(3, version, 8, J=(4.0, 0, 0), h=3.0)
    assert ic.gs_energy() == pytest.approx(_tfim_energy(1.5), abs=1e-8)
    assert ic.converged


def test_returned_state_is_stationary():
    """The inner solves of a run are loose, the returned state is not: AC and
    C are eigenvectors of H_AC and H_C built anew at full tolerance, and AL,
    AR belong to them."""
    np.random.seed(4)
    ic = _chain(1, "python", 12, J=(4.0, 0, 0), h=3.0)
    ic.gs_energy()
    res = ic._vumps_result
    assert res.converged
    pending = idmrg_excitations._pending_channels(res.W)
    h1 = idmrg_excitations._onsite_matrix(res.W)
    GL, GR, e_cell, bonds = vumps._environments(res.AL, res.AR, res.W, pending,
                                                C=res.C)
    assert e_cell == pytest.approx(res.e_cell, abs=1e-12)
    for X, HX in ((res.AC, vumps._h_ac_action(res.AC, GL, GR, bonds, h1)),
                  (res.C, vumps._h_c_action(res.C, GL, GR, bonds))):
        lam = np.vdot(X, HX) / np.vdot(X, X)
        assert np.linalg.norm(HX - lam * X) < 1e-8
    assert vumps._gauge_mismatch(res.AC, res.C, res.AL, res.AR) < 1e-9


def test_loose_environments_differ_by_a_multiple_of_the_identity():
    """A loose iteration closes with C C^dag whatever the mismatch: GL and GR
    then move by a number times the identity, so H_AC and H_C keep their
    eigenvectors. A start from another environment does not matter."""
    ic = _chain(1, "python", 1, J=(1, 1, 1), h=0.3)
    ic.gs_energy()
    W = ic._vumps_result.W
    pending = idmrg_excitations._pending_channels(W)
    D, d = 10, W.shape[1]
    np.random.seed(5)
    AL, AR, C = vumps._random_initial_state(D, d)
    tight = vumps._environments(AL, AR, W, pending, C=C)
    noise = np.random.normal(size=(D, D)) + 0j
    warm = {"GL": tight[0] + 0.1 * noise, "GR": tight[1] + 0.1 * noise}
    loose = vumps._environments(AL, AR, W, pending, C=C, rtol=1e-12, warm=warm)
    for new, old in zip(loose[:2], tight[:2]):
        diff = new - old
        shift = np.trace(diff) / D
        assert np.linalg.norm(diff - shift * np.eye(D)) < 1e-9 * np.linalg.norm(old)
