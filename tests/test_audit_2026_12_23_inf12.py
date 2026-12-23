"""Infinite chains: VUMPS on cells whose bonds carry different numbers of
terms, a rung of the ramp that fails, and operators applied to a state that
needs less than its bond dimension, against exact references."""
import numpy as np
import pytest

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import vumps, vumps_ms

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="mpscpp3 extension not compiled"))]

I2 = np.eye(2)
SX = np.array([[0, 0.5], [0.5, 0]])
SZ = np.diag([0.5, -0.5])


def _spins(n, version, maxm):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"] * n, itensor_version=version)
    ic.gs_method, ic.maxm = "vumps", maxm
    return ic


# -- cells whose bonds carry different numbers of terms ----------------------

def _polarized(n, maxm):
    """-2 sum Sz, and Sz Sz on the bonds inside the cell only."""
    ic = _spins(n, "python", maxm)
    H = 0
    for i in range(n):
        H = H - 2 * ic.SzC[i]
    for i in range(n - 1):
        H = H + ic.SzC[i] * ic.SzC[i + 1]
    ic.set_hamiltonian(H)
    return ic, (-n + 0.25 * (n - 1)) / n


@pytest.mark.parametrize("maxm", [1, 2])
def test_polarized_cell_with_open_bonds(maxm):
    ic, exact = _polarized(3, maxm)
    assert ic.gs_energy() == pytest.approx(exact, abs=1e-9)
    assert ic.converged
    for p in range(3):
        assert ic.vev("Sz", p) == pytest.approx(0.5, abs=1e-8)


def _fermion_blocks(t1, t2, tp, eps, ks):
    """h(k) of a three-site cell: t1 on its bonds, tp from site 0 to site 2
    and t2 to the next cell."""
    h = np.zeros((len(ks), 3, 3), dtype=complex)
    h[:, range(3), range(3)] = eps
    for a, b, t in ((0, 1, t1), (1, 2, t1), (0, 2, tp)):
        h[:, a, b] -= t
        h[:, b, a] -= t
    h[:, 2, 0] -= t2 * np.exp(1j * ks)
    h[:, 0, 2] -= t2 * np.exp(-1j * ks)
    return h


def test_free_fermions_with_bonds_of_different_range():
    """Two pending terms on one bond of the cell and four on the others."""
    t1, t2, tp, eps = 1.0, 0.2, 0.3, 0.6
    w, v = np.linalg.eigh(_fermion_blocks(
        t1, t2, tp, eps, 2 * np.pi * np.arange(64) / 64))
    assert np.all(w[:, 0] < -0.5) and np.all(w[:, 1] > 0.5)
    exact = np.mean(w[:, 0]) / 3
    P = np.mean(np.einsum('ka,kb->kab', v[:, :, 0].conj(), v[:, :, 0]), axis=0)

    ic = infinitechain.Infinite_Many_Body_Chain([0] * 3,
                                                itensor_version="python")
    ic.gs_method, ic.maxm, ic.vumps_nrestarts = "vumps", 8, 2

    def hop(a, b, group):
        return (ic.get_operator("Cdag", a) * ic.get_operator("C", b, group)
                + ic.get_operator("Cdag", b, group) * ic.get_operator("C", a))
    H = -t1 * hop(0, 1, "C") - t1 * hop(1, 2, "C") - tp * hop(0, 2, "C")
    H = H - t2 * hop(2, 0, "R")
    for p in range(3):
        H = H + eps * ic.get_operator("N", p)
    ic.set_hamiltonian(H)
    e = ic.gs_energy()
    assert exact - 1e-9 < e < exact + 1e-4
    for p in range(3):
        assert ic.vev("N", p) == pytest.approx(P[p, p].real, abs=2e-3)
    assert ic.correlator("Cdag", 0, "C", 1) == pytest.approx(P[0, 1].real,
                                                             abs=2e-3)
    assert ic.correlator("Cdag", 0, "C", 2) == pytest.approx(P[0, 2].real,
                                                             abs=2e-3)


@pytest.mark.parametrize("n,failing", [(1, (1, 2)), (1, (2,)),
                                       (3, (1, 2)), (3, (2,))])
def test_a_failing_smaller_rung_does_not_end_the_run(n, failing, monkeypatch):
    mod, name = ((vumps, "_vumps_single_run") if n == 1
                 else (vumps_ms, "single_run"))
    solve = getattr(mod, name)

    def flaky(*a, **k):
        if a[2] in failing:
            raise RuntimeError("degenerate")
        return solve(*a, **k)
    monkeypatch.setattr(mod, name, flaky)
    ic, exact = _polarized(n, 3)
    assert ic.gs_energy() == pytest.approx(exact, abs=1e-9)


# -- operators on a state that needs less than its bond dimension ------------

@pytest.mark.parametrize("version", BACKENDS)
def test_apply_operator_to_a_product_state_at_a_larger_bond(version):
    """W is 16 times larger on a down spin than on the up spins of the state,
    so a bond direction without weight would set the norm."""
    ic = _spins(1, version, 3)
    ic.set_hamiltonian(-2 * ic.SzC[0])
    ic.gs_energy()
    new = ic.apply_operator(1.7 * ic.get_operator("Id", 0) - 3 * ic.SzC[0]
                            + ic.SxC[0])
    v = (1.7 * I2 - 3 * SZ + SX) @ [1, 0]
    eta = v @ v
    assert new.eta == pytest.approx(eta, abs=1e-6)
    mz, mx = v @ SZ @ v / eta, v @ SX @ v / eta
    assert new.vev("Sz", 0) == pytest.approx(mz, abs=1e-6)
    assert new.correlator("Sz", 0, "Sx", 2) == pytest.approx(mz * mx, abs=1e-6)
    f = abs(v[0]) / np.sqrt(eta)
    assert ic.overlap(new) == pytest.approx(f, abs=1e-6)
    assert new.overlap(ic) == pytest.approx(f, abs=1e-6)
    # the chain itself keeps its state
    assert ic.vev("Sz", 0) == pytest.approx(0.5, abs=1e-8)
    assert ic.gs_energy() == pytest.approx(-1.0, abs=1e-9)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("maxm", [1, 3])
def test_norm_of_an_entangling_operator_on_a_two_site_cell(version, maxm):
    ic = _spins(2, version, maxm)
    ic.set_hamiltonian(-2 * ic.SzC[0] - 2 * ic.SzC[1] - ic.SzC[0] * ic.SzC[1])
    new = ic.apply_operator(1.1 * ic.get_operator("Id", 0) + 0.4 * ic.SzC[0]
                            + 1.6 * ic.SxC[0] * ic.SxC[1])
    v = (1.1 * np.eye(4) + 0.4 * np.kron(SZ, I2)
         + 1.6 * np.kron(SX, SX)) @ [1, 0, 0, 0]
    eta = v @ v
    assert new.eta == pytest.approx(eta, abs=1e-6)

    def ev(M):
        return v @ M @ v / eta
    m0, m1 = ev(np.kron(SZ, I2)), ev(np.kron(I2, SZ))
    assert new.vev("Sz", 0) == pytest.approx(m0, abs=1e-6)
    assert new.correlator("Sx", 0, "Sx", 1) == pytest.approx(
        ev(np.kron(SX, SX)), abs=1e-6)
    # two and three cells
    assert new.correlator("Sz", 1, "Sz", 1) == pytest.approx(m1 * m0, abs=1e-6)
    assert new.correlator("Sz", 0, "Sz", 5) == pytest.approx(m0 * m1, abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("maxm", [2, 4])
def test_apply_operator_to_dimers_across_the_cells(version, maxm):
    """Singlets between site 1 and site 0 of the next cell need D = 2."""
    ic = _spins(2, version, maxm)
    ic.set_hamiltonian(ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0]
                       + ic.SzC[1] * ic.SzR[0])
    assert ic.gs_energy() == pytest.approx(-0.375, abs=1e-9)
    Id = ic.get_operator("Id", 0)
    new = ic.apply_operator((1.2 * Id + 0.5 * ic.SzC[0] + 0.3 * ic.SxC[0])
                            * (0.6 * Id - 0.9 * ic.SxC[1]))
    s = np.array([0, 1, -1, 0]) / np.sqrt(2)
    v = np.kron(0.6 * I2 - 0.9 * SX, 1.2 * I2 + 0.5 * SZ + 0.3 * SX) @ s
    eta = v @ v

    def ev(M):
        return v @ M @ v / eta
    assert new.eta == pytest.approx(eta, abs=1e-6)
    m1, m0 = ev(np.kron(SX, I2)), ev(np.kron(I2, SX))
    assert new.vev("Sx", 1) == pytest.approx(m1, abs=1e-6)
    assert new.vev("Sx", 0) == pytest.approx(m0, abs=1e-6)
    assert new.correlator("Sz", 1, "Sz", 1) == pytest.approx(
        ev(np.kron(SZ, SZ)), abs=1e-6)
    assert new.correlator("Sx", 0, "Sx", 1) == pytest.approx(m0 * m1, abs=1e-6)
    assert new.correlator("Sx", 0, "Sx", 5) == pytest.approx(m0 * m1, abs=1e-6)
    assert ic.overlap(new) == pytest.approx(
        np.sqrt(abs(s @ v) / np.sqrt(eta)), abs=1e-6)
    assert ic.correlator("Sz", 1, "Sz", 1) == pytest.approx(-0.25, abs=1e-8)
