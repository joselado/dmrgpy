"""Hunt of 2026-12-25, lens infinite."""
import numpy as np
import pytest

from dmrgpy import cppext, infinitechain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


@pytest.mark.skipif(not cppext.available(3), reason="needs the v3 extension")
def test_the_sum_of_two_states_is_their_mean_at_every_bond_dimension():
    """At a summed bond dimension above 8 some pairs came back as a chain
    whose <Sz> was an arbitrary mixture of the two"""
    chains = []
    for g in (1.2, 1.4, -1.3, -2.0):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=3)
        ic.maxm = 30
        ic.set_hamiltonian(-4*ic.SxC[0]*ic.SxR[0] - 2*g*ic.SzC[0])
        ic.gs_energy()
        chains.append(ic)
    for a in chains:
        for b in chains:
            mean = (a.vev("Sz", 0) + b.vev("Sz", 0)) / 2
            assert a.summps(b).vev("Sz", 0) == pytest.approx(mean, abs=1e-9)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("window", [0, 2])
def test_local_gap_scales_with_the_hamiltonian(window, version):
    """Decoupled dimers in a field: the gap is 0.7 in units of the coupling,
    also for a coupling of 1e-7"""
    for s in (1.0, 1e-7):
        ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"],
                                               itensor_version=version)
        ic.gs_method, ic.maxm = "idmrg", 8
        ic.set_hamiltonian(s*(ic.SxC[1]*ic.SxR[0] + ic.SyC[1]*ic.SyR[0]
                              + ic.SzC[1]*ic.SzR[0]
                              + 0.3*ic.SzC[0] + 0.3*ic.SzC[1]))
        ic.gs_energy()
        for _ in range(2):
            gap = ic.local_excitation_gap(window=window)
            assert np.real(gap)/s == pytest.approx(0.7, abs=1e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_no_order_at_finite_temperature(version):
    """A chain that orders at T = 0 has <Sx> = 0 at any T > 0"""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.set_hamiltonian(-4*ic.SxC[0]*ic.SxR[0] - 0.2*ic.SzC[0])
    for T in (0.05, 0.04):
        assert abs(ic.vev("Sx", 0, T=T)) < 1e-6
