"""Small findings of the second hole hunt of 2026-12-06: the thermal ED sums
take n= as a cap again, a zero state raises in the sweep readers, and CBE on
the real route keeps its expansion directions whole."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


def _ed_chain():
    sc = spinchain.Spin_Chain([2]*6)
    sc.mode = "ED"
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(5)) + 0.3*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc


@pytest.mark.parametrize("sector", [False, True])
def test_thermal_ed_sum_takes_n_above_the_space_as_the_whole_sum(sector):
    """n= of the finite-T ED sums is a cap on the states summed; above the
    space (or the sector) it is the whole sum, as before the ED readers
    refused n above the space"""
    sc = _ed_chain()
    if sector:
        sc.set_conserved_sector(Sz=0)
    full = sc.vev(sc.Sz[0], T=0.7, mode="ED")
    for n in (64, 1000):  # 64 is the space, 20 the sector Sz=0
        assert sc.vev(sc.Sz[0], T=0.7, mode="ED", n=n) == pytest.approx(
            full, abs=1e-12)


def test_thermal_correlation_matrix_takes_n_above_the_space():
    fc = fermionchain.Fermionic_Chain(5)
    h = sum(fc.Cdag[i]*fc.C[i+1] for i in range(4))
    fc.set_hamiltonian(h + h.get_dagger())
    a = fc.get_correlation_matrix(T=0.5, mode="ED")
    b = fc.get_correlation_matrix(T=0.5, mode="ED", n=1000)
    assert np.max(np.abs(np.array(a) - np.array(b))) < 1e-12


@pytest.mark.parametrize("iv", BACKENDS)
def test_a_zero_state_raises_in_the_sweep_readers(iv):
    """get_magnetization/get_correlator with an explicit zero state raise
    ValueError as vev() does; they returned NaN"""
    fc = fermionchain.Fermionic_Chain(6, itensor_version=iv)
    h = sum(fc.Cdag[i]*fc.C[i+1] for i in range(5))
    fc.set_hamiltonian(h + h.get_dagger() + 0.3*fc.N[0])
    fc.maxm, fc.nsweeps = 40, 10
    gs = fc.get_gs()
    with pytest.raises(ValueError):
        fc.get_density(wf=0.*gs)
    d2 = fc.get_density(wf=2.*gs)
    assert np.max(np.abs(np.array(d2) - np.array(fc.get_density()))) < 1e-10


def test_cbe_on_a_real_h_casts_nothing():
    """CBE on the real route concatenated a complex expansion into the dtype
    of a float64 neighbour, dropping its imaginary part with a
    ComplexWarning; the store now takes the promoted dtype"""
    sc = spinchain.Spin_Chain([2]*12, itensor_version="python")
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(11))
    sc.set_hamiltonian(h)
    sc.dmrg_method = "CBE"
    sc.maxm, sc.nsweeps = 32, 6
    with warnings.catch_warnings():
        warnings.simplefilter("error", np.exceptions.ComplexWarning)
        e = sc.gs_energy()
    assert e == pytest.approx(sc.gs_energy(mode="ED"), abs=1e-8)
