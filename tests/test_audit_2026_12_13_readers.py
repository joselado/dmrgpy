"""Two readers that took one full contraction per site or per bond, now
in one sweep (audit_2026_12_13, readers): the density and the density
fluctuation of the spinful chains through correlator.profile_vevs, and
the entropy at every bond through entropy.all_bond_entropies on
"python". Each is checked against the per-site vev or the per-bond loop
it replaces, on random states (not mirror symmetric, so a shifted or
reversed bond order would fail)."""
import numpy as np
import pytest

from dmrgpy import correlator, cppext, entropy, fermionchain, spinchain

TOL = 1e-12

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled")), "ED"]


def _native(version, L=5):
    if version == "ED":
        fc = fermionchain.Spinful_Fermionic_Chain_Native(L, mode="ED")
    else:
        fc = fermionchain.Spinful_Fermionic_Chain_Native(
            L, itensor_version=version, maxm=8, nsweeps=4)
    h = 0
    for i in range(L-1):
        t = 1.0 + 0.3*i
        h = h + t*(fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
        h = h + 0.5*fc.Ntot[i]*fc.Ntot[i+1]
    for i in range(L):
        h = h + 2.0*fc.Nup[i]*fc.Ndn[i] + 0.2*i*fc.Ntot[i]
    h = h + h.get_dagger()
    fc.set_hamiltonian(h)
    return fc


def _state(fc, version):
    return fc.random_state(mode="ED" if version == "ED" else "DMRG")


@pytest.mark.parametrize("version", BACKENDS)
def test_native_spinful_density_and_fluctuation_equal_the_per_site_vevs(
        version):
    fc = _native(version)
    wf = _state(fc, version)
    d = np.array([fc.vev(n, wf=wf).real for n in fc.Ntot])
    d2 = np.array([fc.vev(n*n, wf=wf).real for n in fc.Ntot])
    assert np.max(np.abs(fc.get_density(wf=wf) - d)) < TOL
    assert np.max(np.abs(fc.get_density_fluctuation(wf=wf)
                         - (d2 - d**2))) < TOL
    if version == "python":  # the sweep serves both lists, no fallback
        assert correlator.sweep_vevs(fc, fc.Ntot, wf=wf) is not None
        assert correlator.sweep_vevs(fc, [n*n for n in fc.Ntot],
                                     wf=wf) is not None


def test_spinful_density_fluctuation_equals_the_per_site_vevs():
    # Ntot*Ntot spans the two spinless sites of an orbital, with the
    # pair N_dn N_up in both orders
    L = 4
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version="python",
                                              maxm=8, nsweeps=4)
    h = 0
    for i in range(L-1):
        h = h + (1.0 + 0.4*i)*(fc.Cdagup[i]*fc.Cup[i+1]
                               + fc.Cdagdn[i]*fc.Cdn[i+1])
    for i in range(L):
        h = h + 2.0*fc.Nup[i]*fc.Ndn[i] + 0.3*i*fc.Ntot[i]
    h = h + h.get_dagger()
    fc.set_hamiltonian(h)
    wf = fc.random_state()
    ops = [n*n for n in fc.Ntot]
    assert correlator.sweep_vevs(fc, ops, wf=wf) is not None
    d = np.array([fc.vev(n, wf=wf).real for n in fc.Ntot])
    d2 = np.array([fc.vev(o, wf=wf).real for o in ops])
    assert np.max(np.abs(fc.get_density_fluctuation(wf=wf)
                         - (d2 - d**2))) < TOL


def _spin_chain(L=10):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python",
                              maxm=8, nsweeps=4)
    h = 0
    for i in range(L-1):
        J = 1.0 + 0.2*i
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                   + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    return sc


@pytest.mark.parametrize("scale", [1.0, 2.0])
def test_all_bond_entropies_equal_the_per_bond_loop_on_python(scale):
    sc = _spin_chain()
    wf = scale*sc.random_state()  # norm^2 1 and 4
    center = wf.cpp_handle.center
    ref = np.array([wf.get_bond_entropy(b-1, b) for b in range(1, sc.ns)])
    out = entropy.all_bond_entropies(sc, wf)
    assert out.shape == ref.shape
    assert np.max(np.abs(out - ref)) < TOL
    assert np.max(ref) > 0.1  # an entangled state, not all zeros
    assert abs(wf.get_entropy() - np.mean(ref)) < TOL
    assert wf.cpp_handle.center == center  # the caller's state is kept
    old = entropy.ONE_SWEEP
    entropy.ONE_SWEEP = False
    try:
        c_ref = entropy.central_charge(wf)
    finally:
        entropy.ONE_SWEEP = old
    assert abs(entropy.central_charge(wf) - c_ref) < TOL


def test_all_bond_entropies_of_a_zero_state_raise():
    sc = _spin_chain(L=6)
    wf = 0.0*sc.random_state()
    with pytest.raises(ValueError):
        entropy.all_bond_entropies(sc, wf)
