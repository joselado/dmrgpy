"""Starts of evolutions and of sector solves that are hard to leave: a large
constant in H, padded bonds, one particle on every orbital, and the check
of a Neel state on a one-site cell."""
import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, infinitechain, spinchain, timedependent
from dmrgpy.pyitensor import backend
from dmrgpy.pyitensor import chain as pychain
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.autompo import AutoMPO
from dmrgpy.pyitensor.sites import SiteX


def _quiet(f, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*args, **kwargs)


def _hopping(fc, step=2):
    """Hopping between sites at the distance step, so that it skips a site"""
    h = 0
    for i in range(fc.ns - step):
        h = h + fc.Cdag[i]*fc.C[i+step] + fc.Cdag[i+step]*fc.C[i]
    return h


def _one_particle(fc):
    """The product state with the particle on site 0"""
    fc.set_hamiltonian(sum((1.0 if i else -1.0)*fc.N[i]
                           for i in range(fc.ns)))
    return fc.get_gs()


def _amplitudes(n, t):
    """|<i|exp(-iht)|0>|^2 of one particle, at the times t"""
    h = np.diag(np.ones(n-2), 2) + np.diag(np.ones(n-2), -2)
    w, U = np.linalg.eigh(h)
    return np.array([np.abs(U@(np.exp(-1j*w*x)*U[0]))**2 for x in t])


@pytest.mark.parametrize("version,method", [
    ("python", "TDVP"), ("python", "TDVP_CBE"), (3, "TDVP"),
    (3, "TDVP_CBE"),
    ("python", "biorthogonal"), (3, "biorthogonal")])
def test_a_constant_does_not_freeze_an_evolution(version, method):
    n = 7
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 20
    wf = _one_particle(fc)
    h = _hopping(fc) + 1e5
    if method != "biorthogonal":
        fc.tevol_method = method
        ts, y = timedependent.evolve_and_measure(fc, operator=fc.N[2], h=h,
                                                 wf=wf, nt=30, dt=0.05)
    else:
        fc.set_hamiltonian(h)
        ts, y = fc.evolve_and_measure_biorthogonal(fc.N[2], wf, nt=30,
                                                   dt=0.05)
    exact = _amplitudes(n, np.real(ts))[:, 2]
    assert np.max(exact) > 0.3
    assert np.max(np.abs(np.asarray(y) - exact)) < 1e-4


def test_a_particle_travels_along_padded_bonds():
    n = 21
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    fc.maxm = 16
    wf = _one_particle(fc)
    backend.set_pad_bonds(16)
    try:
        ts, y = _quiet(timedependent.evolve_and_measure, fc,
                       operator=fc.N[n-1], h=_hopping(fc), wf=wf, nt=70, dt=0.1)
    finally:
        backend.set_pad_bonds(None)
    exact = _amplitudes(n, np.real(ts))[:, n-1]
    assert np.max(exact) > 0.4
    assert np.max(np.abs(np.asarray(y) - exact)) < 2e-2


def test_a_boson_chain_loaded_in_another_process(tmp_path):
    """The energy of a pickled chain in a process that never built its
    sites"""
    import os
    import pickle
    import subprocess
    import sys
    import dmrgpy
    from dmrgpy import bosonchain
    bc = bosonchain.Bosonic_Chain(3, maxnb=[3, 4, 3], itensor_version="python")
    H = sum(0.7*bc.N[i] + 0.5*bc.N[i]*bc.N[i] for i in range(3))
    for i in range(2):
        H = H - bc.Adag[i]*bc.A[i+1] - bc.Adag[i+1]*bc.A[i]
    bc.set_hamiltonian(H + 0.3*sum(bc.A[i] + bc.Adag[i] for i in range(3)))
    e = bc.gs_energy()
    f = tmp_path/"chain.pkl"
    f.write_bytes(pickle.dumps(bc))
    code = ("import pickle; c = pickle.load(open(%r, 'rb')); "
            "w = c.get_gs(); print('E', w.dot(c.hamiltonian*w).real)"
            % str(f))
    src = os.path.dirname(os.path.dirname(dmrgpy.__file__))
    out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, env=dict(os.environ, PYTHONPATH=src))
    assert out.returncode == 0, out.stderr
    assert float(out.stdout.split("E")[-1]) == pytest.approx(e, abs=1e-8)


def _heisenberg(fc, n):
    return sum(fc.Sx[i]*fc.Sx[i+1] + fc.Sy[i]*fc.Sy[i+1]
               + fc.Sz[i]*fc.Sz[i+1] for i in range(n-1))


def test_product_state_bound_with_one_electron_per_orbital():
    """Exchange and a repulsion of 6, 14 electrons on 14 orbitals: the bound
    has to have one electron on each, whose energies start at -13/4. A
    random draw has a few empty and double orbitals."""
    n = 14
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version="python")
    H = _heisenberg(fc, n) + sum(6.0*fc.Nup[i]*fc.Ndn[i] for i in range(n))
    sites = SiteX(list(fc.sites))
    terms = [(c, [(name, i) for name, i in f]) for c, f in H.to_terms()]
    e, _ = sectortk.lowest_product_state(
        sites, [("Nf", n)], AutoMPO.from_terms(sites, terms), 512)
    assert -0.25*(n-1) - 1e-9 < e < 0


def test_a_repaired_solve_leaves_the_product_state(monkeypatch):
    """The first solve ends in the block with one empty and one double
    orbital, 6 above. The exchange moves four sites at once, so the second
    solve, from the Neel state, needs its start expanded to leave it."""
    n = 6
    spins = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    spins.set_hamiltonian(_heisenberg(spins, n))
    ref = float(np.real(spins.gs_energy(mode="ED")))
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version="python")
    fc.maxm, fc.nsweeps = 30, 12
    fc.set_hamiltonian(_heisenberg(fc, n)
                       + sum(6.0*fc.Nup[i]*fc.Ndn[i] for i in range(n)))
    fc.set_conserved_sector(Nf=n)
    probe = pychain.Chain._extra_charge_probe

    def after_a_wrong_solve(self, sweeps, record):
        self.wf0 = sectortk.sector_product_mps(
            self.sites, [2, 2, 1, 1] + [2, 1]*(n - 2))
        return probe(self, sweeps, record)
    monkeypatch.setattr(pychain.Chain, "_extra_charge_probe",
                        after_a_wrong_solve)
    with pytest.warns(RuntimeWarning, match="Solved again"):
        e = fc.gs_energy()
    assert e == pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("sector", [dict(Nf=10)])
def test_spinon_chain_in_its_sector(version, sector):
    n = 10
    spins = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    spins.set_hamiltonian(_heisenberg(spins, n))
    ref = float(np.real(spins.gs_energy(mode="ED")))
    fc = fermionchain.Spinon_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 40, 12
    fc.set_hamiltonian(_heisenberg(fc, n))
    fc.set_conserved_sector(**sector)
    for _ in range(2):
        fc.restart()
        assert _quiet(fc.gs_energy) == pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("version", ["python", 3])
def test_spinon_chain_without_a_new_sweep_is_not_a_random_state(version):
    """reconverge=False on a chain that was never solved, and a solve that
    goes on from the solved state of another H"""
    n = 6
    fc = fermionchain.Spinon_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 12
    fc.set_conserved_sector(Nf=n)
    for scale, kw in ((1.0, dict(reconverge=False)), (0.7, {})):
        fc.set_hamiltonian(scale*_heisenberg(fc, n), restart=False)
        spins = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
        spins.set_hamiltonian(scale*_heisenberg(spins, n))
        ref = float(np.real(spins.gs_energy(mode="ED")))
        assert _quiet(fc.gs_energy, **kw) == pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("version", ["python", 3])
def test_spinon_chain_with_a_non_hermitian_exchange(version):
    """Unequal flips J e^g, J e^-g are a gauge transform of the XXZ chain,
    with the same real spectrum"""
    n, g = 6, 0.2
    fc = fermionchain.Spinon_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 12
    Sp = [fc.Sx[i] + 1j*fc.Sy[i] for i in range(n)]
    Sm = [fc.Sx[i] - 1j*fc.Sy[i] for i in range(n)]
    H = sum(0.5*np.exp(g)*Sp[i]*Sm[i+1] + 0.5*np.exp(-g)*Sm[i]*Sp[i+1]
            + fc.Sz[i]*fc.Sz[i+1] for i in range(n-1))
    fc.set_hamiltonian(H)
    fc.set_conserved_sector(Nf=n)
    spins = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    spins.set_hamiltonian(_heisenberg(spins, n))
    ref = float(np.real(spins.gs_energy(mode="ED")))
    assert np.real(_quiet(fc.gs_energy)) == pytest.approx(ref, abs=1e-4)


@pytest.mark.parametrize("version", ["python", 3])
def test_a_pair_with_equal_averages_in_a_neel_state_warns(version):
    """<Sm Sp> = 1/2 - <Sz> differs between the two sites while <Sm> and
    <Sp> are nearly equal"""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.gs_method, ic.maxm, ic.maxiter = "idmrg", 12, 60
    ic.set_hamiltonian(3.0*ic.SzC[0]*ic.SzR[0] - 0.5*ic.SxC[0]
                       + 0.5*(ic.SzC[0]*ic.SxR[0] - ic.SxC[0]*ic.SzR[0]))
    _quiet(ic.gs_energy)
    with pytest.warns(RuntimeWarning, match="two inequivalent sites"):
        ic.correlator("Sm", 0, "Sp", 0)
