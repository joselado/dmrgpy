"""Correlators in a conserved sector for a pair that changes the charge
(sectorpair.py), against the Lehmann sum of dense matrices."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
ES, DELTA = np.linspace(-1, 3, 5), 0.3


def _spins(version):
    """The sector Sz=1, not that of the global ground state"""
    c = spinchain.Spin_Chain(["1/2"]*6, itensor_version=version)
    c.set_hamiltonian(sum(c.SS(i, i + 1) for i in range(5)) + 0.3*c.Sz[1]
                      + 0.4*sum(c.Sz))
    return (c, sum(c.Sz), 1, dict(Sz=2),
            [(c.Sx[2] - 1j*c.Sy[2], c.Sx[2] + 1j*c.Sy[2]), (c.Sx[1], c.Sx[3])])


def _fermions(version):
    c = fermionchain.Fermionic_Chain(6, itensor_version=version)
    t = 1 + 0.3j
    c.set_hamiltonian(sum(-t*c.Cdag[i]*c.C[i+1] - np.conj(t)*c.Cdag[i+1]*c.C[i]
                          + c.N[i]*c.N[i+1] for i in range(5)) + 0.2*c.N[0])
    return c, sum(c.N), 2, dict(Nf=2), [(c.C[2], c.Cdag[2]), (c.Cdag[1], c.C[3])]


def _exact(make, k):
    c, Q, q, _, pairs = make("python")
    ed = c.get_ED_obj()

    def dense(op):
        return np.asarray(ed.MO2matrix(op).todense())
    H, D = dense(c.hamiltonian), dense(Q)
    D = D - q*np.eye(len(D))
    gs = np.linalg.eigh(H + 1e3*D@D)[1][:, 0]
    e, v = np.linalg.eigh(H)
    A, B = (dense(op) for op in pairs[k])
    m = (gs.conj()@A@v)*(v.conj().T@(B@gs))
    gap = e - (gs.conj()@H@gs).real
    return np.array([np.sum(m*DELTA/np.pi/((w - gap)**2 + DELTA**2)) for w in ES])


@pytest.mark.parametrize("mode,submode,tol", [
    ("ED", "INV", 1e-8), ("ED", "TD", 5e-3), ("DMRG", "CVM_explicit", 1e-3),
    ("DMRG", "TD", 5e-3), ("DMRG", "ROOTN", 2e-3)])
@pytest.mark.parametrize("make", [_spins, _fermions])
@pytest.mark.parametrize("version", BACKENDS)
def test_pair_that_changes_the_charge(version, make, mode, submode, tol):
    if mode == "ED" and version != "python":
        pytest.skip("ED does not depend on the backend")
    c, _, _, sector, pairs = make(version)
    c.set_conserved_sector(**sector)
    e0 = c.gs_energy(mode=mode)
    for k, pair in enumerate(pairs):
        y = c.get_dynamical_correlator(mode=mode, submode=submode, name=pair,
                                       es=ES, delta=DELTA)[1]
        exact = _exact(make, k)
        assert np.max(np.abs(y - exact)) < tol*np.max(np.abs(exact))
    # the chain itself stays in its sector
    assert c.conserved_sector and c.gs_energy(mode=mode) == pytest.approx(e0)


@pytest.mark.parametrize("version", BACKENDS)
def test_correction_vector_of_one_particle(version):
    """C|GS> of two particles has bonds of rank 2, and the sweeps wandered at
    omega=3 inside the spectrum: 8e-2 of the peak off on every backend."""
    make = _fermions
    c, _, _, sector, pairs = make(version)
    c.set_conserved_sector(**sector)
    y, info = c.get_dynamical_correlator(
        mode="DMRG", submode="CVM_explicit", name=pairs[1], es=ES, delta=DELTA,
        info=True)[1:]
    exact = _exact(make, 1)
    assert all(info["converged"])
    assert np.max(np.abs(y - exact)) < 1e-4*np.max(np.abs(exact))


@pytest.mark.parametrize("version", BACKENDS)
def test_inverse_by_sweeps_on_one_particle(version):
    """applyinverse by two-site sweeps on the same state: the residual
    stalled at 0.26 of the right-hand side."""
    s, _, _, sector, _ = _fermions(version)
    s.set_conserved_sector(**sector)
    c = _fermions(version)[0]
    c.inverse_solver = "sweep"
    b = c.C[3]*c.import_mps(s.get_gs())
    A = (s.gs_energy() + 3 + 0.3j) - c.hamiltonian
    r = A*c.applyinverse(A, b) + (-1)*b
    assert abs(r.dot(r)) < 1e-8*abs(b.dot(b))
