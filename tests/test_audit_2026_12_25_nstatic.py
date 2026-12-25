"""Regressions of the static readers of the hunt of 2026-12-25: the matrix
of one site of a state that mixes the fermion parity, the correlation matrix
of every chain with electrons, and the profiles of a state from outside the
sector of the chain."""
import numpy as np
import pytest

from dmrgpy import fermionchain


def _entropy(rho):
    p = np.linalg.eigvalsh(rho)
    p = p[p > 1e-14]
    return -np.sum(p*np.log(p))


@pytest.mark.parametrize("mode,version", [("DMRG", 3), ("DMRG", "python"),
                                          ("ED", 3)])
def test_rdm_of_a_state_that_mixes_the_parity(mode, version):
    """rho_i holds <C_i> and <N_i>, for a state of any norm"""
    n = 4
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 20, 20
    h = sum((1+0.4j)*fc.Cdag[j]*fc.C[j+1] for j in range(n-1))
    h = h + sum((0.15+0.05*j)*fc.N[j] for j in range(n)) + (0.4+0.3j)*fc.C[0]
    fc.set_hamiltonian(h + h.get_dagger())
    wf = fc.get_gs(mode=mode)
    c = [fc.vev(X, mode=mode) for X in fc.C]
    d = [fc.vev(X, mode=mode) for X in fc.N]
    assert min(np.abs(c[1:])) > 0.05
    ref = [np.array([[1-d[i], np.conj(c[i])], [c[i], d[i]]])
           for i in range(n)]
    for i in range(n):
        assert fc.get_rdm(i=i, mode=mode) == pytest.approx(ref[i], abs=1e-5)
        assert _entropy(ref[i]) == pytest.approx(fc.get_site_entropy(wf, i),
                                                 abs=1e-4)
    if mode == "DMRG":
        fc.set_gs(3.*wf)
        assert fc.get_rdm(i=2) == pytest.approx(ref[2], abs=1e-5)


@pytest.mark.parametrize("version", [3, "python"])
def test_rdm_of_a_spinful_site_that_mixes_the_parity(version):
    """<Cup_i> = rho[up,0] + rho[both,dn] on a native spinful site"""
    n = 3
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n,
                                                     itensor_version=version)
    fc.maxm, fc.nsweeps = 40, 20
    h = sum(fc.Cdagup[j]*fc.Cup[j+1] + (0.7+0.2j)*fc.Cdagdn[j]*fc.Cdn[j+1]
            for j in range(n-1))
    h = h + (0.4+0.3j)*fc.Cup[0] + 0.3*fc.Cdn[0]
    h = h + h.get_dagger() + sum((0.2*j-0.3)*fc.Ntot[j]
                                 + 0.5*fc.Nup[j]*fc.Ndn[j] for j in range(n))
    fc.set_hamiltonian(h)
    for mode in ("DMRG", "ED"):
        ref = fc.vev(fc.Cup[2], mode=mode)
        rho = fc.get_rdm(i=2, mode=mode) # (empty, up, down, both)
        assert abs(ref) > 0.02
        assert rho[1, 0] + rho[3, 2] == pytest.approx(ref, abs=1e-5)


class _Reversed(fermionchain.Fermionic_Chain):
    """A chain whose C counts the sites from the right"""
    def __init__(self, n, **kwargs):
        super().__init__(n, **kwargs)
        self.C, self.Cdag = self.C[::-1], self.Cdag[::-1]


@pytest.mark.parametrize("version", [3, "python"])
def test_correlation_matrix_of_every_chain_with_electrons(version):
    """The default list is the chain's own C, on DMRG and ED"""
    fch = fermionchain
    for cls, n in ((_Reversed, 4), (fch.Majorana_Chain, 8),
                   (fch.Spinon_Chain, 3)):
        fc = cls(n, itensor_version=version)
        fc.maxm, fc.nsweeps = 30, 20
        if cls is fch.Spinon_Chain:
            h = sum(S[i]*S[i+1] for S in (fc.Sx, fc.Sy, fc.Sz)
                    for i in range(2)) + 0.3*sum(fc.Sz) + 0.1*fc.Sz[0]
        else:
            h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                    for i in range(3))
            h = h + sum((0.4*i-0.7)*fc.Cdag[i]*fc.C[i] for i in range(4))
        fc.set_hamiltonian(h)
        m = len(fc.C)
        ref = np.array([[fc.vev(fc.Cdag[i]*fc.C[j], mode="ED")
                         for j in range(m)] for i in range(m)])
        assert np.ptp(np.diag(ref).real) > 0.1
        for mode in ("DMRG", "ED"):
            cm = fc.get_correlation_matrix(mode=mode)
            assert cm == pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("mode,version", [("DMRG", 3), ("DMRG", "python"),
                                          ("ED", 3)])
def test_a_profile_refuses_a_state_from_outside_the_sector(mode, version):
    """A pairing is zero in a state of the sector, and a state with a finite
    pairing is refused, as by vev(), not read as zero"""
    fc = fermionchain.Spinful_Fermionic_Chain(2, itensor_version=version)
    hop = fc.Cdagup[0]*fc.Cup[1] + fc.Cdagdn[0]*fc.Cdn[1]
    hop = hop + hop.get_dagger() - 0.3*fc.Ntot[0]
    pair = sum((0.6+0.3j)*fc.Cup[i]*fc.Cdn[i] for i in range(2))
    fc.set_hamiltonian(hop + pair + pair.get_dagger())
    wf = fc.get_gs(mode=mode)
    assert np.min(np.abs(fc.get_onsite_pairing(wf=wf, mode=mode))) > 0.1
    fc.set_hamiltonian(hop)
    fc.set_conserved_sector(Nf=2)
    inside = fc.get_gs(mode=mode)
    assert np.all(fc.get_onsite_pairing(wf=inside, mode=mode) == 0)
    with pytest.raises(ValueError):
        fc.get_onsite_pairing(wf=wf, mode=mode)
    with pytest.raises(ValueError):
        fc.get_pairing(pairs=[(0, 1)], wf=wf, mode=mode)
