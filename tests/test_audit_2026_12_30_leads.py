"""The leads left open by the night of 2026-12-30: the tails of the spectral
function of a superconductor. The references are free fermions."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 is not compiled"))]


@pytest.mark.parametrize("v", BACKENDS)
@pytest.mark.parametrize("T", [0., .4])
def test_spectral_function_of_a_superconductor(v, T):
    """A_ij(w) of four sites with random hopping and pairing against the
    resolvent of the Bogoliubov-de Gennes matrix, on frequencies that go out of
    the band. The tails were cut there: 5 and 11 percent of the peak at T=0"""
    rng, n, d, es = np.random.default_rng(7), 4, .3, np.linspace(-3, 3, 31)
    h, D = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
            for _ in range(2))
    h, D = (h + h.conj().T)/3, (D - D.T)/4
    c = fermionchain.Fermionic_Chain(n, itensor_version=v)
    H = 0
    for i in range(n):
        for j in range(n):
            pair = .5*complex(D[i, j])*c.Cdag[i]*c.Cdag[j]
            H = H + complex(h[i, j])*c.Cdag[i]*c.C[j]
            if i != j: H = H + pair + pair.get_dagger()
    c.set_hamiltonian(H)
    c.kpm_n_scale = 2
    e, u = np.linalg.eigh(np.block([[h, D], [D.conj().T, -h.T]]))
    lines = d/np.pi/((es[:, None] - e)**2 + d*d)
    for i, j in ((0, 0), (1, 2)):
        ref = lines @ (u[i]*u[j].conj())
        kw = dict(T=T) if T else {}
        y = c.get_spectral_function(i=i, j=j, es=es, delta=d, **kw)[1]
        assert np.max(np.abs(y - ref)) < 3e-3*np.max(np.abs(ref))
