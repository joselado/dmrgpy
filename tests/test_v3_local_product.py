"""The local products of itensor_version=3 (mpscpp3/fastlocal.h) against ED.

They treat a channel of the environment that is the identity, a term that
ends on one side of the bond and a dense long-range MPO each in its own way,
so the couplings here are between all pairs, real or complex, spin or
electron, and the ground state, the excited states and the real-time
evolution are each checked.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, timedependent

pytestmark = pytest.mark.skipif(not cppext.available(3),
    reason="needs the compiled itensor_version=3 extension")


def random_spins(complex_h, n=8):
    """All pairs coupled with random strengths, in a random field"""
    rng = np.random.default_rng(3)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
    h = 0
    for i in range(n):
        h = h + 0.3*rng.normal()*sc.Sz[i] + 0.2*rng.normal()*sc.Sx[i]
        for j in range(i + 1, n):
            J = rng.normal(size=3)
            h = h + J[0]*sc.Sx[i]*sc.Sx[j] + J[1]*sc.Sy[i]*sc.Sy[j]
            h = h + J[2]*sc.Sz[i]*sc.Sz[j]
            if complex_h:
                h = h + rng.normal()*(sc.Sx[i]*sc.Sy[j] - sc.Sy[i]*sc.Sx[j])
    sc.set_hamiltonian(h)
    return sc, sc.Sz[n//2]


def hubbard_in_field(n=4):
    """Electron sites, with a field that leaves no degenerate level"""
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=3)
    h = 0
    for i in range(n):
        h = h + 3.0*fc.Nup[i]*fc.Ndn[i] - (1.3 + 0.1*i)*fc.Nup[i]
        h = h - (1.1 + 0.17*i)*fc.Ndn[i]
        for j in range(i + 1, n):
            hop = fc.Cdagup[i]*fc.Cup[j] + 0.7*fc.Cdagdn[i]*fc.Cdn[j]
            h = h - (hop + hop.get_dagger())/(j - i)**2
    fc.set_hamiltonian(h)
    return fc, fc.Nup[1]


MODELS = {"real": lambda: random_spins(False),
          "complex": lambda: random_spins(True),
          "electrons": hubbard_in_field}


@pytest.mark.parametrize("model", list(MODELS))
def test_ground_and_excited_states(model):
    mbc, _ = MODELS[model]()
    ref = np.sort(mbc.get_excited(n=3, mode="ED"))[:3]
    assert mbc.gs_energy(mode="DMRG") == pytest.approx(ref[0], abs=1e-7)
    es = np.sort(mbc.get_excited(n=3, mode="DMRG"))[:3]
    assert es == pytest.approx(ref, abs=1e-6)


@pytest.mark.parametrize("model", list(MODELS))
def test_real_time_evolution(model):
    # 8 spins or 4 electron sites fit in maxm=64: no truncation, and the
    # projection of two-site TDVP is exact up to its splitting
    mbc, A = MODELS[model]()
    nt, dt = 11, 0.05
    es, vs = np.linalg.eigh(np.asarray(
        mbc.get_ED_obj().get_operator(mbc.hamiltonian).todense()))
    a = np.asarray(mbc.get_ED_obj().get_operator(A).todense())
    w = np.abs(vs.conj().T@(a@vs[:, 0]))**2
    ts = dt*np.arange(nt)
    ref = np.exp(1j*np.outer(ts, es - es[0]))@w     # conj(S(t))
    mbc.gs_energy(mode="DMRG")
    out = timedependent.split_series(mbc, (A, A), nt, dt, False)[0][1]
    assert out == pytest.approx(ref, abs=1e-4)
