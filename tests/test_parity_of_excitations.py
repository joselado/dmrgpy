"""The parity Pb of the number of excitations of a chain with bosons, which a
coupling Sx (A + Adag) conserves while it conserves neither Nb nor Sz."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _rabi(version, spins=("S=1/2", "S=1"), g=0.7, maxnb=5):
    """Two spins, each between bosonic modes that hop"""
    labels = [spins[0], "B", "B", spins[1], "B"]
    c = bosonchain.SpinBoson_Chain(labels, maxnb=maxnb, itensor_version=version)
    h = 0.9*c.Sz[0] + 0.6*c.Sz[3] + 0.3*c.Sz[3]*c.Sz[3]
    h = h + sum(w*c.N[i] for w, i in ((1., 1), (0.8, 2), (1.1, 4)))
    h = h + 0.2*(c.Adag[1]*c.A[2] + c.Adag[2]*c.A[1])
    for s, b in ((0, 1), (3, 2), (3, 4)):
        h = h + g*c.Sx[s]*(c.A[b] + c.Adag[b])
    c.set_hamiltonian(h)
    c.maxm = 60
    return c


def _dense(c, x):
    return np.asarray(c.toMPO(x, mode="ED").SO.todense())


def _parity_matrix(c):
    """(-1)^(bosons + steps of the spins from their lowest state)"""
    n = sum(c.N[i] for i in (1, 2, 4)) + c.Sz[0] + 0.5*c.Id + c.Sz[3] + c.Id
    return np.diag((-1.)**np.round(np.diag(_dense(c, n)).real))


def _levels(c):
    H, P = _dense(c, c.hamiltonian), _parity_matrix(c)
    assert np.max(np.abs(H@P - P@H)) < 1e-10
    out = []
    for p in (0, 1):
        idx = np.where(np.diag(P) == 1 - 2*p)[0]
        out.append(np.linalg.eigvalsh(H[np.ix_(idx, idx)]))
    return out


@pytest.mark.parametrize("version", BACKENDS)
def test_lowest_level_of_each_parity(version):
    ref = _levels(_rabi("python"))
    assert abs(ref[0][0] - ref[1][0]) > 1e-2
    c = _rabi(version)
    for p in (0, 1):
        c.set_conserved_sector(Pb=p)
        assert c.gs_energy(mode="ED") == pytest.approx(ref[p][0], abs=1e-8)
        assert c.gs_energy() == pytest.approx(ref[p][0], abs=1e-6)
        n = c.N[1] + c.N[2]
        assert c.vev(n) == pytest.approx(c.vev(n, mode="ED"), abs=1e-4)


@pytest.mark.parametrize("version", BACKENDS)
def test_pairs_of_bosons(version):
    """A drive that creates bosons in pairs on a chain of bosons"""
    c = bosonchain.Bosonic_Chain(4, maxnb=4, itensor_version=version)
    h = sum(c.N[i] for i in range(4))
    for i in range(3):
        h = h + 0.3*(c.Adag[i]*c.A[i+1] + c.Adag[i+1]*c.A[i])
        h = h + 0.2*(c.Adag[i]*c.Adag[i+1] + c.A[i]*c.A[i+1])
    c.set_hamiltonian(h)
    H = _dense(c, h)
    p = np.round(np.diag(_dense(c, sum(c.N))).real).astype(int) % 2
    for q in (0, 1):
        idx = np.where(p == q)[0]
        e = np.linalg.eigvalsh(H[np.ix_(idx, idx)])[0]
        c.set_conserved_sector(Pb=q)
        assert c.gs_energy() == pytest.approx(e, abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_spectrum_that_changes_the_parity(version):
    """A + Adag takes the ground state to the other parity"""
    es, out = np.linspace(-0.5, 5., 60), []
    for mode, submode in (("ED", "ED"), ("DMRG", "SECTOR"), ("ED", "KPM"),
                          ("DMRG", "KPM")):
        c = _rabi(version, g=0.4, maxnb=3)
        x = c.A[1] + c.Adag[1]
        kw = dict(name=(x, x), es=es, delta=0.3, mode=mode, submode=submode)
        if submode == "SECTOR":
            kw["nex"] = 8
        c.set_conserved_sector(Pb=int(np.argmin([e[0] for e in _levels(c)])))
        out.append(c.get_dynamical_correlator(**kw)[1])
    for exact, got in (out[:2], out[2:]):
        assert np.max(np.abs(got - exact)) < 2e-2*np.max(np.abs(exact))


def test_where_the_parity_is_no_charge():
    from dmrgpy import spinchain
    c = _rabi("python")
    with pytest.raises(ValueError): # 2 bosons and 2 steps of the spins
        c.set_conserved_sector(Pb=1, Nb=2, Sz=1)
    with pytest.raises(ValueError):
        spinchain.Spin_Chain(["S=1/2"]*4).set_conserved_sector(Pb=0)
