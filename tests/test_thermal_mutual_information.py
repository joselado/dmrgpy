"""The density matrices of the thermal state: Pauli averages, the entropy of
free fermions, and ED in a sector"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
T = 0.4


def _entropy(p):
    p = np.asarray(p)
    p = p[p > 1e-14]
    return -np.sum(p*np.log(p))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("sector", [None, 1])
def test_spins_against_pauli_averages(version, sector):
    n = 5
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm = 60
    h = sum(c.SS(i, i+1) + 0.4*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1])
            for i in range(n-1)) + 0.5*c.Sz[1]
    if not sector:
        h = h + 0.3*c.Sy[0]
    c.set_hamiltonian(h)
    ref = c.clone()
    if sector:
        c.set_conserved_sector(Sz=sector)
        # the canonical average as a chain with a large charge penalty
        ref.set_hamiltonian(h + 200.0*(sum(c.Sz) - 0.5*sector)
                            * (sum(c.Sz) - 0.5*sector))
    s = [np.eye(2), np.array([[0, 1], [1, 0]]),
         np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]

    def ops(k):
        return [1.0, 2*c.Sx[k], 2*c.Sy[k], 2*c.Sz[k]]

    def average(a, b):
        x = a*b
        return x if isinstance(x, float) else ref.vev(x, T=T, mode="ED")
    i, j = 3, 0
    pair = sum(average(a, b)*np.kron(x, y)
               for a, x in zip(ops(i), s) for b, y in zip(ops(j), s))/4
    r = pair.reshape(2, 2, 2, 2)
    di, dj = np.einsum("abcb->ac", r), np.einsum("abac->bc", r)
    exact = sum(_entropy(np.linalg.eigvalsh(x))*k
                for x, k in ((di, 1), (dj, 1), (pair, -1)))
    assert exact > 1e-3
    for mode, tol in (("ED", 1e-9), ("DMRG", 1e-5)):
        assert np.max(np.abs(c.get_rdm(i=i, T=T, mode=mode) - di)) < tol
        assert c.get_mutual_information(i=i, j=j, T=T, mode=mode) \
            == pytest.approx(exact, abs=tol)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("spinful", [False, True])
def test_free_fermions(version, spinful):
    """The entropy of modes from the occupations of their block of
    <c_a^dag c_b>, sites that are not neighbours"""
    n = 3 if spinful else 6
    if spinful:
        c = fermionchain.Spinful_Fermionic_Chain_Native(
            n, itensor_version=version)
        hops = ((c.Cdagup, c.Cup, 0.4), (c.Cdagdn, c.Cdn, -0.4))
    else:
        c = fermionchain.Fermionic_Chain(n, itensor_version=version)
        hops = ((c.Cdag, c.C, 0.0),)
    c.maxm = 80
    h, ts = 0, []
    for cd, a, b in hops:
        t = np.diag([0.3*k - 0.5 + b for k in range(n)]).astype(complex)
        for k in range(n-1):
            t[k, k+1] = -np.exp(0.3j)
            t[k+1, k] = -np.exp(-0.3j)
        ts.append(t)
        h = h + sum(t[k, l]*cd[k]*a[l] for k in range(n) for l in range(n)
                    if t[k, l] != 0)
    c.set_hamiltonian(h)

    def S(sites):
        out = 0
        for t in ts:
            e, v = np.linalg.eigh(t)
            C = (v/(np.exp(e/T) + 1)) @ v.conj().T
            f = np.linalg.eigvalsh(C[np.ix_(sites, sites)])
            out += _entropy(f) + _entropy(1-f)
        return out
    i, j = 0, n-1
    exact = S([i]) + S([j]) - S([i, j])
    assert exact > 1e-3
    for mode, tol in (("ED", 1e-9), ("DMRG", 1e-5)):
        assert c.get_mutual_information(i=i, j=j, T=T, mode=mode) \
            == pytest.approx(exact, abs=tol)
