"""The recursion of the non-Hermitian KPM against ED at the same kernel: the
doubled one, taken when H^T = H and the two states are conjugate, the full
one, and the one on charge blocks."""

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])


def field_chain(version):
    """Heisenberg chain with an imaginary field on one end: H^T = H"""
    c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
    h = sum(a[i]*a[i + 1] for a in (c.Sx, c.Sy, c.Sz) for i in range(5))
    c.set_hamiltonian(h + 0.4j*c.Sz[0] + 0.2*c.Sz[3])
    return c, c.Sz


def hopping_chain(version):
    """Interacting chain with unequal hoppings: H^T is not H"""
    c = fermionchain.Fermionic_Chain(6, itensor_version=version)
    h = sum(1.2*c.Cdag[i]*c.C[i + 1] + 0.8*c.Cdag[i + 1]*c.C[i]
            + c.N[i]*c.N[i + 1] for i in range(5))
    c.set_hamiltonian(h - 1.1*sum(c.N) + 0.3*c.N[0])
    return c, c.N


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("blocks", [False, "always"])
@pytest.mark.parametrize("model,pair", [(field_chain, (1, 1)),
                                        (field_chain, (0, 2)),
                                        (hopping_chain, (1, 1))])
def test_spectrum_against_ed(model, pair, blocks, version, monkeypatch):
    if version != "python" and blocks:
        pytest.skip("the blocks are those of the python backend")
    from dmrgpy.pyitensor import blockkpm
    monkeypatch.setattr(blockkpm, "ENABLED", blocks)
    c, op = model(version)
    c.maxm = 20
    kw = dict(name=(op[pair[0]], op[pair[1]]), submode="KPM", E_max=10.0,
              n=60, es=np.array([0.3, 1.7]), delta=0.3)
    ref = c.get_dynamical_correlator(mode="ED", **kw)[1]
    got = c.get_dynamical_correlator(**kw)[1]
    assert np.max(np.abs(ref)) > 1e-3
    assert np.max(np.abs(got - ref)) < 1e-5*np.max(np.abs(ref))


@pytest.mark.parametrize("n", [1, 2, 3, 4, 7, 12])
def test_doubled_moments_are_those_of_the_matrix(n):
    """The product identity itself, for a random complex symmetric matrix"""
    from dmrgpy.pyitensor import nhkpm
    rng = np.random.default_rng(n)
    w = rng.normal(size=(9, 9)) + 1j*rng.normal(size=(9, 9))
    w = (w + w.T)/(2*np.linalg.norm(w + w.T, 2))
    a = rng.normal(size=9) + 1j*rng.normal(size=9)
    b = (0.3 - 0.8j)*a.conj()

    def add(*terms):
        return sum(c*(x if h is None else h @ x) for c, h, x in terms)
    wd = w.conj().T
    full = nhkpm.moments(add, np.vdot, w, wd, a, b, n)
    half = nhkpm.doubled(add, np.vdot, np.dot, w, wd, a, b, n)
    assert len(full) == len(half) == n
    assert np.allclose(full, half, atol=1e-10)
