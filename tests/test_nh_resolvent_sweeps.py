"""CVM_explicit for a non-Hermitian H at frequencies inside its levels, where
the restarted GMRES of the local problem has to make its cycles longer.
Against ED."""

import numpy as np
import pytest

from dmrgpy import cppext, spinchain
from dmrgpy.pyitensor import blockresolvent

ROUTES = [("python", False), ("python", "always")]
if cppext.available(3):
    ROUTES.append((3, False))


@pytest.mark.parametrize("version,blocks", ROUTES)
@pytest.mark.parametrize("seed", [0, 3, 6])
def test_spectrum_of_a_random_chain(seed, version, blocks, monkeypatch):
    monkeypatch.setattr(blockresolvent, "ENABLED", blocks)
    r = np.random.default_rng(seed)
    n = 8
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    J = 1 + 0.3*r.normal(size=n - 1)
    f = 0.5*r.normal(size=n) + 0.4j*r.normal(size=n)
    c.set_hamiltonian(
        sum(J[i]*(c.Sx[i]*c.Sx[i + 1] + c.Sy[i]*c.Sy[i + 1])
            + c.Sz[i]*c.Sz[i + 1] for i in range(n - 1))
        + sum(f[i]*c.Sz[i] for i in range(n)))
    c.maxm = 40
    np.random.seed(seed)
    i, j = r.integers(n, size=2)
    kw = dict(name=(c.Sx[i] + 1j*c.Sy[i], c.Sx[j] - 1j*c.Sy[j]),
              es=np.linspace(0, 3, 3), delta=0.2)
    ed = c.get_dynamical_correlator(mode="ED", submode="INV", **kw)[1]
    got = c.get_dynamical_correlator(submode="CVM_explicit", **kw)[1]
    assert np.max(np.abs(got - ed)) < 1e-5*np.max(np.abs(ed))
