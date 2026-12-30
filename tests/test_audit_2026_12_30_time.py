"""Imaginary time at every time of the grid and not only at the end, against
closed forms and dense matrices (.claude/rules/thermal.md)."""
import warnings

import numpy as np
import pytest

from dmrgpy import mpsinterop, spinchain

VERSIONS = [3, "python"]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("n,a,tau", [(8, .01, 32.), (20, .1, 20.), (40, .3, 20.)])
def test_free_spins_at_every_imaginary_time(version, n, a, tau):
    """n spins in a tilted field, each with an amplitude a on its lower level.
    The start is far above the ground state in units of one step when the
    energy falls. <H> was 0.8 and 1.7 off there for 8 and 40 spins, with a
    right end and no warning"""
    if version == "python" and n > 8: pytest.skip("the same steps as v3")
    c, th = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version), .7
    c.set_hamiltonian(-1*sum(np.cos(th)*c.Sz[i] + np.sin(th)*c.Sx[i]
                             for i in range(n)))
    site = a*np.array([np.cos(th/2), np.sin(th/2)]) \
        + np.sqrt(1 - a*a)*np.array([-np.sin(th/2), np.cos(th/2)])
    wf = mpsinterop.from_arrays(c, [site.reshape(1, 2, 1) + 0j]*n)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        taus, e = c.evolve_imaginary_time_and_measure(c.hamiltonian, wf, tau)
    x = a*a*np.exp(2.*np.array(taus))
    exact = -n/2.*(x - (1 - a*a))/(x + (1 - a*a))
    assert np.max(np.abs(np.real(e) - exact)) < 1e-3*n
