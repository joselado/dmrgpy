"""dI/dV of get_kondo_spectrum(submode="TASK") at one bias does not depend on
the other biases of the call (hunt of 2026-12-25). The ground states have a
small bond dimension, so the one-site tangent space puts the spin flip at a
wrong energy, and the check of the space has to see it on every grid."""
import numpy as np
import pytest

from dmrgpy import fermionchain, mixedchain, spinchain

LOW = np.array([.35, .5, .6, .75, .85, .95, 1.1])*1e-3


def polarized_hubbard(version, n=4, t=3e-3, U=0.1, B=1e-3):
    c = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=version)
    h = 0
    for i in range(n):
        h = h + U*(c.Nup[i] - .5)*(c.Ndn[i] - .5) + B*c.Sz[i]
    for i in range(n - 1):
        for a, b in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h + t*(a[i]*b[i+1] + a[i+1]*b[i])
    c.set_hamiltonian(h)
    return c


def spin_and_two_orbitals(version, J, t=3e-3, U=0.1, B=1e-3):
    """A spin 1/2 with an exchange J to a polarized Hubbard dimer"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["1/2", "F", "F"],
                                            itensor_version=version)
    h = B*(c.Sz[0] + c.Sz[1] + c.Sz[2])
    for i in (1, 2):
        h = h + U*(c.Nup[i] - .5)*(c.Ndn[i] - .5)
    for a, b in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
        h = h + t*(a[1]*b[2] + a[2]*b[1])
    h = h + J*(c.Sx[0]*c.Sx[1] + c.Sy[0]*c.Sy[1] + c.Sz[0]*c.Sz[1])
    c.set_hamiltonian(h)
    return c


def error(c, eV, site, order):
    y, ref = [c.get_kondo_spectrum(np.array(eV), site=site, Jrho_s=-0.1, U=0.,
                                   T=0., order=order, mode=mode)[1]
              for mode in ("DMRG", "ED")]
    return np.max(np.abs(y - ref))/np.max(ref)


@pytest.mark.parametrize("make,site", [
    (lambda: polarized_hubbard("python"), 1),
    (lambda: spin_and_two_orbitals("python", .45e-3), 0),
    (lambda: spin_and_two_orbitals(3, .45e-3), 0)])
def test_the_kondo_log_at_zero_bias_alone(make, site):
    """The lines above the bias are the intermediate states of the third
    order"""
    assert error(make(), [0.], site, order=3) < 1e-6


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("order", [2, 3])
def test_a_far_bias_leaves_the_steps_at_low_bias(version, order):
    c = spin_and_two_orbitals(version, .2e-3)
    assert error(c, np.append(LOW, .2), 0, order) < 1e-6


def test_a_far_bias_on_a_state_cut_at_maxm():
    """What is left is the error of the cut state"""
    c = spinchain.Spin_Chain(["S=1/2"]*10, itensor_version="python")
    c.maxm = 6
    c.set_hamiltonian(1e-3*sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                               + c.Sz[i]*c.Sz[i+1] for i in range(9)))
    eV = np.array([0., .13, .31, .47, .62, .77, .93, 1.13, 1.61, 2.3, 100.])
    assert error(c, eV*1e-3, 4, order=2) < 1e-2
