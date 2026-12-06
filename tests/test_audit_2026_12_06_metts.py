"""Regressions for docs/audit_2026_12_06_hole_hunt.md, finding metts-1:
the METTS collapse basis guard refuses a basis frozen in a Z_m symmetry
that H keeps when it breaks a charge, on sites with more than two levels
(spin 1, spin 3/2, mixed spins, bosons) and for m > 2. Before the fix it
tested a parity only as prod_i 2O_i with (2O)^2 = 1, which means spin 1/2
only, and METTS returned the parity as +-1 at stderr 1e-16."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, spinchain
from dmrgpy.vevtk.mettsvev import _check_basis

BACKENDS = [
    "python",
    pytest.param(3, marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
]
KW = dict(maxm=16, nsweeps=4, cutoff=1e-12)
T = 0.5


@pytest.fixture(autouse=True)
def _seed():
    np.random.seed(0) # the random witness of the guard


def heis(sc, n, delta=1.0):
    return sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
               + delta*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))


def spin1_rhombic(v, n=4):
    """E(Sx^2-Sy^2) changes Sz by 2: conserves exp(i pi Sztot), not Sztot"""
    sc = spinchain.Spin_Chain(["S=1"]*n, itensor_version=v, **KW)
    h = heis(sc, n) + sum(0.4*(sc.Sx[i]*sc.Sx[i] - sc.Sy[i]*sc.Sy[i])
                          + 0.3*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc, h


def spin1_xxz(v, n=4):
    """conserves exp(i pi Sxtot), not Sxtot"""
    sc = spinchain.Spin_Chain(["S=1"]*n, itensor_version=v, **KW)
    h = heis(sc, n, delta=0.5)
    sc.set_hamiltonian(h)
    return sc, h


def ferrimagnet(v, n=4):
    """the S=1/2, S=1 XXZ chain: conserves exp(i pi Sxtot), not Sxtot"""
    sc = spinchain.Spin_Chain(["S=1/2", "S=1"]*(n//2), itensor_version=v,
                              **KW)
    h = heis(sc, n, delta=0.5)
    sc.set_hamiltonian(h)
    return sc, h


def spin32_cubic(v, n=3):
    """K(S+^3 + S-^3), written with Sx and Sy, changes Sz by 3: conserves
    exp(2 pi i Sztot/3) and not exp(i pi Sztot)"""
    sc = spinchain.Spin_Chain(["S=3/2"]*n, itensor_version=v, **KW)
    h = heis(sc, n)
    for i in range(n):
        sp = sc.Sx[i] + 1j*sc.Sy[i]
        sm = sc.Sx[i] - 1j*sc.Sy[i]
        h = h + 0.3*(sp*sp*sp + sm*sm*sm) + 0.2*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc, h


def boson_pair(v, n=3):
    """a pair term g(AA + AdagAdag): conserves (-1)^N, not N"""
    bc = bosonchain.Bosonic_Chain(n, maxnb=[3]*n, itensor_version=v, **KW)
    h = sum(-1.0*(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i])
            for i in range(n-1))
    h = h + sum(0.5*(bc.N[i]*bc.N[i] - bc.N[i]) - 0.2*bc.N[i]
                + 0.4*(bc.A[i]*bc.A[i] + bc.Adag[i]*bc.Adag[i])
                for i in range(n))
    bc.set_hamiltonian(h)
    return bc, h


# (chain, basis, what the message names). Each basis gives product states
# of definite Z_m charge, so before the fix the samples stayed in the
# sector of the first one.
FROZEN = [
    (spin1_rhombic, ("Sz",), "the parity exp\\(i pi Q\\)"),
    (spin1_xxz, ("Sx",), "the parity exp\\(i pi Q\\)"),
    (ferrimagnet, ("Sx",), "the parity exp\\(i pi Q\\)"),
    (spin32_cubic, ("Sz",), "the Z3 symmetry"),
    (boson_pair, ("N",), "the parity exp\\(i pi Q\\).*boson"),
]
FROZEN_IDS = ["spin1-rhombic-Sz", "spin1-xxz-Sx", "ferri-Sx", "spin32-Z3-Sz",
              "boson-pair-N"]


@pytest.mark.parametrize("chain,basis,match", FROZEN, ids=FROZEN_IDS)
@pytest.mark.parametrize("v", BACKENDS)
def test_metts_vev_refuses_a_basis_frozen_in_a_zm(v, chain, basis, match):
    sc, h = chain(v)
    with pytest.raises(ValueError, match=match) as err:
        sc.metts_vev(h, T, nsamples=4, nwarmup=1, basis_ops=basis, seed=1)
    assert str(err.value).startswith("metts_vev:")


@pytest.mark.parametrize("chain,basis,match", FROZEN, ids=FROZEN_IDS)
@pytest.mark.parametrize("v", BACKENDS)
def test_metts_dynamical_correlator_refuses_a_basis_frozen_in_a_zm(
        v, chain, basis, match):
    sc, h = chain(v)
    with pytest.raises(ValueError, match=match) as err:
        sc.metts_dynamical_correlator((h, h), T, nt=2, dt=0.1, nsamples=2,
                                      nwarmup=1, basis_ops=basis, seed=1)
    assert str(err.value).startswith("metts_dynamical_correlator:")


# Controls: a basis that mixes the sectors, and a chain that keeps no Z_m.
# These pass on the code before the fix too.

def spin1_xfield(v, n=4):
    sc = spinchain.Spin_Chain(["S=1"]*n, itensor_version=v, **KW)
    h = heis(sc, n) + sum(0.5*sc.Sx[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc, h


def boson_drive(v, n=3):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[3]*n, itensor_version=v, **KW)
    h = sum(-1.0*(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i])
            for i in range(n-1))
    h = h + sum(0.5*(bc.N[i]*bc.N[i] - bc.N[i])
                + 0.4*(bc.A[i] + bc.Adag[i]) for i in range(n))
    bc.set_hamiltonian(h)
    return bc, h


MIXING = [(spin1_rhombic, ("Sz", "Sx")), (spin1_xxz, ("Sz", "Sx")),
          (ferrimagnet, ("Sz", "Sx")), (spin32_cubic, ("Sz", "Sx")),
          (spin1_xfield, ("Sz",)), (boson_drive, ("N",)),
          (boson_pair, ("N", "X"))]
MIXING_IDS = ["spin1-rhombic", "spin1-xxz", "ferri", "spin32-Z3",
              "spin1-xfield-Sz", "boson-drive-N", "boson-pair-NX"]


@pytest.mark.parametrize("chain,basis", MIXING, ids=MIXING_IDS)
@pytest.mark.parametrize("v", BACKENDS)
def test_a_basis_that_mixes_passes_the_guard(v, chain, basis):
    sc, h = chain(v)
    _check_basis(sc, basis)
    _check_basis(sc, basis, caller="metts_dynamical_correlator")


# On a chain with no fermion sites the guard decides a conserved charge
# exactly, with no random witness state: the witness applied H Q to an MPS
# and was killed at 6 GB on 100 spins 1 on "python".

def _no_witness(sc):
    def refuse():
        raise RuntimeError("the guard drew a random witness state")
    sc.random_state = refuse


def spin1_hidden_heisenberg(v, n=4):
    """The Heisenberg chain plus 0.3 Sx_0 (S_1.S_1 - 2), which is zero on
    spin 1, written as one term on sites 0,1 and one on site 0. It
    conserves Sztot, which only a sum over both supports shows."""
    sc = spinchain.Spin_Chain(["S=1"]*n, itensor_version=v, **KW)
    s2 = sc.Sx[1]*sc.Sx[1] + sc.Sy[1]*sc.Sy[1] + sc.Sz[1]*sc.Sz[1]
    h = heis(sc, n) + 0.3*sc.Sx[0]*s2 - 0.6*sc.Sx[0]
    sc.set_hamiltonian(h)
    return sc, h


@pytest.mark.parametrize("v", BACKENDS)
def test_the_guard_needs_no_witness_state(v):
    sc, h = spin1_xfield(v)
    _no_witness(sc)
    _check_basis(sc, ("Sz",)) # Sztot not conserved, and no Z_m either
    sc, h = spin1_hidden_heisenberg(v)
    _no_witness(sc)
    with pytest.raises(ValueError, match="conserves the charge Sz"):
        _check_basis(sc, ("Sz",))
