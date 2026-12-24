"""get_charge_gap of a boson chain: the Bose-Hubbard model against its atomic
limit and against exact diagonalization in the sectors of the boson number."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
U = 4.0


def _bose_hubbard(t, mu, version="python", maxnb=(4, 4, 4)):
    c = bosonchain.Bosonic_Chain(len(maxnb), maxnb=list(maxnb),
                                 itensor_version=version)
    h = sum(0.5*U*c.N[i]*(c.N[i] - 1) - mu*c.N[i] for i in range(c.ns))
    if t:
        h = h - t*sum(c.Adag[i]*c.A[i+1] + c.Adag[i+1]*c.A[i]
                      for i in range(c.ns - 1))
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 40, 12
    return c


@pytest.mark.parametrize("filling", [1, 2])
def test_atomic_limit(filling):
    """At t=0 and n bosons per site the next one costs U n - mu, and one
    less gains it at U (n-1) - mu: the charge gap is U"""
    mu = U*(filling - 0.3)
    c = _bose_hubbard(0.0, mu)
    assert c.get_charge_gap(d=1, mode="ED") == pytest.approx(
        U*filling - mu, abs=1e-8)
    assert c.get_charge_gap(d=-1, mode="ED") == pytest.approx(
        mu - U*(filling - 1), abs=1e-8)


@pytest.mark.parametrize("d", [1, -1, 2])
@pytest.mark.parametrize("version", BACKENDS)
def test_against_the_sectors_of_ed(version, d):
    """Sites of different dimension, with a hopping: by the penalty on N and
    in the conserved sector"""
    c = _bose_hubbard(0.4, 1.7, version, maxnb=(3, 4, 3))
    e = []
    for n in (3, 3 + d):
        ref = _bose_hubbard(0.4, 1.7, maxnb=(3, 4, 3))
        ref.set_conserved_sector(Nb=n)
        e.append(ref.gs_energy(mode="ED"))
    assert c.vev(sum(c.N), mode="ED").real == pytest.approx(3, abs=1e-8)
    # the penalty is up to 100 times H, and v3 then stops up to 7e-6 above
    for mode, tol in (("DMRG", 1e-4), ("ED", 1e-6)):
        assert c.get_charge_gap(d=d, mode=mode) == pytest.approx(
            e[1] - e[0], abs=tol)
    c.set_conserved_sector(Nb=3)
    for mode in ("DMRG", "ED"):
        assert c.get_charge_gap(d=d, mode=mode) == pytest.approx(
            e[1] - e[0], abs=1e-6)


def test_attractive_bosons():
    """-n^2 on one site of 9 levels is full, and the last boson is bound by
    8^2 - 7^2, far above the coefficients of H"""
    c = bosonchain.Bosonic_Chain(2, maxnb=[9, 2], itensor_version="python")
    c.set_hamiltonian(-1*c.N[0]*c.N[0] + 40*c.N[1])
    assert c.get_charge_gap(d=-1, mode="ED") == pytest.approx(15, abs=1e-8)


def test_nearly_degenerate_level():
    """At mu = 1e-4 the empty chain is above the state of one boson per site
    by 1e-4 per boson, which the levels per site must not hide"""
    c = _bose_hubbard(0.0, 1e-4, maxnb=(10, 10))
    assert c.get_charge_gap(d=1, mode="ED") == pytest.approx(U - 1e-4,
                                                             abs=1e-8)


def test_no_boson_above_the_highest_level():
    c = _bose_hubbard(0.3, 1.7, maxnb=(2, 2, 2))  # one per site at most
    with pytest.raises(ValueError):
        c.get_charge_gap(d=1, mode="ED")
