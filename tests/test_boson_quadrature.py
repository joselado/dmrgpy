"""The boson quadratures X = A + Adag and P = i(Adag - A) as site names.

They are Hermitian and change the boson number, so a METTS collapse in
basis_ops=("N","X") mixes the number states. Before they existed every
Hermitian name of a boson site was diagonal, and a Bose-Hubbard chain with
a pair term AA + Adag Adag, which keeps (-1)^N, was refused for every
basis. The names are checked in vev against ED on each backend, with a
complex <X P> that a wrong sign or a cast to real would change, and METTS
in ("N","X") against the exact thermal values over several seeds."""
import contextlib
import io

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext
from dmrgpy.vevtk.mettsvev import _check_basis
from _helpers import julia_live_param

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension"))
BACKENDS = ["python", V3, julia_live_param()]


def bose_hubbard(v, n, field=False):
    """hopping, U, mu and a pair term; field adds 0.3 X + 0.2 P on each
    site, which breaks the parity and makes the ground state complex"""
    bc = bosonchain.Bosonic_Chain(n, maxnb=[3]*n, itensor_version=v,
                                  maxm=30, nsweeps=12, cutoff=1e-12)
    h = sum(-1.0*(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i])
            for i in range(n-1))
    h = h + sum(0.5*(bc.N[i]*bc.N[i] - bc.N[i]) - 0.2*bc.N[i]
                + 0.4*(bc.A[i]*bc.A[i] + bc.Adag[i]*bc.Adag[i])
                for i in range(n))
    if field: h = h + sum(0.3*bc.X[i] + 0.2*bc.P[i] for i in range(n))
    bc.set_hamiltonian(h)
    return bc, h


def test_the_quadratures_are_proven_hermitian():
    bc, h = bose_hubbard("python", 3, field=True)
    assert bc.X[0].is_hermitian() and bc.P[1].is_hermitian()
    assert bc.is_hermitian(h)


def test_the_ed_quadratures_are_built_from_the_ladder():
    bc, h = bose_hubbard("python", 3)
    ed = bc.get_ED_obj()
    a, ad = ed.get_operator("A", 1), ed.get_operator("Adag", 1)
    x, p = ed.get_operator("X", 1), ed.get_operator("P", 1)
    assert abs(x - (a + ad)).max() == 0
    assert abs(p - 1j*(ad - a)).max() == 0


@pytest.mark.parametrize("v", BACKENDS)
def test_the_quadratures_in_vev_agree_with_ed(v):
    bc, h = bose_hubbard(v, 4, field=True)
    assert bc.gs_energy() == pytest.approx(bc.gs_energy(mode="ED"), abs=1e-6)
    ops = [bc.X[0], bc.P[1], bc.X[0]*bc.P[0], bc.P[2]*bc.X[3], bc.N[1]]
    for o in ops:
        assert bc.vev(o) == pytest.approx(bc.vev(o, mode="ED"), abs=1e-5)
    # the names are the operators they stand for
    assert bc.vev(bc.X[2]) == pytest.approx(bc.vev(bc.A[2] + bc.Adag[2]),
                                            abs=1e-8)
    assert bc.vev(bc.P[3]) == pytest.approx(
        bc.vev(1j*(bc.Adag[3] - bc.A[3])), abs=1e-8)
    # <X P> - <P X> = <[X, P]> is 2i up to the cutoff, so a sign or a cast
    # to real is seen
    assert abs(np.imag(bc.vev(bc.X[0]*bc.P[0]))) > 0.1


def test_the_number_basis_alone_is_refused_naming_the_quadrature():
    bc, h = bose_hubbard("python", 3)
    with pytest.raises(ValueError, match="boson") as err:
        _check_basis(bc, ("N",))
    assert 'basis_ops=("N","X")' in str(err.value)


T = 0.5


# the small run in the default suite, the present size in the full suite
@pytest.mark.parametrize("seeds,nsamples,nwarmup", [
    pytest.param((1, 2), 30, 5, id="small"),
    pytest.param((1, 2, 3), 60, 10, id="full")])
@pytest.mark.parametrize("v", ["python"])
def test_metts_with_the_quadrature_agrees_with_ed(v, seeds, nsamples, nwarmup):
    """("N","X") on the pair-term chain: every seed within 4 error bars of
    the exact thermal values, and the parity (-1)^N, +-1 at stderr 0 when
    the samples are frozen in one sector, is sampled"""
    def observables(bc, h):
        par = 1
        for i in range(bc.ns):
            par = par*(bc.D[i][0] - bc.D[i][1] + bc.D[i][2])
        return [h, bc.N[0], bc.X[1], par]
    bc, h = bose_hubbard(v, 3)
    exact = [np.real(bc.vev(o, mode="ED", T=T)) for o in observables(bc, h)]
    for seed in seeds:
        bc, h = bose_hubbard(v, 3)
        with contextlib.redirect_stdout(io.StringIO()):
            r = bc.metts_vev(observables(bc, h), T, nsamples=nsamples,
                             nwarmup=nwarmup, basis_ops=("N", "X"),
                             seed=seed)
        r = np.real(np.array(r))
        assert np.all(r[:, 1] > 0), (seed, r)
        assert np.all(np.abs(r[:, 0] - exact) <= 4*r[:, 1]), (seed, r, exact)
