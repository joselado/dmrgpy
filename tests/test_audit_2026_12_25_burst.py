"""Regressions of the last round of the 2026-12-25 hole hunt
(docs/audit_2026_12_25_hole_hunt.md)."""
import numpy as np
import pytest

from dmrgpy import bosonchain, spinchain


@pytest.mark.parametrize("version", [3, "python"])
@pytest.mark.parametrize("maxnb", [[2, 1, 2], [3, 2, 1]])
def test_boson_site_of_one_level(version, maxnb):
    """A site that holds no boson cuts the hopping, as on ED"""
    bc = bosonchain.Bosonic_Chain(3, maxnb=maxnb, itensor_version=version)
    h = sum((-1.3 - 0.1*i)*bc.N[i] for i in range(3))
    for i in range(2):
        h = h + bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i]
    bc.set_hamiltonian(h)
    assert bc.gs_energy() == pytest.approx(bc.gs_energy(mode="ED"), abs=1e-8)
    assert abs(bc.vev(bc.A[maxnb.index(1)])) < 1e-12


def test_distribution_by_inversion_holds_the_values_of_x():
    """X is 15 in the ground state, outside of the old window |x| < 10"""
    sc = spinchain.Spin_Chain(["S=1/2"]*5)
    sc.set_hamiltonian(-3*sum(sc.Sz))
    X = sum((i + 1)*2*sc.Sz[i] for i in range(5))
    kw = dict(X=X, mode="ED", method="INV", delta=0.2)
    x, y = sc.get_distribution(**kw)
    assert x[np.argmax(y.real)] == pytest.approx(15., abs=0.2)
    assert np.trapezoid(y.real, x) > 0.9
    with pytest.raises(ValueError):
        sc.get_distribution(scale=5., **kw)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_nhkpm_refuses_a_diverging_expansion(mode):
    """E_max bounds the norm of z-H, not the largest |E|"""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    h = h + sum(0.1j*(-1)**i*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    kw = dict(name=(sc.Sz[0], sc.Sz[0]), mode=mode, submode="KPM",
              es=np.array([0.]), delta=0.1, n=100)
    assert np.isfinite(sc.get_dynamical_correlator(E_max=8., **kw)[1]).all()
    with pytest.raises(ValueError):
        sc.get_dynamical_correlator(E_max=2.7, **kw)
