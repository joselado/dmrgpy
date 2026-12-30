"""Spectra whose numbers were wrong with no warning, from the hole hunt of
2026-12-30, against free fermions and dense matrices:

- the line of the "hodc" kernel with kpm_extrapolate=True had twice the
  width of delta.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain
from dmrgpy.kpmdmrg import dynamical_correlator_from_moments

V3 = pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension")
ES = np.linspace(-3., 3., 241)
LORENTZ = dict(kernel="hodc", hodc_order=1)


# ------------------------------ the width of the line of extrapolated moments

def _fermions(version, n=6):
    """(chain, single-particle levels, their weight on site 1)"""
    t = np.diag([0.4*(-1)**i for i in range(n)])
    for i in range(n - 1):
        t[i, i + 1] = t[i + 1, i] = -1. - 0.3*(-1)**i
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.maxm = 40
    c.set_hamiltonian(sum(t[i, j]*c.Cdag[i]*c.C[j] for i in range(n)
                          for j in range(n) if t[i, j] != 0.))
    e, u = np.linalg.eigh(t)
    return c, e, u[1]**2


def _lines(x, w, delta):
    return np.sum(w*delta/np.pi/((ES[:, None] - x)**2 + delta**2), axis=1)


@pytest.mark.parametrize("version, mode, T, sector", [
    ("python", mode, T, sector) for mode in ("DMRG", "ED")
    for T, sector in ((0., False), (0., True), (0.4, False))] + [
    pytest.param(3, "DMRG", T, sector, marks=V3)
    for T, sector in ((0., False), (0., True), (0.4, False))])
def test_extrapolated_moments_keep_the_width_of_the_line(version, mode, T,
                                                         sector):
    """An electron added to free fermions: Lorentzians of half width delta at
    the empty levels, on every route that computes the moments"""
    pytest.importorskip("statsmodels")
    c, e, w = _fermions(version)
    if sector: c.set_conserved_sector(Nf=3)
    empty = 1./(1. + np.exp(-e/T)) if T > 0. else 1.*(e > 0.)
    ref = _lines(e, w*empty, 0.15)
    c.kpm_extrapolate = True
    kw = dict(name=(c.C[1], c.Cdag[1]), delta=0.15, mode=mode, T=T)
    y = c.get_dynamical_correlator(submode="KPM", es=ES, **kw, **LORENTZ)[1]
    assert np.max(np.abs(y - ref)) < 0.05*np.max(ref)
    # and the delta that comes with the moments gives the same line
    *out, delta = c.get_dynamical_correlator_moments(**kw)
    y = dynamical_correlator_from_moments(*out, ES, delta=delta, **LORENTZ)[1]
    assert np.max(np.abs(y - ref)) < 0.05*np.max(ref)
