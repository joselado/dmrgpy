"""Spectra whose numbers were wrong with no warning, from the hole hunt of
2026-12-30, against free fermions and dense matrices:

- the line of the "hodc" kernel with kpm_extrapolate=True had twice the
  width of delta;
- in a sector, ED lost the part of an operator that keeps the charge when the
  operator also has a part that changes it (Sx + Sz);
- dex= at T>0 is refused by both solvers.
"""
import functools

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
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


# ---------------------- an operator with a neutral and a charged part, on ED

def _spins(loss=0., n=4):
    """(chain in the sector Sz=0, H, [Sx, Sy, Sz] as dense matrices, its
    lowest state in the sector, its energy)"""
    s = [np.array([[0, 1], [1, 0]])/2, np.array([[0, -1j], [1j, 0]])/2,
         np.diag([0.5, -0.5])]
    S = [[functools.reduce(np.kron, [a if k == i else np.eye(2)
                                     for k in range(n)]) for i in range(n)]
         for a in s]
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h, H = 0.3*c.Sz[0] - 1j*loss*c.Sz[1], 0.3*S[2][0] - 1j*loss*S[2][1]
    for i in range(n - 1):
        for x, X in zip((c.Sx, c.Sy, c.Sz), S):
            h = h + (1. + 0.1*i)*x[i]*x[i + 1]
            H = H + (1. + 0.1*i)*X[i]@X[i + 1]
    c.set_hamiltonian(h)
    c.set_conserved_sector(Sz=0)
    inside = np.flatnonzero(np.abs(np.diag(sum(S[2]))) < 1e-9)
    e, v = np.linalg.eig(H[np.ix_(inside, inside)])
    k = np.argmin(e.real)
    gs = np.zeros(len(H), dtype=complex)
    gs[inside] = v[:, k]
    return c, H, S, gs, e[k]


def _density(H, A, B, gs, e0, es, delta):
    """i(G^R - G^A)/2pi of <gs|A (w + e0 - H)^-1 B|gs>"""
    def g(z):
        return gs.conj()@A@np.linalg.solve((z + e0)*np.eye(len(H)) - H, B@gs)
    return np.array([0.5j/np.pi*(g(w + 1j*delta) - g(w - 1j*delta))
                     for w in es])


def test_moments_of_an_operator_with_a_neutral_part_in_a_sector():
    """The moments of (Sx+Sz, Sx+Sz) are those of dense matrices on the same
    window. mu_0 = <A B> was the one of Sx alone"""
    c, H, (X, _, Z), gs, _ = _spins()
    A, B = X[0] + Z[0], X[1] + Z[1]
    mus, emin, emax, scale, n, _ = c.get_dynamical_correlator_moments(
        name=(c.Sx[0] + c.Sz[0], c.Sx[1] + c.Sz[1]), delta=0.3, mode="ED")
    x = scale*(H - 0.5*(emin + emax)*np.eye(len(H)))
    v, w, ref = B@gs, x@B@gs, []
    for _ in range(n):
        ref.append(gs.conj()@A@v)
        v, w = w, 2.*x@w - v
    assert np.max(np.abs(mus - np.array(ref))) < 1e-9


def test_lowest_levels_of_an_operator_with_a_neutral_part_with_loss():
    """submode="EX" of a chain with loss, over every level, is the resolvent"""
    c, H, (X, _, Z), gs, e0 = _spins(loss=0.2)
    es = np.linspace(-1., 4., 41)
    ref = _density(H, X[0] + Z[0], X[1] + Z[1], gs, e0, es, 0.2)
    y = c.get_dynamical_correlator(
        name=(c.Sx[0] + c.Sz[0], c.Sx[1] + c.Sz[1]), es=es, delta=0.2,
        mode="ED", submode="EX", nex=16)[1]
    assert np.max(np.abs(y - ref)) < 1e-9


# --------------------------------------------------------- the small holes

@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_dex_is_refused_at_finite_temperature(mode):
    """A thermal state weights its levels by itself; dex= was ignored on DMRG"""
    c = _spins()[0]
    with pytest.raises(TypeError):
        c.get_dynamical_correlator(name=(c.Sz[0], c.Sz[0]), T=0.5, dex=0.1,
                                   mode=mode)


@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_pairs_of_two_routes_share_one_grid(mode):
    """In a sector Sz stays in it and S- leaves it, by another method with
    another default grid"""
    c, H, (X, Y, Z), gs, e0 = _spins()
    es, y = c.get_dynamical_correlator(name=[
        (c.Sz[0], c.Sz[0]), (c.Sx[0] + 1j*c.Sy[0], c.Sx[0] - 1j*c.Sy[0])],
        delta=0.3, mode=mode, submode="KPM", **LORENTZ)
    # the levels reached are between 0 and 3, and the expansion has no tail
    # outside of its own window
    es, y = es[(es > 0.) & (es < 3.)], y[(es > 0.) & (es < 3.)]
    P = X[0] + 1j*Y[0]
    for k, (A, B) in enumerate([(Z[0], Z[0]), (P, P.conj().T)]):
        ref = _density(H, A, B, gs, e0, es, 0.3)
        assert np.max(np.abs(y[:, k] - ref)) < 0.05*np.max(np.abs(ref))


# ------------------------------------------- inelastic tunneling at T > 0

@pytest.mark.parametrize("mode,submode", [("ED", "CVM"), ("DMRG", "CVM")])
def test_spin_flip_at_finite_temperature_has_no_elastic_line(mode, submode):
    """A Hubbard dimer in a field: the spectrum is the connected correlator
    of the thermal state, against the sum over all levels. The average of
    the ground state was subtracted (0.5 for a thermal S^z of 0.26)"""
    from dmrgpy.atomtk import iets
    c = fermionchain.Spinful_Fermionic_Chain(2, itensor_version="python")
    h = sum(3*(c.Nup[i] - .5)*(c.Ndn[i] - .5) - .6*c.Sz[i] for i in range(2))
    h = h + .5*sum(a[0]*a[1] for a in (c.Sx, c.Sy, c.Sz))
    c.set_hamiltonian(h)
    T, d, es = 0.3, 0.1, np.linspace(0.05, 2., 14)
    ed = c.get_ED_obj()
    dense = lambda O: np.asarray(ed.get_operator(O).todense())
    e, v = np.linalg.eigh(dense(h))
    p = np.exp(-(e - e[0])/T)
    p /= p.sum()
    ref = 0.
    for S in (c.Sx[0], c.Sy[0], c.Sz[0]):
        A = v.conj().T @ dense(S) @ v
        W = np.abs(A - np.eye(len(e))*np.sum(p*np.diag(A)))**2*p[:, None]
        w = e[None, :] - e[:, None]
        ref = ref + np.array([np.sum(W*d/np.pi/((x - w)**2 + d*d))
                              for x in es])
    y = iets.get_spinflip(c, es=es, delta=d, T=T, mode=mode,
                          submode=submode)[1]
    assert np.max(np.abs(np.asarray(y)[-len(es):] - ref)) < 1e-3*np.max(ref)
