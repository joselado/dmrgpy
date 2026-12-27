"""The resolvent submodes "CVM" and "ROOTN" against exact references.

submode="CVM" solves the resolvent by the direct two-site sweeps
(chain.cvm_solver="direct", the default) and stays accurate where the bond
dimension truncates the correction vector; the conjugate gradient, taken
by name or where the sweeps do not apply, runs in float64 on "python" for
a real problem. submode="ROOTN" takes one pass where G(z*) = s conj(G(z))
is proven, and grows or checks its Krylov dimension.
"""

import contextlib
import io
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, cvm, fermionchain, rootndmrg, spinchain
from dmrgpy.algebra import rootn

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the compiled v3 extension"))
BACKENDS = ["python", V3]


def _heisenberg(n, version="python", maxm=32, field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps = maxm, 12
    h = field*sc.Sz[0]
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    return sc


def _complex_hopping(version="python"):
    """Interacting fermions on a ring with a flux: H is complex, and so
    are the Lehmann weights of (Cdag_0, C_2)"""
    n = 4
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 12
    h = 0
    for i in range(n):
        t = (1.0 + 0.2*i)*np.exp(0.4j)*fc.Cdag[i]*fc.C[(i+1) % n]
        h = h + t + t.get_dagger() + 0.3*i*fc.N[i]
    for i in range(n-1):
        h = h + 0.8*fc.N[i]*fc.N[i+1]
    fc.set_hamiltonian(h - 0.5*sum(fc.N))
    return fc


def _dc(c, pair, es, delta, **kw):
    """The curve (and the info dict) and the messages of its warnings"""
    with warnings.catch_warnings(record=True) as w, \
            contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter("always")
        out = c.get_dynamical_correlator(name=pair, es=es, delta=delta, **kw)
    return out[1:], [str(m.message) for m in w]


def _exact(c, pair, es, delta):
    return np.asarray(_dc(c, pair, es, delta, mode="ED", submode="INV")[0][0])


def _exact_sz0(sc, op, es, delta):
    """The density of (op, op), op diagonal in S^z, from a dense
    diagonalization of the block of total S^z = 0"""
    ed = sc.get_ED_obj()
    keep = np.flatnonzero(np.abs(
        ed.MO2matrix(sum(sc.Sz)).tocsr().diagonal()) < 1e-9)
    block = lambda m: np.asarray(m.tocsr()[keep][:, keep].todense())
    E, U = np.linalg.eigh(block(ed.get_hamiltonian()))
    M = np.abs(U.conj().T @ (block(ed.MO2matrix(op)) @ U[:, 0]))**2
    return np.array([np.sum(M*delta/np.pi/((w-E+E[0])**2+delta**2))
                     for w in es])


# --------------------------------------------------------------- CVM

@pytest.mark.parametrize("version", BACKENDS)
def test_cvm_default_is_accurate_at_a_truncated_bond(version):
    """12 sites at maxm=30, where the conjugate gradient ends 1.1 of the
    peak off"""
    sc = _heisenberg(12, version, maxm=30)
    pair, es, delta = (sc.Sz[6], sc.Sz[6]), np.array([0.4, 1.2]), 0.1
    ref = _exact_sz0(sc, sc.Sz[6], es, delta)
    (y, info), _ = _dc(sc, pair, es, delta, submode="CVM", info=True)
    assert info["solver"] == "direct"
    assert np.max(np.abs(y-ref)) < 1e-3*np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
def test_cvm_default_returns_the_density_of_complex_weights(version):
    """i(G^R-G^A)/2pi, not -Im G^R/pi, for complex Lehmann weights"""
    fc = _complex_hopping(version)
    pair, es, delta = (fc.Cdag[0], fc.C[2]), np.linspace(0.0, 4.0, 5), 0.2
    ref = _exact(fc, pair, es, delta)
    assert np.max(np.abs(ref.imag)) > 0.05*np.max(np.abs(ref))
    (y, info), _ = _dc(fc, pair, es, delta, submode="CVM", info=True)
    assert info["solver"] == "direct"
    assert np.max(np.abs(y-ref)) < 1e-5*np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("submode", ["CVM", "CVM_explicit"])
def test_cvm_in_a_sector_takes_the_direct_sweeps(version, submode):
    es, delta = np.array([0.7, 1.5]), 0.2
    sc = _heisenberg(6, version=version)
    ref = _exact(sc, (sc.Sz[1], sc.Sz[1]), es, delta)
    sc = _heisenberg(6, version=version)
    sc.set_conserved_sector(Sz=0)
    (y, info), msgs = _dc(sc, (sc.Sz[1], sc.Sz[1]), es, delta,
                          submode=submode, info=True)
    assert not msgs
    assert np.max(np.abs(y-ref)) < 1e-7*np.max(np.abs(ref))


def test_real_conjugate_gradient_equals_the_complex_one(monkeypatch):
    """A real problem in float64 against the same loop in complex128, and
    a complex problem, which keeps complex128, against ED"""
    es, delta = np.array([0.6, 1.4]), 0.2
    sc = _heisenberg(8, maxm=16)
    sc.cvm_solver = "cg"
    pair = (sc.Sz[2], sc.Sz[5])
    sc.gs_energy()
    real = []
    system = cvm._real_system
    def spy(*args):
        out = system(*args)
        real.append(out is not None)
        return out
    monkeypatch.setattr(cvm, "_real_system", spy)
    ref = _exact(sc, pair, es, delta)
    (yr,), _ = _dc(sc, pair, es, delta, submode="CVM")
    assert real == [True, True]
    monkeypatch.setattr(cvm, "REAL_CG", False)
    (yc,), _ = _dc(sc, pair, es, delta, submode="CVM")
    assert real == [True, True, False, False]
    peak = np.max(np.abs(ref))
    assert np.max(np.abs(yr-yc)) < 1e-7*peak
    assert np.max(np.abs(yr-ref)) < 1e-4*peak
    monkeypatch.setattr(cvm, "REAL_CG", True)
    fc = _complex_hopping()
    fc.cvm_solver = "cg"
    pair = (fc.Cdag[0], fc.C[2])
    ref = _exact(fc, pair, es, delta)
    (y,), _ = _dc(fc, pair, es, delta, submode="CVM")
    assert real[4:] == [False, False]
    assert np.max(np.abs(y-ref)) < 1e-4*np.max(np.abs(ref))


# ------------------------------------------------------------- ROOTN

PAIRS = {"adjoint": (lambda c: (c.Sz[0], c.Sz[0]), 1),
         "cross": (lambda c: (c.Sz[2], c.Sz[4]), 1),
         "imaginary": (lambda c: (c.Sx[0], c.Sy[1]), -1)}


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("kind", list(PAIRS))
def test_rootn_one_pass_equals_two(version, kind, monkeypatch):
    make, sign = PAIRS[kind]
    sc = _heisenberg(6, version, maxm=8, field=0.3)
    pair = make(sc)
    kw = dict(submode="ROOTN", N=3, nkry=6)
    es, scale = [0.8, 1.6], 0.25/(np.pi*0.3)
    assert rootndmrg._mirror_sign(sc, *pair, sc.get_gs()) == sign
    (one,), _ = _dc(sc, pair, es, 0.3, **kw)
    monkeypatch.setattr(rootndmrg, "_mirror_sign", lambda *a: None)
    (two,), _ = _dc(sc, pair, es, 0.3, **kw)
    # the curve is there: on a vanishing one any sign would pass
    assert np.max(np.abs(two)) > 1e-4*scale
    assert np.max(np.abs(one-two)) < 1e-7*scale


@pytest.mark.parametrize("kind", list(PAIRS)+["complex", "complex adjoint"])
def test_rootn_on_ed_one_pass_equals_two(kind, monkeypatch):
    """At a Krylov dimension far from converged, so that the equality is
    that of the recursion; a complex problem keeps two passes unless the
    pair is adjoint"""
    if kind in PAIRS:
        c = _heisenberg(8, field=0.3)
        pair, one_pass = PAIRS[kind][0](c), True
    else:
        c = _complex_hopping()
        one_pass = kind == "complex adjoint"
        pair = (c.Cdag[0], c.C[0]) if one_pass else (c.Cdag[0], c.C[2])
    found = []
    factor = rootn.mirror_factor
    def spy(*args):
        found.append(factor(*args) is not None)
        return factor(*args)
    kw = dict(mode="ED", submode="ROOTN", N=3, nkry=3)
    es = np.array([0.5, 1.7])
    monkeypatch.setattr(rootn, "mirror_factor", spy)
    (one,), _ = _dc(c, pair, es, 0.2, **kw)
    assert found and all(f == one_pass for f in found)
    monkeypatch.setattr(rootn, "mirror_factor", lambda *a: None)
    (two,), _ = _dc(c, pair, es, 0.2, **kw)
    assert np.max(np.abs(one-two)) < 1e-9*np.max(np.abs(two))


def test_rootn_on_ed_grows_until_converged_or_warns():
    """10 sites: at delta=0.05 a Krylov dimension of 20 is 4% of the peak
    off at w=1.5. A given nkry=20 warns there and is silent at delta=0.2,
    where it is right; the default grows and agrees with the exact one"""
    sc = _heisenberg(10)
    pair, es = (sc.Sz[0], sc.Sz[0]), np.array([0.8, 1.5])
    kw = dict(mode="ED", submode="ROOTN")
    _, msgs = _dc(sc, pair, es, 0.05, nkry=20, **kw)
    assert any("nkry" in m for m in msgs)
    _, msgs = _dc(sc, pair, es, 0.2, nkry=20, **kw)
    assert not any("nkry" in m for m in msgs)
    ref = _exact(sc, pair, es, 0.05)
    (y,), msgs = _dc(sc, pair, es, 0.05, **kw)
    assert np.max(np.abs(y-ref)) < 1e-2*np.max(np.abs(ref))
    assert not any("nkry" in m for m in msgs)


@pytest.mark.parametrize("version", [V3])
def test_rootn_on_mps_grows_until_converged_or_warns(version):
    """8 sites at the full bond dimension"""
    sc = _heisenberg(8, version, maxm=16)
    pair, es, delta = (sc.Sz[0], sc.Sz[0]), np.array([1.5]), 0.05
    scale = np.max(np.abs(_exact(sc, pair, np.linspace(0.3, 2.5, 45), delta)))
    ref = _exact(sc, pair, es, delta)
    kw = dict(submode="ROOTN", N=4)
    (y,), msgs = _dc(sc, pair, es, delta, **kw)
    assert np.max(np.abs(y-ref)) < 1e-2*scale or \
        any("nkry" in m for m in msgs)
    _, msgs = _dc(sc, pair, es, delta, nkry=6, **kw)
    assert any("nkry" in m for m in msgs)
