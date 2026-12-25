"""Calls that ED refused and DMRG answered, or the reverse, against dense
matrices and against the other solver."""
import numpy as np
import pytest

from dmrgpy import cppext
from dmrgpy.algebra import kpm
from test_thermal_spectrum import _electrons, _fermions, _spins

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
ES = np.linspace(-4., 4., 41)
T, DELTA = 0.6, 0.3
# (model, whether its conserved sector is set)
CASES = [(_spins, False), (_fermions, False), (_fermions, True),
         (_electrons, True)]


def _chain(model, in_sector, version="python"):
    c, h, pair, sector = model(version)
    c.maxm = c.kpmmaxm = c.cvm_maxm = 80
    c.set_hamiltonian(h)
    if in_sector:
        c.set_conserved_sector(**sector)
    return c, h, pair, sector if in_sector else None


def _dense(model, h, pair, sector):
    """H, A, B and the thermal density matrix (of the sector, when there is
    one) on the full space"""
    c = model("python")[0]
    H, A, B = (np.asarray(c.toMPO(x, mode="ED").SO.todense())
               for x in (h,) + tuple(pair))
    e, U = np.linalg.eigh(H)
    rho = (U*np.exp(-(e - e[0])/T))@U.conj().T
    if sector:
        up, dn = (c.Nup, c.Ndn) if hasattr(c, "Nup") else (c.N, None)
        charges = {"Nf": sum(up) + (0 if dn is None else sum(dn))}
        if "Sz" in sector:
            charges["Sz"] = sum(up) - sum(dn)
        for k, q in sector.items():
            d = np.diag(np.asarray(c.toMPO(charges[k], mode="ED").SO.todense()))
            rho = rho*(np.abs(d - q) < 1e-8)
    return H, A, B, rho/np.trace(rho)


def _dense_lehmann(H, A, B, rho):
    e, U = np.linalg.eigh(H)
    M = (U.conj().T@B@rho@U)*(U.conj().T@A@U).T
    D = e[:, None] - e[None, :]
    return np.array([np.sum(M*DELTA/np.pi/((w - D)**2 + DELTA**2)) for w in ES])


def _dense_moments(H, A, B, rho):
    """Tr[A T_k(L/half) B rho] with L = [H, .], and half"""
    e = np.linalg.eigvalsh(H)
    half = 0.7*max(2*(e[-1] - e[0]), 10*DELTA)
    n = kpm.polynomials_for_broadening(half, DELTA)
    x0 = B@rho
    x1 = (H@x0 - x0@H)/half
    mus = [np.trace(A@x0), np.trace(A@x1)]
    while len(mus) < n:
        x0, x1 = x1, 2*(H@x1 - x1@H)/half - x0
        mus.append(np.trace(A@x1))
    return np.array(mus), half


def _dense_kpm(mus, half):
    n = len(mus)
    k = np.arange(n)
    g = ((n - k + 1)*np.cos(np.pi*k/(n + 1))
         + np.sin(np.pi*k/(n + 1))/np.tan(np.pi/(n + 1)))/(n + 1)
    g[1:] *= 2
    t = np.arccos(ES/half)
    return (np.cos(np.outer(t, k))@(g*mus))/(np.pi*half*np.sin(t))


@pytest.mark.parametrize("model,in_sector", CASES)
def test_ed_submodes_at_finite_temperature(model, in_sector):
    c, h, pair, sector = _chain(model, in_sector)
    dense = _dense(model, h, pair, sector)
    exact = _dense_lehmann(*dense)
    def run(submode, **kw):
        return c.get_dynamical_correlator(mode="ED", submode=submode, T=T,
                    name=pair, delta=DELTA, es=ES, **kw)[1]
    peak = np.max(np.abs(exact))
    for submode, tol in (("INV", 1e-10), ("CVM", 1e-10), ("ROOTN", 1e-10),
                         ("TD", 3e-3)):
        assert np.max(np.abs(run(submode) - exact)) < tol*peak, submode
    assert np.max(np.abs(run("ROOTN", nkry=60) - exact)) < 1e-3*peak
    got = run("KPM")
    assert np.max(np.abs(got - _dense_kpm(*_dense_moments(*dense)))) < 3e-3*peak
    # and the Jackson kernel is not the Lorentzian one
    assert np.max(np.abs(got - exact)) > 0.1*peak


def test_lowest_states_at_low_temperature():
    """submode="EX" with the lowest states, and a warning when T needs more"""
    c, h, pair, _ = _chain(_spins, False)
    kw = dict(mode="ED", name=pair, delta=DELTA, es=ES)
    exact = c.get_dynamical_correlator(submode="ED", T=T, **kw)[1]
    got = c.get_dynamical_correlator(submode="EX", nex=24, T=T, **kw)[1]
    assert got == pytest.approx(exact, abs=1e-9)
    with pytest.warns(RuntimeWarning):
        c.get_dynamical_correlator(submode="EX", nex=4, T=T, **kw)


def test_thermal_td_of_both_solvers():
    """The same kernel on the two solvers"""
    c, h, pair, _ = _chain(_fermions, True)
    kw = dict(name=pair, delta=1., es=ES, T=T)
    ed = c.get_dynamical_correlator(mode="ED", submode="TD", **kw)[1]
    mps = c.get_dynamical_correlator(submode="TD", **kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-2*np.max(np.abs(ed))


@pytest.mark.parametrize("version", BACKENDS)
def test_lowest_mps_states_at_low_temperature(version):
    c, h, pair, _ = _chain(_spins, False, version)
    kw = dict(name=pair, delta=DELTA, es=ES, T=0.1, submode="EX", nex=10)
    ed = c.get_dynamical_correlator(mode="ED", **kw)[1]
    mps = c.get_dynamical_correlator(**kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-3*np.max(np.abs(ed))
