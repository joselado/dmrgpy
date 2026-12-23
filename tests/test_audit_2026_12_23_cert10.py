"""Certificates that must follow the error: the captured weight of
submode="SECTOR" without the elastic line, the conjugate gradient of CVM on
every curve of a chain, and gs_energy(maxde=) that ends above maxde.
References: dense matrices and mode="ED"."""
import contextlib
import io
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.multioperator import MO2matrix

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]


def _quiet(f, *args, **kw):
    """(value, warnings) of a call, without its prints."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        with contextlib.redirect_stdout(io.StringIO()):
            out = f(*args, **kw)
    return out, rec


def _dense(chain, ops):
    ed = chain.get_ED_obj()
    return [MO2matrix(op, ed).toarray() for op in ops]


def _levels(H, B, Q, q):
    """(E_n - E_0, <n|B|0>) in the block of the diagonal charge Q = q"""
    s = np.flatnonzero(abs(np.diag(Q).real - q) < 1e-9)
    e, v = np.linalg.eigh(H[np.ix_(s, s)])
    return e - e[0], v.conj().T @ (B[np.ix_(s, s)] @ v[:, 0])


FIELD = [0.5, -0.4, 0.6, -0.3, 0.45, -0.55]


def field_chain(n, version):
    """A Heisenberg chain in a field that differs on every site, so that
    <Sz_i> is finite and no level is degenerate"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1))
                       + sum(FIELD[i]*sc.Sz[i] for i in range(n)))
    sc.maxm, sc.nsweeps = 30, 20
    return sc


def hubbard(n, U, version):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(
        n, itensor_version=version)
    h = sum(U*fc.Nup[i]*fc.Ndn[i] for i in range(n))
    for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
        h = h + sum(cd[i]*c[i+1] + cd[i+1]*c[i] for i in range(n-1))
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 20
    return fc


# ------------------------------------------------ the captured weight

@pytest.mark.parametrize("version", VERSIONS)
def test_captured_weight_is_the_inelastic_share(version):
    n, nex, site = 6, 4, 2
    sc = field_chain(n, version)
    H, B, Q = _dense(field_chain(n, "python"),
                     [sc.hamiltonian, sc.Sz[site], sum(sc.Sz)])
    _, b = _levels(H, B, Q, 0)
    w = abs(b)**2
    out, _ = _quiet(sc.get_dynamical_correlator, submode="SECTOR",
                    name=(sc.Sz[site], sc.Sz[site]), sector={"Sz": 0},
                    nex=nex, return_poles=True)
    info = out[2]
    assert info["inelastic_total"] == pytest.approx(w[1:].sum(), abs=1e-6)
    assert info["captured"] == pytest.approx(w[1:nex].sum()/w[1:].sum(),
                                             abs=1e-4)
    assert list(info["elastic"]) == [True] + [False]*(nex-1)


def test_missing_charge_spectrum_of_a_mott_chain_warns():
    """The density of a half-filled Hubbard chain at U = 12: the elastic
    line is most of <n^2>, the six lowest states are spin states and hold
    none of the rest"""
    n, U, site = 4, 12., 1
    fc = hubbard(n, U, "python")
    # n and Sz fixed, by one diagonal charge
    Q = sum(fc.Nup) + 10*sum(fc.Ndn)
    H, B, Q = _dense(hubbard(n, U, "python"),
                     [fc.hamiltonian, fc.Ntot[site], Q])
    e, b = _levels(H, B, Q, 22)
    w = abs(b)**2
    assert w[0] > 0.9*w.sum() and w[1:6].sum() < 1e-6*w[1:].sum()
    out, rec = _quiet(fc.get_dynamical_correlator, submode="SECTOR",
                      name=(fc.Ntot[site], fc.Ntot[site]),
                      sector={"Nf": n, "Sz": 0}, nex=6, return_poles=True)
    assert out[2]["captured"] < 1e-3
    assert any("spectral weight" in str(r.message) for r in rec)


@pytest.mark.parametrize("seed", [0, 1])
def test_captured_weight_from_a_degenerate_ground_level(seed):
    """Three electrons on three sites with only their number fixed: the
    ground level is a doublet, and the share of Sz_0 does not depend on the
    member that the solve lands on"""
    n = 3
    np.random.seed(seed)
    fc = hubbard(n, 4., "python")
    H, B, Q = _dense(hubbard(n, 4., "python"),
                     [fc.hamiltonian, fc.Sz[0], sum(fc.Ntot)])
    e, b = _levels(H, B, Q, 3)
    w = abs(b)**2
    assert e[1] < 1e-9 < 1e-2 < e[2]
    # the cut is at the edge of a multiplet
    nex = max(k for k in range(3, 11) if e[k] - e[k-1] > 1e-2)
    ref = w[2:nex].sum()/w[2:].sum()
    fc.set_conserved_sector(Nf=3)
    out, _ = _quiet(fc.get_dynamical_correlator, submode="SECTOR",
                    name=(fc.Sz[0], fc.Sz[0]), nex=nex, return_poles=True)
    assert out[2]["captured"] == pytest.approx(ref, abs=1e-3)


def test_nothing_is_missing_for_a_conserved_operator():
    sc = field_chain(4, "python")
    Sz = sum(sc.Sz)
    out, rec = _quiet(sc.get_dynamical_correlator, submode="SECTOR",
                      name=(Sz, Sz), sector={"Sz": 2}, nex=2,
                      return_poles=True)
    assert out[2]["captured"] == 1.0
    assert out[2]["sum_rule_total"] == pytest.approx(1., abs=1e-8)
    assert not any("spectral weight" in str(r.message) for r in rec)


def test_connected_structure_factor_is_the_inelastic_sum():
    """All the states of a 4-site chain with finite <Sz_i>"""
    n, site, delta = 4, 1, 0.1
    es = np.linspace(-0.5, 4., 60)
    sc = field_chain(n, "python")
    H, B, Q = _dense(field_chain(n, "python"),
                     [sc.hamiltonian, sc.Sz[site], sum(sc.Sz)])
    e, b = _levels(H, B, Q, 0)
    line = [abs(x)**2*delta/np.pi/((es-y)**2 + delta**2)
            for x, y in zip(b, e)]
    sc.set_conserved_sector(Sz=0)
    for connected, ref in ((True, sum(line[1:])), (False, sum(line))):
        out, _ = _quiet(sc.get_spin_spectral_function, i=site, nex=6, es=es,
                        delta=delta, connected=connected, return_poles=True)
        zz = out[2]
        assert np.max(np.abs(zz["curves"]["zz"] - ref)) < 1e-4
        assert zz["channels"]["zz"]["captured"] == pytest.approx(1., abs=1e-4)


# ----------------------------------------- the conjugate gradient of CVM

def test_every_unconverged_cvm_curve_warns():
    """Two curves of one chain with a bond dimension of the correction
    vector far too small, and a curve of a short chain with enough"""
    delta, es = 0.15, np.array([0.3, 0.9])

    def curve(sc, **kw):
        out, rec = _quiet(sc.get_dynamical_correlator, es=es, delta=delta,
                          name=(sc.Sz[0], sc.Sz[0]), **kw)
        return out[1], sum(r.category is RuntimeWarning
                           and str(r.message).startswith("CVM:") for r in rec)

    for n, maxms in ((10, (4, 6)), (6, (None,))):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
        sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
        sc.maxm, sc.nsweeps, sc.cvm_solver = 40, 10, "cg"
        ref = curve(sc, mode="ED", submode="INV")[0]
        for maxm in maxms:
            sc.cvm_maxm = maxm
            y, warned = curve(sc, submode="CVM")
            err = np.max(np.abs(y - ref))/np.max(np.abs(ref))
            if maxm is None: assert err < 1e-3 and warned == 0
            else: assert err > 0.03 and warned == 1


# ----------------------------------------------------- gs_energy(maxde=)

@pytest.mark.parametrize("version", VERSIONS)
def test_maxde_that_is_not_reached_warns_with_the_fluctuation(version):
    n, maxde = 12, 1e-4

    def solve(**kw):
        np.random.seed(0)
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
        sc.maxm, sc.nsweeps = 2, 4
        _, rec = _quiet(sc.gs_energy, maxde=maxde, **kw)
        warned = sum(r.category is RuntimeWarning for r in rec)
        real, _ = _quiet(sc.gs_energy_fluctuation)
        return sc, warned, np.real(real)/n

    sc, warned, de = solve(maxdepth=1)  # it ends at maxm = 4
    cert = sc.gs_certificate
    assert de > maxde and warned == 1 and not cert["converged"]
    assert cert["fluctuation"] == pytest.approx(de, rel=1e-3)
    sc, warned, de = solve()
    cert = sc.gs_certificate
    assert de < maxde and warned == 0 and cert["converged"]
    assert cert["fluctuation"] < maxde
