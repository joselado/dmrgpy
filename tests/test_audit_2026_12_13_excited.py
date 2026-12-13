"""Regressions of the hole hunt of 2026-12-13 over get_excited_states and
get_kondo_screening.

- With purify=True, get_excited_states(n) solves two extra states to
  purify with, but never more than the space holds: in a sector of
  dimension d with n <= d < n+2, "python" left the sector with the extra
  states and raised RuntimeError for a legal n.
- get_excited_states(n=1) takes the keywords of the penalty search
  (scale=, noise=) that n>=2 and the ED reader take, and still refuses an
  unknown keyword.
- get_kondo_screening works on a native chain in an Sz sector: the
  entries c^dag_dn c_up of the single-occupancy block change Sz and are
  read as exact zeros instead of raising ValueError.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, kondocloud, spinchain


def _backend(version):
    marks = ()
    if version in (2, 3):
        marks = pytest.mark.skipif(not cppext.available(version),
            reason="needs the compiled itensor_version=%d extension" % version)
    return pytest.param(version, id=str(version), marks=marks)


# --- purify=True asks for at most the dimension of the sector -----------

def _tv_chain(version):
    """Spinless t-V chain, 4 sites, Nf=2: a sector of 6 states."""
    L = 4
    fc = fermionchain.Fermionic_Chain(L, itensor_version=version)
    h = 0
    for i in range(L-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
        h = h + 0.3*fc.N[i]*fc.N[i+1]
    h = h + 0.1*fc.N[0]
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=2)
    fc.maxm = 16
    fc.nsweeps = 8
    return fc


@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
@pytest.mark.parametrize("n", [5, 6])
def test_purify_does_not_ask_for_more_states_than_the_sector(version, n):
    np.random.seed(1)
    ref = np.sort(np.real(_tv_chain("python").get_excited(n=6, mode="ED")))
    fc = _tv_chain(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        es = np.sort(np.real(fc.get_excited(n=n)))
    assert len(es) == n
    assert es == pytest.approx(ref[:n], abs=1e-6)


# --- n=1 takes the keywords of the penalty search -----------------------

def _heisenberg(version):
    sc = spinchain.Spin_Chain([2]*6, itensor_version=version)
    h = 0
    for i in range(5):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    sc.maxm = 20
    sc.nsweeps = 6
    return sc


@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
def test_one_state_takes_the_penalty_keywords(version):
    np.random.seed(0)
    e0 = _heisenberg(version).gs_energy(mode="ED")
    for kw in ({"scale": 5.0}, {"noise": 0.0}, {"scale": 5.0, "noise": 0.0}):
        es, ws = _heisenberg(version).get_excited_states(n=1, **kw)
        assert len(es) == 1 and len(ws) == 1
        assert np.real(es[0]) == pytest.approx(e0, abs=1e-6)


@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
def test_one_state_still_refuses_an_unknown_keyword(version):
    with pytest.raises(TypeError):
        _heisenberg(version).get_excited_states(n=1, scael=5.0)


# --- get_kondo_screening in an Sz sector --------------------------------

L_CLOUD = 6


def _lead(version, sector):
    fc = kondocloud.anderson_lead(L_CLOUD, ed=-0.5, U=1.0, Gamma=0.5,
                                  chain="native", itensor_version=version)
    fc.maxm = 64
    fc.nsweeps = 20
    if sector:
        fc.set_conserved_sector(Nf=L_CLOUD, Sz=0)
    return fc


@pytest.fixture(scope="module")
def screening_reference():
    """The same chain without a sector, on ED: the ground state of an even
    half-filled lead is a unique singlet in Nf=L, Sz=0."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return _lead("python", False).get_kondo_screening(mode="ED")


@pytest.mark.parametrize("version,mode", [
    pytest.param("python", "ED", id="python-ED"),
    pytest.param("python", "DMRG", id="python-DMRG"),
    pytest.param(3, "DMRG", id="3-DMRG", marks=pytest.mark.skipif(
        not cppext.available(3), reason="needs the v3 extension")),
])
def test_kondo_screening_in_an_sz_sector(version, mode, screening_reference):
    ref = screening_reference
    np.random.seed(0)
    fc = _lead(version, True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = fc.get_kondo_screening(mode=mode)
    assert r["M_imp"] == pytest.approx(ref["M_imp"], abs=1e-6)
    assert r["M_env"] == pytest.approx(ref["M_env"], abs=1e-6)
    assert np.allclose(r["schmidt"], ref["schmidt"], atol=1e-6)
    assert np.allclose(r["rho"], ref["rho"], atol=1e-6)
    # the entries that change Sz are exact zeros in the sector
    assert r["rho"][0, 1] == 0 and r["rho"][1, 0] == 0
