"""Regressions of the gaussian cluster of the 2026-12-06 hole hunt.

1. get_kondo_cloud on a chain in a Gaussian basis measures the original
   lead orbitals through the rotation, as get_kondo_screening does, so the
   cloud is that of the site basis. The sum rule cannot catch the old
   error, since sum_i S_d.S_i is invariant under a rotation of the lead,
   so every test compares against the chain without the basis.
2. get_gaussian_state warns when a block of the circuit reached
   maxblocksize before its mode decoupled within eigval_cutoff.
3. One GaussianBasis set on two chains: each chain keeps measuring its
   own state with original_correlation_matrix and natural_basis."""

import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, kondocloud, wilsonchain


def _cpp3():
    from dmrgpy import cppext
    return pytest.mark.skipif(not cppext.available(3),
                              reason="the v3 extension is not compiled")


def _lead_pair(L=6, Gamma=0.5, B=0.0, **kw):
    """The Anderson lead in the site basis and the same chain in the
    Gaussian basis of its lead without U."""
    args = dict(ed=-0.5, U=1.0, Gamma=Gamma, B=B, chain="interleaved", **kw)
    site = kondocloud.anderson_lead(L, **args)
    gauss = kondocloud.anderson_lead(L, **args)
    h = -(np.eye(L, k=1)+np.eye(L, k=-1))
    h[0, 1] = h[1, 0] = -np.sqrt(Gamma)
    gauss.set_gaussian_basis(gauss.get_gaussian_basis(h=h, nf=L, fixed=[0]),
                             gauss.hamiltonian)
    return site, gauss


@pytest.mark.parametrize("connected", [False, True])
def test_cloud_of_the_lead_is_the_one_of_the_site_basis(connected):
    site, gauss = _lead_pair()
    a = site.get_kondo_cloud(mode="ED", connected=connected)
    b = gauss.get_kondo_cloud(mode="ED", connected=connected)
    assert np.max(np.abs(a["Sigma"]-b["Sigma"])) < 1e-10  # 0.357 before
    assert np.max(np.abs(a["SdSi"]-b["SdSi"])) < 1e-10
    assert a["xi"] == b["xi"] == 5  # 1 before
    assert a["mu"] == pytest.approx(b["mu"], abs=1e-12)
    assert a["nd"] == pytest.approx(b["nd"], abs=1e-12)


def test_connected_cloud_in_a_field_is_the_one_of_the_site_basis():
    """In a field <Sz_i> of the lead is not zero, so the subtracted
    <Sz_d><Sz_i> goes through the rotation too."""
    site, gauss = _lead_pair(B=0.2)
    a = site.get_kondo_cloud(mode="ED", connected=True)
    b = gauss.get_kondo_cloud(mode="ED", connected=True)
    assert abs(a["mu"]-0.25) > 1e-3  # the field polarizes the dot
    assert np.max(np.abs(a["SdSi"]-b["SdSi"])) < 1e-10


@pytest.mark.filterwarnings("ignore:Sigma")  # a part of the lead
def test_an_explicit_lead_lists_original_orbitals():
    site, gauss = _lead_pair()
    a = site.get_kondo_cloud(mode="ED", lead=[1, 2, 3])
    b = gauss.get_kondo_cloud(mode="ED", lead=[1, 2, 3])
    assert np.max(np.abs(a["Sigma"]-b["Sigma"])) < 1e-10


def test_cloud_of_a_wilson_chain_is_the_one_of_the_site_basis():
    kw = dict(ed=-0.5, U=1.0, tD=0.3, Lambda=3.0)
    site = wilsonchain.anderson_chain(5, **kw)
    gauss = wilsonchain.anderson_chain(5, basis="gaussian", **kw)
    a = site.get_kondo_cloud(mode="ED")
    b = gauss.get_kondo_cloud(mode="ED")
    assert np.max(np.abs(a["Sigma"]-b["Sigma"])) < 1e-10  # 0.66 before


def test_cloud_needs_a_fixed_impurity():
    site, gauss = _lead_pair()
    with pytest.raises(ValueError, match="fixed orbitals"):
        gauss.get_kondo_cloud(mode="ED", imp=1, lead=[2, 3, 4, 5])


@pytest.mark.parametrize("version", ["python",
                                     pytest.param(3, marks=_cpp3())])
@pytest.mark.parametrize("connected", [False, True])
def test_cloud_on_dmrg_is_the_one_of_the_site_basis(version, connected):
    site, _ = _lead_pair()
    ref = site.get_kondo_cloud(mode="ED", connected=connected)
    _, gauss = _lead_pair(itensor_version=version)
    gauss.maxm, gauss.nsweeps = 64, 20
    b = gauss.get_kondo_cloud(connected=connected)
    assert np.max(np.abs(ref["Sigma"]-b["Sigma"])) < 1e-5


def _circuit_warnings(w):
    return [str(x.message) for x in w if "maxblocksize" in str(x.message)]


@pytest.mark.parametrize("version", ["python",
                                     pytest.param(3, marks=_cpp3())])
def test_a_binding_maxblocksize_warns(version):
    n, nf = 12, 6
    h = -np.eye(n, k=1)-np.eye(n, k=-1)
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 64
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.get_gaussian_state(h=h, nf=nf)
        fc.get_gaussian_state(h=h, nf=nf, maxblocksize=n)
    assert _circuit_warnings(w) == []  # the defaults never warn
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.get_gaussian_state(h=h, nf=nf, maxblocksize=2)  # 8% off in E
    assert len(_circuit_warnings(w)) == 1
    # the BdG circuit as well: the Kitaev chain
    n = 10
    h = -2.5*np.eye(n)-np.eye(n, k=1)-np.eye(n, k=-1)
    D = np.eye(n, k=1)-np.eye(n, k=-1)
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 64
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.get_gaussian_state(h=h, delta=D, maxblocksize=2)
    assert len(_circuit_warnings(w)) == 1


@pytest.mark.parametrize("version", ["python",
                                     pytest.param(3, marks=_cpp3())])
def test_an_impure_cm_without_maxblocksize_does_not_warn(version):
    """An eigenvalue 5e-7 from 1 passes the purity check, and the circuit
    then ends with an error above eigval_cutoff; that is not maxblocksize."""
    n, nf = 12, 6
    e, u = np.linalg.eigh(-np.eye(n, k=1)-np.eye(n, k=-1))
    occ = np.r_[np.ones(nf), np.zeros(n-nf)]
    occ[0], occ[-1] = 1-5e-7, 5e-7
    cm = (u.conj()*occ) @ u.T
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 64
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.get_gaussian_state(cm=cm)
    assert _circuit_warnings(w) == []


def _spinful(U, n=4):
    h = -np.eye(n, k=1)-np.eye(n, k=-1)
    fc = fermionchain.Spinful_Fermionic_Chain(n)
    H = sum(h[i, j]*(fc.Cdagup[i]*fc.Cup[j]+fc.Cdagdn[i]*fc.Cdn[j])
            for i in range(n) for j in range(n) if h[i, j] != 0)
    H = H+U*(fc.Nup[0]-0.5)*(fc.Ndn[0]-0.5)-0.3*fc.Nup[0]
    return fc, H, h


def test_one_basis_on_two_chains_measures_each_chain():
    fa, Ha, h = _spinful(0.5)
    fb, Hb, _ = _spinful(6.0)
    b = fa.get_gaussian_basis(h=h, nf=4, fixed=[0])
    fa.set_gaussian_basis(b, Ha)
    fb.set_gaussian_basis(b, Hb)
    for fc, H, U in ((fa, Ha, 0.5), (fb, Hb, 6.0)):
        anchor, H0, _ = _spinful(U)  # no Gaussian basis at all
        anchor.set_hamiltonian(H0)
        cm = np.array(anchor.get_correlation_matrix(mode="ED"))
        cm_b = fc.gaussian_basis.original_correlation_matrix(mode="ED")
        assert np.max(np.abs(cm_b-cm)) < 1e-10  # 0.158 before, on fa
        assert fc.gaussian_basis.chain is fc
    va = fa.gaussian_basis.natural_basis(mode="ED").V
    vb = fb.gaussian_basis.natural_basis(mode="ED").V
    assert np.max(np.abs(va-vb)) > 1e-3  # identical before
