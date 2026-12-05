"""submode="CVM_explicit" on "python" and v3: the direct solve of the
resolvent (z - H) y = B|GS> by two-site sweeps at cvm_maxm
(cvmexplicit.py, pyitensor/resolvent.py, Chain::resolvent_correlator), and
the certificate of the variational route (cvm_solver="variational").

The references are an exact sector diagonalization of the Kondo chain of
ysr.spin_chain_on_metal (two spins, eta = 0.02, the weights below, from
the conv stream of 2026-12-01) and mode="ED" on the same chain for the
spin and fermion chains.
"""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, ysr
from dmrgpy.pyitensor import implicit

ETA = 0.02
# exact weights -Im<B gs|(E0 + omega + i eta - H)^-1|B gs>/pi, by sites
ED_WEIGHTS = {8: {0.3: 0.9341471645250485, 0.0: 0.07398275176152848},
              10: {0.3: 0.011380237569089888, 0.0: 0.0018416295948418596}}


def _backend(version):
    marks = ()
    if version == 3:
        marks = pytest.mark.skipif(not cppext.available(3),
            reason="needs the compiled itensor_version=3 extension")
    return pytest.param(version, id="v3" if version == 3 else str(version),
                        marks=marks)


BACKENDS = [_backend("python"), _backend(3)]


def _kondo(nsites, version):
    """The Kondo chain of the measurements, its ground state at maxm=64"""
    nw = (nsites - 2) // 2
    fc = ysr.spin_chain_on_metal(2, nw, site=[0, 1], Js=0.3,
                                 JK=2*0.15*ysr.lambda_factor(2.0),
                                 Lambda=2.0, order="sides",
                                 itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 20, 1e-10
    fc.gs_energy()
    X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
    return fc, X.get_dagger(), X


def _weight(fc, A, B, omega, chi, info=False):
    fc.cvm_maxm = chi
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = fc.get_dynamical_correlator(submode="CVM_explicit", name=(A, B),
                                          es=np.array([omega]), delta=ETA,
                                          info=True)
    msgs = [str(w.message) for w in wl
            if issubclass(w.category, RuntimeWarning)]
    return float(np.real(out[1][0])), out[2], msgs


@pytest.mark.parametrize("version", BACKENDS)
def test_kondo_chain_matches_ed(version):
    """8 sites at a bond dimension that holds the correction vector"""
    fc, A, B = _kondo(8, version)
    for omega, ed in ED_WEIGHTS[8].items():
        w, rep, msgs = _weight(fc, A, B, omega, 16)
        assert w == pytest.approx(ed, rel=1e-6)
        assert not msgs
        assert rep["converged"][0]


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("nsites", [8, 10])
def test_low_bond_ladder_is_never_zero_and_warns_when_far_off(version,
                                                              nsites):
    """cvm_maxm from 4 to 16: the weight is never exactly 0 (the old
    acceptance rule handed back B|GS> itself, whose weight is 0 at
    8 sites and maxm 4 and 8), and every weight off by more than the
    tolerance comes with the warning naming cvm_maxm"""
    fc, A, B = _kondo(nsites, version)
    for chi in (4, 8, 12, 16):
        for omega, ed in ED_WEIGHTS[nsites].items():
            w, rep, msgs = _weight(fc, A, B, omega, chi)
            assert w != 0.0
            err = abs(w/ed - 1)
            if err > fc.cvm_weight_tol:
                assert any("cvm_maxm" in m for m in msgs), (chi, omega, err)
                assert not rep["converged"][0]
            # the estimate is above the true error on every row measured
            assert rep["estimated_error"][0] > err or err < 1e-6


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_v3_matches_python_where_the_bond_dimension_truncates():
    """10 sites at cvm_maxm=12, 0.8% below ED on both: the same truncated
    sweeps give the same number"""
    out = {}
    for version in ("python", 3):
        fc, A, B = _kondo(10, version)
        out[version] = [_weight(fc, A, B, omega, 12)[0]
                        for omega in (0.3, 0.0)]
    assert np.allclose(out["python"], out[3], rtol=1e-5, atol=0.0)


@pytest.mark.parametrize("version", BACKENDS)
def test_certificate_warning_and_info_keys(version):
    """8 sites, omega = 0.3: cvm_maxm=8 is 6% off and warns, cvm_maxm=16
    is right to 1e-8 and does not"""
    fc, A, B = _kondo(8, version)
    w, rep, msgs = _weight(fc, A, B, 0.3, 8)
    assert any("cvm_maxm" in m for m in msgs)
    for key in ("weight", "discarded", "estimated_error", "change", "sweeps",
                "solves", "solves_at_cap", "matvecs", "seconds", "converged",
                "omega", "solves_per_frequency", "tol", "cvm_maxm"):
        assert key in rep
    assert rep["estimated_error"][0] == pytest.approx(
        100*rep["discarded"][0])
    assert rep["solves_per_frequency"] == 1  # Hermitian H, adjoint pair
    assert len(rep["weight"][0]) == rep["sweeps"][0]
    w, rep, msgs = _weight(fc, A, B, 0.3, 16)
    assert not msgs


@pytest.mark.parametrize("version", BACKENDS)
def test_sweep_cap_warning_names_inverse_nsweeps(version):
    """one sweep cannot measure a change, so it warns"""
    fc, A, B = _kondo(8, version)
    fc.inverse_nsweeps = 1
    w, rep, msgs = _weight(fc, A, B, 0.3, 16)
    assert any("inverse_nsweeps" in m for m in msgs)
    assert rep["sweeps"][0] == 1
    assert w == pytest.approx(ED_WEIGHTS[8][0.3], rel=1e-3)


def _heisenberg(version, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps, sc.cvm_maxm = 40, 12, 40
    return sc


@pytest.mark.parametrize("version", BACKENDS)
def test_heisenberg_adjoint_and_general_pair_match_ed(version):
    """an adjoint pair takes one solve, (Sx0, Sy1) one too by complex
    conjugation (a real H, Sy imaginary), a pair with a complex
    coefficient two, and all are the ED Lehmann density"""
    sc = _heisenberg(version)
    sc.cvm_weight_tol = 1e-7
    es = np.linspace(0.2, 3.0, 5)
    for (A, B), nsol in (((sc.Sz[1], sc.Sz[1]), 1),
                         ((sc.Sx[0], sc.Sy[1]), 1),
                         ((sc.Sx[0], sc.Sx[1] + 1j*sc.Sz[1]), 2)):
        _, y, rep = sc.get_dynamical_correlator(
            submode="CVM_explicit", name=(A, B), es=es, delta=0.2, info=True)
        _, ref = sc.get_dynamical_correlator(
            mode="ED", submode="INV", name=(A, B), es=es, delta=0.2)
        assert rep["solves_per_frequency"] == nsol
        assert np.max(np.abs(np.asarray(y) - ref)) < 1e-6*np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
def test_fermion_chain_matches_ed(version):
    """interacting spinless fermions, an adjoint pair (C2^dagger, C2)"""
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + 0.5*fc.N[i]*fc.N[i+1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 0.2*(1 + 0.1*i)*fc.N[i]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps, fc.cvm_maxm = 40, 12, 40
    # the default cvm_weight_tol=1e-2 stops the sweeps at a change of 1e-3,
    # 2.4e-4 off at omega=2 here; a tight one pins the solve itself
    fc.cvm_weight_tol = 1e-7
    es = np.linspace(-2.0, 2.0, 5)
    A, B = fc.Cdag[2], fc.C[2]
    _, y = fc.get_dynamical_correlator(submode="CVM_explicit", name=(A, B),
                                       es=es, delta=0.2)
    _, ref = fc.get_dynamical_correlator(mode="ED", submode="INV",
                                         name=(A, B), es=es, delta=0.2)
    assert np.max(np.abs(np.asarray(y) - ref)) < 1e-6*np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
def test_non_hermitian_hamiltonian_matches_ed(version):
    """a non-Hermitian H keeps two solves with GMRES, against the dense
    i(G^R - G^A)/(2 pi) on the right eigenvector of smallest real part"""
    sc = _heisenberg(version)
    sc.set_hamiltonian(sc.hamiltonian + 0.3j*sc.Sz[0] + 0.2*sc.Sx[2])
    sc.cvm_weight_tol = 1e-7
    es = np.linspace(0.2, 2.6, 4)
    A = B = sc.Sz[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, y, rep = sc.get_dynamical_correlator(
            submode="CVM_explicit", name=(A, B), es=es, delta=0.2, info=True)
    assert rep["solves_per_frequency"] == 2
    ed = sc.get_ED_obj()
    H = np.asarray(ed.get_hamiltonian().todense())
    E, V = np.linalg.eig(H)
    k = np.lexsort((E.imag, E.real))[0]
    g = V[:, k]/np.linalg.norm(V[:, k])
    Bm = np.asarray(ed.MO2matrix(B).todense())
    Am = np.asarray(ed.MO2matrix(A.get_dagger()).todense())
    b, a = Bm @ g, Am @ g
    eye = np.eye(len(g))
    ref = []
    for w in es:
        gp = np.vdot(a, np.linalg.solve((E[k] + w + 0.2j)*eye - H, b))
        gm = np.vdot(a, np.linalg.solve((E[k] + w - 0.2j)*eye - H, b))
        ref.append(0.5j*(gp - gm)/np.pi)
    ref = np.array(ref)
    assert np.max(np.abs(np.asarray(y) - ref)) < 1e-5*np.max(np.abs(ref))


def test_linear_solve_returns_a_swept_iterate():
    """at a bond dimension too small for the solution the start (the right
    -hand side) is never returned unless it meets tol: the answer is the
    swept iterate of smallest residual"""
    sc = _heisenberg("python", n=8)
    e0 = sc.gs_energy()
    s = sc._session
    A = s._mpo(((e0 + 0.5 + 0.05j) - sc.hamiltonian).to_terms())
    psi = (sc.Sz[3]*sc.get_gs()).cpp_handle
    x, history = implicit.linear_solve(psi, A, 1e-12, 2, 1e-12, nsweeps=4)
    assert len(history) >= 3  # at least two sweeps ran
    assert implicit._residual(A, x, psi) == pytest.approx(min(history[1:]),
                                                          rel=1e-10)


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_v3_applyinverse_sweep_matches_ed():
    """inverse_solver="sweep" on v3, the port of linear_solve"""
    sc = _heisenberg(3)
    sc.inverse_solver = "sweep"
    e0 = sc.gs_energy()
    Aop = (e0 + 1.0 + 0.1j) - sc.hamiltonian
    B = sc.Sz[3]
    psi = B*sc.get_gs()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        x = sc.applyinverse(Aop, psi, delta=1e-8)
    ed = sc.get_ED_obj()
    gs = np.array(sc.get_gs(mode="ED").v)
    b = np.asarray(ed.MO2matrix(B).todense()) @ gs
    Am = np.asarray(ed.MO2matrix(Aop).todense())
    exact = np.vdot(b, np.linalg.solve(Am, b))
    assert abs(psi.dot(x) - exact)/abs(exact) < 1e-7


# ---------------------------------------- the variational route's certificate

def _variational(fc, A, B, omega, chi):
    fc.cvm_solver = "variational"
    fc.cvm_maxm = chi
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = fc.get_dynamical_correlator(submode="CVM", name=(A, B),
                                          es=np.array([omega]), delta=ETA,
                                          info=True)
    msgs = [str(w.message) for w in wl
            if issubclass(w.category, RuntimeWarning)]
    return float(np.real(out[1][0])), out[2], msgs


@pytest.mark.parametrize("version", BACKENDS)
def test_variational_truncation_loss_warns_naming_cvm_maxm(version):
    """8 sites, omega = 0.3: cvm_maxm=8 gives 0.22 of the ED weight and
    warns, cvm_maxm=16 gives it to 3e-4 and does not; the certificate is
    at or above the true relative error on both"""
    fc, A, B = _kondo(8, version)
    ed = ED_WEIGHTS[8][0.3]
    w, rep, msgs = _variational(fc, A, B, 0.3, 8)
    assert w/ed < 0.5
    assert any("cvm_maxm" in m and "truncations" in m for m in msgs)
    assert rep["truncation_loss"][0] >= abs(w/ed - 1)
    w, rep, msgs = _variational(fc, A, B, 0.3, 16)
    assert w == pytest.approx(ed, rel=1e-3)
    assert not any("truncations" in m for m in msgs)


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_variational_truncation_loss_is_the_same_on_v3_and_python():
    out = {}
    for version in ("python", 3):
        fc, A, B = _kondo(8, version)
        out[version] = _variational(fc, A, B, 0.3, 8)[1]["truncation_loss"][0]
    assert out[3] == pytest.approx(out["python"], rel=1e-4)


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
@pytest.mark.parametrize("model", ["heisenberg", "fermions"])
def test_variational_in_a_v3_sector_matches_restricted_ed(model):
    """cvm_solver="variational" with set_conserved_sector on v3 (QN
    tensors, b by the density-matrix apply at cutoff 1e-16) against ED
    restricted to the same sector, on 8 sites at cvm_maxm=16, where it
    truncates nothing; b loses nothing measurable"""
    n = 8
    if model == "heisenberg":
        def make():
            sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
            h = 0
            for i in range(n-1):
                h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
                    + sc.Sz[i]*sc.Sz[i+1]
            sc.set_hamiltonian(h + 0.1*sc.Sz[0]*sc.Sz[3])
            sc.set_conserved_sector(Sz=0)
            return sc, sc.Sz[1]
    else:
        def make():
            fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
            h = 0
            for i in range(n-1):
                h = h + fc.Cdag[i]*fc.C[i+1] + 0.5*fc.N[i]*fc.N[i+1]
            h = h + h.get_dagger()
            for i in range(n):
                h = h + 0.2*(1 + 0.1*i)*fc.N[i]
            fc.set_hamiltonian(h)
            fc.set_conserved_sector(Nf=n//2)
            return fc, fc.N[2]
    es = np.linspace(0.2, 3.0, 5)
    ref_chain, B = make()
    _, ref = ref_chain.get_dynamical_correlator(mode="ED", submode="INV",
                                                name=(B, B), es=es, delta=0.2)
    sc, B = make()
    sc.maxm, sc.nsweeps = 64, 20
    sc.cvm_solver, sc.cvm_maxm = "variational", 16
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, y, rep = sc.get_dynamical_correlator(submode="CVM", name=(B, B),
                                               es=es, delta=0.2, info=True)
    ref = np.real(np.asarray(ref))
    assert np.max(np.abs(np.real(y) - ref)) < 1e-8*np.max(np.abs(ref))
    assert max(abs(v) for v in rep["b_norm_lost"]) < 1e-12
    assert max(rep["truncation_loss"]) < 1e-8
