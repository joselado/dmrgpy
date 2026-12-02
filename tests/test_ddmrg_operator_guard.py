"""The guard of cvm_solver="variational" (dynamical DMRG).

The variational correction vector minimizes a functional built on
M = (H-E0-omega)^2 + eta^2. It used to be one MPO, compressed at the DMRG
cutoff, which on a Kondo chain with two spins on two Wilson chains
(ysr.spin_chain_on_metal) lost positivity from 16 sites: <GS|M|GS> was
-4.1e-3 against an exact 4.4e-4 on 16 sites and -0.152 against 4.0e-4 on
44, and every spectral weight came back negative. v3 and "python" now
keep M as an operator set (two layers of H, H and a number, never
compressed), so it is right at every size and cutoff; cvm.py still
compares <GS|M|GS> with ||(H-c)|GS>||^2 + eta^2 from the uncompressed H
and raises if they ever differ, raises on a negative weight, and warns
when local solves of the last sweep end at cvm_local_maxiter.
"""
import contextlib
import io
import warnings

import numpy as np
import pytest

from dmrgpy import capabilities, cppext, cvm, spinchain, ysr

LAMBDA = 2.0
JK = 2*0.15*ysr.lambda_factor(LAMBDA)


def _dimer(n_wilson, version):
    fc = ysr.spin_chain_on_metal(2, n_wilson, site=[0, 1], Js=0.3, JK=JK,
                                 Lambda=LAMBDA, order="sides",
                                 itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 10, 1e-10
    fc.cvm_solver, fc.cvm_maxm, fc.cvm_nsweeps = "variational", 64, 2
    return fc


@pytest.mark.skipif(not cppext.available(3), reason="needs the v3 extension")
def test_v3_operator_is_right_on_16_sites():
    """16 sites at cutoff 1e-10, where the compressed MPO was 11 eta^2
    off on the ground state: the operator set is exact, no solve meets
    negative curvature, and solves at a small cvm_local_maxiter warn"""
    fc = _dimer(7, 3)
    assert fc.ns == 16
    fc.cvm_maxm, fc.cvm_local_maxiter = 16, 20
    X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
    capabilities.reset_experimental_warnings()
    with contextlib.redirect_stdout(io.StringIO()):
        with pytest.warns(RuntimeWarning, match="cvm_local_maxiter=20"):
            with pytest.warns(capabilities.ExperimentalWarning):
                es, y, info = fc.get_dynamical_correlator(
                    name=(X.get_dagger(), X), es=np.array([0.0]), delta=0.02,
                    submode="CVM", info=True)
    assert abs(info["operator_check"][0]) < 1e-6
    assert info["negative_curvature"][0] == 0
    assert info["solves_at_cap_last_sweep"][0] > 0
    assert not info["converged"][0]
    assert np.real(y[0]) > 0


@pytest.mark.parametrize("version", [3, "python"])
def test_a_good_operator_passes(version):
    """8 sites: the route answers as before"""
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")
    fc = _dimer(3, version)
    assert fc.ns == 8
    with contextlib.redirect_stdout(io.StringIO()):
        y = ysr.get_stm_spectrum(fc, np.array([0.0, 0.3]), delta=0.02,
                                 imp=fc.impurities[0], submode="CVM")[1]
    assert np.all(np.real(y) > 0)


def test_python_operator_does_not_depend_on_the_cutoff():
    """a cutoff far above the default compressed the old MPO on 6 spins
    until it was wrong on the ground state; the operator set does not
    compress, so the check passes and the weight is not negative"""
    sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version="python")
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(5))
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 32, 10
    sc.gs_energy()
    sc.cutoff = 1e-2
    sc.cvm_solver, sc.cvm_maxm, sc.cvm_nsweeps = "variational", 32, 2
    with contextlib.redirect_stdout(io.StringIO()):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            es, y, info = sc.get_dynamical_correlator(
                name=(sc.Sz[1], sc.Sz[1]), es=np.array([0.5]), delta=0.02,
                submode="CVM", info=True)
    assert abs(info["operator_check"][0]) < 1e-6
    assert info["negative_curvature"][0] == 0
    assert np.real(y[0]) >= 0


def test_a_wrong_operator_raises():
    """the check itself: the numbers of the operator set against the
    exact ones; 1 eta^2 off raises"""
    eta, c = 0.02, -3.0
    hh, e = 9.5, -3.0
    cvm._check_ddmrg_operator((hh, e, hh, e), c, eta)
    with pytest.raises(RuntimeError, match="eta\\^2 off"):
        cvm._check_ddmrg_operator((hh - eta*eta, e, hh, e), c, eta)


def test_a_wrong_operator_raises_from_the_route():
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] + sc.Sx[i]*sc.Sx[i+1]
                           for i in range(3)))
    sc.cvm_solver, sc.cvm_maxm = "variational", 16
    sc.gs_energy()
    good = sc._session.ddmrg_operator_check
    sc._session.ddmrg_operator_check = (
        lambda: (good()[0] - 1.0,) + tuple(good()[1:]))
    with contextlib.redirect_stdout(io.StringIO()):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", capabilities.ExperimentalWarning)
            with pytest.raises(RuntimeError, match="eta\\^2 off"):
                sc.get_dynamical_correlator(name=(sc.Sz[1], sc.Sz[1]),
                                            es=np.array([0.5]), delta=0.02,
                                            submode="CVM")


def test_info_keys_and_default_return():
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] + sc.Sx[i]*sc.Sx[i+1]
                           for i in range(3)))
    sc.cvm_solver, sc.cvm_maxm, sc.cvm_nsweeps = "variational", 16, 3
    kw = dict(name=(sc.Sz[1], sc.Sz[1]), es=np.array([0.5, 1.0]),
              delta=0.1, submode="CVM")
    with contextlib.redirect_stdout(io.StringIO()):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r0 = sc.get_dynamical_correlator(**kw)
            r1 = sc.get_dynamical_correlator(info=True, **kw)
    assert len(r0) == 2 and len(r1) == 3
    assert np.allclose(r0[1], r1[1])
    info = r1[2]
    for k in ("operator_check", "W", "solves", "solves_at_cap",
              "negative_curvature", "solves_at_cap_last_sweep",
              "max_residual", "matvecs", "seconds", "converged", "omega"):
        assert len(info[k]) == 2, k
    assert all(len(w) == 3 for w in info["W"])


def test_a_negative_weight_raises():
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] for i in range(3)))
    sc.gs_energy()
    wf = sc.get_gs()
    cvm._check_ddmrg_values(sc.Sx[0], wf, 0.1, [0.0, 1.0], [0.2, 0.1])
    with pytest.raises(RuntimeError, match="negative spectral weight"):
        cvm._check_ddmrg_values(sc.Sx[0], wf, 0.1, [0.0, 1.0], [0.2, -0.01])
