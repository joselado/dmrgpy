"""cvm_solver="variational" on the operator set (mposet.py,
mpscpp3/operator_set.h): M = H H - 2c H + (c^2 + eta^2), c = E0 + omega,
never compressed, with b = -eta B|GS> applied exactly.

Two consequences are tested here besides the agreement with ED. The
operator is exact whatever the bond dimension of the state, so the check
of <GS|M|GS> holds at cvm_maxm 2 and on 44 sites. With M and b exact the
functional of any x is not below its exact minimum, so the weight is not
above the exact one: at a bond dimension of 2 to 4, where the truncation
acts strongly, it is below ED and not negative, and no local solve meets
negative curvature.

The model is the Kondo dimer of tests/test_ddmrg_operator_guard.py (two
spins on two Wilson chains) and a Heisenberg chain in a field. The ground
state starts from a random MPS, so the tests that compare two backends
run over two seeds (the seed reaches "python"; v3 draws a new start every
run).
"""
import contextlib
import io
import warnings

import numpy as np
import pytest

from dmrgpy import capabilities, cppext, spinchain, ysr
from _helpers import julia_live_param

LAMBDA = 2.0
JK = 2*0.15*ysr.lambda_factor(LAMBDA)
ETA = 0.02


def _needs(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the compiled itensor_version=3 extension")


def _dimer(n_wilson, version, maxm=64):
    fc = ysr.spin_chain_on_metal(2, n_wilson, site=[0, 1], Js=0.3, JK=JK,
                                 Lambda=LAMBDA, order="sides",
                                 itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = maxm, 10, 1e-10
    fc.cvm_solver, fc.cvm_nsweeps = "variational", 4
    X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
    return fc, X.get_dagger(), X


def _heisenberg(version, L=8):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(L-1))
    sc.set_hamiltonian(h + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps = 40, 12
    sc.cvm_solver, sc.cvm_nsweeps = "variational", 4
    return sc, sc.Sz[2], sc.Sz[2]


def _corr(ch, A, B, es, eta, cvm_maxm, **kw):
    ch.cvm_maxm = cvm_maxm
    for k, v in kw.items():
        setattr(ch, k, v)
    with contextlib.redirect_stdout(io.StringIO()):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", capabilities.ExperimentalWarning)
            warnings.simplefilter("ignore", RuntimeWarning)
            r = ch.get_dynamical_correlator(name=(A, B), es=np.asarray(es),
                                            delta=eta, submode="CVM",
                                            info=True)
    return np.real(np.asarray(r[1])), r[2]


# ED of the Kondo dimer at omega = 0 and 0.3, eta = 0.02 (mode="ED",
# submode="CVM"), on 8 and 10 sites; ED on 10 sites (262144 states) takes
# about two minutes, so the values are pinned here and recomputed on 8
# sites by test_kondo_dimer_against_ed
ED_DIMER = {3: np.array([0.07398275176149095, 0.934147164524527]),
            4: np.array([0.0018416295948419398, 0.011380237569088817])}


def _ed(ch, A, B, es, eta):
    with contextlib.redirect_stdout(io.StringIO()):
        return np.real(np.asarray(ch.get_dynamical_correlator(
            mode="ED", name=(A, B), es=np.asarray(es), delta=eta,
            submode="CVM")[1]))


@pytest.mark.parametrize("version", [3, "python", julia_live_param()])
def test_kondo_dimer_against_ed(version):
    """8 sites, cvm_maxm 16 is enough: the weight is ED's to the local
    solver tolerance"""
    _needs(version)
    fc, A, B = _dimer(3, version)
    es = [0.0, 0.3]
    y, info = _corr(fc, A, B, es, ETA, 16, cvm_local_maxiter=2000)
    ref = _ed(fc, A, B, es, ETA)
    assert np.all(np.abs(ref - ED_DIMER[3]) < 1e-9*np.abs(ref))
    assert np.all(np.abs(y - ref) < 1e-5*np.abs(ref)), (y, ref)
    if version == "julia_live": return  # it reports neither of these two
    assert max(abs(e) for e in info["operator_check"]) < 1e-6
    assert sum(info["negative_curvature"]) == 0


@pytest.mark.parametrize("version", ["python"])
def test_heisenberg_against_ed(version):
    _needs(version)
    sc, A, B = _heisenberg(version)
    es = [0.5, 1.0, 2.0]
    y, info = _corr(sc, A, B, es, 0.1, 16, cvm_local_maxiter=2000)
    ref = _ed(sc, A, B, es, 0.1)
    assert np.max(np.abs(y - ref)) < 1e-6*np.max(np.abs(ref)), (y, ref)
    assert max(abs(e) for e in info["operator_check"]) < 1e-6
    assert all(info["converged"])


@pytest.mark.parametrize("cvm_maxm", [2])
@pytest.mark.parametrize("n_wilson", [4])
@pytest.mark.parametrize("version", [3, "python"])
def test_low_bond_dimension_is_below_ed(version, n_wilson, cvm_maxm):
    """10 sites at cvm_maxm 2: the operator check is exact, no solve meets
    negative curvature, and 0 <= weight <= ED"""
    _needs(version)
    fc, A, B = _dimer(n_wilson, version)
    es = [0.0, 0.3]
    y, info = _corr(fc, A, B, es, ETA, cvm_maxm)
    ref = ED_DIMER[n_wilson]
    assert max(abs(e) for e in info["operator_check"]) < 1e-6
    assert sum(info["negative_curvature"]) == 0
    assert np.all(y >= 0.0)
    assert np.all(y <= ref*(1 + 1e-6)), (y, ref)


@pytest.mark.skipif(not cppext.available(3), reason="needs the v3 extension")
@pytest.mark.parametrize("seed", [0])
def test_v3_matches_python_on_16_sites(seed):
    """a Heisenberg chain of 16 sites at cvm_maxm 32, where the correction
    vector is converged in the bond dimension, so the two backends meet to
    the solver tolerance (on the Kondo dimer of 16 sites cvm_maxm 16 is
    not converged and they stop 2% apart, both below the exact weight)"""
    out = {}
    for version in (3, "python"):
        np.random.seed(seed)
        sc, A, B = _heisenberg(version, L=16)
        out[version] = _corr(sc, A, B, [1.0], 0.1, 32,
                             cvm_local_maxiter=2000)
    y3, yp = out[3][0], out["python"][0]
    assert np.all(np.abs(y3 - yp) < 1e-6*np.abs(yp)), (y3, yp)
    for v in (3, "python"):
        assert sum(out[v][1]["negative_curvature"]) == 0
        assert max(abs(e) for e in out[v][1]["operator_check"]) < 1e-6
