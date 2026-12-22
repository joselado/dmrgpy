"""2026-12-13 hole hunt, the right-hand side of submode="CVM" (cvm.py).

The conjugate gradient route solves [(H-w-E0)^2+eta^2] xc = b with
b = -eta*B|GS>. b was formed as MultiOperator*MPS, which goes through
applyoperator and keeps the chain's maxm by design, so inside
_cvm_sweep_params it was truncated at maxm and not at cvm_maxm. On a
10-site Heisenberg chain at maxm=4 and cvm_maxm=32 (the full bond) b lost
4.2e-2 of ||B|GS>||^2 and the CVM value moved by 3.7e-2, on "python" and
v3. b is now formed as StaticOperator*MPS (cvm._cvm_rhs), which truncates
at cvm_maxm. Measured by the lead before the fix.
"""
import numpy as np
import pytest

from dmrgpy import cppext, cvm, spinchain

BACKENDS = ["python",
            pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="v3 extension not compiled"))]

L, MAXM, CVM_MAXM, ETA, OMEGA = 8, 4, 16, 0.2, 1.0  # 16 is the full bond


def chain_and_operator(backend):
    sc = spinchain.Spin_Chain(["S=1/2"] * L, itensor_version=backend)
    h = 0
    for i in range(L - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
              + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h + 0.1 * sc.Sz[0])
    sc.maxm, sc.nsweeps, sc.cvm_maxm = MAXM, 10, CVM_MAXM
    B = sum(float(np.cos(np.pi * 0.7 * i)) * sc.Sz[i] for i in range(L))
    return sc, B


@pytest.mark.parametrize("backend", BACKENDS)
def test_b_keeps_the_weight_of_b_gs(backend):
    sc, B = chain_and_operator(backend)
    wf0 = sc.get_gs()
    exact = sc.vev(B * B, wf=wf0).real  # <GS|B^dag B|GS>, no truncation
    with cvm._cvm_sweep_params(sc):
        b = cvm._cvm_rhs(sc, B, wf0, ETA)
        b_mpo = cvm._cvm_rhs(sc, sc.toMPO(B), wf0, ETA)  # toMPO() input
        b_maxm = (-ETA) * (B * wf0)  # applyoperator, cut at the chain's maxm
    for x in (b, b_mpo):
        n2 = x.dot(x).real / ETA**2
        assert abs(n2 - exact) <= 1e-10 * exact
    # the case binds: at maxm the same product loses weight
    n2_maxm = b_maxm.dot(b_maxm).real / ETA**2
    assert exact - n2_maxm > 1e-3 * exact


@pytest.mark.parametrize("backend", BACKENDS)
def test_cvm_value_equals_b_formed_at_cvm_maxm(backend):
    sc, B = chain_and_operator(backend)
    wf0 = sc.get_gs()
    with cvm._cvm_sweep_params(sc):
        b_full = (-ETA) * (sc.toMPO(B) * wf0)
        ref = cvm.cvm_correction_vector(sc, B, B, OMEGA, ETA, tol=sc.cvm_tol,
                                        max_it=int(sc.cvm_nit), b=b_full)[0]
    # the default b of cvm_correction_vector
    own = cvm.cvm_correction_vector(sc, B, B, OMEGA, ETA, tol=sc.cvm_tol,
                                    max_it=int(sc.cvm_nit))[0]
    # the public route, on the solver that has this right-hand side
    sc.cvm_solver = "cg"
    _, y = sc.get_dynamical_correlator(submode="CVM", name=(B, B),
                                       es=[OMEGA], delta=ETA)
    for value in (own, y[0]):
        assert abs(value - ref) <= 1e-6 * abs(ref)  # the effect was 3.7e-2
