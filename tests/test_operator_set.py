"""The operator set: a sum of MPO terms kept as a set, each term a
coefficient times a product of MPO layers, plus a number
(pyitensor/mposet.py, mpscpp3/operator_set.h).

<a|O|b> is compared with ED on two models, a spin chain and a spinless
fermion chain, with a = A|GS>, b = B|GS>, so that the phase of the ground
state drops out. O mixes a product of two layers of H, a product of two
different operators (the first acting first), H alone, a complex
coefficient and a number. Nothing is compressed, so the only differences
left are those of the ground state, converged at maxm 40 on 6 sites.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

VERSIONS = [3, "python"]


def _needs(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the compiled itensor_version=3 extension")


def _spin(version):
    sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(5))
    h = h + 0.3*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc, h, (sc.Sx[1], sc.Sz[2], sc.Sx[0], sc.Sz[4])


def _fermion(version):
    fc = fermionchain.Fermionic_Chain(6, itensor_version=version)
    h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] for i in range(5))
    h = h + 0.4*fc.N[0] + 0.5*fc.N[1]*fc.N[2]
    fc.set_hamiltonian(h)
    return fc, h, (fc.Cdag[1], fc.C[2], fc.N[0], fc.Cdag[3]*fc.C[4])


MODELS = [("spin", _spin), ("fermion", _fermion)]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("name,build", MODELS, ids=[m[0] for m in MODELS])
def test_matrix_element_against_ed(name, build, version):
    _needs(version)
    ch, h, (A, B, X, Y) = build(version)
    ch.maxm, ch.nsweeps = 40, 12
    ch.gs_energy()
    gs = ch.get_gs()
    a, b = A*gs, B*gs
    ged = ch.get_gs(mode="ED")
    c1, c2, c3, s = 0.7, 0.3 + 0.2j, -1.1, 0.5
    O = c1*h*h + c2*Y*X + c3*h + s
    ref = (A*ged).dot(O*(B*ged))
    S = ch._session
    Hm = S.hamiltonian_mpo()
    Xm, Ym = S.build_operator(X.to_terms()), S.build_operator(Y.to_terms())
    got = S.operator_set_matrix_element(
        [(c1, [Hm, Hm]), (c2, [Xm, Ym]), (c3, [Hm])], s,
        a.cpp_handle, b.cpp_handle)
    assert abs(got - ref) < 1e-8*max(1.0, abs(ref))


@pytest.mark.parametrize("version", VERSIONS)
def test_layer_order_and_scalar(version):
    """[X, Y] is Y X, not X Y, and the scalar multiplies <a|b>"""
    _needs(version)
    ch, h, (A, B, X, Y) = _spin(version)
    ch.maxm, ch.nsweeps = 40, 12
    ch.gs_energy()
    gs = ch.get_gs()
    a, b = gs, ch.Sz[1]*gs # Sy Sx Sz = -i/2 Sz^2 on one site: -i/8
    S = ch._session
    Sx1 = S.build_operator(ch.Sx[1].to_terms())
    Sy1 = S.build_operator(ch.Sy[1].to_terms())
    xy = S.operator_set_matrix_element([(1.0, [Sx1, Sy1])], 0.0,
                                       a.cpp_handle, b.cpp_handle)
    yx = S.operator_set_matrix_element([(1.0, [Sy1, Sx1])], 0.0,
                                       a.cpp_handle, b.cpp_handle)
    ref = a.dot((ch.Sy[1]*ch.Sx[1])*b)
    assert abs(xy - ref) < 1e-10
    assert abs(xy - (-0.125j)) < 1e-10
    assert abs(yx - 0.125j) < 1e-10
    ov = S.operator_set_matrix_element([(0.0, [Sx1])], 2.5,
                                       a.cpp_handle, b.cpp_handle)
    assert abs(ov - 2.5*a.dot(b)) < 1e-10
