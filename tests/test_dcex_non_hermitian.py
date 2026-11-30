"""submode="EX" on a non-Hermitian H: with the whole Fock space as its
basis the EX sum is exact, so it equals the Lehmann sum of the house
convention of the non-Hermitian CVM, <GS|A (z-H)^-1 B|GS> with <GS| the
conjugate of the right ground state and (z-H)^-1 = sum_n |R_n><L_n|/(z-E_n).
Before, dcex.py diagonalized the projected H with eigh and took <n| as the
bra of B|GS>, 0.88 off against a peak of 0.91 on the 6-site
non-reciprocal chain (docs/nh_eigensolver_plan/ex_non_hermitian.out).
"""
import numpy as np
import pytest
import scipy.linalg as dlg

from dmrgpy.algebra import algebra

from test_block_davidson import nonreciprocal_chain, dense


def _exact(ch, h, A, B, es, delta):
    M = dense(ch, h)
    w, VL, VR = dlg.eig(M, left=True, right=True)
    k0 = algebra.eigen_order(w)[0]
    r0 = VR[:, k0] / np.linalg.norm(VR[:, k0])
    ed = ch.get_ED_obj()
    def mat(op):
        m = ed.MO2matrix(op)
        return m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    Lb = VL.conj().T
    Lb = Lb / np.diag(Lb @ VR)[:, None]
    a = (r0.conj() @ mat(A)) @ VR
    b = Lb @ (mat(B) @ r0)
    def G(d): return np.array([np.sum(a * b / (x + w[k0] + 1j * d - w)) for x in es])
    return 1j * (G(delta) - G(-delta)) / (2 * np.pi)


@pytest.mark.parametrize("pair", [(2, 2), (1, 2)])
def test_ex_with_the_whole_space_is_exact(pair):
    """4 sites, nex=16, the dimension of the Fock space; (1,2) is not an
    adjoint pair. Measured 1e-13 on 6 sites."""
    i, j = pair
    es = np.linspace(-1., 8., 120)
    delta = 0.2
    ch, h = nonreciprocal_chain(4)
    ch.mode = "ED"
    ch.set_hamiltonian(h)
    A, B = ch.C[i], ch.Cdag[j]
    ref = _exact(ch, h, A, B, es, delta)
    x, y = ch.get_dynamical_correlator(submode="EX", name=(A, B), es=es,
            delta=delta, nex=16)
    assert np.abs(ref).max() > 0.1
    assert np.abs(y - ref).max() < 1e-10
