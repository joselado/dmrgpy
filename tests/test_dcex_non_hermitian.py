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


@pytest.mark.parametrize("pair", [(2, 2), (0, 2)])
def test_ex_with_the_whole_space_is_exact(pair):
    """4 sites, nex=16, the dimension of the Fock space; (0,2) is not an
    adjoint pair and not a mirror pair either (reflection maps this H to
    its adjoint). The ground energy is complex, so a real reference energy
    fails. Measured 1e-13 on 6 sites."""
    i, j = pair
    es = np.linspace(-1., 8., 120)
    delta = 0.2
    ch, h = nonreciprocal_chain(4)
    ch.mode = "ED"
    ch.set_hamiltonian(h)
    A, B = ch.C[i], ch.Cdag[j]
    ref = _exact(ch, h, A, B, es, delta)
    w = dlg.eigvals(dense(ch, h))
    assert abs(w[algebra.eigen_order(w)[0]].imag) > 0.1
    x, y = ch.get_dynamical_correlator(submode="EX", name=(A, B), es=es,
            delta=delta, nex=16)
    assert np.abs(ref).max() > 0.1
    assert np.abs(y - ref).max() < 1e-10


def test_ex_on_a_truncated_basis_keeps_the_true_residues():
    """nex of 5 to 9 of 16 states on ED, at the first cut between two
    levels: the EX sum is the exact sum over the nex lowest levels with
    their true left states, so only the dropped poles
    are missing. The left vectors of the projected problem, used on MPS,
    change the kept residues for a non-normal H (0.16 against 9.5e-3 on 6
    sites with nex=20)."""
    es = np.linspace(-1., 8., 120)
    delta = 0.2
    ch, h = nonreciprocal_chain(4)
    ch.mode = "ED"
    ch.set_hamiltonian(h)
    A, B = ch.C[0], ch.Cdag[2]
    M = dense(ch, h)
    w, VL, VR = dlg.eig(M, left=True, right=True)
    o = algebra.eigen_order(w)
    k0 = o[0]
    r0 = VR[:, k0] / np.linalg.norm(VR[:, k0])
    ed = ch.get_ED_obj()
    def mat(op):
        m = ed.MO2matrix(op)
        return m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    Lb = VL.conj().T
    Lb = Lb / np.diag(Lb @ VR)[:, None]
    a = (r0.conj() @ mat(A)) @ VR
    b = Lb @ (mat(B) @ r0)
    nex = next(k for k in range(5, 10) if abs(w[o[k - 1]] - w[o[k]]) > 1e-6)
    low = o[:nex]
    def G(d): return np.array([np.sum(a[low] * b[low] / (x + w[k0] + 1j * d - w[low])) for x in es])
    ref6 = 1j * (G(delta) - G(-delta)) / (2 * np.pi)
    ref = _exact(ch, h, A, B, es, delta)
    x, y = ch.get_dynamical_correlator(submode="EX", name=(A, B), es=es,
            delta=delta, nex=nex)
    assert np.abs(ref6 - ref).max() > 1e-3 # the truncation matters here
    assert np.abs(y - ref6).max() < 1e-10


def test_mps_basis_that_misses_the_weight_warns():
    """On MPS the bra of B|GS> is the left vector of the projected problem,
    whose residue carries the coupling to the rest of the space: a basis
    of nex=4 on 4 sites holds 0.28 of the weight of B|GS> (measured), and
    the call says so."""
    es = np.linspace(-1., 8., 60)
    ch, h = nonreciprocal_chain(4)
    ch.setup_python()
    ch.maxm = 64
    ch.set_hamiltonian(h)
    with pytest.warns(RuntimeWarning, match="weight of B"):
        ch.get_dynamical_correlator(submode="EX", name=(ch.C[0], ch.Cdag[2]),
                es=es, delta=0.2, nex=4)
