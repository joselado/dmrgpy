"""The Jordan-Wigner terms of MultiOperator.to_terms() against dense
matrices.

to_terms() writes a fermionic operator as products of the site operators
A, Adag and F that every MPS backend reads (1-based sites, F = 1 - 2n the
string on every site to the left). Read as a dense matrix, the sum of these
products has to be the operator itself: the same matrix as the product of
C and Cdag built with an explicit string in _dense_jw_reference.py, which
shares no code with multioperatortk/jordanwigner.py. A hopping Hamiltonian
read the same way has the many-body spectrum of free fermions, every sum
of single-particle levels. No term list is stored here."""
import itertools

import numpy as np
import pytest

from dmrgpy import fermionchain

from _dense_jw_reference import embed, fermion_ops

N = 6
_A = np.array([[0, 1], [0, 0]], dtype=complex)  # basis (|0>, |1>)
LOCAL = {"A": _A, "Adag": _A.T.conj(), "F": np.diag([1.0, -1.0]).astype(complex)}


def _dense(op, n=N):
    """The dense matrix of op.to_terms(): each term a product of embedded
    site matrices, in the order written"""
    out = np.zeros((2**n, 2**n), dtype=complex)
    for coef, factors in op.to_terms():
        m = coef*np.eye(2**n, dtype=complex)
        for name, site in factors:
            m = m @ embed(LOCAL[name], site - 1, n)
        out = out + m
    return out


@pytest.fixture(scope="module")
def dense_ops():
    C, Cdag, _ = fermion_ops([True]*N)
    return C, Cdag


def test_two_fermion_terms_are_the_dense_operator(dense_ops):
    """Cdag_i C_j on one site, on neighbours and far apart, in both orders:
    the string between i and j and the sign of the order."""
    C, Cdag = dense_ops
    fc = fermionchain.Fermionic_Chain(N)
    for (i, j) in [(0, 0), (0, 1), (1, 0), (0, 3), (3, 0), (2, 5)]:
        got = _dense(fc.Cdag[i]*fc.C[j])
        assert np.max(np.abs(got - Cdag[i] @ C[j])) < 1e-12, (i, j)


def test_four_fermion_term_is_the_dense_operator(dense_ops):
    """Cdag_0 C_2 Cdag_3 C_1: strings that overlap, with two factors on one
    site of a string, and a sign from the order of the four."""
    C, Cdag = dense_ops
    fc = fermionchain.Fermionic_Chain(N)
    got = _dense(fc.Cdag[0]*fc.C[2]*fc.Cdag[3]*fc.C[1])
    ref = Cdag[0] @ C[2] @ Cdag[3] @ C[1]
    assert np.max(np.abs(ref)) > 0.5  # not the zero operator
    assert np.max(np.abs(got - ref)) < 1e-12


def test_dagger_is_the_adjoint(dense_ops):
    """get_dagger() reverses the order of each term and conjugates its
    coefficient: its terms are the adjoint matrix, for a complex hopping
    and a pairing term."""
    C, Cdag = dense_ops
    fc = fermionchain.Fermionic_Chain(N)
    op = (0.3 + 0.7j)*fc.Cdag[1]*fc.C[4] + 0.5*fc.Cdag[0]*fc.Cdag[2]
    ref = (0.3 + 0.7j)*Cdag[1] @ C[4] + 0.5*Cdag[0] @ Cdag[2]
    assert np.max(np.abs(_dense(op) - ref)) < 1e-12
    assert np.max(np.abs(_dense(op.get_dagger()) - ref.conj().T)) < 1e-12


def test_hopping_hamiltonian_has_the_free_fermion_spectrum():
    """H = sum_ij h_ij Cdag_i C_j with a complex hopping and onsite
    energies: the eigenvalues of its dense matrix are the sums of the
    single-particle levels over every set of occupied orbitals."""
    fc = fermionchain.Fermionic_Chain(N)
    h = np.diag([0.3, -0.2, 0.1, 0.4, -0.5, 0.2]).astype(complex)
    for i in range(N - 1):
        h[i, i + 1] = -np.exp(0.4j*(i + 1))
        h[i + 1, i] = np.conj(h[i, i + 1])
    H = sum(h[i, j]*fc.Cdag[i]*fc.C[j] for i in range(N) for j in range(N)
            if h[i, j] != 0)
    eps = np.linalg.eigvalsh(h)
    levels = np.sort([sum(eps[list(s)]) for k in range(N + 1)
                      for s in itertools.combinations(range(N), k)])
    Hd = _dense(H)
    assert np.max(np.abs(Hd - Hd.conj().T)) < 1e-12
    assert np.max(np.abs(np.linalg.eigvalsh(Hd) - levels)) < 1e-10
