"""The ED operator builders against the loops they replaced.

The spin operators of pychain (generate_chain), the fermion annihilation
operators of pyfermion (states.destroy_bits), the assembly of a
MultiOperator (multioperator.MO2matrix) and the KPM recursion of
algebra/kpm.py were rewritten for speed on 2026-12-06 to give the same
arrays bit for bit. Each test compares the new builder with the old route,
kept here (or in the module) as the reference, on the stored arrays of the
sparse matrices: indptr, indices, data and dtype.
"""
import numpy as np
import pytest
from scipy.sparse import csc_matrix

from dmrgpy import spinchain, fermionchain, bosonchain, parafermionchain
from dmrgpy import mixedchain, multioperator
from dmrgpy.pychain import chain as pychain
from dmrgpy.pyfermion import states
from dmrgpy.pyfermion.mbfermion import MBFermion
from dmrgpy.algebra import kpm
from dmrgpy.edtk import dynamics as eddynamics


def same_sparse(A, B):
    """Same stored arrays and dtype, not only the same values"""
    A = A.tocsc()
    B = B.tocsc()
    return (A.shape == B.shape and A.dtype == B.dtype
            and np.array_equal(A.indptr, B.indptr)
            and np.array_equal(A.indices, B.indices)
            and np.array_equal(A.data, B.data))


def generate_chain_loop(spins):
    """The loop over the basis states that generate_chain used to be"""
    basis = pychain.generate_basis(spins)
    bdict = pychain.get_dictionary(basis)
    sxs, sys, szs = [], [], []
    for ispin in range(len(spins)):
        szi = pychain.get_szi(spins, basis, ispin)
        smi = pychain.get_smi(spins, basis, ispin, bdict=bdict)
        spi = pychain.get_spi(spins, basis, ispin, bdict=bdict)
        sxs.append((spi + smi)/2.)
        sys.append((spi - smi)/2j)
        szs.append(szi)
    return basis, sxs, sys, szs


@pytest.mark.parametrize("spins", [
    [0.5]*5,                 # spin 1/2
    [1.0]*4,                 # spin 1
    [0.5, 1.0, 1.5, 0.5],    # mixed spins
    [1.5],                   # one site
])
def test_spin_operators_equal_the_loop(spins):
    spins = np.array(spins)
    b0, sx0, sy0, sz0 = generate_chain_loop(spins)
    b1, sx1, sy1, sz1 = pychain.generate_chain(spins)
    assert np.array_equal(np.array(b0).astype(int), np.array(b1).astype(int))
    for ops0, ops1 in ((sx0, sx1), (sy0, sy1), (sz0, sz1)):
        assert len(ops0) == len(ops1)
        for a, b in zip(ops0, ops1):
            assert a.dtype == np.complex128
            assert same_sparse(a, b)


@pytest.mark.parametrize("n", [1, 2, 5, 7])
def test_fermion_destroy_equals_the_loop(n):
    basis = states.generate_basis(n)
    bdict = states.get_dictionary(basis)
    for i in range(n):
        assert same_sparse(states.destroy(basis, bdict, n, i),
                           states.destroy_bits(n, i))


def test_mbfermion_basis_is_built_on_read():
    mb = MBFermion(4)
    assert mb.nMB == 16
    assert mb._basis is None  # not built by the constructor
    ref = states.generate_basis(4)
    assert np.array_equal(np.array(mb.basis), np.array(ref))
    assert mb.basis_dict == states.get_dictionary(ref)


