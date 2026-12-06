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


def mo2matrix_reference(MO, obj):
    """MO2matrix as it was: every product started from c*Id"""
    out = 0.0*obj.get_identity()
    for iop in multioperator._filter_small(MO.op):
        otmp = iop[0]*obj.get_identity()
        for i in range(len(iop)-1):
            term = iop[i+1]
            otmp = otmp@obj.get_operator(term[0], term[1])
        out = out + otmp
    return out


def _heisenberg(sc, n):
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
              + 0.7*sc.Sz[i]*sc.Sz[i+1]
    return h + 0.3*sc.Sz[0] + 0.2*sc.Sx[n-1] + 0.1


def _spin(labels):
    sc = spinchain.Spin_Chain(labels, mode="ED")
    return sc, _heisenberg(sc, len(labels))


def _mixed():
    labels = ["1/2", "F", "1", "F"]
    mc = mixedchain.Mixed_Spin_Fermion_Chain(labels, itensor_version="python")
    return mc, _heisenberg(mc, len(labels))


def _spinless():
    fc = fermionchain.Fermionic_Chain(5, mode="ED")
    h = 0
    for i in range(4):
        h = h + fc.Cdag[i]*fc.C[i+1] + 0.5*fc.N[i]*fc.N[i+1]
    h = h + h.get_dagger() + 0.3*fc.N[0] - 0.2
    return fc, h


def _spinful():
    fc = fermionchain.Spinful_Fermionic_Chain(3, mode="ED")
    h = 0
    for i in range(2):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(3):
        h = h + 4.0*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5)
    return fc, h


def _boson():
    bc = bosonchain.Bosonic_Chain(3, maxnb=[4]*3)
    h = 0
    for i in range(2):
        h = h + bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i]
    for i in range(3):
        h = h + 0.3*bc.N[i]*bc.N[i] + 0.5*(bc.A[i] + bc.Adag[i])
    return bc, h


def _parafermion():
    pf = parafermionchain.Parafermionic_Chain(4)
    h = 0
    for i in range(3):
        h = h + pf.Chi[i]*pf.Chid[i+1]
    return pf, h + h.get_dagger()


def same_storage(A, B):
    """Same format and the same stored arrays, in the same order"""
    return (A.format == B.format and A.shape == B.shape
            and A.dtype == B.dtype
            and np.array_equal(A.indptr, B.indptr)
            and np.array_equal(A.indices, B.indices)
            and np.array_equal(A.data, B.data))


@pytest.mark.parametrize("build,stored_alike", [
    (lambda: _spin(["S=1/2"]*6), True),
    (lambda: _spin(["S=1"]*4), False),
    (lambda: _spin(["S=1/2", "S=1", "S=3/2", "S=1/2"]), False),
    (_mixed, True), (_spinless, True), (_spinful, True), (_boson, True),
    (_parafermion, True),
], ids=["spin12", "spin1", "mixedspins", "spinfermion", "spinless",
        "spinful", "boson", "parafermion"])
def test_mo2matrix_equals_the_identity_route(build, stored_alike):
    """Every entry is the same number, and on most chains the matrix is
    stored exactly as before. On spin-1 and mixed-spin chains the old
    route inherited the order of each row from a sparse product, which
    reversed it, so there only the values are compared: the order moves a
    product with a vector by rounding"""
    chain, h = build()
    chain.set_hamiltonian(h)
    ed = chain.get_ED_obj()
    ref = mo2matrix_reference(h, ed)
    new = multioperator.MO2matrix(h, ed)
    if stored_alike:
        assert same_storage(ref, new)
    ref = ref.tocsr(copy=True)
    new = new.tocsr(copy=True)
    ref.sum_duplicates()  # sorted storage, same values
    new.sum_duplicates()
    assert same_sparse(ref, new)


def test_kpm_moments_equal_the_old_recursion():
    """2.*(m@a) against the old (2.*m)@a, scaling by 2 being exact"""
    rng = np.random.default_rng(1)
    sc, h = _spin(["S=1/2"]*6)
    sc.set_hamiltonian(h)
    m = csc_matrix(sc.get_ED_obj().get_hamiltonian()/10., dtype=np.complex128)
    vi = rng.normal(size=m.shape[0]) + 1j*rng.normal(size=m.shape[0])
    vj = rng.normal(size=m.shape[0]) + 1j*rng.normal(size=m.shape[0])
    vi, vj = vi/np.linalg.norm(vi), vj/np.linalg.norm(vj)
    n = 40
    ref = np.zeros(n, dtype=np.complex128)
    am, a = vi.copy(), m@vi
    ref[0], ref[1] = np.conjugate(vj)@vi, np.conjugate(vj)@a
    for ii in range(2, n):
        ap = 2.*m@a - am  # the old spelling, (2.*m)@a
        ref[ii] = np.conjugate(vj)@ap
        am, a = a.copy(), ap.copy()
    assert np.array_equal(ref, kpm.get_moments_vivj_python(m, vi, vj, n=n))


def test_kpm_emax_is_the_top_level():
    """The KPM window asks the deflated solver for the top level only
    (n=1); it has to be the top of the spectrum, here the (N+1)-fold
    ferromagnetic multiplet at (N-1)/4 of the Heisenberg chain, on the
    ARPACK path (dimension 4096)"""
    n = 12
    sc = spinchain.Spin_Chain(["S=1/2"]*n, mode="ED")
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    e0 = sc.gs_energy(mode="ED")
    ed = sc.get_ED_obj()
    from scipy.sparse import identity
    h = ed.get_hamiltonian()
    m = h - e0*identity(h.shape[0])
    emax = eddynamics.get_kpm_emax(None, m, e0)
    assert emax == pytest.approx((n-1)/4. - e0, abs=1e-9)
