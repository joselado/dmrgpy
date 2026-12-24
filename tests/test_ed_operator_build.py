"""The ED operator builders against the loops they replaced.

The fermion annihilation operators of pyfermion (states.destroy_bits) and
the assembly of a MultiOperator (multioperator.MO2matrix) were rewritten
for speed on 2026-12-06 to give the same arrays bit for bit. Each test compares the new builder with the old route,
kept here (or in the module) as the reference, on the stored arrays of the
sparse matrices: indptr, indices, data and dtype.
"""
import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain, multioperator
from dmrgpy.pyfermion import states
from dmrgpy.edtk import dynamics as eddynamics


def same_sparse(A, B):
    """Same stored arrays and dtype, not only the same values"""
    A = A.tocsc()
    B = B.tocsc()
    return (A.shape == B.shape and A.dtype == B.dtype
            and np.array_equal(A.indptr, B.indptr)
            and np.array_equal(A.indices, B.indices)
            and np.array_equal(A.data, B.data))


@pytest.mark.parametrize("n", [5])
def test_fermion_destroy_equals_the_loop(n):
    basis = states.generate_basis(n)
    bdict = states.get_dictionary(basis)
    for i in range(n):
        assert same_sparse(states.destroy(basis, bdict, n, i),
                           states.destroy_bits(n, i))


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


def _spinful():
    fc = fermionchain.Spinful_Fermionic_Chain(3, mode="ED")
    h = 0
    for i in range(2):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(3):
        h = h + 4.0*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5)
    return fc, h


def same_storage(A, B):
    """Same format and the same stored arrays, in the same order"""
    return (A.format == B.format and A.shape == B.shape
            and A.dtype == B.dtype
            and np.array_equal(A.indptr, B.indptr)
            and np.array_equal(A.indices, B.indices)
            and np.array_equal(A.data, B.data))


@pytest.mark.parametrize("build,stored_alike", [(_spinful, True)],
                         ids=["spinful"])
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


def test_vev_without_the_matrix():
    """vev() of an operator reads its terms on the state, with Jordan-Wigner
    strings and local spins of different size; the reference is the product
    of the full-space single-site matrices"""
    rng = np.random.default_rng(3)
    fc, h = _spinful()
    c = fc.C
    sc = spinchain.Spin_Chain(["S=1/2", "S=1", "S=3/2", "S=1/2", "S=1"],
                              mode="ED")
    hs = sum(sc.SS(i, i+1) for i in range(4))
    cases = [(fc, h, [h, 1j*c[0]*fc.Cdag[4] + c[5]*c[1],
                      fc.Cdag[5]*c[0]*fc.Cdag[2]*c[3], fc.Nup[1]*fc.Ndn[2]]),
             (sc, hs, [hs, hs*hs, 1j*sc.Sx[0]*sc.Sy[2] + sc.Sz[4],
                       sc.Sx[0]*sc.Sx[1]*sc.Sx[2]*sc.Sx[3]*sc.Sx[4]])]
    for chain, H, ops in cases:
        chain.set_hamiltonian(H)
        ed = chain.get_ED_obj()
        n = ed.full_dimension()
        v = rng.normal(size=n) + 1j*rng.normal(size=n)
        v = v/np.linalg.norm(v)
        for op in ops:
            ref = np.vdot(v, mo2matrix_reference(op, ed)@v)
            O = chain.toMPO(op, mode="ED")
            # the second reading takes the matrix
            assert ed.vev(O, wf=v) == pytest.approx(ref, abs=1e-12)
            assert ed.vev(O, wf=v) == pytest.approx(ref, abs=1e-12)
