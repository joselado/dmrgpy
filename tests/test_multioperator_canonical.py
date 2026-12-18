"""Canonical form for MultiOperator (multioperatortk/canonical.py).

Two things are pinned here. First, that the rewrite is exact: putting an
operator in canonical form must not change the matrix it builds on the ED
backend, for every statistics dmrgpy supports, including the fermionic
signs that reordering two factors across sites picks up. Second, that the
Hermiticity proof is one-sided in the direction it claims -- a True is a
proof, a False only means not proven -- and in particular that it proves
the Heisenberg Hamiltonian, which is the case the sympy round trip this
replaced got wrong (it reported False for Sx[i]Sx[j]+Sy[i]Sy[j]+Sz[i]Sz[j]
and took 0.834 s at n=20 to do it, which is why mpsalgebra.exponential and
infinitechain.set_hamiltonian both carried a comment about not using it).
"""

import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain, bosonchain, parafermionchain
from dmrgpy.multioperator import MO2matrix
from dmrgpy.multioperatortk import canonical


def _spin_operators():
    sc = spinchain.Spin_Chain(["1/2"]*4)
    ops = {
            "heisenberg bond": sc.SS(0,1),
            "reversed product": sc.Sx[1]*sc.Sx[0],
            "three sites out of order": sc.Sz[2]*sc.Sx[0]*sc.Sy[1],
            "same site twice": sc.Sx[0]*sc.Sx[0],
            "full chain": sum([sc.SS(i,i+1) for i in range(3)],0),
            }
    return sc,ops


def _spinless_fermion_operators():
    fc = fermionchain.Fermionic_Chain(4)
    fc.set_hamiltonian(sum([fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i]
                            for i in range(3)],0))
    ops = {
            "hopping out of order": fc.Cdag[2]*fc.C[0],
            "reversed hopping": fc.C[0]*fc.Cdag[2],
            "four fermions": fc.Cdag[3]*fc.Cdag[1]*fc.C[2]*fc.C[0],
            "density times hopping": fc.N[2]*fc.Cdag[0]*fc.C[1],
            "occupation on one site": fc.Cdag[0]*fc.C[0],
            "anticommutator": fc.C[0]*fc.C[2]+fc.C[2]*fc.C[0],
            }
    return fc,ops


def _spinful_fermion_operators():
    fs = fermionchain.Spinful_Fermionic_Chain(3)
    fs.set_hamiltonian(sum([fs.Cdagup[i]*fs.Cup[i+1]+fs.Cdagup[i+1]*fs.Cup[i]
                            for i in range(2)],0))
    ops = {
            "up hopping out of order": fs.Cdagup[1]*fs.Cup[0],
            "down hopping and density": fs.Cdagdn[2]*fs.Cdn[0]*fs.Nup[1],
            }
    return fs,ops


def _boson_operators():
    bc = bosonchain.Bosonic_Chain(3,maxnb=[3,3,3])
    bc.set_hamiltonian(sum([bc.Adag[i]*bc.A[i+1]+bc.Adag[i+1]*bc.A[i]
                            for i in range(2)],0))
    ops = {
            "hopping out of order": bc.Adag[2]*bc.A[0],
            "density times hopping": bc.N[1]*bc.Adag[0]*bc.A[2],
            "occupation projector": bc.D[1][1]*bc.Adag[0],
            }
    return bc,ops


_BUILDERS = {
        "spin": _spin_operators,
        "spinless fermion": _spinless_fermion_operators,
        "spinful fermion": _spinful_fermion_operators,
        "boson": _boson_operators,
        }


@pytest.mark.parametrize("statistics",sorted(_BUILDERS))
def test_canonical_form_is_the_same_operator(statistics):
    """The rewrite sorts factors by site and signs the fermionic
    exchanges, so the matrix it builds has to be unchanged."""
    chain,ops = _BUILDERS[statistics]()
    obj = chain.get_ED_obj()
    for (label,op) in ops.items():
        m0 = np.array(MO2matrix(op,obj))
        m1 = np.array(MO2matrix(op.simplify(),obj))
        assert np.max(np.abs(m0-m1))<1e-10, label


def test_heisenberg_hamiltonian_is_proven_hermitian():
    """The case the sympy round trip got wrong, on every chain length,
    and the fermionic and bosonic analogues of it."""
    for n in (4,10,20):
        sc = spinchain.Spin_Chain(["1/2"]*n)
        h = sum([sc.SS(i,i+1) for i in range(n-1)],0)
        assert h.is_hermitian()
        assert (h + 0.3*sum([sc.Sz[i] for i in range(n)],0)).is_hermitian()
    fc = fermionchain.Fermionic_Chain(4)
    assert (fc.Cdag[0]*fc.C[1]+fc.Cdag[1]*fc.C[0]).is_hermitian()
    assert (fc.N[0]*fc.N[1]).is_hermitian()
    bc = bosonchain.Bosonic_Chain(3,maxnb=[3,3,3])
    assert (bc.Adag[0]*bc.A[1]+bc.Adag[1]*bc.A[0]).is_hermitian()


def test_a_non_hermitian_operator_is_not_proven_hermitian():
    sc = spinchain.Spin_Chain(["1/2"]*4)
    assert not (1j*sc.Sx[0]).is_hermitian()
    assert (1j*sc.Sx[0]).is_antihermitian()
    fc = fermionchain.Fermionic_Chain(4)
    assert not (fc.Cdag[0]*fc.C[1]).is_hermitian()
    assert not (fc.Cdag[0]*fc.C[1]+1j*fc.Cdag[1]*fc.C[0]).is_hermitian()


def test_the_proof_is_one_sided_and_the_chain_falls_back():
    """Sx Sx Sy is (1/4)Sy on a spin-1/2 site, so it is Hermitian, but
    saying so needs the local Hilbert space and not just the names. The
    symbolic test is allowed to miss it; Many_Body_Chain.is_hermitian,
    which probes numerically when the proof does not land, is not."""
    sc = spinchain.Spin_Chain(["1/2"]*4)
    op = sc.Sx[0]*sc.Sx[0]*sc.Sy[0]
    assert not op.is_hermitian() # not proven, which is allowed
    assert sc.is_hermitian(op) # the numerical probe sees through it
    # and the chain-level check still rejects a genuinely non-Hermitian one
    assert not sc.is_hermitian(1j*sc.Sx[0])


def test_an_unknown_name_is_never_reordered_or_proven():
    """Parafermionic operators reorder with a Z_n phase rather than a
    sign, so the canonical form leaves them exactly as written, and a
    term built out of them is never proven Hermitian."""
    pf = parafermionchain.Parafermionic_Chain(4,Z=3)
    h = pf.Sig[0]*pf.Sigd[1] + pf.Sig[1]*pf.Sigd[0]
    assert not h.is_hermitian()
    assert canonical.parity("Sig") is None
    # left spelled the way it was built, no reordering behind the caller
    terms = [tuple((o[0],o[1]) for o in t[1:]) for t in h.simplify().op]
    assert (("Sig",0),("SigDag",1)) in terms
    assert (("Sig",1),("SigDag",0)) in terms


def test_a_term_mixing_c_and_a_names_is_left_as_written():
    """C_j = F_0...F_{j-1} A_j, so A_i anticommutes with C_j for j>i and
    commutes with it for j<i: not a grading, so a term naming both is
    never reordered, while a term in either representation alone still
    is (the A-type names are even among themselves, and are the boson
    ladder operators on a bosonic chain)."""
    fc = fermionchain.Fermionic_Chain(4)
    term = (fc.Cdag[3]*fc.Adag[0]).simplify().op[0]
    assert [(o[0],o[1]) for o in term[1:]]==[("Cdag",3),("Adag",0)]
    assert term[0]==pytest.approx(1.0)
    # so an exactly zero mixed commutator is not proven zero, the safe way
    assert not (fc.C[0]*fc.A[1]-fc.A[1]*fc.C[0]).is_zero()
    term = (fc.Adag[3]*fc.A[0]).simplify().op[0]
    assert [(o[0],o[1]) for o in term[1:]]==[("A",0),("Adag",3)]
    assert term[0]==pytest.approx(1.0)
    term = (fc.Cdag[3]*fc.C[0]).simplify().op[0]
    assert [(o[0],o[1]) for o in term[1:]]==[("C",0),("Cdag",3)]
    assert term[0]==pytest.approx(-1.0)


@pytest.mark.parametrize("itensor_version",[2])
def test_ground_state_energy_is_unchanged(itensor_version):
    """The canonical form sits on the path every gs_energy() takes (the
    Hermiticity gate), so the energies it gates have to be untouched."""
    n = 6
    sc = spinchain.Spin_Chain(["1/2"]*n,itensor_version=itensor_version)
    h = sum([sc.SS(i,i+1) for i in range(n-1)],0)
    sc.set_hamiltonian(h)
    assert sc.gs_energy(mode="DMRG")==pytest.approx(sc.gs_energy(mode="ED"),
            abs=1e-6)


def test_hubbard_u_term_is_proven_hermitian():
    """Nup[i]*Ndn[i] and its dagger differ only in the order of two
    factors sharing a site, so sorting by site alone left the Hubbard U
    term, and with it the whole native-spinful Hubbard Hamiltonian,
    unproven while its hopping part was proven. Both factors are
    diagonal, hence commuting, so the canonical form orders them too."""
    fs = fermionchain.Spinful_Fermionic_Chain_Native(3)
    assert (fs.Nup[0]*fs.Ndn[0]).is_hermitian()
    h = 0
    for i in range(2): h = h + fs.Cdagup[i]*fs.Cup[i+1] + fs.Cdagup[i+1]*fs.Cup[i]
    for i in range(3): h = h + 2.0*fs.Nup[i]*fs.Ndn[i]
    assert h.is_hermitian()
    # and the reordering really is an identity, not a convenience
    fs.set_hamiltonian(h)
    obj = fs.get_ED_obj()
    m0 = np.array(MO2matrix(fs.Nup[0]*fs.Ndn[0],obj))
    m1 = np.array(MO2matrix(fs.Ndn[0]*fs.Nup[0],obj))
    assert np.max(np.abs(m0-m1))<1e-12


def test_non_diagonal_same_site_factors_keep_their_order():
    """Sx[i] and Sz[i] are both even and do not commute, so a general
    same-site sort would be wrong: only diagonal factors are ordered."""
    sc = spinchain.Spin_Chain(["1/2"]*4)
    term = (sc.Sx[0]*sc.Sz[0]).simplify().op[0]
    assert [(o[0],o[1]) for o in term[1:]]==[("Sx",0),("Sz",0)]
    assert not (sc.Sx[0]*sc.Sz[0]-sc.Sz[0]*sc.Sx[0]).is_zero()
    assert not canonical.is_diagonal("Sx")


def test_an_unknown_name_is_never_its_own_adjoint():
    """get_dagger() leaves a name it does not recognize alone, so such
    an operator cancels against its own "dagger". is_zero() is a
    statement about the operator it is handed and says so correctly;
    the adjoint questions have to refuse, which is what
    distribution.dynamical_correlator_positive_defined asks."""
    from dmrgpy import multioperator as mo
    A = mo.obj2MO([["Foo",0]])
    assert (A-A.get_dagger()).is_zero() # is_zero is answering literally
    assert not A.is_hermitian()
    assert not canonical.is_dagger_pair(A,A)
    # while a genuine adjoint pair is recognized
    fc = fermionchain.Fermionic_Chain(4)
    assert canonical.is_dagger_pair(fc.Cdag[1]*fc.C[2],fc.Cdag[2]*fc.C[1])
    assert not canonical.is_dagger_pair(fc.Cdag[1]*fc.C[2],fc.Cdag[1]*fc.C[2])


def _dense(chain, h):
    chain.set_hamiltonian(h)
    m = chain.get_ED_obj().MO2matrix(h)
    return np.array(m.todense()) if hasattr(m, "todense") else np.array(m)


def test_complex_symmetry_proof_agrees_with_the_dense_transpose():
    """is_complex_symmetric() proves H^T = H in the site basis, the
    property that makes conj(psir) the exact left eigenvector of a
    non-Hermitian H (nhlevels._left_state). A True must be a dense
    H^T = H, on spins (Sy imaginary) and on fermions (the reordering
    signs of the transpose); every case here is decided, so a False is
    also a dense H^T != H."""
    sc = spinchain.Spin_Chain(["1/2"]*5)
    xx = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] for i in range(4))
    fc = fermionchain.Fermionic_Chain(5)
    hop = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] for i in range(4))
    cases = [
        (sc, xx + sum(0.3j*(-1)**i*sc.Sz[i] for i in range(5)), True),
        (sc, xx + 0.3j*sc.Sx[0], True),
        (sc, xx + 0.3j*sc.Sy[0], False),
        (sc, xx + 0.4j*(sc.Sx[0]*sc.Sy[1] - sc.Sy[0]*sc.Sx[1]), False),
        (fc, hop + 0.3j*(fc.C[0]*fc.C[1] + fc.Cdag[1]*fc.Cdag[0])
             + 0.2j*fc.N[0]*fc.N[1], True),
        (fc, sum(1.2*fc.Cdag[i]*fc.C[i+1] + 0.8*fc.Cdag[i+1]*fc.C[i]
                 for i in range(4)), False),
        (fc, sum(np.exp(0.3j)*fc.Cdag[i]*fc.C[i+1]
                 + np.exp(-0.3j)*fc.Cdag[i+1]*fc.C[i] for i in range(4)), False),
        (fc, hop + 0.3*fc.C[0]*fc.C[1], False),
    ]
    for chain, h, expected in cases:
        m = _dense(chain, h)
        assert canonical.is_complex_symmetric(h) == expected
        assert (np.abs(m.T - m).max() < 1e-12) == expected
