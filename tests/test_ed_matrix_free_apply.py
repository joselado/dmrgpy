"""An ED state is multiplied by a MultiOperator term by term
(multioperator.apply_to_vector) instead of through the assembled matrix,
and MBFermion keeps get_cd/get_density per site. Both are held against
the old constructions: the matrix route, and the matrices formed again on
every call."""
import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain, multioperator
from dmrgpy.edtk.edchain import State


def _matrix_route(MO, wf):
    old = multioperator.matrix_free_apply
    multioperator.matrix_free_apply = False
    try:
        return (MO * wf).v
    finally:
        multioperator.matrix_free_apply = old


def _spin(labels):
    sc = spinchain.Spin_Chain(labels, mode="ED")
    n = len(labels)
    sc.set_hamiltonian(sum(sc.SS(i, i + 1) for i in range(n - 1))
                       + 0.3 * sc.Sz[0] + 0.2 * sc.Sy[1])
    return sc


def _ops_spin(sc):
    Sp = sc.Sx[0] + 1j * sc.Sy[0]
    return [sc.Sz[0] + 0.5, Sp, (sc.Sz[1] + 0.5) * Sp.get_dagger() * Sp,
            sc.SS(0, 3) + 2.0, 0.7 + 0 * sc.Sz[0], sc.Sx[2] * sc.Sy[2]]


def test_spin_half_state_times_operator_matches_the_matrix_route():
    sc = _spin(["S=1/2"] * 6)
    wf = sc.get_gs(mode="ED")
    for MO in _ops_spin(sc):
        assert multioperator.apply_to_vector(MO, wf.MBO, wf.v) is not None
        new = (MO * wf).v
        old = _matrix_route(MO, wf)
        assert new.dtype == np.complex128
        assert np.max(np.abs(new - old)) < 1e-13


def test_spin_one_falls_back_to_the_matrix_route():
    sc = _spin(["S=1"] * 4)
    wf = sc.get_gs(mode="ED")
    MO = sc.Sx[0] * sc.Sx[1] + sc.Sz[2]
    assert multioperator.apply_to_vector(MO, wf.MBO, wf.v) is None
    assert np.array_equal((MO * wf).v, _matrix_route(MO, wf))


def test_fermion_state_times_operator_matches_the_matrix_route():
    fc = fermionchain.Spinful_Fermionic_Chain(3, mode="ED")
    h = 0
    for i in range(2):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger() + sum(2. * fc.Nup[i] * fc.Ndn[i] for i in range(3))
    fc.set_hamiltonian(h)
    wf = fc.get_gs(mode="ED")
    for MO in (fc.Cdagup[0] * fc.Cup[2], fc.Nup[1] - 0.5, fc.Cdagdn[2],
               h, fc.Cdagup[0] * fc.Cdagdn[0] * fc.Cdn[1] * fc.Cup[1]):
        new = (MO * wf).v
        assert np.max(np.abs(new - _matrix_route(MO, wf))) < 1e-13


def test_entropies_match_the_matrix_route():
    sc = _spin(["S=1/2"] * 8)
    wf = sc.get_gs(mode="ED")
    new = [sc.get_pair_entropy(wf, 0, 3), sc.get_site_entropy(wf, 2),
           sc.get_mutual_information(wf, 1, 4)]
    multioperator.matrix_free_apply = False
    try:
        old = [sc.get_pair_entropy(wf, 0, 3), sc.get_site_entropy(wf, 2),
               sc.get_mutual_information(wf, 1, 4)]
    finally:
        multioperator.matrix_free_apply = True
    assert np.max(np.abs(np.array(new) - np.array(old))) < 1e-13


def test_a_sector_keeps_the_matrix_route():
    sc = _spin(["S=1/2"] * 6)
    sc.set_hamiltonian(sum(sc.SS(i, i + 1) for i in range(5)))
    sc.set_conserved_sector(Sz=0)
    wf = sc.get_gs(mode="ED")
    MO = sc.Sz[0] * sc.Sz[1]
    assert np.array_equal((MO * wf).v, _matrix_route(MO, wf))
    with pytest.raises(ValueError):
        (sc.Sx[0] + 1j * sc.Sy[0]) * wf # S+ leaves the sector


def test_fermion_operators_are_kept_and_unchanged():
    fc = fermionchain.Spinful_Fermionic_Chain(3, mode="ED")
    fc.set_hamiltonian(fc.Nup[0])
    ed = fc.get_ED_obj()
    for i in range(6):
        cd = np.conjugate(ed.get_c(i)).T # what get_cd formed every call
        n = cd @ ed.get_c(i)
        assert ed.get_cd(i) is ed.get_cd(i)
        assert ed.get_density(i) is ed.get_density(i)
        assert (ed.get_cd(i) != cd).nnz == 0
        assert (ed.get_density(i) != n).nnz == 0
