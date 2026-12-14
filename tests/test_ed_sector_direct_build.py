"""The ED backend builds every operator directly inside a conserved
sector (edtk/sectorbuild.py), applying each term to the sector's basis
states instead of building the full-space matrix and slicing it.

The checks are physics: on every ED class with a sector (spins 1/2 and 1,
spinless fermions, the interleaved and the native spinful chains, bosons,
the mixed spin-fermion chain) the sector matrices of H and of conserving
operators equal the full-space matrices sliced by hand, the sector ground
energy equals that of the full-space H restricted by hand, and an operator
that changes a fixed charge is refused, in both directions: leaving the
sector from its columns, and entering its rows from outside.
"""
import numpy as np
import pytest

from dmrgpy import bosonchain, fermionchain, mixedchain, spinchain
from dmrgpy.edtk import edchain
from dmrgpy.multioperator import MO2matrix


def heisenberg(n=8, site=2):
    """Sx.Sx+Sy.Sy+Sz.Sz plus a field: no Sx.Sx term conserves Sz alone"""
    sc = spinchain.Spin_Chain([site] * n)
    sc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
              + 0.7 * sc.Sz[i] * sc.Sz[i + 1]
    h = h + 0.3 * sc.Sz[0]
    sc.set_hamiltonian(h)
    ops = [sc.Sz[1] * sc.Sz[3],
           sc.Sx[0] * sc.Sx[2] + sc.Sy[0] * sc.Sy[2],
           sc.Sx[1] * sc.Sy[2] - sc.Sy[1] * sc.Sx[2]] # a spin current
    return sc, h, {"Sz": 2 * sum(sc.Sz)}, ops


def spin_one(n=5):
    """Bilinear-biquadratic spin-1 chain: products of four factors"""
    sc = spinchain.Spin_Chain([3] * n)
    sc.mode = "ED"
    h = 0
    for i in range(n - 1):
        ss = sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
           + sc.Sz[i] * sc.Sz[i + 1]
        h = h + ss + 0.3 * ss * ss
    h = h + 0.2 * sc.Sz[2] * sc.Sz[2]
    sc.set_hamiltonian(h)
    ops = [sc.Sz[0] * sc.Sz[4], sc.Sx[1] * sc.Sx[2] + sc.Sy[1] * sc.Sy[2]]
    return sc, h, {"Sz": 2 * sum(sc.Sz)}, ops


def spinless(n=8):
    fc = fermionchain.Fermionic_Chain(n)
    fc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
        h = h + 1.5 * fc.N[i] * fc.N[i + 1]
    h = h + 0.4 * fc.Cdag[0] * fc.C[3] + 0.4 * fc.Cdag[3] * fc.C[0]
    fc.set_hamiltonian(h)
    ops = [fc.Cdag[1] * fc.C[5], fc.N[2] * fc.N[6]] # the first not Hermitian
    return fc, h, {"Nf": sum(fc.N)}, ops


def hubbard_interleaved(n=4):
    fc = fermionchain.Spinful_Fermionic_Chain(n)
    fc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 3.0 * fc.Nup[i] * fc.Ndn[i]
    fc.set_hamiltonian(h)
    charges = {"Nf": sum(fc.Ntot), "Sz": sum(fc.Nup) + (-1) * sum(fc.Ndn)}
    ops = [fc.Cdagup[0] * fc.Cdagdn[1] * fc.Cdn[2] * fc.Cup[3],
           fc.Nup[1] * fc.Ndn[2]]
    return fc, h, charges, ops


def hubbard_native(n=4):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n)
    fc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 3.0 * fc.Nup[i] * fc.Ndn[i]
    fc.set_hamiltonian(h)
    charges = {"Nf": sum(fc.Ntot), "Sz": sum(fc.Nup) + (-1) * sum(fc.Ndn)}
    ops = [fc.Cdagup[0] * fc.Cdn[0] * fc.Cdagdn[2] * fc.Cup[2], fc.Ntot[1]]
    return fc, h, charges, ops


def bosons(n=4):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[3] * n)
    bc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + bc.Adag[i] * bc.A[i + 1] + bc.Adag[i + 1] * bc.A[i]
    for i in range(n):
        h = h + 0.5 * bc.N[i] * bc.N[i]
    bc.set_hamiltonian(h)
    ops = [bc.Adag[0] * bc.A[2], bc.N[1] * bc.N[3]]
    return bc, h, {"Nb": sum(bc.N)}, ops


def kondo_mixed():
    """A spin 1/2 between two spinful fermion locations, with a hopping
    across it"""
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"], mode="ED")
    hop = 0.6 * (mc.Cdagup[0] * mc.Cup[2] + mc.Cdagdn[0] * mc.Cdn[2])
    h = 0.9 * mc.SS(0, 1) + 0.5 * mc.SS(1, 2) + hop + hop.get_dagger() \
        + 0.2 * mc.Ntot[0] + 0.1 * mc.Sz[1]
    mc.set_hamiltonian(h)
    charges = mc.get_sector_charge_operators()
    ops = [mc.SS(0, 1), mc.Cdagup[0] * mc.Cup[2]]
    return mc, h, charges, ops


CASES = [
    pytest.param(heisenberg, dict(Sz=0), id="spin-half"),
    pytest.param(heisenberg, dict(Sz=2), id="spin-half-Sz2"),
    pytest.param(spin_one, dict(Sz=2), id="spin-one"),
    pytest.param(spinless, dict(Nf=3), id="spinless"),
    pytest.param(hubbard_interleaved, dict(Nf=4, Sz=0), id="hubbard"),
    pytest.param(hubbard_native, dict(Nf=3, Sz=1), id="hubbard-native"),
    pytest.param(bosons, dict(Nb=3), id="bosons"),
    pytest.param(kondo_mixed, dict(Nf=2, Sz=1), id="mixed"),
]


def _sector(make, sector, direct, monkeypatch):
    """A fresh chain of the model in the sector, built by one route"""
    monkeypatch.setattr(edchain, "direct_sector_build", direct)
    chain, h, charges, ops = make()
    chain.set_conserved_sector(**sector)
    ed = chain.get_ED_obj()
    mats = [ed.get_hamiltonian()] + [ed.get_operator(o) for o in ops]
    return chain, h, charges, ops, mats


@pytest.mark.parametrize("make,sector", CASES)
def test_direct_sector_matrices_equal_the_sliced_ones(make, sector,
                                                      monkeypatch):
    """H and the conserving operators, entry by entry, against the
    full-space matrices sliced by the charges, and the sector ground energy
    against the full-space H restricted by hand"""
    chain, h, charges, ops, new = _sector(make, sector, True, monkeypatch)
    _, _, _, _, old = _sector(make, sector, False, monkeypatch)
    # an independent reference: full-space matrices from the single-site
    # operators, restricted by the diagonals of the charges
    ed = chain.get_ED_obj()
    sel = None
    for k, q in charges.items():
        if k not in sector: continue
        d = np.real(MO2matrix(q, ed).diagonal())
        s = np.abs(d - sector[k]) < 1e-9
        sel = s if sel is None else sel & s
    sel = np.flatnonzero(sel)
    for A, B, mo in zip(new, old, [h] + ops):
        ref = MO2matrix(mo, ed).tocsr()[sel][:, sel].toarray()
        scale = max(np.max(np.abs(ref)), 1.0)
        assert A.shape == (len(sel), len(sel))
        assert np.max(np.abs(A.toarray() - ref)) < 1e-12 * scale
        assert np.max(np.abs(A.toarray() - B.toarray())) < 1e-12 * scale
    e_ref = np.linalg.eigvalsh(
        MO2matrix(h, ed).tocsr()[sel][:, sel].toarray())[0]
    assert chain.gs_energy(mode="ED") == pytest.approx(e_ref, abs=1e-9)


def _refused(make, sector, op, monkeypatch, direct=True):
    monkeypatch.setattr(edchain, "direct_sector_build", direct)
    chain = make()[0]
    chain.set_conserved_sector(**sector)
    with pytest.raises(ValueError):
        chain.get_ED_obj().get_operator(op(chain))


@pytest.mark.parametrize("direct", [True, False])
def test_an_operator_leaving_the_sector_is_refused(direct, monkeypatch):
    """Sx[i]*Sx[j] alone changes Sz by 2; its sum with Sy[i]*Sy[j] does not"""
    _refused(heisenberg, dict(Sz=0), lambda c: c.Sx[0] * c.Sx[1],
             monkeypatch, direct)
    _refused(bosons, dict(Nb=2), lambda c: c.A[1], monkeypatch, direct)
    monkeypatch.setattr(edchain, "direct_sector_build", direct)
    sc = heisenberg()[0]
    sc.set_conserved_sector(Sz=0)
    op = sc.Sx[0] * sc.Sx[1] + sc.Sy[0] * sc.Sy[1] # (S+S- + S-S+)/2
    A = sc.get_ED_obj().get_operator(op).toarray()
    # in Sz=0 it only swaps the two spins: Hermitian, eigenvalues 0, +-1/2
    assert np.allclose(A, A.conj().T, atol=1e-14)
    assert set(np.round(np.linalg.eigvalsh(A), 12)) == {-0.5, 0.0, 0.5}


def test_the_refusal_is_relative_to_the_size_of_the_terms(monkeypatch):
    """The dust that Sx.Sx + Sy.Sy leaves where the two cancel is relative
    to the size of the terms: at a coupling of 1e8 it is accepted in the
    polarized sector, where the operator is zero, and a charge-changing
    operator is refused however small it is"""
    monkeypatch.setattr(edchain, "direct_sector_build", True)
    sc = heisenberg(4)[0]
    sc.set_conserved_sector(Sz=4)
    J = 1e8
    op = J*(0.3*sc.Sx[0]*sc.Sx[1] + (0.1*3)*sc.Sy[0]*sc.Sy[1])
    A = sc.get_ED_obj().get_operator(op)
    assert np.max(np.abs(A.toarray()), initial=0.) < 1e-6*J
    _refused(spinless, dict(Nf=2), lambda c: 1e-11*c.C[1], monkeypatch)


@pytest.mark.parametrize("direct", [True, False])
def test_an_operator_entering_the_sector_is_refused(direct, monkeypatch):
    """C annihilates every state of Nf=0, and S+ = Sx + i Sy every state of
    the fully polarized sector, so their columns stay inside; they map
    other sectors into it, which the adjoint pass sees"""
    _refused(spinless, dict(Nf=0), lambda c: c.C[2], monkeypatch, direct)
    _refused(heisenberg, dict(Sz=8), lambda c: c.Sx[3] + 1j * c.Sy[3],
             monkeypatch, direct)


def test_a_hamiltonian_that_changes_the_charge_is_refused(monkeypatch):
    """A pairing term on the fermion route of get_hamiltonian"""
    monkeypatch.setattr(edchain, "direct_sector_build", True)
    fc = fermionchain.Fermionic_Chain(4)
    fc.mode = "ED"
    h = 0
    for i in range(3):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
    h = h + 0.3 * (fc.C[0] * fc.C[1] + fc.Cdag[1] * fc.Cdag[0])
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=2)
    with pytest.raises(ValueError):
        fc.gs_energy(mode="ED")
