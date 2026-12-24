"""The ED full diagonalization block by block (edtk/eigenblocks.py) gives
the spectrum and the Lehmann sums of the dense eigh, on Hamiltonians whose
blocks come from Sz, from Nf and Sz together, from a parity only, and on
one that is a single block."""
import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain
from dmrgpy.edtk import eigenblocks


def _heisenberg(n, bz=0.0, bx=0.0, spin=2, e_aniso=0.0):
    sc = spinchain.Spin_Chain([spin]*n)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + bz*sc.Sz[i] + bx*sc.Sx[i]
        h = h + e_aniso*(sc.Sx[i]*sc.Sx[i] - sc.Sy[i]*sc.Sy[i])
    sc.set_hamiltonian(h)
    return sc


def _hubbard(n, U=2.0):
    fc = fermionchain.Spinful_Fermionic_Chain(n)
    h = 0
    for i in range(n-1):
        h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
    h = h + h.get_dagger()
    for i in range(n):
        h = h + U*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5) + 0.1*i*fc.Ntot[i]
    fc.set_hamiltonian(h)
    return fc


def _both(chain, fun):
    """fun() with the block route and with the dense route, each on a
    freshly built ED object"""
    out = []
    for use in (True, False):
        eigenblocks.use_blocks = use
        try:
            chain.has_ED_obj = False
            out.append(fun())
        finally:
            eigenblocks.use_blocks = True
    return out


@pytest.mark.parametrize("make,nblocks", [
    (lambda: _heisenberg(7), 8), # Sz, odd chain: ground level in two blocks
    (lambda: _heisenberg(4, spin=3, e_aniso=0.3, bz=0.1), 2), # Sz parity only
    (lambda: _hubbard(3), 16), # Nf and Sz
])
def test_spectrum_and_vectors(make, nblocks):
    chain = make()
    ed = chain.get_ED_obj()
    h = ed.get_hamiltonian().toarray()
    be = eigenblocks.of_ed(ed)
    assert be is not None and len(be.blocks) == nblocks
    emu, vs = ed.get_diagonalized_hamiltonian()
    assert np.allclose(emu, np.linalg.eigvalsh(h), atol=1e-12)
    assert np.allclose(vs @ np.diag(emu) @ vs.conj().T, h, atol=1e-12)
    assert np.allclose(vs.conj().T @ vs, np.eye(len(emu)), atol=1e-12)


def test_weak_coupling_joins_the_blocks():
    """A transverse field of 1e-6 is physics, not rounding: one block,
    and the levels are those of the dense eigh"""
    chain = _heisenberg(6, bz=0.2, bx=1e-6)
    ed = chain.get_ED_obj()
    assert eigenblocks.find_blocks(ed.get_hamiltonian()) is None
    emu, _ = ed.get_diagonalized_hamiltonian()
    assert np.allclose(emu, np.linalg.eigvalsh(ed.get_hamiltonian().toarray()),
                       atol=1e-12)


@pytest.mark.parametrize("which", ["SzSz", "SpSm"])
def test_finite_T_correlator_spins(which):
    chain = _heisenberg(7, bz=0.05)
    if which == "SzSz": name = (chain.Sz[0], chain.Sz[3])
    else: name = (chain.Sx[2] + 1j*chain.Sy[2], chain.Sx[2] - 1j*chain.Sy[2])
    es = np.linspace(-1., 4., 60)
    f = lambda: chain.get_dynamical_correlator(name=name, mode="ED",
                    submode="ED", T=0.7, es=es, delta=0.1)[1]
    yb, yd = _both(chain, f)
    assert np.max(np.abs(yb - yd)) < 1e-10*np.max(np.abs(yd))


def test_finite_T_correlator_charge_changing():
    """C_up then Cdag_up: the pair goes from the Nf block to Nf-1 and back"""
    chain = _hubbard(3)
    es = np.linspace(-4., 4., 50)
    f = lambda: chain.get_dynamical_correlator(
            name=(chain.Cdagup[1], chain.Cup[1]), mode="ED", submode="ED",
            T=0.5, es=es, delta=0.1)[1]
    yb, yd = _both(chain, f)
    assert np.max(np.abs(yd)) > 1e-3
    assert np.max(np.abs(yb - yd)) < 1e-10*np.max(np.abs(yd))


def test_zero_T_manifold_across_blocks():
    """The ground level of an odd Heisenberg chain at zero field is a
    doublet in Sz=+1/2 and -1/2: the T=0 manifold average is the same"""
    chain = _heisenberg(7)
    es = np.linspace(-1., 4., 60)
    f = lambda: chain.get_dynamical_correlator(name=(chain.Sx[0], chain.Sx[0]),
                    mode="ED", submode="ED", es=es, delta=0.1)[1]
    yb, yd = _both(chain, f)
    assert np.max(np.abs(yb - yd)) < 1e-10*np.max(np.abs(yd))


def test_a_coupling_far_below_the_norm_still_joins():
    """A field of 2.6e-12 on a spin 1/2 next to S=5/2 spins with Sz^4
    (largest entry 39, infinity norm about 117) splits a degenerate level
    that the dense eigh resolves; the blocks must keep that coupling"""
    sc = spinchain.Spin_Chain(["S=1/2", "S=5/2", "S=5/2", "S=5/2"])
    h = 2.6e-12*sc.Sx[0]
    for i in (1, 2, 3):
        h = h + sc.Sz[i]*sc.Sz[i]*sc.Sz[i]*sc.Sz[i] + 0.1*i*sc.Sz[i]
    sc.set_hamiltonian(h)
    ed = sc.get_ED_obj()
    emu, _ = ed.get_diagonalized_hamiltonian()
    ref = np.linalg.eigvalsh(ed.get_hamiltonian().toarray())
    assert np.max(np.abs(emu - ref)) < 1e-13
    split = np.diff(ref)[np.diff(ref) > 1e-13]
    assert np.min(split) < 1e-11 # the split by the weak field is there


@pytest.mark.parametrize("j", [1.0, -1.0])
def test_lowest_levels_by_blocks(j):
    """The lowest levels and states of a dense solve come from the symmetry
    blocks. The ground level of the ferromagnet on 8 spins has 9 members in
    9 blocks and none is lost; the ground state of the antiferromagnet is
    the same ray as that of the whole matrix"""
    from dmrgpy.algebra import algebra
    sc = spinchain.Spin_Chain(["S=1/2"] * 8, mode="ED")
    sc.set_hamiltonian(j * sum(sc.SS(i, i + 1) for i in range(7)))
    h = sc.get_ED_obj().get_hamiltonian()
    exact, vs = np.linalg.eigh(h.toarray())
    assert np.max(np.abs(sc.get_excited(n=12, mode="ED") - exact[:12])) < 1e-12
    e, w = algebra.lowest_states(h, n=12)
    assert np.max(np.abs(e - exact[:12])) < 1e-12
    assert np.max(np.abs(h @ w.T - w.T * e)) < 1e-12
    assert np.max(np.abs(w.conj() @ w.T - np.eye(12))) < 1e-12
    if j > 0:
        assert algebra._block_states(h, 1) is not None
        w0 = algebra.lowest_states(h, n=1)[1][0]
        assert abs(np.vdot(w0, vs[:, 0])) == pytest.approx(1, abs=1e-12)


@pytest.mark.parametrize("bz,solved", [(0.0, 2), (0.1, 4)])
def test_blocks_at_opposite_sz_are_solved_once(bz, solved, monkeypatch):
    """Without a field Sz and -Sz have the same block in reverse order; a
    field splits them. Seven spins have blocks of 35, 21, 7 and 1 states,
    and the ones below 16 states are always solved"""
    h = _heisenberg(7, bz=bz).get_ED_obj().get_hamiltonian()
    exact = np.linalg.eigvalsh(h.toarray())
    sizes = []
    eigh = np.linalg.eigh
    monkeypatch.setattr(np.linalg, "eigh",
                        lambda a: sizes.append(len(a)) or eigh(a))
    be = eigenblocks.block_eigen(h)
    assert sum(s >= 16 for s in sizes) == solved
    v = be.dense()
    assert np.max(np.abs(be.e - exact)) < 1e-12
    assert np.max(np.abs(h @ v - v * be.e)) < 1e-12
    assert np.max(np.abs(v.conj().T @ v - np.eye(len(exact)))) < 1e-12


@pytest.mark.parametrize("bz", [0.0, 0.1])
def test_thermal_average_from_the_vectors(bz, monkeypatch):
    """The first average at a temperature takes a large block from its
    eigenvectors and the next one from its density matrix; both are the
    full trace of the dense matrices"""
    monkeypatch.setattr(eigenblocks, "MIN_VECTOR_BLOCK", 20)
    sc = _heisenberg(7, bz=bz)
    ed = sc.get_ED_obj()
    e, u = np.linalg.eigh(ed.get_hamiltonian().toarray())
    ops = [sc.Sz[0]*sc.Sz[3], sc.Sx[1]*sc.Sy[2] + sc.Sz[4], sc.Sx[0]]
    for T in (0.2, 2.0):
        p = np.exp(-(e - e[0])/T)
        rho = (u*(p/np.sum(p))) @ u.conj().T
        for op in ops:
            m = ed.get_operator(op).toarray()
            exact = np.trace(rho @ m)
            assert abs(sc.vev(op, T=T, mode="ED") - exact) < 1e-13
            st = eigenblocks.thermal_state(ed, T)
            assert st._rho is not None or op is ops[0]
            assert abs(st.trace(m) - exact) < 1e-13
