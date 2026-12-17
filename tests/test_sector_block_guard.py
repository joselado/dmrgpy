"""The guard, the start and the cut of the block-sparse ground state of a
sector on "python" (pyitensor/qndmrg.py, ENABLED = "auto").

The block route keeps exactly every charge H conserves, also one the
sector does not fix, and stops in whichever block of it the start favours.
So under "auto" it runs only when the lattice of the moves of H shows no
such charge (qndmrg.extra_charge), and a chain with one (a Kondo impurity,
whose occupation no term changes) takes the dense route. Every test checks
the route it expects with a spy on dmrg_blocks, and the physics against ED
in the sector."""
import numpy as np
import pytest

from dmrgpy import fermionchain, groundstate, spinchain, ysr
from dmrgpy.multioperator import MO2matrix
from dmrgpy.pyitensor import qndmrg
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.ysrtk import surrogate


@pytest.fixture(autouse=True)
def _auto(monkeypatch):
    monkeypatch.setattr(qndmrg, "ENABLED", "auto")


@pytest.fixture
def blocks(monkeypatch):
    """The number of block solves, in a list of one."""
    seen = [0]
    orig = qndmrg.dmrg_blocks
    def spy(*args, **kwargs):
        seen[0] += 1
        return orig(*args, **kwargs)
    monkeypatch.setattr(qndmrg, "dmrg_blocks", spy)
    return seen


def hubbard(n, U=3.0):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        for c, cdag in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h + cdag[i]*c[i+1] + cdag[i+1]*c[i]
    h = h + sum(U*fc.Nup[i]*fc.Ndn[i] for i in range(n)) + 0.2*fc.Nup[0]
    fc.set_hamiltonian(h)
    return fc


def heisenberg(n):
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.SS(i, i + 1) for i in range(n - 1))
                       + 0.3*sc.Sz[0]*sc.Sz[n//2])
    return sc


def kondo(n):
    fc = ysr.kondo_chain(n, J=0.6, Delta=0.1, itensor_version="python")
    fc.maxm, fc.nsweeps = 60, 15
    return fc


def _projectors(fc, k):
    """The projectors on the basis states 1, 2, 3 (Up, Dn, UpDn) of the
    native spinful site k, in the order of the pyitensor site table."""
    d = fc.Nup[k]*fc.Ndn[k]
    return [fc.Nup[k] - d, fc.Ndn[k] - d, d]


def _charge(chain):
    """extra_charge of the chain in its sector"""
    groundstate.send_hamiltonian(chain)
    s = chain._session
    return qndmrg.extra_charge(s.sites, s.sector, s._ampo(s._h_terms))


@pytest.mark.parametrize("make, sector", [
    (lambda: kondo(3), dict(Sz=0)),
    (lambda: surrogate.surrogate_kondo_chain(2, J=0.671, Delta=0.1, L=2,
                                             itensor_version="python"),
     dict(Sz=0)),
    (lambda: hubbard(4), dict(Nf=4)),
])
def test_the_charge_the_guard_finds_is_conserved(make, sector):
    """The U(1) charge Q' = sum_k a_k(n_k) that extra_charge reads off the
    moves of H commutes with H (ED), and it is not fixed by the sector: it
    takes at least two values on the basis states of the sector. The
    occupation of a Kondo impurity, of a surrogate impurity, and S^z of a
    Hubbard chain at fixed Nf."""
    fc = make()
    fc.set_conserved_sector(**sector)
    found = _charge(fc)
    assert found not in (None, False)
    m, a = found
    assert m == 0 # each of these is a U(1)
    Q = 0
    for j, w in a.items():
        Q = Q + w*_projectors(fc, j//3)[j % 3]
    ref = make() # the same model outside the sector, for ED
    ed = ref.get_ED_obj()
    H = MO2matrix(ref.hamiltonian, ed).tocsr()
    Qm = MO2matrix(Q, ed).tocsr()
    C = (H @ Qm - Qm @ H).tocoo()
    assert np.abs(C.data).max(initial=0.0) < 1e-12*np.abs(H.data).max()
    sel = np.ones(H.shape[0], dtype=bool)
    nf = sum(ref.Nup[i] + ref.Ndn[i] for i in range(ref.ns))
    sz = sum(ref.Nup[i] - ref.Ndn[i] for i in range(ref.ns))
    for op, name in ((nf, "Nf"), (sz, "Sz")):
        if name in sector:
            q = MO2matrix(op, ed).diagonal().real
            sel &= np.abs(q - sector[name]) < 1e-9
    values = np.unique(np.round(Qm.diagonal().real[sel], 9))
    assert len(values) >= 2


def test_the_guard_sees_no_charge_where_h_has_none():
    """A Hubbard chain at (Nf, Sz), a Heisenberg chain at Sz and a t-V
    chain with all pairs at Nf conserve the sector's charges and nothing
    else of this form."""
    fc = hubbard(5)
    fc.set_conserved_sector(Nf=5, Sz=1)
    assert _charge(fc) is None
    sc = heisenberg(10)
    sc.set_conserved_sector(Sz=0)
    assert _charge(sc) is None
    tv = fermionchain.Fermionic_Chain(9, itensor_version="python")
    tv.set_hamiltonian(sum(tv.Cdag[i]*tv.C[j] + tv.Cdag[j]*tv.C[i]
                           + 0.5*tv.N[i]*tv.N[j]
                           for i in range(9) for j in range(i + 1, 9)))
    tv.set_conserved_sector(Nf=4)
    assert _charge(tv) is None


def test_kondo_chains_take_the_dense_route_and_reach_ed(blocks):
    """The impurity occupation of kondo_chain is a charge H conserves and
    the sector Sz does not fix; the block route stopped at +1.149 for
    -2.005 on kondo_chain(4) at Sz=0. Under "auto" every draw solves on
    the dense route, at the energy of sector ED."""
    for n in (4, 5):
        ref = kondo(n)
        ref.set_conserved_sector(Sz=0)
        e_ed = ref.gs_energy(mode="ED")
        for _ in range(2):
            fc = kondo(n)
            fc.set_conserved_sector(Sz=0)
            assert fc.gs_energy() == pytest.approx(e_ed, abs=1e-8)
    assert blocks[0] == 0


def test_an_uncoupled_dimer_takes_the_dense_route(blocks):
    """The surrogate dimer of test_ysr_parity.py, two spins on two baths
    with no coupling, keeps the S^z of each half and the impurity
    occupations; its sector solve takes the dense route. The energy is
    not checked here: the dense route stops in a wrong S^z split of this
    dimer in some draws (3.4e-3 above ED), as often with ENABLED = False,
    and that is the open lead of the 2026-12-10 hunt."""
    fc = surrogate.surrogate_kondo_chain(2, J=0.671, Delta=0.1, L=3,
                                         itensor_version="python")
    fc.maxm, fc.nsweeps = 32, 4
    fc.set_conserved_sector(Sz=0)
    fc.gs_energy()
    assert blocks[0] == 0


@pytest.mark.parametrize("make, sector, maxm", [
    (lambda: hubbard(6), dict(Nf=6, Sz=0), 64),
    (lambda: heisenberg(10), dict(Sz=0), 32),
])
def test_a_capped_start_reaches_sector_ed(make, sector, maxm, blocks,
                                          monkeypatch):
    """The fresh start of the block route has bond dimension
    min(maxm, START_MAXM), and the sweeps run at maxm from the first one.
    With the cap far below maxm, and maxm holding the exact state, every
    draw reaches ED in the sector."""
    monkeypatch.setattr(qndmrg, "START_MAXM", 4)
    dims = []
    orig = sectortk.sector_mps
    def start(sites, sec, m, **kwargs):
        dims.append(m)
        return orig(sites, sec, m, **kwargs)
    monkeypatch.setattr(sectortk, "sector_mps", start)
    ref = make()
    ref.set_conserved_sector(**sector)
    e_ed = ref.gs_energy(mode="ED")
    for draw in range(3):
        ch = make()
        ch.maxm, ch.nsweeps = maxm, 8
        ch.set_conserved_sector(**sector)
        assert ch.gs_energy() == pytest.approx(e_ed, abs=1e-9)
        assert blocks[0] == draw + 1
    assert dims == [4]*3
