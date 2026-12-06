"""The block-sparse ground state of a conserved sector on the pure-Python
backend (pyitensor/qndmrg.py), against ED restricted to the sector, against
the dense route of the sector and against v3's QN-blocked solve.

The ground state of a sector on itensor_version="python" takes this route
by default. Every test checks that it was taken (a spy on dmrg_blocks), so a
silent fallback to the dense route cannot pass for it."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, spinchain, ysr
from dmrgpy.multioperator import MO2matrix
from dmrgpy.pyitensor import qndmrg
from dmrgpy.pyitensor.mpsalgebra import inner

TOL = 1e-9


@pytest.fixture
def blocks(monkeypatch):
    """The block states each block solve ran on, in call order."""
    seen = []
    orig = qndmrg.dmrg_blocks
    def spy(st, *args, **kwargs):
        seen.append(st)
        return orig(st, *args, **kwargs)
    monkeypatch.setattr(qndmrg, "dmrg_blocks", spy)
    return seen


@pytest.fixture(autouse=True)
def _block_route_on(monkeypatch):
    """The route is off by default while the Kondo-chain start is open
    (qndmrg.ENABLED); these tests are of the route itself."""
    monkeypatch.setattr(qndmrg, "ENABLED", True)


def ed_sector(chain, h, charges):
    """Lowest eigenvalue of h restricted to the sector where every
    (diagonal) operator of charges takes its target."""
    chain.set_hamiltonian(h)
    ed = chain.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    sel = np.ones(H.shape[0], dtype=bool)
    for op, target in charges:
        q = np.diag(np.array(MO2matrix(op, ed).todense())).real
        sel &= np.abs(q - target) < 1e-9
    return float(np.linalg.eigvalsh(H[np.ix_(sel, sel)])[0])


def heisenberg(n, S=2, version="python"):
    sc = spinchain.Spin_Chain([S]*n, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n - 1))
    return sc, h, lambda c: sum(c.Sz)


def t_v(n, phase=1.0, version="python"):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(phase*fc.Cdag[i]*fc.C[i+1] + np.conj(phase)*fc.Cdag[i+1]*fc.C[i]
            + 2.0*fc.N[i]*fc.N[i+1] for i in range(n - 1)) + 0.3*fc.N[0]
    return fc, h, lambda c: sum(c.N)


def long_range(n):
    """Hopping and density interaction between every pair, decaying as
    1/r: a machine with O(n) channels per bond, Jordan-Wigner strings of
    every length and channels that die on the way."""
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n):
        for j in range(i + 1, n):
            r = float(j - i)
            h = h + (fc.Cdag[i]*fc.C[j] + fc.Cdag[j]*fc.C[i])/r
            h = h + 0.5*fc.N[i]*fc.N[j]/r**2
    return fc, h


def hubbard(n, cls):
    hc = cls(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        for c, cdag in [(hc.Cup, hc.Cdagup), (hc.Cdn, hc.Cdagdn)]:
            h = h + cdag[i]*c[i+1] + cdag[i+1]*c[i]
    h = h + sum(4.0*hc.Nup[i]*hc.Ndn[i] for i in range(n)) + 0.2*hc.Nup[0]
    return hc, h


def bosons(n):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[3]*n, itensor_version="python")
    h = sum(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i] for i in range(n - 1))
    h = h + sum(1.5*bc.N[i]*bc.N[i] for i in range(n))
    return bc, h


def _cases():
    nat = fermionchain.Spinful_Fermionic_Chain_Native
    inter = fermionchain.Spinful_Fermionic_Chain
    def total(c, n):
        return sum(c.Nup[i] + c.Ndn[i] for i in range(n))
    def spin(c, n):
        return sum(c.Nup[i] - c.Ndn[i] for i in range(n))
    return {
        "heisenberg Sz=0": (lambda: heisenberg(10)[:2], dict(Sz=0),
                            lambda c: [(sum(c.Sz), 0.0)]),
        "heisenberg Sz=2": (lambda: heisenberg(10)[:2], dict(Sz=2),
                            lambda c: [(sum(c.Sz), 1.0)]),
        "spin one Sz=2": (lambda: heisenberg(6, S=3)[:2], dict(Sz=2),
                          lambda c: [(sum(c.Sz), 1.0)]),
        "t-V Nf=3": (lambda: t_v(10)[:2], dict(Nf=3),
                     lambda c: [(sum(c.N), 3)]),
        "complex t-V Nf=4": (lambda: t_v(9, phase=np.exp(0.7j))[:2], dict(Nf=4),
                             lambda c: [(sum(c.N), 4)]),
        "t-V empty Nf=0": (lambda: t_v(6)[:2], dict(Nf=0),
                           lambda c: [(sum(c.N), 0)]),
        "t-V one hole Nf=5": (lambda: t_v(6)[:2], dict(Nf=5),
                              lambda c: [(sum(c.N), 5)]),
        "t-V full Nf=6": (lambda: t_v(6)[:2], dict(Nf=6),
                          lambda c: [(sum(c.N), 6)]),
        "long-range fermions Nf=4":(lambda: long_range(9), dict(Nf=4),
                                     lambda c: [(sum(c.N), 4)]),
        "native hubbard Nf=4 Sz=0":(lambda: hubbard(5, nat), dict(Nf=4, Sz=0),
                                     lambda c: [(total(c, 5), 4),
                                                (spin(c, 5), 0)]),
        "native hubbard Nf=5": (lambda: hubbard(5, nat), dict(Nf=5),
                                lambda c: [(total(c, 5), 5)]),
        "interleaved hubbard Nf=5": (lambda: hubbard(5, inter), dict(Nf=5),
                                     lambda c: [(total(c, 5), 5)]),
        "bosons Nb=4": (lambda: bosons(5), dict(Nb=4),
                        lambda c: [(sum(c.N), 4)]),
    }


CASES = _cases()


@pytest.mark.parametrize("name", list(CASES))
def test_the_block_route_matches_sector_ed(name, blocks):
    make, sector, charges = CASES[name]
    ch, h = make()
    ch.maxm, ch.nsweeps = 60, 10
    ch.set_hamiltonian(h)
    ch.set_conserved_sector(**sector)
    e = ch.gs_energy()
    assert len(blocks) == 1
    for op, target in charges(ch):
        assert ch.vev(op).real == pytest.approx(target, abs=1e-10)
    s = ch._session
    assert s._grading().is_graded(s.wf0)
    assert s.gs_sweep_record() # the record the convergence check reads
    ref, href = make()
    assert e == pytest.approx(ed_sector(ref, href, charges(ref)), abs=TOL)


def test_a_real_hamiltonian_runs_in_float64_and_a_complex_one_does_not(blocks):
    for phase, dtype in ((1.0, np.float64), (np.exp(0.7j), complex)):
        fc, h, _ = t_v(8, phase=phase)
        fc.set_hamiltonian(h)
        fc.set_conserved_sector(Nf=3)
        fc.gs_energy()
        assert np.dtype(blocks[-1].dtype) == np.dtype(dtype)
        # the state handed back is complex128, as everywhere in the engine
        assert fc._session.wf0.A(1).array.dtype == np.complex128


def test_the_block_operator_is_the_hamiltonian(blocks):
    """<psi|H|psi> through the block environments equals the dense inner
    product with the session's own MPO, on a state that is not an
    eigenstate (a sector start)."""
    for make, sector in ((lambda: hubbard(5, fermionchain.Spinful_Fermionic_Chain),
                          dict(Nf=5)),
                         (lambda: t_v(9, phase=np.exp(0.7j))[:2], dict(Nf=4))):
        ch, h = make()
        ch.set_hamiltonian(h)
        ch.set_conserved_sector(**sector)
        ch.gs_energy()
        s = ch._session
        psi = s._default_mps(20)
        g = s._grading()
        assert g.grade(psi)
        st, _ = qndmrg.from_dense(psi, g, complex)
        sw = qndmrg._Sweeper(st, qndmrg.block_operator(s))
        for j in range(st.n, 0, -1):
            sw.extend_right(j)
        value = complex(sw.R[0][(0, 0)][0, 0, 0])
        assert value == pytest.approx(inner(psi, s.H, psi), abs=1e-10)


def test_the_block_route_agrees_with_the_dense_route_over_several_starts(
        blocks, monkeypatch):
    """24 sites, outside the reach of ED: three fresh starts of the block
    route and the dense route give one energy."""
    sc, h, sz = heisenberg(24)
    sc.maxm, sc.nsweeps = 60, 10
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=2)
    es = []
    for _ in range(3):
        sc.restart()
        es.append(sc.gs_energy())
    assert len(blocks) == 3
    monkeypatch.setattr(qndmrg, "ENABLED", False)
    sc.restart()
    dense = sc.gs_energy()
    assert len(blocks) == 3
    assert max(es) - min(es) < 1e-9
    assert np.mean(es) == pytest.approx(dense, abs=1e-8)
    assert sc.vev(sz(sc)).real == pytest.approx(1.0, abs=1e-10)


@pytest.mark.skipif(not cppext.available(3),
                    reason="the itensor_version=3 extension is not compiled")
def test_the_block_route_agrees_with_v3(blocks):
    out = []
    for version in ("python", 3):
        fc, h, number = t_v(24, version=version)
        fc.maxm, fc.nsweeps = 60, 10
        fc.set_hamiltonian(h)
        fc.set_conserved_sector(Nf=9)
        out.append(fc.gs_energy())
    assert len(blocks) == 1
    assert out[0] == pytest.approx(out[1], abs=1e-8)


def test_a_warm_start_stays_on_the_block_route(blocks):
    sc, h, _ = heisenberg(12)
    sc.maxm, sc.nsweeps = 40, 6
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    e1 = sc.gs_energy()
    e2 = sc._session.gs_energy() # from the state just solved
    assert len(blocks) == 2
    assert e2 == pytest.approx(e1, abs=1e-10)


def test_the_switch_and_the_fallbacks_take_the_dense_route(blocks, monkeypatch):
    sc, h, _ = heisenberg(8)
    ref_chain, ref_h, _ = heisenberg(8)
    ref = ed_sector(ref_chain, ref_h, [(sum(ref_chain.Sz), 1.0)])
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=2)
    with monkeypatch.context() as m:
        m.setattr(qndmrg, "ENABLED", False)
        assert sc.gs_energy() == pytest.approx(ref, abs=1e-8)
    with monkeypatch.context() as m:
        def refuse(*args, **kwargs):
            raise qndmrg.NotBlockable("refused for the test")
        m.setattr(qndmrg, "block_mpo", refuse)
        sc._session._block_mpo_cache = None
        sc.restart()
        assert sc.gs_energy() == pytest.approx(ref, abs=1e-8)
    sc._session._block_mpo_cache = None
    sc.dmrg_method = "CBE"
    sc.restart()
    assert sc.gs_energy() == pytest.approx(ref, abs=1e-6)
    assert len(blocks) == 0


def test_an_operator_cut_by_mpomaxm_is_not_blocked(blocks):
    """When the bond cap of the operator cuts H, the block cut and the
    dense cut of the session's MPO are two operators; the block operator
    is then refused (NotBlockable), and the dense route solves."""
    fc, h = long_range(9)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=4)
    fc.gs_energy()
    s = fc._session
    ampo, g = s._ampo(s._h_terms), s._grading()
    assert qndmrg.block_mpo(ampo, g, cutoff=1e-14, maxdim=1000).maxdim() > 4
    with pytest.raises(qndmrg.NotBlockable):
        qndmrg.block_mpo(ampo, g, cutoff=1e-14, maxdim=4)


@pytest.mark.xfail(strict=False, reason="open: the block route settles in "
                   "the block of the impurity charge its start favours, "
                   "1 of 3 draws at (5, 0.6, 0.1, 0); why it is off")
@pytest.mark.parametrize("n,J,Delta,sz", [(5, 0.6, 0.1, 0), (5, 1.2, 0.0, 1)])
def test_a_kondo_impurity_reaches_single_occupancy(n, J, Delta, sz, blocks):
    """No term of H changes the occupation of the impurity, and the sector
    fixes only Sz, so the occupation is a charge the block route conserves
    exactly and the sector does not fix. The start has to hold the singly
    occupied impurity: the permutations of one plan had every site empty or
    doubly occupied at 2Sz = 0 and stopped at the charge penalty of the
    impurity (+0.86 against -2.41). Three draws of the start, against ED
    restricted to the sector. The route stays off by default
    (qndmrg.ENABLED): with the start of sector.sector_mps it still stops
    at +0.86 in about 1 of 3 draws of the first case."""
    ref = ysr.kondo_chain(n, J=J, Delta=Delta, itensor_version="python")
    ref.set_conserved_sector(Sz=sz)
    e_ed = ref.gs_energy(mode="ED")
    fc = ysr.kondo_chain(n, J=J, Delta=Delta, itensor_version="python")
    fc.maxm, fc.nsweeps = 60, 15
    fc.set_conserved_sector(Sz=sz)
    for k in range(3):
        fc.restart()
        assert fc.gs_energy() == pytest.approx(e_ed, abs=1e-7)
        assert fc.vev(fc.Nup[0] + fc.Ndn[0]).real == pytest.approx(1.0,
                                                                    abs=1e-8)
    assert len(blocks) == 3
