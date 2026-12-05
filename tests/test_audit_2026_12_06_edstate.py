"""Regressions of the 2026-12-06 hole hunt, cluster edstate: how the ED
backend reads an explicit state.

- edstate-1: vev(op, wf=x) on ED returned <x|op|x>, not <x|op|x>/<x|x> as
  v3 and "python" do, and a zero state gave 0 on ED, NaN on v3 and
  ZeroDivisionError on "python".
- edstate-2: the ED readers kept a **kwargs that nothing read, so
  vev(op, wf0=x, mode="ED") answered for the ground state, get_excited()
  returned 10 levels against 2 on DMRG, and purify=/scale= raised there.
- edstate-3: an ED state of one conserved sector was read in the basis of
  another sector of the same dimension (vev, overlap, save_state).

Self-contained (no _helpers import), so a copy runs on an older tree.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain, statefile

warnings.simplefilter("ignore")

N = 6


def _xxz(backend, n=N):
    sc = spinchain.Spin_Chain([2]*n)
    if backend == "ED": sc.mode = "ED"
    elif backend == "python": sc.setup_python()
    else: sc.setup_cpp(version=3)
    sc.maxm = 40
    sc.nsweeps = 12
    h = 0
    for i in range(n-1):
        h = h+sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+0.7*sc.Sz[i]*sc.Sz[i+1]
    for i in range(n): h = h+0.3*(1+0.1*i)*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


def _dense_anchor(n=N):
    """<x|Sz0|x>/<x|x> and <x|H|x>/<x|x> for x = Sx_1|gs>, by dense numpy
    on the ED operators of the same chain"""
    ref = _xxz("ED", n)
    ed = ref.get_ED_obj()
    H = np.array(ed.get_operator(ref.hamiltonian).todense())
    e, v = np.linalg.eigh(H)
    g = v[:, 0]
    Sx1 = np.array(ed.get_operator(ref.Sx[1]).todense())
    Sz0 = np.array(ed.get_operator(ref.Sz[0]).todense())
    x = Sx1@g
    nx = np.vdot(x, x).real
    return nx, (np.vdot(x, Sz0@x)/nx).real, (np.vdot(x, H@x)/nx).real


def test_explicit_state_is_read_as_its_ray_on_every_backend():
    """vev(op, wf=x), get_magnetization(wf=x) and gs_energy_fluctuation(
    wf=x) give the same number for x and 2x, on ED, v3 and "python", and
    that number is <x|op|x>/<x|x>. ED gave the anchor times <x|x>: 0.011970
    for 0.047880, and a fluctuation of 6|E0| for the exact 2|gs>."""
    nx, sz, hx = _dense_anchor()
    assert nx == pytest.approx(0.25, abs=1e-6)  # x is not of unit norm
    for b in ("ED", 3, "python"):
        sc = _xxz(b)
        gs = sc.get_gs()
        x = sc.applyoperator(sc.Sx[1], gs)
        # the reference of each backend: its own x, normalized by hand
        ref = (x.aMb(sc.Sz[0], x)/x.dot(x)).real
        if b == "ED": assert ref == pytest.approx(sz, abs=1e-10)
        else: assert ref == pytest.approx(sz, abs=1e-5)
        assert sc.vev(sc.Sz[0], wf=x).real == pytest.approx(ref, abs=1e-8), b
        assert sc.get_magnetization(wf=x)[2][0] == \
            pytest.approx(ref, abs=1e-8), b
        hx_b = (x.aMb(sc.hamiltonian, x)/x.dot(x)).real
        assert sc.vev(sc.hamiltonian, wf=x).real == \
            pytest.approx(hx_b, abs=1e-8), b
        # 2|gs> is the ground state: its fluctuation is that of gs
        e0 = sc.vev(sc.hamiltonian).real
        assert sc.vev(sc.hamiltonian, wf=gs*2.0).real == \
            pytest.approx(e0, abs=1e-8), b
        assert sc.gs_energy_fluctuation(wf=gs*2.0) < 1e-3, b


def test_short_v3_chain_routed_to_ed_reads_the_ray():
    """A v3 chain of 2 sites runs on ED without being asked (mode.py), and
    there vev(Sz0, wf=x) was 0.003748 against 0.014993."""
    nx, sz, hx = _dense_anchor(2)
    sc = _xxz(3, n=2)
    x = sc.applyoperator(sc.Sx[1], sc.get_gs())
    assert sc.vev(sc.Sz[0], wf=x).real == pytest.approx(sz, abs=1e-10)


def test_zero_state_raises_value_error_on_every_backend():
    """A zero state names no state: ValueError on ED, v3 and "python",
    where ED returned 0, v3 NaN and "python" raised ZeroDivisionError."""
    for b in ("ED", 3, "python"):
        sc = _xxz(b)
        z = sc.get_gs()*0.0
        with pytest.raises(ValueError, match="norm"):
            sc.vev(sc.Sz[0], wf=z)
        with pytest.raises(ValueError, match="norm"):
            sc.gs_energy_fluctuation(wf=z)


def test_ed_vev_refuses_an_unknown_keyword():
    """vev(Sz0, wf0=x) raises TypeError on ED as on DMRG; it answered for
    the ground state (0.04788 for x's -0.31244), also on a v3 chain of 2
    sites that falls back to ED."""
    sc = _xxz("ED")
    x = sc.get_excited_states(n=2)[1][1]
    assert sc.vev(sc.Sz[0], wf=x).real == pytest.approx(-0.31244, abs=1e-5)
    with pytest.raises(TypeError, match="wf0"):
        sc.vev(sc.Sz[0], wf0=x)
    s2 = _xxz(3, n=2)
    x1 = s2.get_excited_states(n=2)[1][1]
    with pytest.raises(TypeError, match="wf0"):
        s2.vev(s2.Sz[0], wf0=x1)
    # the same fallback keeps the DMRG count and keywords: 4 levels and
    # TypeError on purify= before
    assert len(s2.get_excited()) == 2
    assert len(s2.get_excited(n=2, purify=False)) == 2
    # the finite-temperature route still reads its own keyword
    full = sc.vev(sc.Sz[0], T=0.5).real
    assert sc.vev(sc.Sz[0], T=0.5, n=64).real == pytest.approx(full,
                                                              abs=1e-12)


def test_ed_excited_takes_the_dmrg_keywords():
    """The ED get_excited/get_excited_states take the keywords of the DMRG
    ones, with the same default n=2, and raise TypeError on any other."""
    sc = _xxz("ED")
    es = sc.get_excited()
    assert len(es) == 2  # was 10
    full = np.linalg.eigvalsh(np.array(
        sc.get_ED_obj().get_hamiltonian().todense()))
    assert np.allclose(es, full[:2], atol=1e-10)
    assert np.allclose(sc.get_excited(n=3, purify=False), full[:3],
                       atol=1e-10)  # raised TypeError
    assert np.allclose(sc.get_excited(n=2, scale=5.), full[:2], atol=1e-10)
    es3, ws3 = sc.get_excited_states(n=3, method="state_averaged", nguard=2)
    assert np.allclose(es3, full[:3], atol=1e-10)
    with pytest.raises(TypeError, match="nguard"):
        sc.get_excited_states(n=3, nguard=2)  # as on DMRG with "penalty"
    with pytest.raises(TypeError, match="sclae"):
        sc.get_excited_states(n=2, sclae=5.)
    with pytest.raises(ValueError, match="method"):
        sc.get_excited(n=2, method="lanczos")


def test_ed_applyinverse_refuses_a_misspelled_keyword():
    """applyinverse(A, wf, dleta=...) raises TypeError on ED as on DMRG;
    delta= and maxn= are accepted and change nothing on the exact solve."""
    sc = _xxz("ED")
    gs = sc.get_gs()
    A = sc.hamiltonian+10.
    y = sc.applyinverse(A, gs, delta=1e-3, maxn=5)
    e0 = sc.gs_energy()
    assert sc.overlap(gs, y).real == pytest.approx(1./(e0+10.), abs=1e-12)
    with pytest.raises(TypeError, match="dleta"):
        sc.applyinverse(A, gs, dleta=1e-3)


def _spin_sector_chain():
    sc = spinchain.Spin_Chain([2]*N, itensor_version="python")
    h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1]
            for i in range(N-1))
    h = h+0.4*sum(sc.Sz)+0.3*sc.Sz[0]*sc.Sz[2]
    sc.set_hamiltonian(h)
    return sc, h


def test_ed_state_of_another_sector_is_refused():
    """A state of Sz=+2 read on the chain moved to Sz=-2 (the same
    dimension, 15 on 6 spins) raises ValueError; it was read in the wrong
    basis, <H> = -0.7996 for -1.5931. The same for Nf=2 and Nf=4 on a
    fermion chain. A state of the same sector after set_hamiltonian()
    rebuilt the ED object is still read."""
    sc, h = _spin_sector_chain()
    sc.set_conserved_sector(Sz=2)
    wf = sc.get_gs(mode="ED")
    e2 = sc.gs_energy(mode="ED")
    assert sc.vev(h, wf=wf, mode="ED").real == pytest.approx(e2, abs=1e-10)
    sc.set_conserved_sector(Sz=-2)
    for op in (h, sum(sc.Sz)):
        with pytest.raises(ValueError, match="sector"):
            sc.vev(op, wf=wf, mode="ED")
    # the other readers of a state: it does not become the chain's ground
    # state, the correlator does not start from it, and the chain's
    # operators are not applied to it
    with pytest.raises(ValueError, match="sector"):
        sc.set_gs(wf)
    with pytest.raises(ValueError, match="sector"):
        sc.get_dynamical_correlator(mode="ED", submode="ED", wf0=wf,
                name=(sc.Sz[0], sc.Sz[0]), es=np.linspace(-1., 1., 5))
    with pytest.raises(ValueError, match="sector"):
        sc.exponential(0.1*h, wf)
    with pytest.raises(ValueError, match="sector"):
        sc.toMPO(h, mode="ED")*wf
    # the control: same sector, new Hamiltonian, new ED object
    sc.set_conserved_sector(Sz=2)
    h2 = h+0.1*sc.Sz[1]*sc.Sz[3]
    sc.set_hamiltonian(h2)
    assert sc.get_ED_obj() is not wf.MBO
    assert sc.vev(h2, wf=wf, mode="ED").real == \
        pytest.approx(wf.MBO.vev(h2, wf=wf).real, abs=1e-12)
    # fermions, Nf=2 read in Nf=4 (dimension 15 both)
    fc = fermionchain.Fermionic_Chain(N)
    hf = sum(-(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i])
             for i in range(N-1))
    hf = hf+0.5*sum(fc.N[i]*fc.N[i+1] for i in range(N-1))
    fc.set_hamiltonian(hf)
    fc.set_conserved_sector(Nf=2)
    wn = fc.get_gs(mode="ED")
    fc.set_conserved_sector(Nf=4)
    with pytest.raises(ValueError, match="sector"):
        fc.vev(hf, wf=wn, mode="ED")


def test_ed_overlap_across_sectors_is_zero():
    """The ground states of Sz=+2 and Sz=-2 are orthogonal: their overlap
    is exactly 0, where the vectors were contracted entry by entry (0.439).
    A sector state against a state of the full space has no common basis
    and raises."""
    sc, h = _spin_sector_chain()
    sc.set_conserved_sector(Sz=2)
    wa = sc.get_gs(mode="ED")
    sc.set_conserved_sector(Sz=-2)
    wb = sc.get_gs(mode="ED")
    assert wa.dot(wb) == 0.
    assert sc.overlap(wa, wb) == 0.
    assert abs(wa.dot(wa)) == pytest.approx(1., abs=1e-12)
    sc.set_conserved_sector()
    wf = sc.get_gs(mode="ED")
    with pytest.raises(ValueError, match="sector"):
        wa.dot(wf)


def test_save_state_writes_the_sector_of_the_state(tmp_path):
    """sc.save_state(wf) after the chain moved to Sz=-2 wrote the header
    {'Sz': -2} for a state of Sz=+2, and the file loaded in Sz=-2 in the
    wrong basis. The header now names the state's own sector, so the file
    loads back in Sz=+2 with its energy and is refused in Sz=-2."""
    sc, h = _spin_sector_chain()
    sc.set_conserved_sector(Sz=2)
    wf = sc.get_gs(mode="ED")
    e2 = sc.gs_energy(mode="ED")
    sc.set_conserved_sector(Sz=-2)
    name = str(tmp_path/"ed_chain")
    sc.save_state(wf, name)
    assert statefile.read_header(name)["sector"] == {"Sz": 2}
    fr, hf = _spin_sector_chain()
    fr.set_conserved_sector(Sz=2)
    b = fr.load_state(name)
    assert fr.vev(hf, wf=b, mode="ED").real == pytest.approx(e2, abs=1e-10)
    fm, _ = _spin_sector_chain()
    fm.set_conserved_sector(Sz=-2)
    with pytest.raises(ValueError):
        fm.load_state(name)
