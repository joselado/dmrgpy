"""States exchanged between backends, chains and storages (mpsinterop.py).

A ground state solved on one backend is used on the other, states of
different backends and storages (a conserved sector, dense sites) are
summed and compared, and a dense state of definite charge enters a
sector chain, all exactly. The references are ED and the dense vectors of
the states themselves, contracted from their site arrays, so every check
is free of the phase of a solve.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain, cppext, mpsinterop

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="needs the compiled mpscpp3 extension")
PAIRS = [pytest.param(3, "python", marks=needs_v3, id="v3-to-python"),
         pytest.param("python", 3, marks=needs_v3, id="python-to-v3")]


# ------------------------------------------------------------------ models
# Ground states that are unique, of definite charge, and with no symmetry
# that would hide a reordering of the basis.

def spin_chain(iv, sector=False):
    n = 8
    sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n-2):
        h = h + 0.3*(sc.Sx[i]*sc.Sx[i+2] + sc.Sy[i]*sc.Sy[i+2]
                     + sc.Sz[i]*sc.Sz[i+2])
    h = h + sum(0.1*(i+1)/n*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    sc.maxm, sc.cutoff = 40, 1e-14
    if sector: sc.set_conserved_sector(Sz=0)
    probe = sc.Sz[1]*sc.Sz[4] + sc.Sx[2]*sc.Sx[3] + sc.Sy[2]*sc.Sy[3]
    charge = sum(sc.Sz[i] for i in range(n))
    return sc, probe, charge, {"Sz": 0}


def spinless_chain(iv, sector=False):
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=iv)
    h = 0
    for i in range(n-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
        h = h + 0.5*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    h = h + 0.4*(fc.Cdag[0]*fc.C[2] + fc.Cdag[2]*fc.C[0]) # a sign that JW sees
    h = h + sum(0.3*(-1)**i*fc.N[i] for i in range(n))
    fc.set_hamiltonian(h)
    fc.maxm, fc.cutoff = 40, 1e-14
    if sector: fc.set_conserved_sector(Nf=3)
    probe = fc.Cdag[0]*fc.C[3] + fc.Cdag[3]*fc.C[0] + fc.N[1]*fc.N[4]
    charge = sum(fc.N[i] for i in range(n))
    return fc, probe, charge, {"Nf": 3}


def spinful_chain(iv, sector=False):
    n = 4
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=iv)
    h = 0
    for i in range(n-1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h - (cd[i]*c[i+1] + cd[i+1]*c[i])
    for i in range(n):
        h = h + 2.0*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5) + 0.1*i*(fc.Nup[i]+fc.Ndn[i])
    fc.set_hamiltonian(h)
    fc.maxm, fc.cutoff = 40, 1e-14
    if sector: fc.set_conserved_sector(Nf=n, Sz=0)
    probe = (fc.Cdagup[0]*fc.Cup[2] + fc.Cdagup[2]*fc.Cup[0]
             + fc.Nup[1]*fc.Ndn[1])
    charge = sum(fc.Nup[i]+fc.Ndn[i] for i in range(n))
    return fc, probe, charge, {"Nf": n, "Sz": 0}


MODELS = [spin_chain, spinless_chain, spinful_chain]
IDS = ["spin", "spinless", "spinful"]


def _ed(model):
    c, probe, _, _ = model("python")
    c.mode = "ED"
    return c.gs_energy(), c.vev(probe).real


def vec(wf):
    """The dense vector of a state, from its own site arrays"""
    arrs = mpsinterop.export_arrays(wf)
    v = arrs[0][0]
    for a in arrs[1:]:
        v = np.tensordot(v, a, axes=(-1, 0))
    return v.reshape(-1)


def _solved(model, iv, sector=False):
    c, probe, charge, sec = model(iv, sector=sector)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c.get_gs()
    return c, probe, charge, sec


# ------------------------------------------------------------- the tests

@pytest.mark.parametrize("model", MODELS, ids=IDS)
@pytest.mark.parametrize("src,dst", PAIRS)
def test_a_ground_state_is_used_on_the_other_backend(model, src, dst):
    e_ed, probe_ed = _ed(model)
    a, _, _, _ = _solved(model, src)
    b, probe, _, _ = _solved(model, dst)
    wa = a.get_gs()
    assert b.vev(b.hamiltonian, wf=wa).real == pytest.approx(e_ed, abs=1e-8)
    assert b.vev(probe, wf=wa).real == pytest.approx(probe_ed, abs=1e-8)
    assert abs(b.get_gs().dot(wa)) == pytest.approx(1.0, abs=1e-8)
    assert abs(wa.dot(b.get_gs())) == pytest.approx(1.0, abs=1e-8)
    b.set_gs(wa) # taken unswept, with its own energy
    assert b.gs_energy() == pytest.approx(e_ed, abs=1e-8)
    assert b.vev(probe).real == pytest.approx(probe_ed, abs=1e-8)


@needs_v3
def test_a_ground_state_moves_at_a_larger_size():
    """A 40-site J1-J2 chain at maxm 64: the v3 ground state read on a
    "python" chain has the energy v3 gives it to rounding, and agrees with
    the ground state "python" solves itself (full suite only)."""
    n = 40
    def chain(iv):
        sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
        h = 0
        for d, J in ((1, 1.0), (2, 0.3)):
            for i in range(n-d):
                h = h + J*(sc.Sx[i]*sc.Sx[i+d] + sc.Sy[i]*sc.Sy[i+d]
                           + sc.Sz[i]*sc.Sz[i+d])
        sc.set_hamiltonian(h)
        sc.maxm, sc.nsweeps = 64, 12
        return sc
    a, b = chain(3), chain("python")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ea, eb = a.gs_energy(), b.gs_energy()
    wa = a.get_gs()
    assert b.vev(b.hamiltonian, wf=wa).real == pytest.approx(ea, abs=1e-9)
    assert abs(b.get_gs().dot(wa)) == pytest.approx(1.0, abs=1e-4)
    assert eb == pytest.approx(ea, abs=1e-5)
    s = chain("python")
    s.set_conserved_sector(Sz=0)
    s.set_gs(wa)
    assert s.gs_energy() == pytest.approx(ea, abs=1e-9)


@pytest.mark.parametrize("model", MODELS, ids=IDS)
@needs_v3
def test_a_sum_of_states_of_both_backends_is_the_dense_sum(model):
    a, probe, _, _ = _solved(model, 3)
    b, _, _, _ = _solved(model, "python")
    wa = a.get_gs()
    wb = b.applyoperator(probe, b.get_gs()) # another state, of "python"
    ref = vec(wa) + 0.7*vec(wb)
    for out in (wa + 0.7*wb, 0.7*wb + wa):
        assert np.linalg.norm(vec(out) - ref) < 1e-9*np.linalg.norm(ref)


@pytest.mark.parametrize("iv", [pytest.param(3, marks=needs_v3), "python"])
@pytest.mark.parametrize("model", MODELS, ids=IDS)
def test_a_sector_state_plus_a_dense_state_is_the_dense_sum(model, iv):
    other = "python" if iv == 3 else 3
    s, _, _, _ = _solved(model, iv, sector=True)
    d, _, _, _ = _solved(model, iv)
    ws, wd = s.get_gs(), d.get_gs()
    wd2 = d.applyoperator(d.hamiltonian, wd) # dense, not an eigenstate
    for out in (ws + wd2, wd2 + ws):
        ref = vec(ws) + vec(wd2)
        assert np.linalg.norm(vec(out) - ref) < 1e-9*np.linalg.norm(ref)
        assert not mpsinterop.in_sector_storage(out)
    # two states of one sector, from both backends: the sum stays in it
    if cppext.available(3):
        t, _, _, _ = _solved(model, other, sector=True)
        wt = t.get_gs()
        out = ws + 0.5*wt
        ref = vec(ws) + 0.5*vec(wt)
        assert np.linalg.norm(vec(out) - ref) < 1e-9*np.linalg.norm(ref)
        assert mpsinterop.in_sector_storage(out)


@pytest.mark.parametrize("iv", [pytest.param(3, marks=needs_v3), "python"])
@pytest.mark.parametrize("model", MODELS, ids=IDS)
def test_a_dense_state_of_definite_charge_enters_a_sector(model, iv):
    e_ed, probe_ed = _ed(model)
    d, probe, _, _ = _solved(model, iv)
    x = d.get_gs()
    y = d.applyoperator(probe, x) # conserves the charge, not an eigenstate
    s, sprobe, _, _ = _solved(model, iv, sector=True)
    xs, ys = s.import_mps(x), s.import_mps(y)
    assert mpsinterop.in_sector_storage(xs) and mpsinterop.in_sector_storage(ys)
    # the overlaps and the norms are kept, phases included
    assert ys.dot(xs) == pytest.approx(y.dot(x), abs=1e-10)
    assert ys.dot(ys).real == pytest.approx(y.dot(y).real, abs=1e-10)
    assert abs(s.get_gs().dot(xs)) == pytest.approx(1.0, abs=1e-8)
    s.set_gs(y)
    assert s.vev(sprobe).real == pytest.approx(d.vev(probe, wf=y).real,
                                               abs=1e-8)


@needs_v3
def test_a_truncated_dense_ground_state_enters_a_sector():
    """A dense ground state at a bond dimension that truncates is out of
    its sector at the level of its truncation (1e-13 here, in a field that
    lifts the multiplets), not of rounding; it still enters a sector chain,
    with its energy. Without the field, where the triplet is close, the
    same solve at maxm 12 had 1.1e-5 outside, and that raises (the
    mixed-charge test below)"""
    n = 40
    def chain(iv, sector=False):
        sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
        h = 0
        for d, J in ((1, 1.0), (2, 0.3)):
            for i in range(n-d):
                h = h + J*(sc.Sx[i]*sc.Sx[i+d] + sc.Sy[i]*sc.Sy[i+d]
                           + sc.Sz[i]*sc.Sz[i+d])
        h = h + sum(0.05*(i % 3)*sc.Sz[i] for i in range(n))
        sc.set_hamiltonian(h)
        sc.maxm, sc.nsweeps = 12, 15
        if sector: sc.set_conserved_sector(Sz=0)
        return sc
    d = chain("python")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = d.get_gs()
    e = d.vev(d.hamiltonian).real
    for iv in (3, "python"):
        s = chain(iv, sector=True)
        s.set_gs(wf)
        assert s.gs_energy() == pytest.approx(e, abs=1e-8)


@pytest.mark.parametrize("iv", [pytest.param(3, marks=needs_v3), "python"])
def test_a_state_of_mixed_charge_raises_and_projects_on_request(iv):
    d, _, charge, _ = _solved(spin_chain, iv)
    x = d.get_gs()
    mixed = x + d.applyoperator(d.Sx[0], x) # 1/5 of the weight at Sz = +-1
    s, _, _, _ = _solved(spin_chain, iv, sector=True)
    # S^x_0 of the ground state has norm^2 1/4, all of it at Sz = +-1,
    # so 0.25/1.25 = 0.2 of the weight of the sum is outside Sz = 0
    for call in (lambda: s.set_gs(mixed), lambda: s.vev(s.Sz[0], wf=mixed)):
        with pytest.raises(mpsinterop.SectorWeightError) as err:
            call()
        assert isinstance(err.value, ValueError)
        assert err.value.weight == pytest.approx(0.2, abs=1e-8)
    p = s.import_mps(mixed, project=True)
    # the projection on Sz = 0 of the dense vector: up is the first state
    n = s.ns
    bits = (np.arange(2**n)[:, None] >> np.arange(n-1, -1, -1)) & 1
    in_sector = np.sum(1-2*bits, axis=1) == 0
    ref = vec(mixed)*in_sector
    assert np.linalg.norm(vec(p) - ref) < 1e-10*np.linalg.norm(ref)


@pytest.mark.parametrize("iv", [pytest.param(3, marks=needs_v3), "python"])
def test_a_state_of_another_site_list_raises(iv):
    sc, _, _, _ = _solved(spin_chain, iv)
    fc = fermionchain.Fermionic_Chain(sc.ns, itensor_version=iv)
    fc.set_hamiltonian(sum(fc.N[i] for i in range(sc.ns)))
    with pytest.raises(ValueError):
        fc.vev(fc.N[0], wf=sc.get_gs())


@pytest.mark.parametrize("model", MODELS, ids=IDS)
@pytest.mark.parametrize("sector", [False, True], ids=["dense", "sector"])
@needs_v3
def test_a_backend_switch_starts_from_the_ground_state(model, sector):
    """The stored ground state is the start of the new backend's solve:
    the answer is the new backend's own, converged by its own sweep check
    from the first sweep, and it is the ground state of ED"""
    e_ed, probe_ed = _ed(model)
    c, probe, _, _ = _solved(model, 3, sector=sector)
    e3 = c.gs_energy()
    v = vec(c.get_gs())
    for target in ("python", 3):
        if target == "python": c.setup_python()
        else: c.setup_cpp(3)
        assert c.wf0 is not None
        assert mpsinterop.in_sector_storage(c.wf0) == sector
        assert c.gs_energy() == pytest.approx(e_ed, abs=1e-8)
        # swept on the new backend, and converged from the first sweep
        energies = [r["energy"] if isinstance(r, dict) else r[0]
                    for r in c._session.gs_sweep_record()]
        assert len(energies) == c.nsweeps
        assert max(abs(e - e_ed) for e in energies) < 1e-8
        assert c.vev(probe).real == pytest.approx(probe_ed, abs=1e-8)
        assert abs(np.vdot(v, vec(c.get_gs()))) == pytest.approx(1.0, abs=1e-8)
    assert e3 == pytest.approx(e_ed, abs=1e-8)


@pytest.mark.parametrize("model", MODELS, ids=IDS)
@pytest.mark.parametrize("src", [pytest.param(3, marks=needs_v3), "python"])
def test_a_state_crosses_to_julia_live_and_back(src, model):
    pytest.importorskip("juliacall")
    e_ed, probe_ed = _ed(model)
    a, aprobe, _, sec = _solved(model, src)
    j, probe, _, _ = model("julia_live")
    wa = a.get_gs()
    assert j.vev(j.hamiltonian, wf=wa).real == pytest.approx(e_ed, abs=1e-8)
    # an MPO of julia_live on a state of src, and the overlap back
    assert wa.dot(j.toMPO(probe)*wa).real == pytest.approx(probe_ed,
                                                          abs=1e-8)
    assert a.aMb(j.get_gs(), aprobe, j.get_gs()).real == pytest.approx(
        probe_ed, abs=1e-8)
    j.set_gs(wa)
    assert j.vev(probe).real == pytest.approx(probe_ed, abs=1e-8)
    assert abs(a.overlap(wa, j.get_gs())) == pytest.approx(1.0, abs=1e-8)
    # a Julia state from before set_conserved_sector meets an operator of
    # the chain in its sector
    wj = j.get_gs()
    j.set_conserved_sector(**sec)
    assert wj.dot(probe*wj).real == pytest.approx(probe_ed, abs=1e-8)
    # into a sector of julia_live, and back to the chain of src
    js, jprobe, _, _ = model("julia_live", sector=True)
    js.set_gs(wa)
    assert js.gs_energy() == pytest.approx(e_ed, abs=1e-8)
    assert mpsinterop.in_sector_storage(js.get_gs())
    assert a.vev(aprobe, wf=js.get_gs()).real == pytest.approx(probe_ed,
                                                               abs=1e-8)


@pytest.mark.parametrize("iv", [pytest.param(3, marks=needs_v3), "python"])
def test_a_sum_kept_as_a_list_mixes_storages(iv):
    """A sum kept as a list of a sector state, plus a dense state of
    another chain, is the dense sum of the two"""
    s, probe, _, _ = _solved(spin_chain, iv, sector=True)
    d, _, _, _ = _solved(spin_chain, iv)
    ws = s.get_gs()
    # a dense state at Sz=0 that is not the ground state
    x = (d.Sx[0]*d.Sx[1] + d.Sy[0]*d.Sy[1] + 0.3*d.Sz[2])*d.get_gs()
    v = vec(ws) + vec(x)
    mixed = s.mps_sum([ws]) + x
    together = s.mps_sum([ws, x], [1.0, 1.0])
    assert mixed.norm() == pytest.approx(np.linalg.norm(v), abs=1e-8)
    assert mixed.expectation(probe).real == pytest.approx(
        together.expectation(probe).real, abs=1e-8)
    assert mixed.overlap(x).real == pytest.approx(np.vdot(v, vec(x)).real,
                                                  abs=1e-8)
    w = vec(mixed.contract())
    assert np.linalg.norm(w - v) < 1e-8*np.linalg.norm(v)


@needs_v3
def test_the_import_at_cutoff_zero_keeps_the_bond():
    """At cutoff=0 the import of a dense ground state into a sector keeps
    its bond dimension (the leak of a truncated state sits on every charge
    of a bond, and grew it from 32 to 240 at 40 sites), and keeps the
    state"""
    n, m = 24, 16
    def chain(iv, sector=False):
        sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
        h = 0
        for d, J in ((1, 1.0), (2, 0.5)):
            for i in range(n-d):
                h = h + J*(sc.Sx[i]*sc.Sx[i+d] + sc.Sy[i]*sc.Sy[i+d]
                           + sc.Sz[i]*sc.Sz[i+d])
        sc.set_hamiltonian(h)
        sc.maxm, sc.cutoff = m, 0.0
        if sector: sc.set_conserved_sector(Sz=0)
        return sc
    d = chain(3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wd = d.get_gs()
    e = d.vev(d.hamiltonian).real
    for iv in (3, "python"):
        s = chain(iv, sector=True)
        p = s.import_mps(wd, project=True)
        bonds = [a.shape[-1] for a in mpsinterop.export_arrays(p)[:-1]]
        assert max(bonds) <= m
        f = abs(p.dot(wd))**2/(p.dot(p).real*wd.dot(wd).real)
        assert 1.0 - f < 1e-6
        assert s.vev(s.hamiltonian, wf=p).real == pytest.approx(e, abs=1e-5)


@needs_v3
def test_a_bond_state_of_no_weight_does_not_stop_the_import():
    """|up up down down> with one more bond state of zero weight, whose
    charge the bond left of it does not reach once the sweep back has
    dropped its own partner of rounding weight. About one dense v3 ground
    state in 25 of the test above has one."""
    sc = spinchain.Spin_Chain([2]*4, itensor_version=3)
    sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] for i in range(3)))
    sc.set_conserved_sector(Sz=0)
    from dmrgpy.pyitensor.grading import Grading
    from dmrgpy.pyitensor.sites import SiteX
    g = Grading(SiteX(list(sc.sites)), [("Sz", 0)])
    # the bonds carry the charge of the sites on their left; the second state
    # of the middle bond, charge -2, has no partner left of it
    up, dn = 0, 1
    arrs = [np.zeros(s) for s in ((1, 2, 1), (1, 2, 2), (2, 2, 1), (1, 2, 1))]
    arrs[0][0, up, 0] = arrs[1][0, up, 0] = arrs[2][0, dn, 0] = 1.0
    arrs[3][0, dn, 0] = 1.0
    labels = [np.array([[1]]), np.array([[2], [-2]]), np.array([[1]])]
    mpsinterop._drop_unreached(g, arrs, labels, g.site_q)
    assert [len(x) for x in labels] == [1, 1, 1]
    wit = mpsinterop._witnesses(g, labels, g.site_q, 4)
    p = mpsinterop._wrap(sc, sc._session.mps_from_graded_arrays(
        [a.astype(complex) for a in arrs], wit))
    assert [sc.vev(sc.Sz[i], wf=p).real for i in range(4)] == pytest.approx(
        [0.5, 0.5, -0.5, -0.5], abs=1e-12)


def test_v2_states_stay_in_their_session():
    if not cppext.available(2):
        pytest.skip("needs the compiled mpscpp2 extension")
    a, _, _, _ = _solved(spin_chain, 2)
    b, probe, _, _ = _solved(spin_chain, "python")
    with pytest.raises(NotImplementedError):
        b.vev(probe, wf=a.get_gs())
    with pytest.raises(NotImplementedError):
        a.vev(a.Sz[0], wf=b.get_gs())


ABORT_SCRIPT = r"""
import sys, copy, warnings
sys.path.insert(0, sys.argv[1])
warnings.simplefilter("ignore")
from dmrgpy import fermionchain, multioperator, rootndmrg
V = eval(sys.argv[2])
n = 6
def chain():
    fc = fermionchain.Fermionic_Chain(n, itensor_version=V); fc.maxm = 32
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i]
                           for i in range(n-1))
                       + sum(0.3*(-1)**i*fc.N[i] for i in range(n)))
    return fc
def copied():
    fc = chain(); wf = fc.get_gs(); return copy.deepcopy(fc), wf
def moved():
    fc = chain(); fc.set_conserved_sector(Nf=2); wf = fc.get_gs()
    fc.set_conserved_sector(Nf=4); return fc, wf
def dense_on_sector(): # the dense ground state is at Nf=3
    wf = chain().get_gs(); fc = chain(); fc.set_conserved_sector(Nf=3)
    return fc, wf
def sector_on_dense():
    fc = chain(); fc.set_conserved_sector(Nf=3); return chain(), fc.get_gs()
one = multioperator.identity()
CALLS = [
 ("vev", lambda c, w: c.vev(c.N[2], wf=w)),
 ("correlation matrix", lambda c, w: c.get_correlation_matrix(wf=w)),
 ("bond entropy", lambda c, w: c.get_bond_entropy(w, 2, 3)),
 ("site entropy", lambda c, w: c.get_site_entropy(w, 2)),
 ("pair entropy", lambda c, w: c.get_pair_entropy(w, 1, 2)),
 ("hadamard", lambda c, w: c.hadamard_product(w, w, conj=(True, False))),
 ("mps_sum", lambda c, w: c.mps_sum([w, w], [1.0, 0.5]).norm()),
 ("applyinverse", lambda c, w: c.applyinverse(c.hamiltonian + 10.0*one, w)),
 ("exponential", lambda c, w: c.exponential(-0.1*c.hamiltonian, w)),
 ("imaginary time", lambda c, w: c.evolve_imaginary_time(w, 0.1)),
 ("mpo aMb", lambda c, w: c.aMb(w, c.toMPO(c.N[2]), w)),
 ("distribution", lambda c, w: c.get_distribution(X=c.N[2], wf=w)),
 ("rootn", lambda c, w: (c.gs_energy(), # it reads e0 of the chain
          rootndmrg.rootn_resolvent(c, c.N[2], c.N[2], 0.5, 0.3, N=2,
                                    nkry=3, wf0=w))),
]
for case, make in (("copied", copied), ("moved", moved),
                   ("dense on sector", dense_on_sector),
                   ("sector on dense", sector_on_dense)):
    for name, call in CALLS:
        fc, wf = make()
        try:
            call(fc, wf)
            print("%s|%s|returned" % (case, name), flush=True)
        except ValueError:
            print("%s|%s|ValueError" % (case, name), flush=True)
        except Exception as e:
            print("%s|%s|%s" % (case, name, type(e).__name__), flush=True)
"""


@pytest.mark.parametrize("iv", [pytest.param(3, marks=needs_v3), "python"])
def test_no_method_aborts_on_a_state_of_another_session(iv):
    """Every method that takes a state, given the state of a copy of the
    chain, of another conserved sector, a dense state on a sector chain or
    a sector state on a dense chain, returns or raises a Python exception,
    in a fresh interpreter so that an abort fails the test (a sector state
    against a dense one crashed v3 in innerC): the copy and the two
    storages are converted and answer, the other sector answers where the
    operation goes dense and refuses where it needs the sector"""
    import os, subprocess, sys
    src = os.path.join(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))), "src")
    p = subprocess.run([sys.executable, "-c", ABORT_SCRIPT, src, repr(iv)],
                       capture_output=True, text=True, timeout=900)
    assert p.returncode == 0, (p.returncode, p.stdout[-2000:],
                               p.stderr[-2000:])
    out = [line.split("|") for line in p.stdout.splitlines()
           if line.count("|") == 2]
    assert len(out) == 52, p.stdout
    # these two refuse any state on a chain with a sector (dense only)
    dense_only = ("hadamard", "imaginary time")
    for case, name, kind in out:
        if case == "moved" or (case == "dense on sector"
                               and name in dense_only):
            assert kind in ("returned", "ValueError"), (name, kind)
        else:
            assert kind == "returned", (case, name, kind)
