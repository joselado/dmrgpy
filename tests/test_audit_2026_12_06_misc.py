"""Regressions of the misc cluster of the 2026-12-06 hole hunt.

misc-1: get_charge_gap doubled its penalty with no bound. In a conserved
sector the penalty cannot move N, and on a filled chain N+1 does not
exist, so ED looped forever, v3 raised after about 1022 solves or aborted
the process, and "python" raised a different error. It now solves the
shifted sector directly when the chain holds one, refuses a target out of
reach with ValueError before the loop, and bounds the penalty at a few
times the energy scale of H. The anchor is ED restricted to the sectors.

misc-2: an H set as an MPO had |e0| as the scale of its sweep check, so an
H whose ground energy is 0 (S^2_total) warned "did not converge" on every
converged solve. The MPO now carries the coefficient scale of the
MultiOperators it was built from, the scale of the same H written as a
MultiOperator.

misc-3: ctmode="full" on native spinful sites raised AttributeError on
"python", and the refusal of ctmode="sweep" pointed there. A refusal for a
backend is NotImplementedError, as capabilities.REFUSAL."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension"))
BACKENDS = ["ED", "python", V3]
MAX_SOLVES = 30  # far above what any case needs, far below the old loop


def _on(chain, b):
    if b == "ED":
        chain.mode = "ED"
    elif b == "python":
        chain.setup_python()
    else:
        chain.setup_cpp(version=3)
    chain.maxm = 30
    chain.nsweeps = 10
    return chain


def _count_solves(monkeypatch, cls):
    """Count the ground-state solves of every chain of class cls, and
    stop the old unbounded loop early instead of letting it hang or
    abort the process."""
    calls = [0]
    orig = cls.gs_energy

    def counted(self, *a, **k):
        calls[0] += 1
        if calls[0] > MAX_SOLVES:
            raise AssertionError("more than %d ground-state solves"
                                 % MAX_SOLVES)
        return orig(self, *a, **k)
    monkeypatch.setattr(cls, "gs_energy", counted)
    return calls


def _spinless(b, n=7, mu=0.0, sector=None):
    fc = _on(fermionchain.Fermionic_Chain(n), b)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.N[i] * fc.N[i + 1]
    h = h + h.get_dagger() - mu * sum(fc.N)
    for i in range(n):
        h = h + 0.05 * i * fc.N[i]
    fc.set_hamiltonian(h)
    if sector:
        fc.set_conserved_sector(**sector)
    return fc


def _native(b, n=3, sector=None):
    fc = _on(fermionchain.Spinful_Fermionic_Chain_Native(n), b)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 1.5 * fc.Nup[i] * fc.Ndn[i] - 0.6 * (fc.Nup[i] + fc.Ndn[i])
        h = h + 0.1 * i * fc.Nup[i]  # no spin or reflection degeneracy
    fc.set_hamiltonian(h)
    if sector:
        fc.set_conserved_sector(**sector)
    return fc


def _quiet(f, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*a, **k)


# ------------------------------------------------------------------ misc-1

@pytest.mark.parametrize("b", BACKENDS)
def test_charge_gap_in_an_nf_sector_is_the_shifted_sector_gap(b, monkeypatch):
    ref = (_spinless("ED", sector=dict(Nf=4)).gs_energy()
           - _spinless("ED", sector=dict(Nf=3)).gs_energy())
    fc = _spinless(b, sector=dict(Nf=3))
    calls = _count_solves(monkeypatch, fermionchain.Fermionic_Chain)
    gap = _quiet(fc.get_charge_gap)
    assert gap == pytest.approx(ref, abs=1e-6)
    assert calls[0] <= 3
    # the same number as the penalty route without a sector
    assert _quiet(_spinless(b).get_charge_gap) == pytest.approx(ref, abs=1e-6)


@pytest.mark.parametrize("b", BACKENDS)
def test_charge_gap_in_an_nf_sz_sector_takes_both_spins(b, monkeypatch):
    """Adding an electron to (Nf=3, Sz=1) reaches Sz=0 and Sz=2 (Sz in
    2*Sz units); the gap is the lower of the two."""
    e0 = _native("ED", sector=dict(Nf=3, Sz=1)).gs_energy()
    e1 = min(_native("ED", sector=dict(Nf=4, Sz=s)).gs_energy()
             for s in (0, 2))
    fc = _native(b, sector=dict(Nf=3, Sz=1))
    calls = _count_solves(monkeypatch,
                          fermionchain.Spinful_Fermionic_Chain_Native)
    assert _quiet(fc.get_charge_gap) == pytest.approx(e1 - e0, abs=1e-6)
    assert calls[0] <= 4


def _interleaved(b, n=3, sector=None):
    fc = _on(fermionchain.Spinful_Fermionic_Chain(n), b)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 1.5 * fc.Nup[i] * fc.Ndn[i] - 0.6 * (fc.Nup[i] + fc.Ndn[i])
        h = h + 0.1 * i * fc.Nup[i]
    fc.set_hamiltonian(h)
    if sector:
        fc.set_conserved_sector(**sector)
    return fc


@pytest.mark.parametrize("b,sector", [("ED", dict(Nf=3, Sz=1)),
                                      ("python", dict(Nf=3)),
                                      (V3.values[0], dict(Nf=3))],
                         ids=["ED-Nf-Sz", "python-Nf", "3-Nf"])
def test_charge_gap_on_the_interleaved_spinful_chain(b, sector, monkeypatch):
    """2n spinless modes, Sz only on ED: the shifted sector, against ED."""
    if b == 3 and not cppext.available(3):
        pytest.skip("requires the compiled mpscpp3 (ITensor v3) extension")
    e0 = _interleaved("ED", sector=sector).gs_energy()
    if "Sz" in sector:
        e1 = min(_interleaved("ED", sector=dict(Nf=4, Sz=s)).gs_energy()
                 for s in (0, 2))
    else:
        e1 = _interleaved("ED", sector=dict(Nf=4)).gs_energy()
    fc = _interleaved(b, sector=sector)
    calls = _count_solves(monkeypatch, fermionchain.Fermionic_Chain)
    assert _quiet(fc.get_charge_gap) == pytest.approx(e1 - e0, abs=1e-6)
    assert calls[0] <= 4


@pytest.mark.parametrize("b", BACKENDS)
def test_charge_gap_refuses_a_filled_chain(b, monkeypatch):
    fc = _spinless(b, n=5, mu=5.0)
    calls = _count_solves(monkeypatch, fermionchain.Fermionic_Chain)
    with pytest.raises(ValueError, match="outside 0..5"):
        _quiet(fc.get_charge_gap)
    assert calls[0] <= 1
    # and the same in a full sector, before any solve of N+1
    fc = _spinless(b, n=5, sector=dict(Nf=5))
    with pytest.raises(ValueError, match="outside 0..5"):
        _quiet(fc.get_charge_gap)


@pytest.mark.parametrize("b", ["ED", "python"])
def test_charge_gap_refuses_a_non_integer_d(b, monkeypatch):
    fc = _spinless(b)
    calls = _count_solves(monkeypatch, fermionchain.Fermionic_Chain)
    with pytest.raises(ValueError, match="not an integer"):
        _quiet(fc.get_charge_gap, d=0.5)
    assert calls[0] == 0


def test_the_penalty_of_sector_gap_is_bounded(monkeypatch):
    """A target that is not an eigenvalue of A is never reached; the loop
    stops at a few times the energy scale of H and says so."""
    from dmrgpy import gap
    fc = _spinless("ED")
    calls = _count_solves(monkeypatch, fermionchain.Fermionic_Chain)
    with pytest.raises(RuntimeError, match="not reached"):
        _quiet(gap.sector_gap, fc, sum(fc.N), d=0.5)
    assert calls[0] <= 12


# ------------------------------------------------------------------ misc-2

def _s2_chain(n=6):
    sc = spinchain.Spin_Chain([2] * n, itensor_version=3)
    sc.maxm, sc.nsweeps = 40, 20
    return sc


@pytest.mark.skipif(not cppext.available(3), reason="needs itensor_version=3")
@pytest.mark.parametrize("rep", range(2))
def test_an_mpo_hamiltonian_with_zero_ground_energy_is_judged_by_its_scale(rep):
    sc = _s2_chain()
    Sx, Sy, Sz = sum(sc.Sx), sum(sc.Sy), sum(sc.Sz)
    S2 = (sc.toMPO(Sx) * sc.toMPO(Sx) + sc.toMPO(Sy) * sc.toMPO(Sy)
          + sc.toMPO(Sz) * sc.toMPO(Sz))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        sc.set_hamiltonian(S2)
        e = sc.gs_energy()
        sc.get_gs()
    msgs = [str(x.message) for x in w if "did not converge" in str(x.message)]
    assert abs(e) < 1e-8  # the minimum of S^2 is 0
    assert msgs == []
    cert = sc.gs_certificate
    assert cert["converged"] is True
    # the scale of the same operator written as a MultiOperator
    mo = _s2_chain()
    mo.set_hamiltonian(Sx * Sx + Sy * Sy + Sz * Sz)
    from dmrgpy import groundstate
    assert cert["scale"] == pytest.approx(groundstate.energy_scale(mo))


@pytest.mark.skipif(not cppext.available(3), reason="needs itensor_version=3")
def test_a_constant_does_not_enter_the_scale_of_an_mpo():
    """toMPO(h + c) gets the scale of h, as h + c does as a MultiOperator."""
    from dmrgpy import groundstate
    sc = spinchain.Spin_Chain([2] * 8, itensor_version=3)
    h = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
            for i in range(7))
    mo_scale = groundstate.coefficient_scale(h)[0]
    op = sc.toMPO(h + 1e4)
    assert op.coefficient_scale == pytest.approx(mo_scale)
    assert op.constant == pytest.approx(1e4)
    sc.set_hamiltonian(op)
    assert groundstate.energy_scale(sc, 1e4) == pytest.approx(mo_scale)
    # the bound follows the algebra: 2*(A+c)*(A+c) - (A+c)^dagger
    a = sc.toMPO(h + 2.0)
    s, c = mo_scale, 2.0
    b = 2 * (a * a) - a.get_dagger()
    assert b.coefficient_scale == pytest.approx(2 * (s * s + 2 * c * s) + s)
    assert b.constant == pytest.approx(2 * c * c - c)


# ------------------------------------------------------------------ misc-3

def _native_gs(b):
    fc = _native(b)
    fc.maxm, fc.nsweeps = 40, 12
    return _quiet(fc.get_gs)


def test_full_four_point_tensor_on_native_spinful_python():
    wf = _native_gs("python")
    full = wf.get_four_correlation_tensor(ctmode="full")
    fold = wf.get_four_correlation_tensor(ctmode="fold")
    assert np.max(np.abs(full - fold)) < 1e-10
    noacc = wf.get_four_correlation_tensor(ctmode="full", accelerate=False)
    assert np.max(np.abs(full - noacc)) < 1e-10
    ed = _native_gs("ED").get_four_correlation_tensor()
    assert np.max(np.abs(full - ed)) < 1e-5


@pytest.mark.parametrize("b", ["python", V3])
def test_sweep_refusal_on_native_spinful_names_fold(b):
    wf = _native_gs(b)
    with pytest.raises(NotImplementedError, match='ctmode="fold"'):
        wf.get_four_correlation_tensor(ctmode="sweep")
    wf.get_four_correlation_tensor(ctmode="fold")  # and that one answers


@pytest.mark.skipif(not cppext.available(3), reason="needs itensor_version=3")
def test_batched_refuses_v3_with_the_refusal_type():
    from dmrgpy import capabilities
    wf = _native_gs(3)
    with pytest.raises(capabilities.REFUSAL):
        wf.get_four_correlation_tensor(ctmode="batched")
