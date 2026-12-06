"""Regressions of the second group of leads left by the 2026-12-06 hole
hunt (docs/audit_2026_12_06_hole_hunt.md, "Left open, and new leads").

- summps refuses an unknown keyword with TypeError.
- On DMRG in a conserved sector, get_excited_states checks n against the
  dimension of the sector, counted from the site charges, and raises
  ValueError as ED does.
- kpm_extrapolate is applied on the ED KPM route as on DMRG.
- The reuse of an unconverged NH-DMRG state warns (RuntimeWarning) and
  prints nothing.
- The METTS guard refuses a basis name that some sites do not carry.
- CVM_explicit info counts the cost of a warm solve that is redone cold.
- get_charge_gap has a row in the capability table, with its gate.

Self-contained (no _helpers import), so a copy runs on an older tree.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension"))


def _on(chain, backend, maxm=30, nsweeps=10):
    if backend == "ED":
        chain.mode = "ED"
    elif backend == "python":
        chain.setup_python()
    else:
        chain.setup_cpp(version=backend)
    chain.maxm = maxm
    chain.nsweeps = nsweeps
    return chain


def _heisenberg(backend, n=4):
    sc = _on(spinchain.Spin_Chain([2] * n), backend)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
        h = h + 0.7 * sc.Sz[i] * sc.Sz[i + 1]
    for i in range(n):
        h = h + 0.05 * i * sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


def _quiet(f, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*a, **k)


# ------------------------------------------------------------------ summps

@pytest.mark.parametrize("backend", ["ED", "python"])
def test_summps_refuses_an_unknown_keyword(backend):
    sc = _heisenberg(backend)
    wf = _quiet(sc.get_gs)
    with pytest.raises(TypeError):
        sc.summps(wf, wf, maxm=3)
    from dmrgpy import mpsalgebra
    with pytest.raises(TypeError):
        mpsalgebra.summps(sc, wf, wf, cutoff=1e-3)
    # the documented keyword still works
    s = sc.summps(wf, wf, mode="ED" if backend == "ED" else "DMRG")
    assert abs(sc.overlap(s, s) - 4.0) < 1e-8


# --------------------------------------------------- excited states, sector

def _spin1(backend, n=4):
    sc = _on(spinchain.Spin_Chain([3] * n), backend)
    h = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
            + sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1))
    sc.set_hamiltonian(h)
    return sc


def _spinless(backend, n=6):
    fc = _on(fermionchain.Fermionic_Chain(n), backend)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.N[i] * fc.N[i + 1]
    h = h + h.get_dagger()
    fc.set_hamiltonian(h)
    return fc


def _native(backend, n=3):
    fc = _on(fermionchain.Spinful_Fermionic_Chain_Native(n), backend)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 1.5 * fc.Nup[i] * fc.Ndn[i]
    fc.set_hamiltonian(h)
    return fc


@pytest.mark.parametrize("make,sector", [
    (_heisenberg, dict(Sz=0)), (_heisenberg, dict(Sz=4)),
    (_spin1, dict(Sz=2)), (_spinless, dict(Nf=2)),
    (_native, dict(Nf=3, Sz=1)), (_native, dict(Nf=4))],
    ids=["spin-Sz0", "spin-Sz4", "spin1-Sz2", "spinless-Nf2",
         "native-Nf3-Sz1", "native-Nf4"])
def test_the_sector_dimension_on_dmrg_is_that_of_ed(make, sector):
    from dmrgpy import excited
    assert hasattr(excited, "sector_dimension")
    ed = make("ED")
    ed.set_conserved_sector(**sector)
    ref = ed.get_ED_obj().sector_dimension()
    dm = make("python")
    dm.set_conserved_sector(**sector)
    assert excited.sector_dimension(dm) == ref
    assert excited.space_dimension(dm) == ref
    assert excited.search_space_dimension(dm) == ref


def test_an_ed_only_sector_charge_is_not_counted_as_zero():
    """the interleaved spinful chain has spinless sites, so its Sz sector
    exists on ED only: the count is None there, never 0"""
    from dmrgpy import excited
    fc = _on(fermionchain.Spinful_Fermionic_Chain(3), "ED")
    h = 0
    for i in range(2):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    fc.set_hamiltonian(h + h.get_dagger() + 0.3 * sum(fc.Nup))
    fc.set_conserved_sector(Nf=3, Sz=1)
    assert excited.sector_dimension(fc) is None
    assert len(fc.get_excited(n=2)) == 2


def test_the_sector_dimension_is_counted_at_any_size():
    """C(100, 50) states, counted without building anything"""
    from math import comb
    from dmrgpy import excited
    fc = fermionchain.Fermionic_Chain(100)
    fc.setup_python()
    fc.set_conserved_sector(Nf=50)
    assert excited.sector_dimension(fc) == comb(100, 50)


@pytest.mark.parametrize("backend", ["python", V3])
def test_dmrg_request_above_the_sector_raises(backend):
    sc = _heisenberg(backend)
    sc.set_conserved_sector(Sz=2)  # 4 states of 16
    with pytest.raises(ValueError, match="sector .* has dimension 4"):
        _quiet(sc.get_excited, n=5)
    with pytest.raises(ValueError, match="sector .* has dimension 4"):
        _quiet(sc.get_excited_states, n=5)
    # at the dimension it still runs
    es = _quiet(sc.get_excited, n=4)
    ed = _heisenberg("ED")
    ed.set_conserved_sector(Sz=2)
    assert np.allclose(np.sort(np.real(es)), ed.get_excited(n=4, mode="ED"),
                       atol=1e-6)


def test_dmrg_request_above_a_one_state_sector_raises():
    """4 sites at Sz=4 (2*Sz units) hold one state: n=2 used to return
    one energy after three "not normalizable" prints"""
    sc = _heisenberg("python")
    sc.set_conserved_sector(Sz=4)
    with pytest.raises(ValueError, match="dimension 1"):
        _quiet(sc.get_excited, n=2)


# --------------------------------------------------- kpm_extrapolate on ED

def _stub(calls):
    """A stand-in for the autoregressive extrapolation, which needs
    statsmodels: the moments padded with zeros to fac times as many."""
    def extrapolate(mus, fac, extrapolation_mode="1/n"):
        calls.append(len(mus))
        out = np.zeros(int(fac * len(mus)), dtype=np.complex128)
        out[:len(mus)] = mus
        return out
    return extrapolate


def _kpm(backend, es, extrapolate):
    sc = _heisenberg(backend, n=6)
    sc.maxm, sc.nsweeps = 40, 12
    sc.kpmmaxm = 40
    sc.kpm_extrapolate = extrapolate
    sc.kpm_extrapolate_factor = 2.0
    sc.kpm_extrapolate_mode = "plain"
    return _quiet(sc.get_dynamical_correlator, name=(sc.Sz[1], sc.Sz[1]),
                  es=es, delta=0.2)[1]


def test_kpm_extrapolate_is_applied_on_ed_as_on_dmrg(monkeypatch):
    from dmrgpy.algebra import kpm, kpmextrapolate
    calls = []
    monkeypatch.setattr(kpm, "extrapolate_moments", _stub(calls))
    monkeypatch.setattr(kpmextrapolate, "require_statsmodels", lambda: None)
    es = np.linspace(-0.5, 4.0, 60)
    ed = _kpm("ED", es, True)
    assert len(calls) == 1  # the ED route took the extrapolation
    dmrg = _kpm("python", es, True)
    assert len(calls) == 2
    plain = _kpm("ED", es, False)
    # the flag changes the curve, and ED and DMRG change it the same way
    assert np.max(np.abs(ed - plain)) > 1e-2
    assert np.max(np.abs(ed - dmrg)) < 1e-3


def test_kpm_extrapolate_refuses_a_bad_mode_on_ed_before_the_solve():
    sc = _heisenberg("ED")
    sc.kpm_extrapolate = True
    sc.kpm_extrapolate_mode = "bogus"
    with pytest.raises(ValueError, match="kpm_extrapolate_mode"):
        sc.get_dynamical_correlator(submode="KPM", delta=0.2,
                                    name=(sc.Sz[0], sc.Sz[0]))
    assert not sc.computed_gs


def test_kpm_extrapolate_without_statsmodels_raises_before_the_solve(
        monkeypatch):
    import builtins
    real = builtins.__import__

    def no_statsmodels(name, *a, **k):
        if name.startswith("statsmodels"):
            raise ImportError("no statsmodels here")
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", no_statsmodels)
    for backend in ("ED", "python"):
        sc = _heisenberg(backend)
        sc.kpm_extrapolate = True
        sc.kpm_extrapolate_mode = "plain"
        with pytest.raises(ImportError, match="statsmodels"):
            sc.get_dynamical_correlator(submode="KPM", delta=0.2,
                                        name=(sc.Sz[0], sc.Sz[0]))
        assert not sc.computed_gs


def test_kpm_extrapolate_ed_and_dmrg_agree_with_statsmodels():
    pytest.importorskip("statsmodels")
    es = np.linspace(-0.5, 4.0, 60)
    ed = _kpm("ED", es, True)
    dmrg = _kpm("python", es, True)
    assert np.max(np.abs(ed - dmrg)) < 1e-3


# ----------------------------------------- reuse of an unconverged NH state

def _pt_chain(backend, n=4, g=0.3):
    sc = _on(spinchain.Spin_Chain([2] * n), backend)
    h = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
            for i in range(n - 1))
    h = h + sum(1j * g * (-1)**i * sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


@pytest.mark.parametrize("backend", ["python", V3])
def test_the_reuse_of_an_unconverged_nh_state_warns_and_prints_nothing(
        backend, capsys):
    sc = _pt_chain(backend)
    _quiet(sc.gs_energy, tol=1e-30, ntries=1)  # no solve reaches it
    capsys.readouterr()
    with pytest.warns(RuntimeWarning, match="did not converge"):
        sc.vev(sc.Sz[0])
    with pytest.warns(RuntimeWarning, match="did not converge"):
        sc.gs_energy()
    assert "did not converge" not in capsys.readouterr().out


# ------------------------------------------------ METTS guard, mixed chain

def _spin_boson(backend):
    c = bosonchain.SpinBoson_Chain(["S=1/2", "B2", "S=1/2", "B2"])
    _on(c, backend)
    h = c.Sz[0] * c.Sz[2] + c.Sx[0] * c.Sx[2] + c.Sy[0] * c.Sy[2]
    h = h + 0.5 * c.Sz[0] * (c.A[1] + c.Adag[1])
    h = h + 0.5 * c.Sz[2] * (c.A[3] + c.Adag[3]) + c.N[1] + c.N[3]
    c.set_hamiltonian(h)
    return c


@pytest.mark.parametrize("backend", ["python", V3])
@pytest.mark.parametrize("basis", [("Sz",), ("Sz", "Sx"), ("N",)])
def test_metts_refuses_a_basis_name_some_sites_lack(backend, basis):
    """Sz is not defined on a boson site and N not on a spin site, so the
    collapse cannot draw a product state; every backend's sampler refused
    it in its own way (ValueError on "python", RuntimeError on v3) and the
    guard returned without a check"""
    c = _spin_boson(backend)
    from dmrgpy.vevtk import mettsvev
    with pytest.raises(ValueError, match="not defined on sites"):
        mettsvev._check_basis(c, basis)
    with pytest.raises(ValueError, match="not defined on sites"):
        c.metts_vev(c.Sz[0], 1.0, nsamples=2, nwarmup=1, basis_ops=basis)
    with pytest.raises(ValueError, match="not defined on sites"):
        c.metts_dynamical_correlator((c.Sz[0], c.Sz[0]), 1.0, nsamples=2,
                                     nwarmup=1, basis_ops=basis)


# ----------------------------------------- CVM_explicit, a redone warm solve

def _cvm_chain(backend, n=8):
    sc = _on(spinchain.Spin_Chain([2] * n), backend, maxm=20, nsweeps=10)
    h = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
            + sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1))
    sc.set_hamiltonian(h)
    _quiet(sc.gs_energy)
    return sc


def test_cvm_explicit_info_counts_a_redone_warm_solve(monkeypatch):
    """Every warm solve is made to fail its certificate, so every
    frequency after the first is solved twice; info must count both"""
    from dmrgpy.pyitensor import resolvent
    real_solve = resolvent.resolvent_solve
    calls = []

    def solve(H, b, a, z, *args, **kwargs):
        y, rec = real_solve(H, b, a, z, *args, **kwargs)
        rec["_warm"] = kwargs.get("y0") is not None
        calls.append((complex(z), sum(rec["matvecs"]), sum(rec["solves"]),
                      sum(rec["seconds"]), rec["_warm"]))
        return y, rec
    monkeypatch.setattr(resolvent, "resolvent_solve", solve)
    monkeypatch.setattr(resolvent, "certified",
                        lambda rec, tol: not rec.get("_warm", False))
    sc = _cvm_chain("python")
    sc.cvm_maxm = 8
    es = np.linspace(0.4, 1.0, 5)  # spacing 0.15, neighbours at delta=0.2
    _, _, rep = _quiet(sc.get_dynamical_correlator, submode="CVM_explicit",
                       name=(sc.Sz[3], sc.Sz[3]), es=es, delta=0.2,
                       info=True)
    assert sum(w for *_, w in calls) == len(es) - 1  # warm, then redone
    e0 = sc.gs_energy()
    for k, e in enumerate(es):
        mine = [c for c in calls if abs(c[0] - (e0 + e + 0.2j)) < 1e-12]
        assert len(mine) == (1 if k == 0 else 2)
        assert rep["matvecs"][k] == sum(c[1] for c in mine)
        assert rep["solves"][k] == sum(c[2] for c in mine)
        assert rep["seconds"][k] == pytest.approx(sum(c[3] for c in mine))


@pytest.mark.parametrize("backend", ["python", V3])
def test_a_redone_warm_solve_keeps_its_cost_in_the_record(backend):
    """A natural crossing from a certified to an uncertified frequency, on
    the session's records: the cold redo is the cold solve to the bit,
    and the dropped warm solve's cost is in the redo_* fields"""
    from dmrgpy.pyitensor import resolvent
    sc = _cvm_chain(backend)
    e0 = sc.gs_energy()
    A = sc.Sz[3]
    zs = [e0 + w + 0.2j for w in np.linspace(0.4, 1.6, 9)]

    def records(warm, maxdim, tol):
        if backend == 3:
            cppext.get_backend(3).set_resolvent_warm_start(warm)
        else:
            resolvent.WARM_START = warm
        try:
            recs = sc._session.resolvent_correlator(
                sc.hamiltonian.to_terms(), A.to_terms(), None,
                sc.get_gs().cpp_handle, [complex(z) for z in zs], maxdim, 10,
                tol, True, "imag")
        finally:
            if backend == 3:
                cppext.get_backend(3).set_resolvent_warm_start(True)
            else:
                resolvent.WARM_START = True
        return [dict(r) for r in recs]
    found = None
    for maxdim, tol in ((8, 1e-2), (6, 1e-2), (10, 1e-2), (8, 3e-2)):
        warm = records(True, maxdim, tol)
        redone = [k for k in range(1, len(zs))
                  if resolvent.certified(warm[k - 1], tol)
                  and not resolvent.certified(warm[k], tol)]
        if redone:
            found = (maxdim, tol, warm, redone)
            break
    if found is None:
        pytest.skip("no certified-to-uncertified crossing on this grid")
    maxdim, tol, warm, redone = found
    cold = records(False, maxdim, tol)
    for k in redone:
        assert warm[k]["G_sweeps"] == cold[k]["G_sweeps"]
        assert warm[k]["matvecs"] == cold[k]["matvecs"]
        assert warm[k]["redo_matvecs"] > 0
        assert warm[k]["redo_solves"] > 0
        assert warm[k]["redo_seconds"] > 0.0
    for k in range(len(zs)):
        if k not in redone:
            assert warm[k]["redo_matvecs"] == 0


# ------------------------------------------------- charge gap, capability

def test_get_charge_gap_has_a_row_with_its_gate():
    from dmrgpy import capabilities as cap
    assert cap.owner("get_charge_gap") == "gap.charge"
    row = cap.CAPABILITIES["gap.charge"]
    assert not row.experimental and row.gate
    assert row.status["julia_live"] == cap.UNTESTED


def _gap_chain(backend, n):
    fc = _on(fermionchain.Fermionic_Chain(n), backend, maxm=40, nsweeps=12)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + 0.5 * fc.N[i] * fc.N[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h - 0.2 * (1 + 0.1 * i) * fc.N[i]
    fc.set_hamiltonian(h)
    return fc


@pytest.mark.skipif(not cppext.available(3),
                    reason="requires the compiled mpscpp3 (ITensor v3) "
                    "extension")
def test_charge_gap_python_matches_v3_at_a_larger_size():
    """The gate's second MPS backend at a larger size: the shifted-sector
    route at 14 sites and the penalty route at 10"""
    for n, sector in ((14, dict(Nf=6)), (10, None)):
        gaps, warned = [], False
        for backend in ("python", 3):
            fc = _gap_chain(backend, n)
            if sector:
                fc.set_conserved_sector(**sector)
            with warnings.catch_warnings(record=True) as rec:
                warnings.simplefilter("always")
                gaps.append(fc.get_charge_gap())
            warned = warned or any("did not converge" in str(r.message)
                                   for r in rec)
        # a random start of the penalty route at 10 sites on v3 misses by
        # 1.4e-6 about once in ten, and then warns that its ground state
        # did not converge: an uncertified result is returned and warned
        tol = 1e-4 if warned else 1e-6
        assert gaps[0] == pytest.approx(gaps[1], abs=tol)
