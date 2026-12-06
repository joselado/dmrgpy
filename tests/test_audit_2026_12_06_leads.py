"""Regressions of the leads the 2026-12-06 hole hunt left open
(docs/audit_2026_12_06_hole_hunt.md, "Left open, and new leads"): an
input out of reach raises instead of running.

- delta <= 0 raises ValueError on every submode of
  get_dynamical_correlator, on DMRG and on ED, before any solve.
- An unknown kpm_extrapolate_mode raises ValueError naming the allowed
  values.
- applyoperator() refuses an unknown keyword with TypeError.
- An ED request for more states than the sector (or the space) holds
  raises ValueError, as DMRG does above the dimension of the space; the
  internal ED loops that grow n until a level closes stop at the
  dimension instead.
- vev(op, wf=<ED state>) on a DMRG chain is read by the ED reader.
- thermal_vev_ex refuses a mode= other than "ED".

Self-contained (no _helpers import), so a copy runs on an older tree.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import spinchain

warnings.simplefilter("ignore")


def _heisenberg(backend, n=4, J=1.0, field=0.0):
    sc = spinchain.Spin_Chain([2]*n)
    if backend == "ED": sc.mode = "ED"
    elif backend == "python": sc.setup_python()
    else: sc.setup_cpp(version=backend)
    sc.maxm = 20
    sc.nsweeps = 8
    h = 0
    for i in range(n-1):
        h = h+J*(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1])
    for i in range(n): h = h+field*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


# ---------------------------------------------------------------- delta

DMRG_SUBMODES = ["TD", "TDZ", "EX", "ROOTN", "SECTOR", "KPM", "CVM",
                 "CVM_explicit", "CVMimag"]
ED_SUBMODES = ["ED", "EX", "ROOTN", "TD", "KPM", "CVM", "INV"]


@pytest.mark.parametrize("delta", [0.0, -0.1])
@pytest.mark.parametrize("submode", DMRG_SUBMODES)
def test_nonpositive_delta_raises_on_every_dmrg_submode(submode, delta):
    """each call is otherwise valid: nex below the 16 states of the space
    for EX, a conserved sector for SECTOR"""
    sc = _heisenberg("python")
    extra = {"EX": dict(nex=6)}.get(submode, {})
    if submode == "SECTOR": sc.set_conserved_sector(Sz=0)
    with pytest.raises(ValueError, match="delta must be positive"):
        sc.get_dynamical_correlator(submode=submode, delta=delta,
                                    name=(sc.Sz[0], sc.Sz[0]), **extra)


@pytest.mark.parametrize("delta", [0.0, -0.1])
@pytest.mark.parametrize("submode", ED_SUBMODES)
def test_nonpositive_delta_raises_on_every_ed_submode(submode, delta):
    sc = _heisenberg("ED")
    with pytest.raises(ValueError, match="delta must be positive"):
        sc.get_dynamical_correlator(mode="ED", submode=submode, delta=delta,
                                    name=(sc.Sz[0], sc.Sz[0]))


def test_nonpositive_delta_raises_at_finite_temperature_on_ed():
    sc = _heisenberg("ED")
    with pytest.raises(ValueError, match="delta must be positive"):
        sc.get_dynamical_correlator(mode="ED", submode="ED", T=0.5,
                                    delta=0.0, name=(sc.Sz[0], sc.Sz[0]))


def test_nonpositive_delta_is_refused_before_the_ground_state():
    """the check sits ahead of the solve, so a bad call costs nothing"""
    sc = _heisenberg("python")
    with pytest.raises(ValueError):
        sc.get_dynamical_correlator(submode="TD", delta=0.0,
                                    name=(sc.Sz[0], sc.Sz[0]))
    assert not sc.computed_gs


# ---------------------------------------------------- kpm_extrapolate_mode

def test_unknown_extrapolation_mode_raises_in_the_extrapolation():
    from dmrgpy.algebra import kpm
    with pytest.raises(ValueError, match="1/n"):
        kpm.extrapolate_moments(np.linspace(1.0, 0.1, 40), 2.0,
                                extrapolation_mode="bogus")


def test_unknown_kpm_extrapolate_mode_raises_before_the_solve():
    sc = _heisenberg("python")
    sc.kpm_extrapolate = True
    sc.kpm_extrapolate_mode = "bogus"
    with pytest.raises(ValueError, match="kpm_extrapolate_mode"):
        sc.get_dynamical_correlator(submode="KPM", delta=0.2,
                                    name=(sc.Sz[0], sc.Sz[0]))
    assert not sc.computed_gs


# ---------------------------------------------------------- applyoperator

@pytest.mark.parametrize("backend", ["ED", "python"])
def test_applyoperator_refuses_an_unknown_keyword(backend):
    sc = _heisenberg(backend)
    wf = sc.get_gs()
    with pytest.raises(TypeError):
        sc.applyoperator(sc.Sz[0], wf, maxm=4)
    from dmrgpy import mpsalgebra
    with pytest.raises(TypeError):
        mpsalgebra.applyoperator(sc, sc.Sz[0], wf, cutoff=1e-3)
    # the documented keyword still works
    sc.applyoperator(sc.Sz[0], wf, mode="ED" if backend == "ED" else "DMRG")


# ------------------------------------------------- ED states beyond the space

@pytest.mark.parametrize("reader", ["get_excited", "get_excited_states"])
def test_ed_request_above_the_space_raises_as_on_dmrg(reader):
    sc = _heisenberg("ED")
    with pytest.raises(ValueError, match="dimension 16"):
        getattr(sc, reader)(mode="ED", n=17)
    dm = _heisenberg("python")
    with pytest.raises(ValueError):
        getattr(dm, reader)(n=17)


@pytest.mark.parametrize("reader", ["get_excited", "get_excited_states"])
def test_ed_request_above_the_sector_raises(reader):
    """Sz=4 in units of 2Sz on 4 spins is the one state up-up-up-up; Sz=2
    holds 4 states"""
    sc = _heisenberg("ED")
    sc.set_conserved_sector(Sz=2)
    out = getattr(sc, reader)(mode="ED", n=4)
    es = out if reader == "get_excited" else out[0]
    assert len(es) == 4
    with pytest.raises(ValueError, match="dimension 4"):
        getattr(sc, reader)(mode="ED", n=5)


def test_ed_loops_that_grow_n_stop_at_the_dimension():
    """Guards, not regressions: the internal ED loops that ask for more
    states until a level closes relied on the silent cut, and stop at the
    dimension now. A ferromagnetic dimer has a triplet ground level in a
    space of 4; EX asks for nex=20 states by default."""
    fm = _heisenberg("ED", n=2, J=-1.0)
    assert round(float(fm.get_gs_degeneracy(mode="ED"))) == 3
    assert len(fm.get_gs_manifold(mode="ED", n=2)) == 3
    # a level that fills the whole space of 4
    flat = spinchain.Spin_Chain([2]*2)
    flat.mode = "ED"
    flat.set_hamiltonian(flat.Sz[0]*flat.Sz[0]+flat.Sz[1]*flat.Sz[1])
    assert len(flat.get_gs_manifold(mode="ED", n=2)) == 4
    assert round(float(flat.get_gs_degeneracy(mode="ED"))) == 4
    # the ground level of a sector of 2 states, asked from n=4 up
    from dmrgpy.ysr import _ed_ground_level
    fm.set_conserved_sector(Sz=0)
    assert len(_ed_ground_level(fm)) == 1
    sc = _heisenberg("ED")
    es, y = sc.get_dynamical_correlator(mode="ED", submode="EX", delta=0.1,
                                        name=(sc.Sz[0], sc.Sz[0]))
    es2, y2 = sc.get_dynamical_correlator(mode="ED", submode="ED", delta=0.1,
                                          name=(sc.Sz[0], sc.Sz[0]), es=es)
    assert np.max(np.abs(y-y2)) < 1e-8*np.max(np.abs(y2))


# ------------------------------------------- vev of an ED state on a DMRG chain

@pytest.mark.parametrize("backend", ["python", 3])
def test_vev_of_an_ed_state_on_a_dmrg_chain_is_read_by_ed(backend):
    sc = _heisenberg(backend, field=0.1)
    ed = sc.get_ED_obj()
    w = sc.get_excited_states(mode="ED", n=2)[1][1] # the first excited state
    op = sc.Sz[0]*sc.Sz[1]+0.3*sc.Sx[2]
    ref = sc.vev(op, mode="ED", wf=w)
    assert abs(sc.vev(op, wf=w)-ref) < 1e-12
    # and the state is not the ground state, so the answer is not the
    # ground-state one by accident
    assert abs(sc.vev(op, mode="ED")-ref) > 1e-3
    assert ed is not None


# --------------------------------------------------------- thermal_vev_ex

def test_thermal_vev_ex_refuses_a_mode_it_does_not_use():
    from dmrgpy.vevtk.thermalvev import thermal_vev_ex
    sc = _heisenberg("ED")
    ed = sc.get_ED_obj()
    op = ed.get_operator(sc.Sz[0]*sc.Sz[1])
    ref = sc.vev(sc.Sz[0]*sc.Sz[1], mode="ED", T=0.5)
    assert abs(thermal_vev_ex(ed, op, T=0.5)-ref) < 1e-12
    assert abs(thermal_vev_ex(ed, op, T=0.5, mode="ED")-ref) < 1e-12
    with pytest.raises(ValueError, match="mode"):
        thermal_vev_ex(ed, op, T=0.5, mode="DMRG")
