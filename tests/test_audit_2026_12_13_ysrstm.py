"""The 2026-12-13 hole hunt, YSR STM and ESR-STM inputs: three findings.

zaverage_stm_spectrum chose the state of each mesh (plain, probed, or in
its parity sector) and then called stm_poles with its default
parity="auto", which probed that state again and, on a mixture, solved
the sectors again, also with parity=False. On ED, get_stm_spectrum set
only a lowest level of several members, so a level of one member was read
by the ED routes as every state within their absolute dex = 1e-5: a
singlet 1e-6 below the doublet near a YSR transition came out averaged
with the doublet, 0.33 of the peak off the T = 0 curve. get_esr_spectrum
took nkry= with submode=None and nstates= on mode="ED" without reading
them, and nstates=-5 passed."""
import copy
import warnings

import numpy as np
import pytest
from scipy.optimize import brentq

from dmrgpy import spinchain, ysr
from dmrgpy.ysrtk import paritystate, zaverage


# ---------------------------------------------------------------- (1)

def _count_parity_calls(monkeypatch):
    calls = dict(probe=0, sector=0)
    probe, sector = paritystate.auto_parity_state, \
        paritystate.parity_ground_state

    def counted_probe(*a, **k):
        calls["probe"] += 1
        return probe(*a, **k)

    def counted_sector(*a, **k):
        calls["sector"] += 1
        return sector(*a, **k)
    monkeypatch.setattr(paritystate, "auto_parity_state", counted_probe)
    monkeypatch.setattr(paritystate, "parity_ground_state", counted_sector)
    return calls


ZKW = dict(J=0.6, Delta=0.1, Lambda=2.0, nz=1, maxm=16, nsweeps=6, nkry=30,
           itensor_version="python")
ZES = np.linspace(-0.5, 0.5, 41)


@pytest.mark.parametrize("parity,forced,probes,sectors",
                         [(False, False, 0, 0),
                          (False, True, 0, 0),
                          ("auto", False, 1, 0),
                          ("auto", True, 1, 1),
                          (True, False, 0, 1)])
def test_zaverage_takes_the_state_it_chose(parity, forced, probes, sectors,
                                           monkeypatch):
    """One probe or sector solve per mesh at most, as parity= asks: before,
    parity=False probed once, parity="auto" probed twice, and a forced trip
    (MIXTURE_TOL < 0 stands for a plain state stopped at a mixture) solved
    the sectors twice, or once with parity=False"""
    calls = _count_parity_calls(monkeypatch)
    if forced:
        monkeypatch.setattr(paritystate, "MIXTURE_TOL", -1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, A, info = zaverage.zaverage_stm_spectrum(4, ZES, parity=parity,
                                                    **ZKW)
    assert calls["probe"] == probes
    if parity == "auto" and not forced: # a sector solve only on a trip
        sectors = sum(s is not None for s in info["parity"])
    assert calls["sector"] == sectors
    assert np.all(np.isfinite(A))
    assert len(info["E0"]) == 1


# ---------------------------------------------------------------- (2)

N, DELTA, LAM = 2, 0.2, 2.0
SKW = dict(delta=0.02, U=0.3, mode="ED", submode="ED")
SES = np.linspace(-0.6, 0.6, 241)


def _chain(J):
    return ysr.kondo_chain(N, J=J, Delta=DELTA, Lambda=LAM)


def _at(target):
    """The chain whose E_ysr is target, from the transition near J = 1.4186"""
    def f(J):
        return ysr.subgap_energies(_chain(J), mode="ED")["E_ysr"] - target
    lo, hi = 1.40, 1.44
    assert f(lo)*f(hi) < 0.0
    return _chain(brentq(f, lo, hi, xtol=1e-15))


def test_a_level_of_one_member_is_set_on_ed():
    """The singlet 1e-6 below the doublet: the curve is that of the singlet
    alone, set by hand, and close to that of the singlet 1e-4 below the
    doublet, which the plain ED route (ground_level=False on an unset
    chain) reads alone since 1e-4 is above its dex. Before, 0.33 of the
    peak off both"""
    fc = _at(1e-6)
    ens = np.real(np.asarray(fc.get_excited_states(mode="ED", n=4)[0]))
    members = ysr._ed_ground_level(fc)
    assert len(members) == 1 # the singlet alone
    assert 0.0 < ens[1] - ens[0] < 1e-5 # the doublet within dex
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, A = ysr.get_stm_spectrum(fc, SES, **SKW)
        c = copy.deepcopy(fc)
        c.set_gs(members[0])
        _, ref = ysr.get_stm_spectrum(c, SES, ground_level=False, **SKW)
        far = _at(1e-4)
        _, plain = ysr.get_stm_spectrum(far, SES, ground_level=False, **SKW)
    peak = np.max(np.abs(ref))
    assert np.max(np.abs(A - ref)) < 1e-10*peak
    assert np.max(np.abs(A - plain)) < 5e-2*peak
    # the chain itself is left unset
    assert not getattr(getattr(fc, "ED_obj", None), "_injected_state", False)


# ---------------------------------------------------------------- (3)

HEV = 4.135667696e-6 # eV/GHz
EKW = dict(tip=[0.6, 0., 0.8], T=1.2, T1=100., T2=50., f_ref=20., rabi=1e-3)
EF = np.linspace(19.95, 20.05, 41)


def _free_spin():
    sc = spinchain.Spin_Chain(["S=1/2"])
    sc.set_hamiltonian(HEV*20.*sc.Sz[0])
    return sc


@pytest.mark.parametrize("extra,name", [(dict(nkry=1), "nkry"),
                                        (dict(nkry=10**6), "nkry"),
                                        (dict(nkry=5, mode="DMRG"), "nkry"),
                                        (dict(nstates=1), "nstates"),
                                        (dict(nstates=-5), "nstates"),
                                        (dict(nstates=-5, mode="DMRG"),
                                         "nstates"),
                                        (dict(nstates=0, mode="DMRG"),
                                         "nstates"),
                                        (dict(nstates=True, mode="DMRG"),
                                         "nstates"),
                                        (dict(nstates=2.5, mode="DMRG"),
                                         "nstates")])
def test_esr_refuses_a_keyword_it_does_not_read(extra, name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ValueError, match=name):
            _free_spin().get_esr_spectrum(EF, **EKW, **extra)


def test_esr_keeps_nstates_through_the_fallback():
    """mode="DMRG" on one site falls back to ED (both MPS backends), and its
    nstates is then not read, without raising; the default nstates on ED
    passes as well"""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, a = _free_spin().get_esr_spectrum(EF, **EKW)
        _, b = _free_spin().get_esr_spectrum(EF, mode="DMRG", nstates=4,
                                             **EKW)
        _, c = _free_spin().get_esr_spectrum(EF, nstates=16, **EKW)
    assert np.allclose(a, b, rtol=0., atol=1e-12*np.max(np.abs(a)))
    assert np.array_equal(a, c)
