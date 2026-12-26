"""Combinations of the impurity methods filled on 2026-12-26: the exact NRG
with a gap for a spin S >= 1, an Anderson level and two superconducting
leads (nrgpairing._metal_poles), one normal and one superconducting lead,
the DMRG head of a spin S >= 1, the sector and TASK routes of a level on a
superconductor, the Kondo spectrum of a warm sample on DMRG, and the ESR
Krylov route with a drive on two MPS sites."""

import numpy as np
import pytest

from dmrgpy import (fermionchain, mixedchain, nrgpairing, nrgspectral,
                    nrgthermo, spinchain, wilsonchain, ysr)
from dmrgpy.ysrtk import metalnrg
from test_holes_2026_12_25_imp import dense_resolvent, resolvent
from test_nrg_spin_spectrum import assert_halves, dense_halves
from test_ysr_shared_metal import _channel_chains, _dot, _hop

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

PY = dict(itensor_version="python", Lambda=2.5)

GAPPED = {
    # name: chain, the contact under the tip, T, the vertex
    "spin 1": (lambda: ysr.kondo_chain(3, J=0.7, S=1, Dz=0.13, B=0.07, z=0.2,
                                       Delta=0.2, **PY), 0, 0.0,
               dict(U=0.3)),
    "spin 3/2": (lambda: ysr.kondo_chain(2, J=0.7, S="3/2", z=0.2, Delta=0.2,
                                         **PY), 0, 0.06, dict(U=0.3)),
    "level": (lambda: ysr.anderson_spin_chain(
        2, 3, site=1, ed=-0.3, U=0.8, tD=0.35, Js=0.3, Delta=0.15, **PY),
        0, 0.06, dict(q=0.4)),
    "one metal": (lambda: ysr.spin_chain_on_metal(
        2, 2, site=[0, 1], JK=[0.6, 0.9], Js=0.2, B=0.03, Delta=0.15,
        shared=0.4, **PY), 1, 0.0, dict(U=0.2)),
    "two leads": (lambda: ysr.spin_chain_on_metal(
        3, 1, site=[2, 0], JK=[0.6, 0.9], Js=0.2, B=0.02, Delta=[0.2, -0.1],
        **PY), 1, 0.0, dict(U=0.2)),
    "two leads, longer": (lambda: ysr.spin_chain_on_metal(
        2, 2, site=[0, 1], JK=[0.6, 0.9], Js=0.2, Delta=[0.2, 0.1], **PY),
        1, 0.06, dict(U=0.2)),
}


@pytest.mark.parametrize("version,case", [("python", "field"),
                                          (3, "doublet")])
def test_a_warm_sample_against_ed(version, case):
    """The third-order dI/dV with excited states occupied, with a field off
    the z axis (a complex H) and on the doublets of an odd chain."""
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=version)
    h = 0
    for i in range(2):
        h = h + 1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                      + sc.Sz[i]*sc.Sz[i+1])
    if case == "field":
        h = h + sum(3e-4*sc.Sy[i] + 2e-4*(i + 1)*sc.Sz[i] for i in range(3))
    sc.set_hamiltonian(h)
    sc.maxm, sc.cutoff, sc.nsweeps = 8, 0.0, 12
    eV = np.linspace(-4e-3, 4e-3, 41)
    kw = dict(site=0, Jrho_s=-0.1, U=0.3, T=5.0, omega0=20e-3, Gamma0=5e-5)
    for order in (2, 3):
        ed = sc.get_kondo_spectrum(eV, mode="ED", order=order, **kw)[1]
        with pytest.warns(RuntimeWarning, match="occupied"):
            d = sc.get_kondo_spectrum(eV, mode="DMRG", submode="TASK",
                                      nkry=20, order=order, p_cut=1e-6,
                                      **kw)[1]
        assert np.max(np.abs(d - ed)) < 1e-6*np.max(np.abs(ed))


def test_esr_krylov_with_a_drive_on_two_sites():
    """The spin of a spinful fermion on two spin-orbital sites: the DMRG
    Krylov route against ED on a Hubbard chain with complex hoppings."""
    def chain():
        fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
        h = 0
        for i in range(2):
            h = h + np.exp(0.6j)*(fc.Cdagup[i]*fc.Cup[i+1]
                                  + fc.Cdagdn[i]*fc.Cdn[i+1])
        h = 60.0*(h + h.get_dagger())
        for i in range(3):
            h = h + 480.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5) \
                + 20.0*fc.Sz[i]
        h = h + 4.0*(np.sin(0.7)*fc.Sx[0] + np.cos(0.7)*fc.Sz[0])
        fc.set_hamiltonian(H*h)
        fc.maxm, fc.nsweeps = 64, 14
        return fc
    f = np.linspace(15.0, 28.0, 66)
    kw = dict(site=0, tip=[np.sin(0.7), 0, np.cos(0.7)], T=0.05, T1=5.0,
              T2=2.0, f_ref=20.0, rabi=1e-3, p_cut=1e-4)
    a = chain().get_esr_spectrum(f, mode="ED", **kw)[1]
    b = chain().get_esr_spectrum(f, mode="DMRG", submode="KRYLOV",
                                 nstates=8, **kw)[1]
    assert np.max(np.abs(a - b)) < 1e-4*np.max(np.abs(a))
