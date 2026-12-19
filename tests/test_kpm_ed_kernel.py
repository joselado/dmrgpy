"""The KPM kernel on mode="ED".

kernel=, hodc_order= and hodc_eta= reach the ED route of submode="KPM"
as they reach the DMRG one (edtk/dynamics.py::dynamical_correlator_kpm,
algebra/kpm.py::dm_vivj_energy). Before 2026-12-19 they raised a
TypeError there, so a "hodc" curve could not be checked against ED with
the same kernel."""

import numpy as np
import pytest

from dmrgpy import spinchain


def heisenberg(n=6, itensor_version="python"):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=itensor_version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    sc.set_hamiltonian(h)
    sc.maxm = 64
    return sc


ES = np.linspace(-0.5, 4.0, 200)
DELTA = 0.1


def test_the_hodc_kernel_of_order_one_gives_the_lorentzian_on_ed():
    """The order-1 kernel is the Lorentzian of half width delta, so with
    twice the moments the ED KPM curve falls on the exact Lehmann sum."""
    sc = heisenberg()
    pair = (sc.Sz[0], sc.Sz[0])
    _, exact = sc.get_dynamical_correlator(mode="ED", submode="ED",
            name=pair, es=ES, delta=DELTA)
    sc.kpm_n_scale = 2
    _, y = sc.get_dynamical_correlator(mode="ED", submode="KPM", name=pair,
            es=ES, delta=DELTA, kernel="hodc", hodc_order=1)
    peak = np.max(np.abs(exact))
    assert np.max(np.abs(y - exact)) < 5e-3*peak


def test_ed_and_dmrg_give_the_same_hodc_curve():
    """The same moments with the same kernel and width on both solvers."""
    sc = heisenberg()
    pair = (sc.Sz[0], sc.Sz[1])
    _, ye = sc.get_dynamical_correlator(mode="ED", submode="KPM", name=pair,
            es=ES, delta=DELTA, kernel="hodc")
    _, yd = sc.get_dynamical_correlator(submode="KPM", name=pair, es=ES,
            delta=DELTA, kernel="hodc")
    peak = np.max(np.abs(ye))
    assert np.max(np.abs(ye - yd)) < 5e-3*peak
