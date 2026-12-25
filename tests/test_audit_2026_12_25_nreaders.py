"""Leads of the readers of 2026-12-25: the units of H in METTS, an electron added
to an empty interleaved chain, and the fermions of a Majorana chain."""
import numpy as np
import pytest

from dmrgpy import cppext, spinchain

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="v3 extension not compiled")
BACKENDS = ["python", pytest.param(3, marks=needs_v3)]


@pytest.mark.parametrize("version", BACKENDS)
def test_metts_does_not_depend_on_the_units_of_h(version):
    """<H>/J at T/J fixed: the default TDVP step follows the coupling"""
    out = []
    for J in (1., 100.):
        sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
        h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                + sc.Sz[i]*sc.Sz[i+1] for i in range(3))
        sc.set_hamiltonian(J*h)
        out.append(sc.metts_vev(h, 0.5*J, nsamples=8, nwarmup=2, seed=3)[0])
    assert out[1] == pytest.approx(out[0], abs=1e-5)
