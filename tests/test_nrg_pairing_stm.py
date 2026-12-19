"""The public entry of Route A of the exact NRG with a gap:
ysr.get_stm_spectrum(fc, es, submode="NRG") on a chain with a gap, phase
3 of docs/nrg_pairing_plan.md, step 3; and Route A against DMRG at a
larger size."""

import numpy as np
import pytest

from dmrgpy import nrgpairing, wilsonchain, ysr


@pytest.mark.parametrize("chain", ["kondo", "metal"])
def test_the_public_route_is_route_a_on_the_record_of_the_chain(chain):
    """get_stm_spectrum with a gap is pairing_spectrum on the model the
    builder recorded (spins, couplings, field, gap, band, mesh), in the
    chain's own units (continuum_norm=False, those of the ED and TASK
    routes of get_stm_spectrum, which tests/test_nrg_pairing.py checks
    against ED), with the twists from the z of the chain: the same curve
    to the bit. The NRG takes its own Wilson chain down to stop_gap*Delta,
    not the sites of fc."""
    Delta, z, U = 0.02, 0.3, 0.2
    if chain == "kondo":
        fc = ysr.kondo_chain(4, J=0.3, Delta=Delta, Lambda=4.0, z=z,
                             itensor_version="python")
        model = dict(ns=1, site=0, Js=0.0, JK=0.3)
    else:
        fc = ysr.spin_chain_on_metal(2, 4, site=[1], Js=0.2, JK=0.3,
                                     Delta=Delta, Lambda=4.0, z=z,
                                     itensor_version="python")
        model = dict(ns=2, site=1, Js=0.2, JK=0.3)
    es = np.linspace(-0.06, 0.06, 61)
    kw = dict(U=U, keep=120, nz=2, delta_sub=1e-3)
    es1, A, info = ysr.get_stm_spectrum(fc, es, submode="NRG",
                                        return_poles=True, **kw)
    _, ref, rinfo = nrgpairing.pairing_spectrum(
        es, Delta=Delta, Lambda=4.0, D=1.0, B=0.0, mesh="mean",
        continuum_norm=False, z=z, info=True, **model, **kw)
    assert np.array_equal(A, ref)
    assert info["z"] == pytest.approx([z, z + 0.5])
    assert info["E_sub"] == rinfo["E_sub"]
    assert 0.0 < info["E_sub_mean"] < Delta


@pytest.mark.parametrize("case", ["spin 1", "two leads", "hand-built band",
                                  "dmrg head"])
def test_a_chain_without_the_record_of_route_a_raises(case):
    """A chain with a gap that Route A cannot take from what its builder
    recorded raises, one case per mechanism: a spin above 1/2, two
    superconducting leads, a band given by hand (nothing records its
    symmetry), and a DMRG head, which is not built with a gap."""
    kw = dict(Delta=0.02, Lambda=4.0, itensor_version="python")
    head = None
    if case == "spin 1":
        fc = ysr.kondo_chain(4, J=0.3, S="1", **kw)
    elif case == "two leads":
        fc = ysr.spin_chain_on_metal(3, 3, site=[0, 2], JK=0.3, **kw)
    elif case == "hand-built band":
        eps, t = wilsonchain.wilson_chain(4, Lambda=4.0)
        fc = ysr.spin_chain_on_metal(1, 4, site=[0], JK=0.3, wilson=(eps, t),
                                     **kw)
    else:
        fc = ysr.kondo_chain(4, J=0.3, **kw)
        head = "dmrg"
    with pytest.raises(ValueError):
        ysr.get_stm_spectrum(fc, np.zeros(1), submode="NRG", head=head,
                             nz=1, keep=40)


@pytest.mark.parametrize("n,maxm,nsweeps,tol", [(10, 64, 12, 1e-3),
                                                (20, 96, 20, 1e-5)])
def test_route_a_against_dmrg_at_a_larger_size(n, maxm, nsweeps, tol):
    """The subgap energy E_odd - E_even of the last shell of Route A, with
    no stop rule on the chain of ysr.kondo_chain(n, Delta), is that of the
    DMRG sector solves of ysr.subgap_energies on "python", within the
    error of the DMRG solves (in units of Delta, measured 1.5e-4 on 10
    sites at maxm 64, 1.9e-5 at maxm 80; 9.3e-7 on 20 sites at maxm 96,
    1.5e-4 at maxm 64), while Route A gives -0.50775 on both lengths at
    keep 1000. The case of 20 sites runs in the full suite."""
    J, Delta, z = 0.4, 0.05, 0.3
    fc = ysr.kondo_chain(n, J=J, Delta=Delta, Lambda=4.0, z=z,
                         itensor_version="python")
    fc.maxm, fc.nsweeps = maxm, nsweeps
    ref = ysr.subgap_energies(fc)["E_ysr"]
    _, _, info = nrgpairing.pairing_poles(n=n, JK=J, Delta=Delta, z=z,
                                          keep=1000, Lambda=4.0,
                                          operators="ldos")
    assert info["E_parity"] == pytest.approx(ref, abs=tol*Delta)
