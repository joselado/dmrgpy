"""Regressions of the 2026-12-18b hole hunt (docs/audit_2026_12_18b_hole_hunt.md),
the cluster of session state: a setting that one call left on the session, or
that a cache key did not see.

- A KPM with kpm_energy_truncate=True left the flag on the "python" session,
  so a later KPM of a charged pair in a sector (kpmsector, which does not push
  the flag) ran energy-truncated and without its doubling check: 2.7e-2 of
  the peak off ED where a fresh chain gives 2.6e-2, and silent.
- thermal.purification_key did not hold compress_method, so a purified state
  came back after the method changed, 2.0e-3 away from the other route.
"""
import contextlib
import io
import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, thermal


def _tv(kpmmaxm):
    """A 10-site t-V chain at Nf=5 on "python", seeded"""
    np.random.seed(7)
    m = 10
    fc = fermionchain.Fermionic_Chain(m, itensor_version="python")
    h = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]) for i in range(m-1))
    h = h + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(m-1)) + 0.13*fc.N[0]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps, fc.kpmmaxm = 40, 10, kpmmaxm
    fc.set_conserved_sector(Nf=5)
    return fc


def test_a_sector_kpm_after_an_energy_truncated_one_is_the_fresh_one():
    """The charged autocorrelator in a sector, at a kpmmaxm that truncates,
    is the same after an energy-truncated KPM on the chain as on a fresh
    chain: the flag of a KPM holds for that call only"""
    es = np.linspace(-2.0, 8.0, 201)
    kw = dict(es=es, delta=0.15, submode="KPM")
    fresh = _tv(8)
    fresh.gs_energy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, y0 = fresh.get_dynamical_correlator(name=(fresh.C[4], fresh.Cdag[4]), **kw)
    used = _tv(8)
    used.gs_energy()
    used.kpm_energy_truncate = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        used.get_dynamical_correlator(name=(used.N[3], used.N[3]), **kw)
        used.kpm_energy_truncate = False
        _, y1 = used.get_dynamical_correlator(name=(used.C[4], used.Cdag[4]), **kw)
    y0, y1 = np.asarray(y0), np.asarray(y1)
    assert np.max(np.abs(y1 - y0)) < 1e-8*np.max(np.abs(y0))


def _purify(version, method, switch_to=None):
    """The thermal energies of an 8-site J1-J2 chain at T=0.5, maxm=12,
    purified with compress_method `method`, and, with switch_to, purified
    again on the same object after the method is changed to switch_to"""
    n = 8
    np.random.seed(5)
    tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, T=0.5, itensor_version=version,
                                    maxm=12, compress_method=method)
    tc.anneal_method = "taylor"
    h = 0
    for i in range(n-1):
        h = h + tc.Sx[i]*tc.Sx[i+1] + tc.Sy[i]*tc.Sy[i+1] + tc.Sz[i]*tc.Sz[i+1]
    for i in range(n-2):
        h = h + 0.5*(tc.Sx[i]*tc.Sx[i+2] + tc.Sy[i]*tc.Sy[i+2] + tc.Sz[i]*tc.Sz[i+2])
    tc.set_hamiltonian(h)
    out = []
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for m in (method, switch_to):
            if m is None:
                break
            tc.MBChain.compress_method = m
            wf = tc.get_gs()
            out.append(float(np.real(tc.MBChain.vev(tc.hamiltonian, wf=wf))))
    return out


@pytest.mark.parametrize("version", [3, "python"])
def test_a_new_compress_method_purifies_again(version):
    """After the method of MBChain changes, get_gs() gives the energy of a
    fresh purification with that method: the two routes differ by 1e-3 to
    2e-3 here, and a purification on "python" spreads by about 2e-4 run to
    run (the random starts of the band edges), so the switched energy is
    compared with that difference"""
    auto, switched = _purify(version, "auto", switch_to="deterministic")
    fresh, = _purify(version, "deterministic")
    assert abs(switched - fresh) < 0.3*abs(auto - fresh)
