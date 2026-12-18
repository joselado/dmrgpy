"""Regression for the hole hunt of 2026-12-18b (findings 1 and 2): the
start of a two-site solve or evolution from B|GS> on a chain whose terms
skip a site.

A two-site update sees a term of H only through the two sites it
updates. On Spinful_Fermionic_Chain up and down sit on interleaved
spinless sites, so every hopping skips a site. Then b = Cdag_0|GS> is an
eigenstate of the occupation of the end orbital, every term that changes
that occupation skips a site, and no sweep and no two-site TDVP step
ever opens the first bond: <n_0> stays 1. On the 4-site Hubbard chain at
half filling the spectral function of the end orbital came out 0.54 of
its peak off ED, silently, by CVM_explicit, TD, TDZ and TD with
TDVP_CBE, on "python" and v3; the sweep of applyinverse was 0.76 off
(warned), and evolve_and_measure with TDVP_CBE stayed frozen at its
start on "python". Now each of these routes takes a global subspace
expansion of its start when a term of H skips a site and a bond of the
start is below full, as a METTS sample does. Every check is against
mode="ED" of the same call."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, timedependent


def _backend(version):
    marks = ()
    if version == 3:
        marks = pytest.mark.skipif(not cppext.available(3),
            reason="needs the compiled itensor_version=3 extension")
    return pytest.param(version, id="v3" if version == 3 else str(version),
                        marks=marks)


BACKENDS = [_backend("python"), _backend(3)]

L = 4                 # orbitals, 2L spinless sites
K = 0                 # the end orbital, spin up
DELTA = 0.3
ES = np.linspace(-1.0, 4.0, 21)


def hubbard(version):
    """Hubbard chain t=1, U=2 at half filling; every hopping skips a site"""
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=version)
    h = 0
    for i in range(L - 1):
        h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagup[i+1]*fc.Cup[i])
        h = h - (fc.Cdagdn[i]*fc.Cdn[i+1] + fc.Cdagdn[i+1]*fc.Cdn[i])
    for i in range(L):
        h = h + 2.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 20
    return fc


_REF = {}


def reference(submode, **kw):
    """the same call on mode="ED", computed once"""
    key = (submode, tuple(sorted(kw.items())))
    if key not in _REF:
        fc = hubbard("python")
        _, y = fc.get_dynamical_correlator(mode="ED", submode=submode,
                name=(fc.C[K], fc.Cdag[K]), es=ES, delta=DELTA, **kw)
        _REF[key] = np.real(np.asarray(y))
    return _REF[key]


def dmrg(version, submode, method="TDVP", **kw):
    fc = hubbard(version)
    fc.tevol_method = method
    _, y = fc.get_dynamical_correlator(submode=submode,
            name=(fc.C[K], fc.Cdag[K]), es=ES, delta=DELTA, **kw)
    return np.real(np.asarray(y))


def off(y, ref):
    return np.max(np.abs(y - ref))/np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
def test_cvm_explicit_end_orbital_matches_ed(version):
    """the resolvent sweeps start from an expanded b (0.54 off before,
    1e-11 after)"""
    assert off(dmrg(version, "CVM_explicit"), reference("ED")) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_td_end_orbital_matches_ed(version):
    """two-site TDVP of the quench, and CBE on v3 (0.54 off before; 5e-9
    and 6e-5 after, the second the error of one-site TDVP at dt=0.1)"""
    ref = reference("TD")
    assert off(dmrg(version, "TD"), ref) < 1e-6
    if version == 3:
        assert off(dmrg(version, "TD", method="TDVP_CBE"), ref) < 1e-3


def test_tdz_end_orbital_matches_ed():
    """complex time on "python", against real time on ED with the same
    frequency stage (0.55 off before, 2.5e-5 after)"""
    ref = reference("TD", predict=False)
    assert off(dmrg("python", "TDZ"), ref) < 1e-3


def test_applyinverse_sweep_end_orbital_matches_ed():
    """the sweep, the "python" default for z - H (0.76 off before, 5e-12
    after)"""
    fc = hubbard("python")
    e0 = fc.gs_energy()
    b = fc.Cdag[K]*fc.get_gs()
    z = e0 + 1.0 + 1j*DELTA
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the number is what is checked
        x = fc.applyinverse(z - fc.hamiltonian, b)
    ed = hubbard("python")
    bed = ed.Cdag[K]*ed.get_gs(mode="ED")
    ged = bed.dot(ed.applyinverse(ed.gs_energy(mode="ED") + 1.0 + 1j*DELTA
                                  - ed.hamiltonian, bed))
    assert abs(b.dot(x) - ged)/abs(ged) < 1e-6


def test_cbe_evolve_and_measure_leaves_the_start():
    """public evolve_and_measure with TDVP_CBE from Cdag_0|GS> on "python"
    (frozen at its start before, 0.17 off; 5.5e-6 after)"""
    nt, dt = 60, 0.05
    fc = hubbard("python")
    fc.tevol_method = "TDVP_CBE"
    _, v = timedependent.evolution_ABA(fc, A=fc.Cdag[K], B=fc.N[K],
                                       nt=nt, dt=dt)
    ed = hubbard("python")
    _, ve = timedependent.evolution_ABA(ed, A=ed.Cdag[K], B=ed.N[K],
                                        nt=nt, dt=dt, mode="ED")
    assert np.ptp(np.real(ve)) > 0.1    # the occupation moves
    assert np.max(np.abs(np.array(v) - np.array(ve))) < 1e-4


def _v3_end_orbital_off_ed(submode, n=6, maxm=32):
    """v3 quench of the end orbital on n orbitals at a maxm below the full
    bonds, so the expansion of the start meets the cap, against mode="ED"
    of the same call"""
    def chain(version):
        fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
        h = 0
        for i in range(n - 1):
            h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagup[i+1]*fc.Cup[i])
            h = h - (fc.Cdagdn[i]*fc.Cdn[i+1] + fc.Cdagdn[i+1]*fc.Cdn[i])
        for i in range(n):
            h = h + 2.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
        fc.set_hamiltonian(h)
        fc.maxm, fc.nsweeps = maxm, 20
        return fc
    ed = chain("python")
    _, ref = ed.get_dynamical_correlator(mode="ED", submode="TD",
            name=(ed.C[K], ed.Cdag[K]), es=ES, delta=DELTA)
    fc = chain(3)
    _, y = fc.get_dynamical_correlator(submode=submode,
            name=(fc.C[K], fc.Cdag[K]), es=ES, delta=DELTA)
    return off(np.real(np.asarray(y)), np.real(np.asarray(ref)))


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_v3_tdz_end_orbital_with_the_expansion_at_maxm():
    """v3 TDZ on 6 orbitals at maxm=32: the expansion of the start passes
    maxm. Its bonds were cut back by two SVD sweeps, which replace the
    zero-weight Krylov directions by an arbitrary completion (1.8e-2
    to 2.4e-2 of the peak off before in four starts, and 0.84 in a fifth;
    2.7e-3 after in every start, the truncation at maxm=32, as on
    "python")"""
    assert _v3_end_orbital_off_ed("TDZ") < 8e-3


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_v3_td_end_orbital_with_the_expansion_at_maxm():
    """the same for two-site TDVP of the quench (2.2e-2 off before, 2.2e-4
    after, as on "python")"""
    assert _v3_end_orbital_off_ed("TD") < 2e-3
