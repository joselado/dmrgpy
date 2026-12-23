"""Two-point values of a state from one sweep with the closing site built once
(pyitensor/chain.py's sweep_values, on "python" and v3): a real state, whose
sweep runs in float64, against the same state times a phase, the per-term vev
and ED; the spin correlators of the interleaved spinful chain, products of four
fermions, from one sweep over whole orbitals; and pairs of operators on two
kinds of site, in both orders."""
from contextlib import contextmanager
from functools import lru_cache

import numpy as np
import pytest

from dmrgpy import (bosonchain, correlator, cppext, fermionchain, kondocloud,
                    mixedchain, spinchain)

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="no compiled mpscpp3 extension")
VERSIONS = ["python", pytest.param(3, marks=needs_v3)]
TOL = 1e-11     # against the per-term vev, on the same state
ED_TOL = 1e-5   # against ED, the convergence of the state


@contextmanager
def per_term():
    """One vev per operator"""
    old = correlator.ONE_SWEEP
    correlator.ONE_SWEEP = False
    try:
        yield
    finally:
        correlator.ONE_SWEEP = old


def _pairs(n):
    return [(i, j) for i in range(n) for j in range(n)]


def _per_term(chain, ops, **kwargs):
    with per_term():
        return np.array([chain.vev(o, **kwargs) for o in ops])


def _swept(chain, ops, **kwargs):
    """The sweep, never the per-term route it falls back to"""
    out = correlator.sweep_vevs(chain, ops, **kwargs)
    assert out is not None
    return out


def _gap(a, b):
    return np.max(np.abs(np.asarray(a) - np.asarray(b)))


@pytest.mark.parametrize("version", VERSIONS)
def test_a_real_state_equals_its_phase_rotated_copy(version):
    """<O> does not see a global phase, and the phase takes the state from
    the real arithmetic to the complex one. Sy is imaginary, Sx Sy has no
    adjoint relation between its two factors."""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps, sc.cutoff = 40, 16, 1e-14
    h = sum(sc.SS(i, i+1) for i in range(n-1))
    sc.set_hamiltonian(h + 0.3*sc.Sz[0] + 0.4*sc.Sx[2] - 0.2*sc.Sx[5])
    wf = sc.get_gs()
    ops = list(sc.Sx) + list(sc.Sy) + list(sc.Sz)
    ops += [sc.Sx[i]*sc.Sz[i] for i in range(n)]
    for A, B in ((sc.Sx, sc.Sy), (sc.Sy, sc.Sy), (sc.Sz, sc.Sx)):
        ops += [A[i]*B[j] for i, j in _pairs(n)]
    out = correlator.sweep_vevs(sc, ops, wf=wf)
    assert np.max(np.abs(out)) > 0.1
    assert _gap(out, correlator.sweep_vevs(sc, ops, wf=complex(np.exp(0.4j))*wf)) < TOL
    assert _gap(out, _per_term(sc, ops, wf=wf)) < TOL
    assert _gap(out, _per_term(sc, ops, mode="ED")) < ED_TOL


@lru_cache(maxsize=None)
def _hubbard(version, sector):
    """Three interleaved orbitals with complex hoppings and spin mixing, so
    that no spin correlator is real or symmetric by accident"""
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 16, 1e-14
    h = 0.4*complex(np.exp(0.5j))*fc.Cdagup[1]*fc.Cdn[1] + 0.3*fc.Cdagup[0]*fc.Cdn[2]
    for i in range(2):
        h = h + complex(np.exp(0.3j))*(fc.Cdagup[i]*fc.Cup[i+1]
                                       + fc.Cdagdn[i]*fc.Cdn[i+1])
    h = h + h.get_dagger()
    h = h + 2.0*sum(fc.Nup[i]*fc.Ndn[i] for i in range(3))
    h = h + 0.3*fc.Nup[0] - 0.2*fc.Ndn[2]
    fc.set_hamiltonian(h)
    if sector:
        fc.set_conserved_sector(Nf=3)
    fc.get_gs()
    return fc


@pytest.mark.parametrize("sector", [False, True], ids=["dense", "Nf"])
@pytest.mark.parametrize("version", VERSIONS)
def test_spin_correlators_of_the_interleaved_chain(version, sector):
    fc = _hubbard(version, sector)
    pairs = _pairs(3)
    A = {"X": fc.Sx, "Y": fc.Sy, "Z": fc.Sz,
         "+": [x + 1j*y for x, y in zip(fc.Sx, fc.Sy)],
         "-": [x - 1j*y for x, y in zip(fc.Sx, fc.Sy)]}
    for name in ("XX", "XY", "ZX", "+-"):
        ops = [A[name[0]][i]*A[name[1]][j] for i, j in pairs]
        out = _swept(fc, ops)
        assert _gap(out, correlator.get_correlator(fc, pairs=pairs,
                                                   name=name)) < TOL
        assert _gap(out, _per_term(fc, ops)) < TOL
        ed = _per_term(fc, ops, mode="ED")
        assert _gap(out, ed) < ED_TOL
        assert np.max(np.abs(ed)) > 1e-2
    # S_i.S_j is served by the sweep, and it is symmetric in i and j
    ss = [sum(S[i]*S[j] for S in (fc.Sx, fc.Sy, fc.Sz)) for i, j in pairs]
    out = correlator.sweep_vevs(fc, ss)
    assert out is not None
    assert _gap(out, correlator.get_correlator(fc, pairs=pairs, name="SS")) < TOL
    assert _gap(out.reshape(3, 3), out.reshape(3, 3).T) < TOL


@pytest.mark.parametrize("sector", [False, True], ids=["dense", "Nf"])
@pytest.mark.parametrize("version", VERSIONS)
def test_orbitals_with_an_odd_number_of_fermions(version, sector):
    """A list with a term on four sites is measured orbital by orbital, the
    hoppings between two orbitals too: their operators are odd, and the
    string is the parity of both spins"""
    fc = _hubbard(version, sector)
    ops = [fc.Sx[0]*fc.Sx[2] + 0.7]
    ops += [fc.C[i]*fc.Cdag[j] for i, j in _pairs(6)]
    ops += [fc.Cdagdn[i]*fc.Cup[j] for i, j in _pairs(3)]
    # correlated hoppings, three fermions on one orbital and one on another
    ops += [fc.Nup[i]*fc.Cdagdn[i]*fc.Cdn[j] for i, j in _pairs(3)]
    ops += [fc.Cdn[j]*fc.Cdagdn[i]*fc.Nup[i] for i, j in _pairs(3)]
    out = correlator.sweep_vevs(fc, ops)
    assert out is not None
    assert _gap(out, _per_term(fc, ops)) < TOL
    assert _gap(out, _per_term(fc, ops, mode="ED")) < ED_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_a_term_on_three_orbitals_keeps_the_vev(version):
    fc = _hubbard(version, False)
    op = fc.Sx[0]*fc.Sx[1]*fc.Sz[2]
    assert correlator.sweep_vevs(fc, [op]) is None
    out = correlator.profile_vevs(fc, [op])[0]
    assert abs(out - fc.vev(op, mode="ED")) < ED_TOL


def test_orbitals_of_three_modes():
    """Conduction spins next to an f mode: three sites per orbital"""
    fc = fermionchain.Spinful_F_Fermionic_Chain(2, itensor_version="python")
    fc.maxm, fc.nsweeps, fc.cutoff = 40, 16, 1e-14
    a = np.random.default_rng(3).normal(size=(6, 6, 2)) @ np.array([1.0, 1.0j])
    h = sum(complex(a[i, j])*fc.Cdag[i]*fc.C[j] for i, j in _pairs(6))
    h = h + h.get_dagger() + 0.8*fc.N[1]*fc.N[5]
    fc.set_hamiltonian(h)
    ops = [S[i]*S[j] for S in (fc.Sx, fc.Sy, fc.Sz) for i, j in _pairs(2)]
    ops += [(fc.Cdagup[i]*fc.F[i])*(fc.Fdag[j]*fc.Cdn[j]) for i, j in _pairs(2)]
    out = correlator.sweep_vevs(fc, ops)
    assert out is not None
    assert _gap(out, _per_term(fc, ops)) < TOL
    assert _gap(out, _per_term(fc, ops, mode="ED")) < ED_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_kondo_cloud_of_the_interleaved_chain(version):
    """The spins of a half-filled chain of four orbitals form a singlet, so
    the integrated correlation ends at zero"""
    fc = kondocloud.anderson_lead(4, ed=-0.5, U=1.0, Gamma=0.5,
                                  chain="interleaved", itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 16, 1e-14
    _swept(fc, [kondocloud._dot(fc, [0], i) for i in range(4)])
    new = fc.get_kondo_cloud()
    with per_term():
        old = fc.get_kondo_cloud()
    for key in ("SdSi", "SdSd", "Sigma"):
        assert _gap(new[key], old[key]) < TOL
    assert abs(new["sum_rule"]) < ED_TOL
    assert abs(new["SdSi"][0]) > 1e-2


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("cls", [fermionchain.Spinful_Fermionic_Chain,
                                 fermionchain.Spinful_Fermionic_Chain_Native],
                         ids=["interleaved", "native"])
def test_onsite_pairing(cls, version):
    """A complex pairing field on a chain of three orbitals"""
    fc = cls(3, itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 16, 1e-14
    h = 0
    for i in range(3):
        h = h + 0.5*complex(np.exp(0.6j*i))*fc.Cup[i]*fc.Cdn[i] - 0.1*(i+1)*fc.Nup[i]
    for i in range(2):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    fc.set_hamiltonian(h + h.get_dagger())
    ops = [fc.Cup[i]*fc.Cdn[i] for i in range(3)]
    out = fc.get_onsite_pairing()
    assert _gap(out, _swept(fc, ops)) < TOL
    assert _gap(out, _per_term(fc, ops)) < TOL
    ed = fc.get_onsite_pairing(mode="ED")
    assert _gap(out, ed) < ED_TOL
    assert np.max(np.abs(np.imag(out))) > 1e-2
    # a state of the ED solver is read by the ED reader
    wf = fc.get_gs(mode="ED")
    assert _gap(fc.get_onsite_pairing(wf=wf), ed) < 1e-9
    assert _gap(fc.get_density(wf=wf), fc.get_density(mode="ED")) < 1e-9


@pytest.mark.parametrize("version", VERSIONS)
def test_pairs_of_a_spin_and_a_boson(version):
    """The spin site has no A and the boson site no Sx, so a pair in the
    order right to left cannot be read from its adjoint"""
    sb = bosonchain.SpinBoson_Chain(["S=1/2", "B3", "S=1/2"],
                                    itensor_version=version)
    sb.maxm, sb.nsweeps, sb.cutoff = 40, 16, 1e-14
    a, ad = sb.A[1], sb.Adag[1]
    sb.set_hamiltonian(sb.N[1] + 0.5*sb.Sz[0] + 0.3*sb.Sx[2]
                       + 0.8*sb.Sx[0]*(a + ad) + 0.6j*(ad - a)*sb.Sy[2]
                       + 0.4*sb.Sy[0]*sb.Sy[2])
    ops = []
    for i in (0, 2):
        for S in (sb.Sx, sb.Sy, sb.Sz):
            ops += [S[i]*a, a*S[i], S[i]*ad, ad*S[i]]
    out = _swept(sb, ops)
    assert np.max(np.abs(out)) > 1e-2
    assert _gap(out, _per_term(sb, ops)) < TOL
    assert _gap(out, _per_term(sb, ops, mode="ED")) < ED_TOL


@pytest.mark.parametrize("version", VERSIONS)
def test_cells_of_one_and_two_sites(version):
    """An electron, a spin 1/2 and an electron: S_i.S_j between a spin site
    and an orbital of two sites, and a hopping whose string crosses the
    spin"""
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                             itensor_version=version)
    mc.site_cells = (2, 1, 2)
    mc.maxm, mc.nsweeps, mc.cutoff = 60, 24, 1e-14
    hop = 0.4*complex(np.exp(0.5j))*(mc.Cdagup[0]*mc.Cup[2]
                                     + mc.Cdagdn[0]*mc.Cdn[2])
    mc.set_hamiltonian(0.5*mc.SS(0, 1) + 0.35*mc.SS(1, 2) + hop
                       + hop.get_dagger() + 0.15*mc.Ntot[0] - 0.2*mc.Ntot[2]
                       + 0.13*(mc.Sz[0] + mc.Sz[1] + mc.Sz[2]) + 0.2*mc.Sx[1])
    ops = [A[i]*B[j] for A, B in ((mc.Sx, mc.Sx), (mc.Sy, mc.Sy),
                                  (mc.Sz, mc.Sx)) for i, j in _pairs(3)]
    ops += [mc.Cdagup[2]*mc.Cup[0], mc.Cup[0]*mc.Cdagup[2],
            mc.Cdagdn[0]*mc.Cup[2]]
    out = _swept(mc, ops)
    assert np.max(np.abs(out)) > 1e-2
    assert _gap(out, _per_term(mc, ops)) < TOL
    assert _gap(out, _per_term(mc, ops, mode="ED")) < ED_TOL
