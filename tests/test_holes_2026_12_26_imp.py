"""Combinations of the impurity methods filled on 2026-12-26: the exact NRG
with a gap for a spin S >= 1, an Anderson level and two superconducting
leads (nrgpairing._metal_poles), one normal and one superconducting lead,
the DMRG head of a spin S >= 1, the sector and TASK routes of a level on a
superconductor, the Kondo spectrum of a warm sample on DMRG, and the ESR
Krylov route with a drive on two MPS sites."""

import warnings

import numpy as np
import pytest

from dmrgpy import (atom, fermionchain, mixedchain, nrgpairing, nrgspectral,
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


def poles_of_chain(fc, tip=0, **kwargs):
    """The NRG on the Wilson chains of fc itself, with every state kept."""
    model = metalnrg.Metal(fc)
    model.hand = getattr(fc, "lead_chains", [fc.wilson_chain])
    return nrgpairing._metal_poles(model, 0.0, tip=tip, keep=None,
                                   check=False, **kwargs)


@pytest.mark.parametrize("case", GAPPED)
def test_a_gapped_start_shell_against_dense_ed(case):
    """With every state kept, the NRG on the superconducting leads of fc is
    the exact spectrum of fc, whose pairing is written out (at most 2e-13)."""
    build, tip, T, vertex = GAPPED[case]
    fc = build()
    info = poles_of_chain(fc, tip, T=T, **vertex)
    w, W = (np.concatenate([info["by_spin"][a][k] for a in ("up", "dn")])
            for k in (0, 1))
    imp = fc.impurities[tip] if hasattr(fc, "impurities") else None
    ref = dense_resolvent(fc, imp, T, **vertex)
    assert np.max(np.abs(resolvent(w, W) - ref)) < 1e-10*np.max(np.abs(ref))


def test_two_spins_on_one_superconducting_lattice():
    """Two spins on the sites 1 and 2 of an open lattice of 4 sites with an
    s-wave pairing on every site, written on the lattice, and through the
    even and odd channels of the builder, whose chains are the exact Lanczos
    chains of the lattice: the lowest energies of both parities agree, so
    both channels pair with the Delta of the lattice, with its sign."""
    eps, r1, r2 = np.array([0.1, -0.2, -0.2, 0.1]), 1, 2
    J, Js, B, Upen, Delta = [0.7, 0.4], 0.3, 0.05, 10.0, 0.3
    hmat = np.diag(eps) - np.eye(4, k=1) - np.eye(4, k=-1)
    lat = fermionchain.Spinful_Fermionic_Chain_Native(6)
    h = Js*_dot(lat, 0, 1) + J[0]*_dot(lat, 0, 2 + r1) \
        + J[1]*_dot(lat, 1, 2 + r2)
    for j in range(4):
        h = h + eps[j]*(lat.Nup[2 + j] + lat.Ndn[2 + j])
        h = h + Delta*(lat.Cdagup[2 + j]*lat.Cdagdn[2 + j]
                       + lat.Cdn[2 + j]*lat.Cup[2 + j])
        if j < 3:
            h = h - _hop(lat, 2 + j, 3 + j)
    for p in (0, 1):
        q = lat.Nup[p] + lat.Ndn[p] - 1
        h = h + B*lat.Sz[p] + Upen*q*q
    lat.set_hamiltonian(h)
    fc = ysr.spin_chain_on_metal(
        2, 2, site=[0, 1], Js=Js, JK=J, B=B, Upen=Upen, Delta=Delta,
        shared=0.0, wilson=_channel_chains(hmat, r1, r2))
    for sz in (-1, 0, 1, 2):
        e = []
        for x in (fc, lat):
            x.set_conserved_sector(Sz=sz)
            e.append(x.gs_energy(mode="ED"))
        assert e[0] == pytest.approx(e[1], abs=1e-10)


def test_two_leads_with_no_exchange_between_their_spins():
    """Two spins with Js = 0, each on its own superconductor, with states cut:
    the YSR line of the tip spin and the continuum above it are those of the
    spin alone on the chain of its lead, whose twist is z + 1/4."""
    kw = dict(Lambda=4.0, mesh="zp", itensor_version="python", Delta=0.02)
    es = np.linspace(-0.08, 0.08, 81)
    run = dict(submode="NRG", U=0.1, nz=1, keep_check=False)
    one = ysr.get_stm_spectrum(ysr.spin_chain_on_metal(
        1, 4, site=[0], JK=0.4, z=0.25, **kw), es, **run)[1]
    fc = ysr.spin_chain_on_metal(2, 4, site=[0, 1], JK=[0.2, 0.4], Js=0.0,
                                 **kw)
    two = ysr.get_stm_spectrum(fc, es, imp=fc.impurities[1], **run)[1]
    # 0.41, 0.10 and 0.024 of the peak at keep = 500, 1000 and 2000
    assert np.max(np.abs(two - one)) < 0.04*np.max(one)


def test_two_leads_of_different_gap():
    """A spin on the lead of the larger gap, with Js = 0 to a second one: its
    YSR line lies above the smaller gap, and it is the line of the spin
    alone, in the list and in the curve."""
    kw = dict(Lambda=4.0, mesh="zp", itensor_version="python")
    es = np.linspace(-0.16, 0.16, 81)
    run = dict(submode="NRG", nz=1, keep_check=False, return_poles=True)
    _, a, one = ysr.get_stm_spectrum(ysr.spin_chain_on_metal(
        1, 4, site=[0], JK=0.4, z=0.25, Delta=0.06, **kw), es, **run)
    fc = ysr.spin_chain_on_metal(2, 4, site=[0, 1], JK=[0.2, 0.4], Js=0.0,
                                 Delta=[0.02, 0.06], **kw)
    _, b, two = ysr.get_stm_spectrum(fc, es, imp=fc.impurities[1], **run)
    ref, sub = one["subgap"][0], two["subgap"][0]
    assert 0.02 < ref["omega"][-1] < 0.06
    near = np.abs(np.abs(sub["omega"]) - ref["omega"][-1]) < 5e-4
    assert np.sum(sub["weight"][near]) == pytest.approx(
        np.sum(ref["weight"]), rel=0.03)
    assert np.max(np.abs(a - b)) < 0.05*np.max(a)


def test_a_normal_lead_next_to_a_superconducting_one():
    """With every state kept and the whole chains, the route of a metal is
    the exact spectrum of a chain between a normal and a superconducting
    lead."""
    fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], JK=[0.6, 0.9], Js=0.2,
                                 B=0.02, Delta=[0.0, 0.2], **PY)
    model = metalnrg.Metal(fc)
    model.hand = fc.lead_chains
    for T in (0.0, 0.06):
        r = metalnrg.exact_poles(model, 0.0, tip=0, keep=None, T=T, U=0.2,
                                 bins_per_decade=None)
        ref = dense_resolvent(fc, fc.impurities[0], T, U=0.2)
        w, W = r.omega, r.weight
        assert np.max(np.abs(resolvent(w, W) - ref)) \
            < 1e-10*np.max(np.abs(ref))


@pytest.mark.parametrize("version", ["python", 3])
def test_a_level_on_a_superconductor_on_dmrg(version):
    """subgap_energies and the TASK spectrum of one Anderson level away from
    half filling against ED."""
    kw = dict(ed=-0.2, U=0.6, tD=0.3, Delta=0.15, Lambda=2.5)
    ref = ysr.anderson_spin_chain(1, 4, **kw)
    fc = ysr.anderson_spin_chain(1, 4, itensor_version=version, **kw)
    fc.maxm, fc.nsweeps = 64, 16
    e, d = ysr.subgap_energies(ref, mode="ED"), ysr.subgap_energies(fc)
    assert d["E_ysr"] == pytest.approx(e["E_ysr"], abs=1e-7)
    es = np.linspace(-1.2, 1.2, 81)
    a = ysr.get_stm_spectrum(ref, es, delta=0.05, q=0.3, mode="ED",
                             submode="CVM")[1]
    b = ysr.get_stm_spectrum(fc, es, delta=0.05, q=0.3)[1]
    assert np.max(np.abs(a - b)) < 1e-3*np.max(a)


@pytest.mark.parametrize("version,site,Delta", [
    ("python", [0, 1], [0.15, 0.3]), (3, [0, 1], [0.15, 0.3]),
    (3, [1], 0.2)])
def test_two_spins_between_superconductors_on_task(version, site, Delta):
    """TASK with its space expanded to convergence against ED, under every
    spin on a lead: two leads with two gaps, and one lead under the second
    spin."""
    def chain(v):
        fc = ysr.spin_chain_on_metal(2, 2, site=site, JK=0.8, Js=0.2, B=0.02,
                                     Delta=Delta, Lambda=2.5, Upen=6.0,
                                     order="sides", itensor_version=v)
        fc.maxm, fc.nsweeps = 64, 16
        return fc
    ref, fc = chain("python"), chain(version)
    es = np.linspace(-1.2, 1.2, 61)
    for i in ref.impurities:
        a = ysr.get_stm_spectrum(ref, es, delta=0.06, U=0.2, imp=i, mode="ED",
                                 submode="CVM")[1]
        b = ysr.get_stm_spectrum(fc, es, delta=0.06, U=0.2, imp=i, nkry=200,
                                 expand_bonds=8, expand_rounds="auto")[1]
        assert np.max(np.abs(a - b)) < 1e-3*np.max(a)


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


def test_p_cut_below_the_threshold_of_a_warm_sample():
    """A triplet with a Boltzmann factor below 1e-3: p_cut=1e-6 asks for it,
    and the ground state alone is 2e-3 of the peak off ED."""
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    sc.set_hamiltonian(1e-3*sum(S[i]*S[i+1] for S in (sc.Sx, sc.Sy, sc.Sz)
                                for i in range(3)))
    sc.maxm, sc.nsweeps = 16, 12
    eV = np.linspace(-6e-3, 6e-3, 31)
    kw = dict(site=0, Jrho_s=-0.1, U=0.3, T=1.1)
    ed = sc.get_kondo_spectrum(eV, mode="ED", **kw)[1]
    with pytest.warns(RuntimeWarning, match="occupied"):
        d = sc.get_kondo_spectrum(eV, mode="DMRG", submode="TASK",
                                  p_cut=1e-6, **kw)[1]
    assert np.max(np.abs(d - ed)) < 1e-5*np.max(ed)


@pytest.mark.parametrize("v", ["python", 3])
def test_an_occupied_state_that_the_spin_does_not_reach(v):
    """The flip of a neighbour with an Ising coupling keeps S_0 |GS>
    orthogonal to it, and it shifts the step of the spin under the tip."""
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=v)
    sc.set_hamiltonian(1e-3*sc.Sz[0]*sc.Sz[1] + 2e-4*sc.Sz[1]
                       + 2e-3*sc.Sz[2] + 3e-3*sc.Sz[0])
    eV = np.linspace(-6e-3, 6e-3, 41)
    kw = dict(site=0, T=2., Jrho_s=-0.05, Gamma0=5e-5, order=2)
    ref = sc.get_kondo_spectrum(eV, mode="ED", **kw)[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = sc.get_kondo_spectrum(eV, mode="DMRG", submode="TASK",
                                    p_cut=1e-6, **kw)[1]
    assert np.max(np.abs(out - ref)) < 1e-5*np.max(ref)


H = 4.135667696e-6 # eV/GHz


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


@pytest.mark.filterwarnings("ignore:head_tail_poles")
@pytest.mark.parametrize("version,Dz", [("python", 0.0), (3, 0.05)])
def test_a_dmrg_head_of_a_spin_one(version, Dz):
    """The DMRG head with its NRG tail against the exact start shell, for an
    isotropic and an anisotropic spin 1, below the scale of the hand-over,
    where the curve is the tail of the DMRG basis."""
    es = np.logspace(-6, -2, 12)
    es = np.concatenate([-es[::-1], es])
    fc = ysr.kondo_chain(7, J=0.6, S=1, Dz=Dz, Lambda=4.0, mesh="zp",
                         itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 12
    kw = dict(submode="NRG", nz=1, keep=500)
    a = ysr.get_stm_spectrum(fc, es, head="exact", **kw)[1]
    b = ysr.get_stm_spectrum(fc, es, head="dmrg", m=3, nkry=10, **kw)[1]
    assert np.max(np.abs(a - b)) < 0.01*np.max(a)


def _moments(labels, version, J=0.8, phase=0.4, B=0.0):
    """Spins and electrons in a row: SU(2) symmetric exchange between
    neighbours of different kind, hopping between electrons, across a spin
    too, and a tilted field on the last location."""
    c = mixedchain.Mixed_Spin_Fermion_Chain(labels, itensor_version=version)
    n, h = len(labels), 0
    el = [i for i in range(n) if labels[i] == "F"]
    for i, j in zip(el[:-1], el[1:]):
        t = np.exp(1j*phase)*(c.Cdagup[i]*c.Cup[j] + c.Cdagdn[i]*c.Cdn[j])
        h = h - t - t.get_dagger()
    for i in range(n - 1):
        if labels[i] != labels[i+1]:
            h = h + J*c.SS(i, i+1)
    for i in el:
        h = h + 2.0*c.Nup[i]*c.Ndn[i] - 1.0*c.Ntot[i]
    h = h + B*(c.Sx[n-1] + 0.5*c.Sy[n-1] + 0.3*c.Sz[n-1])
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps, c.cutoff = 64, 20, 1e-14
    return c


@pytest.mark.parametrize("version", ["python", 3])
def test_the_screening_of_two_local_moments(version):
    """A spin 1/2 and a spin 1 next to electrons in a tilted field: rho of
    each gives every moment <S_a> and <S_a S_b> of its spin, M_n is
    4<Sz Sz_n> and the default impurity is both spins."""
    c = _moments(["F", "1/2", "F", "1"], version, B=0.4)
    r = c.get_kondo_screening()
    vev = lambda op: complex(c.vev(op, mode="ED"))
    for l, (i, S) in enumerate([(1, 0.5), (3, 1.0)]):
        m = np.arange(S, -S - 1, -1)
        sp = np.diag(np.sqrt(S*(S + 1) - m[1:]*(m[1:] + 1)), 1)
        mats = [(sp + sp.T)/2, (sp - sp.T)/2j, np.diag(m)]
        ops = [c.Sx[i], c.Sy[i], c.Sz[i]]
        for a in range(3):
            assert abs(np.trace(r["rho"][l] @ mats[a]) - vev(ops[a])) < 1e-6
            for b in range(3):
                x = np.trace(r["rho"][l] @ mats[a] @ mats[b])
                assert abs(x - vev(ops[a]*ops[b])) < 1e-6
        assert np.sum(r["schmidt"][l]**2) == pytest.approx(1.0, abs=1e-9)
        assert r["M_imp"][l] == pytest.approx(4*vev(ops[2]*ops[2]).real,
                                              abs=1e-6)
        ref = [4*vev(ops[2]*c.Sz[j]).real for j in (0, 2)]
        assert r["M_n"][l] == pytest.approx(ref, abs=1e-6)


@pytest.mark.parametrize("version", ["python", 3])
def test_the_cloud_of_a_local_moment(version):
    """A spin 1/2 at the end of a lead of three electrons is a singlet: the
    cloud closes its sum rule, every correlation is that of ED, and the
    Schmidt coefficients are two equal values."""
    c = _moments(["1/2", "F", "F", "F"], version)
    r = c.get_kondo_cloud()
    ref = [complex(c.vev(c.SS(0, i), mode="ED")).real for i in (1, 2, 3)]
    assert r["SdSi"] == pytest.approx(ref, abs=1e-6)
    assert r["SdSd"] == pytest.approx(0.75, abs=1e-9)
    assert r["sum_rule"] == pytest.approx(0.0, abs=1e-6)
    s = c.get_kondo_screening()
    assert s["M_imp"] == pytest.approx(1.0, abs=1e-9)
    assert s["M_env"] == pytest.approx(-1.0, abs=1e-6)
    assert s["schmidt"] == pytest.approx([0.5**0.5]*2, abs=1e-6)


@pytest.mark.parametrize("S,Dz,B,T", [
    (["1", "1/2"], [0.2, 0.0], 0.05, 0.0), (["1/2", "3/2"], -0.1, 0.0, 0.08)])
def test_the_spin_spectrum_of_larger_spins(S, Dz, B, T):
    """Two spins of different size with an anisotropy, the second one on the
    metal: S^z and S^+ of it with every state kept, against the dense
    Hamiltonian of a mixed chain."""
    eps, t = wilsonchain.wilson_chain(2, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    r = nrgspectral.chain_poles(ns=2, n=2, Js=0.3, JK=0.4, B=B, S=S, Dz=Dz,
                                wilson=(eps, t), keep=None, T=T,
                                bins_per_decade=None, operators="spin")
    c = mixedchain.Mixed_Spin_Fermion_Chain(S + ["F", "F"],
                                            itensor_version="python")
    hop = t[0]*(c.Cdagup[2]*c.Cup[3] + c.Cdagdn[2]*c.Cdn[3])
    h = 0.3*c.SS(0, 1) + 0.4*c.SS(1, 2) + hop + hop.get_dagger()
    for i in (0, 1):
        h = h + B*c.Sz[i] + np.broadcast_to(Dz, 2)[i]*c.Sz[i]*c.Sz[i] \
            + eps[i]*c.Ntot[2 + i]
    c.set_hamiltonian(h)
    ed = c.get_ED_obj()
    dense = lambda o: np.real(np.asarray(ed.get_operator(o).todense()))
    ops = {"Sz": dense(c.Sz[1]), "S+": dense(c.Sx[1] + 1j*c.Sy[1])}
    assert_halves(r, dense_halves(dense(c.hamiltonian), ops, T,
                                  nrgspectral.DEG_TOL*r.omega_n[-1]))


def test_the_thermodynamics_of_a_spin_one():
    """Every state of a spin 1 with an anisotropy and a field on two Wilson
    sites against dense ED, and the fixed points of a long chain: one channel
    screens the spin to a free spin 1/2, an easy plane leaves the singlet
    S^z = 0, and an easy axis a doublet, whose moment the metal reduces."""
    kw = dict(J=0.4, Lambda=4.0, z=0.3)
    r = nrgthermo.kondo_nrg(2, S=1, Dz=0.15, B=0.05, keep=None, **kw)
    eps, t = wilsonchain.wilson_chain(2, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    c = mixedchain.Mixed_Spin_Fermion_Chain(["1", "F", "F"],
                                            itensor_version="python")
    hop = t[0]*(c.Cdagup[1]*c.Cup[2] + c.Cdagdn[1]*c.Cdn[2])
    c.set_hamiltonian(0.4*c.SS(0, 1) + hop + hop.get_dagger() + 0.05*c.Sz[0]
                      + 0.15*c.Sz[0]*c.Sz[0] + eps[0]*c.Ntot[1]
                      + eps[1]*c.Ntot[2])
    H = c.get_ED_obj().get_hamiltonian().toarray()
    assert np.sort(r.spectrum) == pytest.approx(np.linalg.eigvalsh(H),
                                                abs=1e-12)
    for Dz, entropy, moment in ((0.0, np.log(2), 0.25), (0.1, 0.0, 0.0),
                                (-0.1, np.log(2), None)):
        r = nrgthermo.kondo_nrg(40, S=1, Dz=Dz, keep=400, **dict(kw, J=0.6))
        assert np.mean(r.S_imp[-2:]) == pytest.approx(entropy, abs=0.02)
        if moment is not None:
            assert np.mean(r.Tchi_imp[-2:]) == pytest.approx(moment, abs=0.02)


def test_the_spin_spectrum_on_a_superconductor():
    """S^z and S^+ of a spin 1 with an anisotropy and a field on the rotated
    chain of a gapped band, with every state kept, against the dense
    Hamiltonian with the pairing. On a long truncated chain the static
    susceptibility of the spectrum is -d<S^z>/dB, and the spectrum begins at
    E_sub + Delta."""
    kw = dict(S=1, Dz=0.13, B=0.07)
    fc = ysr.kondo_chain(3, J=0.7, Delta=0.2, Lambda=4.0, z=0.2,
                         itensor_version="python", **kw)
    ed = fc.get_ED_obj()
    ix = np.arange(ed.get_hamiltonian().shape[0])
    for q in fc.penalized: # one electron on every site of the spin
        m = np.real(ed.get_operator(fc.Nup[q] + fc.Ndn[q]).diagonal())
        ix = ix[np.abs(m[ix] - 1.0) < 1e-9]
    dense = lambda o: np.real(ed.get_operator(o).tocsr()[ix][:, ix].toarray())
    S = ysr.impurity_spin(fc, None)
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    eps, t, _, _ = nrgpairing.rotated_chain(eps, t, 0.2)
    r = nrgspectral.chain_poles(n=3, JK=0.7, wilson=(eps, t), keep=None,
                                bins_per_decade=None, operators="spin", **kw)
    assert_halves(r, dense_halves(
        dense(fc.hamiltonian), {"Sz": dense(S[2]),
                                "S+": dense(S[0] + 1j*S[1])}, 0.0, 1e-6))
    kw = dict(JK=0.5, Lambda=4.0, keep=300)
    es = np.logspace(-3, 0, 121)
    es, c, info = nrgspectral.spin_spectrum(es, Delta=0.01, nz=1, **kw)
    n, B = len(info["results"][0].eps), 1e-5
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0),
                                      z=info["z"][0])
    eps, t, _, _ = nrgpairing.rotated_chain(eps, t, 0.01)
    r = nrgspectral.chain_poles(n=n, B=B, wilson=(eps, t), operators="spin",
                                env_eps=eps[1:], stop_omega=2e-4, **kw)
    assert info["static"]["zz"] == pytest.approx(-r.means["Sz"]/B, rel=0.02)
    assert info["E_parity"][0] > 0.0 and info["background"] < 1e-4
    assert np.all(c["zz"][es < info["edge"][0]] == 0.0)


@pytest.mark.parametrize("JK,comp,sign", [
    (0.3, "mp", -1.0), # the doublet with S^z = -1/2, S^-: 2 Delta
    (0.5, "pm", 1.0)]) # the singlet, S^+: the upper state of the doublet
def test_the_threshold_of_a_spin_in_a_field_on_a_superconductor(JK, comp,
                                                                sign):
    """S^z is conserved, so in a field S^+ and S^- do not reach the lowest
    state of the other parity and one quasiparticle: the curve is zero up to
    where the poles of the operator begin, above E_sub + Delta."""
    D = 0.01
    es, c, info = nrgspectral.spin_spectrum(
        np.linspace(D, 4*D, 1501), JK=JK, Delta=D, B=0.2*D, nz=1, keep=300,
        keep_check=False)
    w, W = info["results"][0].by_operator["S+"] # S^- at w is S^+ at -w
    w, W = sign*w, sign*W
    k = np.argsort(w)
    w, W = w[k][w[k] > info["edge"][0]], W[k][w[k] > info["edge"][0]]
    first = w[np.searchsorted(np.cumsum(W), 1e-5*np.sum(W))]
    edge = info["edges"][0][comp]
    assert edge > info["edge"][0] + 0.1*D
    assert edge*(1.0 - 1e-6) < first < edge + 0.05*D
    assert np.all(c[comp][es < edge] == 0.0) and np.max(c[comp]) > 0.0
    if comp == "mp":
        assert edge == pytest.approx(2*D, rel=1e-6)


def test_a_chain_too_short_for_the_gap_warns():
    """Five sites end above Delta, so the gap is not resolved and E_sub is
    that of a few levels of a finite chain."""
    with pytest.warns(RuntimeWarning, match="stop_omega"):
        nrgspectral.spin_spectrum(np.linspace(0.01, 0.1, 11), JK=0.5,
                                  Delta=0.01, n=5, nz=1, keep=100)


@pytest.mark.parametrize("version,kw", [
    (3, dict(ns=2, n=4, site=[1])), # one end of the chain
    ("python", dict(ns=2, n=4, site=[1])),
    ("python", dict(ns=3, n=3, site=[1], B=0.1))]) # and the middle spin
def test_the_parities_of_spins_on_one_superconductor(version, kw):
    """The lowest energy of each fermion parity and the ground state of
    definite parity against ED."""
    from dmrgpy.ysrtk import paritystate
    kw = dict(dict(Js=0.3, JK=0.8, Delta=0.15, Lambda=3.0), **kw)
    fc = ysr.spin_chain_on_metal(itensor_version=version, **kw)
    fc.maxm, fc.nsweeps = 64, 16
    ed = ysr.subgap_energies(fc, mode="ED")
    e0 = fc.gs_energy(mode="ED")
    assert min(ed["E_even"], ed["E_odd"]) == pytest.approx(e0, abs=1e-9)
    r = ysr.subgap_energies(fc)
    for k in ("E_bath_even", "E_bath_odd", "E_ysr"):
        assert r[k] == pytest.approx(ed[k], abs=1e-6)
    c, info = paritystate.parity_ground_state(fc)
    assert info["E0"] == pytest.approx(e0, abs=1e-6)
    assert np.real(c.vev(c.hamiltonian)) == pytest.approx(e0, abs=1e-6)


@pytest.mark.parametrize("S,kw,T", [
    ((1, "1/2"), dict(site=0, Dz=(0.13, 0.0), B=0.07), 0.0),
    ((1, "3/2"), dict(site=1), 0.06)]) # on multiplets
def test_the_stm_spectrum_of_larger_spins_on_a_superconductor(S, kw, T):
    """The tip over one of two coupled spins of different S, by the frame of
    Route A and by the physical chain of Route B, against the dense
    Hamiltonian with the pairing (at most 2e-13)."""
    eps, t = wilsonchain.wilson_chain(2, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    fc = mixedchain.Mixed_Spin_Fermion_Chain(
        [str(x) for x in S] + ["F", "F"], itensor_version="python")
    p, D = kw["site"], np.broadcast_to(kw.get("Dz", 0.0), (2,))
    h = 0.3*_dot(fc, 0, 1) + 0.7*_dot(fc, p, 2) + t[0]*_hop(fc, 2, 3)
    for i in (0, 1):
        h = h + D[i]*fc.Sz[i]*fc.Sz[i] + kw.get("B", 0.0)*fc.Sz[i]
        h = h + 0.2*(fc.Cdagup[2 + i]*fc.Cdagdn[2 + i]
                     + fc.Cdn[2 + i]*fc.Cup[2 + i])
    fc.set_hamiltonian(h)
    fc.penalized, fc.channels = [], [[2, 3]]
    ref = dense_resolvent(fc, p, T, U=0.3)
    for poles in (nrgpairing.pairing_poles, nrgpairing.routeb_poles):
        info = poles(ns=2, n=2, Js=0.3, JK=0.7, Delta=0.2, U=0.3, S=S, T=T,
                     wilson=(eps, t), keep=None, check=False, **kw)[2]
        assert info["su2"] == ("Dz" not in kw)
        r = sum(resolvent(*info["by_spin"][a]) for a in ("up", "dn"))
        assert np.max(np.abs(r - ref)) < 1e-10*np.max(np.abs(ref))


@pytest.mark.parametrize("version", [3, "python"])
def test_task_on_a_chain_of_spins_on_one_superconductor(version):
    """TASK in the default order with a field against ED. The one-site
    tangent space alone is 5e-3 of the peak off here, and TASK enlarges it."""
    fc = ysr.spin_chain_on_metal(2, 3, site=[1], Js=0.3, JK=0.8, Delta=0.15,
                                 B=0.1, Lambda=3.0, itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 16
    es = np.linspace(-1.5, 1.5, 61)
    c = ysr.get_stm_spectrum(fc, es, U=0.3, delta=0.05, submode="TASK")[1]
    ref = ysr.get_stm_spectrum(fc, es, U=0.3, delta=0.05, mode="ED",
                               submode="CVM")[1]
    assert np.max(np.abs(c - ref)) < 1e-5*np.max(ref)


@pytest.mark.parametrize("version", [3, "python"])
def test_the_parities_of_a_chain_with_a_level_on_a_superconductor(version):
    """An Anderson level above the Fermi energy next to a spin, where the
    odd bath is the ground state, against ED."""
    from dmrgpy.ysrtk import paritystate
    fc = ysr.anderson_spin_chain(2, 4, site=1, ed=0.3, U=0.5, tD=0.3, Js=0.3,
                                 Delta=0.15, Lambda=3.0,
                                 itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 16
    ed, r = ysr.subgap_energies(fc, mode="ED"), ysr.subgap_energies(fc)
    for k in ("E_bath_even", "E_bath_odd"):
        assert r[k] == pytest.approx(ed[k], abs=1e-8)
    c, info = paritystate.parity_ground_state(fc)
    e0 = fc.gs_energy(mode="ED")
    assert info["E0"] == pytest.approx(e0, abs=1e-8)
    assert np.real(c.vev(c.hamiltonian)) == pytest.approx(e0, abs=1e-8)
    assert r["ground_state"] == "odd"


@pytest.mark.parametrize("version", [3, "python"])
def test_iets_of_a_doublet_on_dmrg(version):
    """Three electrons on three orbitals with a spin-orbit coupling: the
    spin flips and the cotunneling of the default DMRG call against the
    exact Lehmann sum over the doublet."""
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=version)
    hop = _hop(fc, 0, 1) + 1.2*_hop(fc, 1, 2)
    soc = 1j*(fc.Cdagup[0]*fc.Cup[2] - fc.Cdagdn[0]*fc.Cdn[2])
    fc.set_hamiltonian(0.3*(soc + soc.get_dagger()) - hop + sum(
        3.0*fc.Nup[i]*fc.Ndn[i] - (1.5 - 0.1*i)*(fc.Nup[i] + fc.Ndn[i])
        for i in range(3)))
    fc.maxm, fc.nsweeps = 40, 16
    kw = dict(es=np.linspace(0.02, 3.0, 40), delta=0.05, iorb=0)
    for call in (atom.get_spinflip, atom.get_orbital_cotunneling):
        ref = call(fc, mode="ED", **kw)[1]
        c = call(fc, mode="DMRG", **kw)[1]
        assert np.max(np.abs(c - ref)) < 1e-3*np.max(np.abs(ref))
