"""Ground-state layer, sectors and Krylov spectra: the default time step in
the units of the generator, KPM of a charge-changing pair in an Sz sector of
the spinless-mode chains on ED, the extrapolated moments there, and the
chain after a generalized or a non-Hermitian solve. References: ED, dense
matrices, the native spinful chain, sum rules, a closed form."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, mixedchain, spinchain
from dmrgpy.lindblad import Lindblad_Chain

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]


def heisenberg(n, version, field=0.0):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.maxm, sc.nsweeps, sc.cutoff = 40, 12, 1e-12
    h = sum(sc.SS(i, i+1) for i in range(n-1))
    if field: h = h + field*sum(sc.Sz)
    sc.set_hamiltonian(h)
    return sc


# ------------------------------------------------ the default time step

@pytest.mark.parametrize("s", [100., 0.01])
@pytest.mark.parametrize("version", VERSIONS)
def test_krylov_levels_follow_the_units_of_h(version, s):
    """The levels of s*H are s times those of H, at the default step. A
    field on every site leaves no degenerate level."""
    n, fields = 6, [0.31, -0.17, 0.43, 0.11, -0.29, 0.23]
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    h = sum(sc.SS(i, i+1) for i in range(n-1))
    h = h + sum(fields[i]*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    exact = np.real(sc.get_excited(n=3, mode="ED"))
    sc.set_hamiltonian(s*h)
    ev = sc.get_krylov_spectrum()[0]
    assert -np.real(ev[:3])/s == pytest.approx(exact, abs=1e-2)


def test_krylov_levels_at_a_strong_onsite_repulsion():
    """Three electrons on three Hubbard sites at U = 8 t: the levels are an
    exchange apart, and a step of 1/U loses them"""
    fc = hubbard(fermionchain.Spinful_Fermionic_Chain, {}, n=3, U=8.0)
    fc.mode = "DMRG"
    exact = np.real(fc.get_excited(n=3, mode="ED"))
    assert -np.real(fc.get_krylov_spectrum()[0][:3]) == pytest.approx(
        exact, abs=1e-2)


@pytest.mark.parametrize("s", [100., 0.01])
def test_lindblad_spectrum_follows_the_units(s):
    """H = h Sz, L = sqrt(g) S-: 0, -g/2 +- i h, -g, with h and g scaled
    together"""
    h, g = 0.8, 0.3
    sc = spinchain.Spin_Chain([2], itensor_version="python")
    sc.set_hamiltonian(s*h*sc.Sz[0])
    lc = Lindblad_Chain(sc, [np.sqrt(s*g)*(sc.Sx[0] - 1j*sc.Sy[0])])
    lam = lc.get_spectrum(nk=10)[0]/s
    for x in (0, -g/2 + 1j*h, -g/2 - 1j*h, -g):
        assert np.min(np.abs(lam - x)) < 1e-6


# --------------------------------------- KPM in an Sz sector, on ED

ES = np.linspace(-6., 14., 801)
KW = dict(mode="ED", submode="KPM", es=ES, delta=0.15)


def hubbard(cls, sector, n=4, U=2.0):
    fc = cls(n, itensor_version="python")
    h = 0.2*fc.Nup[0] + sum(U*fc.Nup[i]*fc.Ndn[i] for i in range(n))
    for C, Cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
        h = h - sum(Cd[i]*C[i+1] + Cd[i+1]*C[i] for i in range(n-1))
    fc.set_hamiltonian(h)
    fc.mode = "ED"  # an Sz sector of the interleaved chain exists on ED only
    if sector: fc.set_conserved_sector(**sector)
    return fc


@pytest.mark.parametrize("sector,pair", [
    (dict(Nf=3, Sz=1), lambda c: (c.Cup[2], c.Cdagup[2])),
    (dict(Nf=2, Sz=0), lambda c: (c.Cdagdn[1], c.Cdn[2])),
    (dict(Nf=3, Sz=1), lambda c: (c.Sx[1], c.Sx[2]))],
    ids=["add-up", "remove-down", "SxSx"])
def test_interleaved_and_native_spinful_chains_agree(sector, pair):
    """One model on spinless modes and on spinful sites"""
    a = hubbard(fermionchain.Spinful_Fermionic_Chain, sector)
    b = hubbard(fermionchain.Spinful_Fermionic_Chain_Native, sector)
    ya = a.get_dynamical_correlator(name=pair(a), **KW)[1]
    yb = b.get_dynamical_correlator(name=pair(b), **KW)[1]
    peak = np.max(np.abs(yb))
    assert peak > 1e-2
    assert np.max(np.abs(ya - yb)) < 1e-6*peak


def test_sum_rule_of_the_addition_spectrum_of_a_mixed_chain():
    """A Kondo dimer, spin sites and spinful orbitals, at fixed Nf and Sz:
    the weight of (c_up, c^dag_up) is 1 - <n_up>"""
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["1/2", "fermion", "fermion"],
                                             itensor_version="python")
    h = 0.8*mc.SS(0, 1) + 0.1*mc.Nup[1]
    for C, Cd in ((mc.Cup, mc.Cdagup), (mc.Cdn, mc.Cdagdn)):
        h = h - (Cd[1]*C[2] + Cd[2]*C[1])
    mc.set_hamiltonian(h)
    mc.mode = "ED"
    mc.set_conserved_sector(Nf=1, Sz=0)
    y = mc.get_dynamical_correlator(name=(mc.Cup[1], mc.Cdagup[1]), **KW)[1]
    exact = 1. - np.real(mc.vev(mc.Nup[1], mode="ED"))
    assert np.trapezoid(np.real(y), ES) == pytest.approx(exact, rel=1e-2)


def test_extrapolation_in_a_sector_does_not_read_the_norm():
    """The moments of a complex hopping are complex, which the
    extrapolation refuses, for the pair and for the pair times 1e-3"""
    pytest.importorskip("statsmodels")
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    t = np.exp(0.6j)
    h = sum(t*fc.Cdag[i]*fc.C[i+1] + np.conj(t)*fc.Cdag[i+1]*fc.C[i]
            for i in range(n-1))
    fc.set_hamiltonian(h + 0.13*fc.N[0]
                       + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(n-1)))
    fc.set_conserved_sector(Nf=3)
    fc.kpm_extrapolate = True
    for eps in (1., 1e-3):
        with pytest.raises(NotImplementedError):
            fc.get_dynamical_correlator(
                name=(eps*fc.C[0], eps*fc.Cdag[2]), **KW)


# ------------------------------------------- after a generalized solve

@pytest.mark.parametrize("version", VERSIONS)
def test_sector_correlator_after_a_generalized_solve(version):
    """SECTOR measures the ground state of a sector: it refuses the
    eigenvector of A = 1 + 0.8 Sz0, and answers for A = 2, whose
    eigenvector is the ground state of H"""
    kw = dict(submode="SECTOR", es=np.linspace(-1.5, 3.5, 101), delta=0.15)
    sc = heisenberg(4, version, field=0.3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # nex cut to the sector dimension
        name = (sc.Sz[0], sc.Sz[0])
        ref = sc.get_dynamical_correlator(name=name, **kw)[1]
        sc.gs_energy_generalized(1 + 0.8*sc.Sz[0])
        with pytest.raises(NotImplementedError):
            sc.get_dynamical_correlator(name=name, **kw)
        sc.gs_energy_generalized(2*sc.Id)
        y = sc.get_dynamical_correlator(name=name, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-4*np.max(np.abs(ref))


@pytest.mark.parametrize("how", ["maxm", "maxde"])
@pytest.mark.parametrize("version", VERSIONS)
def test_plain_solve_after_a_generalized_one(version, how):
    """The eigenvector of A = 1 + 0.3 Sz has Sz = -1 and the ground state
    of H has Sz = 0. The state left on the session is made one of sharp
    Sz = -1, which no sweep takes to another sector; the small weight in
    the other sectors that the solve leaves let most sweeps escape."""
    sc = heisenberg(6, version)
    exact = np.real(sc.gs_energy(mode="ED"))
    sc.gs_energy_generalized(1 + 0.3*sum(sc.Sz))
    assert np.real(sc.vev(sum(sc.Sz))) == pytest.approx(-1., abs=1e-5)
    up, dn = [1.+0j, 0j], [0j, 1.+0j]
    sc._session.set_wavefunction(
        sc._session.product_mps([dn, up, dn, dn, up, dn]))
    if how == "maxm":
        sc.maxm += 10
        e = sc.gs_energy()
    else: e = sc.gs_energy(maxde=1e-4)
    assert e == pytest.approx(exact, abs=1e-6)


# -------------------------------------------- a non-Hermitian chain

def hatano_nelson(version, n=4):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 10
    h = sum(-1.0*fc.Cdag[i]*fc.C[i+1] - 0.7*fc.Cdag[i+1]*fc.C[i]
            + 0.5*fc.N[i]*fc.N[i+1] for i in range(n-1))
    fc.set_hamiltonian(h + sum((0.1*i + 0.05j*(-1)**i)*fc.N[i]
                               for i in range(n)))
    return fc


@pytest.mark.parametrize("version", VERSIONS)
def test_best_of_n_non_hermitian_solves(version):
    """The energy is the eigenvalue of smallest real part, and the left
    state kept with it is its own: the biorthogonal KPM is the one of a
    single solve"""
    kw = dict(submode="KPM", E_max=8., delta=0.3, n=40,
              es=np.linspace(0., 4., 9))
    fc = hatano_nelson(version)
    ev = np.linalg.eigvals(fc.get_ED_obj().get_operator(
        fc.hamiltonian).toarray())
    name = (fc.C[0], fc.Cdag[0])
    ref = fc.get_dynamical_correlator(name=name, **kw)[1]
    fc.get_gs(best=True, n=2)
    assert abs(fc.gs_energy() - ev[np.argmin(ev.real)]) < 1e-6
    y = fc.get_dynamical_correlator(name=name, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-3*np.max(np.abs(ref))


def test_non_hermitian_ground_state_refuses_an_unread_keyword():
    fc = hatano_nelson("python")
    with pytest.raises(TypeError):
        fc.gs_energy(maxit=3)


def test_reconverge_solves_over_a_set_state_of_a_non_hermitian_chain():
    """After set_gs(x) the energy is <x|H|x>, and reconverge=True asks for
    the eigenvalue of smallest real part instead"""
    fc = hatano_nelson("python")
    ev = np.linalg.eigvals(fc.get_ED_obj().get_operator(
        fc.hamiltonian).toarray())
    fc.set_gs(fc.random_state())
    e = fc.gs_energy(reconverge=True)
    assert abs(e - ev[np.argmin(ev.real)]) < 1e-6
