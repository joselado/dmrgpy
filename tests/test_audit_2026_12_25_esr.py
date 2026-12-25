"""The fixes of 2026-12-25 to get_esr_spectrum (findings 7 and 8 of
docs/audit_2026_12_24b_hole_hunt.md and the open ESR lines of the rules).

What is pinned, each against ED: on DMRG a fermion chain whose kept states
lie in two charge sectors keeps them as separate blocks of the relaxation,
also when the two levels are closer than the solve can tell apart, and a
pairing term leaves the two parities as blocks; a chain
whose whole spectrum lies below the energy asked for is answered from all
its states; the kept states follow the drive on submode="KRYLOV" of ED, and
on DMRG as far as the solved states reach; and the closure guard of the
DMRG Krylov route sees a field and a tip along any axis, not only z."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not built"))
BACKENDS = ["python", V3]
UNITS = dict(h=1., kB=20.836619) # H in GHz
WARN = "can take part under this drive"


def error(a, b):
    """The largest difference, in units of the peak of a"""
    assert np.max(np.abs(a)) > 0.
    return np.max(np.abs(np.asarray(a) - b))/np.max(np.abs(a))


def hubbard(mu, iv=3, pair=0.):
    """3 Hubbard orbitals (U = 800 GHz, t = 100 GHz) in a field of about 10
    GHz, with a transverse tip field on the first one and an onsite pairing
    pair"""
    c = fermionchain.Spinful_Fermionic_Chain_Native(3, itensor_version=iv)
    h = 3.*c.Sx[0]
    for i in range(3):
        h = h + 800.*c.Nup[i]*c.Ndn[i] - mu*(c.Nup[i] + c.Ndn[i])
        h = h + 10.*(1. + .1*i)*c.Sz[i]
        if pair:
            h = h + pair*(c.Cdagup[i]*c.Cdagdn[i] + c.Cdn[i]*c.Cup[i])
    for i in range(2):
        for a, b in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h + 100.*(a[i]*b[i+1] + a[i+1]*b[i])
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 64, 20
    return c


def crossing():
    """The chemical potential where the lowest levels of 2 and 3 electrons
    cross"""
    e = []
    for n in (2, 3):
        c = hubbard(0.)
        c.set_conserved_sector(Nf=n)
        e.append(c.gs_energy(mode="ED"))
    return e[1] - e[0]


@pytest.mark.parametrize("submode,dmu", [
    (None, 6.), ("KRYLOV", 6.), (None, 1e-3)])
@pytest.mark.parametrize("iv", BACKENDS)
def test_two_electron_numbers(iv, submode, dmu):
    """Finding 7: the ground levels of 3 and 2 electrons 6 GHz apart, both
    populated at 50 mK. "python" refused the call and v3 was up to 0.44 of
    the peak off, since the rounding of the matrix elements joined the two
    sectors; 1e-3 GHz apart the solve returns mixtures of the two"""
    mu = crossing() + dmu
    f = np.linspace(9., 14., 21)
    kw = dict(tip=[1., 0., 1.], T=.05, T1=100., T2=20., f_ref=10., **UNITS)
    a = hubbard(mu).get_esr_spectrum(f, **kw)[1]
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # the convergence notes of v3
        b = hubbard(mu, iv).get_esr_spectrum(f, mode="DMRG", submode=submode,
                                             nstates=8, **kw)[1]
    assert error(a, b) < 1e-3


@pytest.mark.parametrize("iv,submode", [
    ("python", None), pytest.param(3, "KRYLOV", marks=V3.marks)])
def test_two_parities_with_a_pairing_term(iv, submode):
    """The same with a pairing of 40 GHz: H conserves the parity of the
    electron number only, and at this chemical potential the lowest even and
    odd levels are 3.96 GHz apart. The rounding joined the two parities, and
    the call refused"""
    mu = 104.514694
    f = np.linspace(9., 14., 21)
    kw = dict(tip=[1., 0., 1.], T=.05, T1=100., T2=20., f_ref=10., **UNITS)
    a = hubbard(mu, pair=40.).get_esr_spectrum(f, **kw)[1]
    np.random.seed(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # the convergence notes of v3
        b = hubbard(mu, iv, pair=40.).get_esr_spectrum(
            f, mode="DMRG", submode=submode, nstates=10, **kw)[1]
    assert error(a, b) < 1e-3


def test_a_drive_between_two_electron_numbers_raises_on_dmrg():
    """A drive that moves an electron still has no steady state: the zeros
    are only those of the operators that conserve the number"""
    c = hubbard(crossing() + 11., "python")
    with pytest.raises(ValueError, match="does not connect"):
        c.get_esr_spectrum(np.linspace(9., 14., 21), tip=[1., 0., 1.],
                           drive=c.Cdagup[0] + c.Cup[0], T=.05, T1=100.,
                           T2=20., f_ref=10., mode="DMRG", nstates=8, **UNITS)


@pytest.mark.parametrize("submode", [None, "KRYLOV"])
@pytest.mark.parametrize("iv", BACKENDS)
def test_every_state_of_the_space_is_enough(iv, submode):
    """Finding 8: 3 spins at 1 K need the states up to 300 GHz and have 8
    states up to 67 GHz; the default nstates is above 8"""
    def chain(iv):
        c = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=iv)
        h = 0
        for i in range(2):
            h = h + 30.*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                         + c.Sz[i]*c.Sz[i+1])
        c.set_hamiltonian(h + sum(10.*(1. + .1*i)*c.Sz[i] for i in range(3)))
        c.maxm, c.nsweeps = 20, 15
        return c
    f = np.linspace(9.5, 11.5, 41)
    kw = dict(tip=[1., 0., 1.], T=1., T1=100., T2=50., f_ref=10., **UNITS)
    a = chain(3).get_esr_spectrum(f, **kw)[1]
    np.random.seed(0)
    b = chain(iv).get_esr_spectrum(f, mode="DMRG", submode=submode, **kw)[1]
    assert error(a, b) < 1e-8


F0 = 20.
FL = np.linspace(19.9, 20.1, 41)
KL = dict(tip=[.6, 0., .8], T1=100., T2=50., f_ref=F0, **UNITS)


def test_krylov_follows_the_drive_on_ed():
    """A saturated spin 3/2 at T = 0, whose three rungs all lie at 20 GHz:
    the Krylov space of the ground state holds the first one only, and the
    line was 0.66 of the peak off with no word"""
    c = spinchain.Spin_Chain(["S=3/2"])
    c.set_hamiltonian(F0*c.Sz[0])
    a = c.get_esr_spectrum(FL, T=0., rabi=5e-2, **KL)[1]
    b = c.get_esr_spectrum(FL, T=0., rabi=5e-2, submode="KRYLOV", **KL)[1]
    assert error(a, b) < 1e-10


def test_krylov_with_a_populated_final_state_on_ed():
    """The fermion chain of finding 7 on ED: the upper states of its lines
    are populated at 50 mK, so a state starts the closing space twice. The
    call must still end (the first version of the loop that follows the
    drive did not)"""
    c = hubbard(crossing() + 6.)
    f = np.linspace(9., 14., 21)
    kw = dict(tip=[1., 0., 1.], T=.05, T1=100., T2=20., f_ref=10., **UNITS)
    a = c.get_esr_spectrum(f, **kw)[1]
    b = c.get_esr_spectrum(f, submode="KRYLOV", **kw)[1]
    assert error(a, b) < 1e-8


def ladder(iv):
    """A spin 1 at 20 GHz under the tip and two spins 1/2 at 7 and 100 GHz:
    levels at 0, 7, 20, 27, 40 and 47 GHz and the same 100 GHz higher. At
    the default drive the second rungs, 40 and 47 GHz, carry population"""
    c = spinchain.Spin_Chain(["S=1", "S=1/2", "S=1/2"], itensor_version=iv)
    c.set_hamiltonian(F0*c.Sz[0] + 7.*c.Sz[1] + 100.*c.Sz[2])
    c.maxm, c.nsweeps = 8, 10
    return c


@pytest.mark.parametrize("iv", BACKENDS)
def test_dmrg_follows_the_drive_in_the_solved_states(iv):
    """The 7 lowest states reach 100 GHz, above all that the drive needs, so
    the call uses the second rungs and does not warn (it dropped them, 4e-2
    of the peak off, and warned whatever nstates was)"""
    a = ladder(3).get_esr_spectrum(FL, T=.05, **KL)[1]
    np.random.seed(0)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        b = ladder(iv).get_esr_spectrum(FL, T=.05, mode="DMRG", nstates=7,
                                        **KL)[1]
    assert error(a, b) < 1e-6
    assert not any(WARN in str(x.message) for x in rec)


def test_dmrg_krylov_warns_when_the_drive_needs_more_states():
    """The tangent spaces hold the transitions out of the thermal states
    only, so the second rungs are left out, and the call says so"""
    np.random.seed(0)
    with pytest.warns(RuntimeWarning, match=WARN):
        ladder("python").get_esr_spectrum(FL, T=.05, mode="DMRG", nstates=4,
                                          submode="KRYLOV", **KL)


@pytest.mark.parametrize("axis", [[1., 0., 0.], [.6, 0., .8]])
@pytest.mark.parametrize("iv", [V3])
def test_dmrg_krylov_guard_for_a_field_along_any_axis(iv, axis):
    """4 spins with the field, the tip field and the tip moment along one
    axis: the partners in the other sectors of the spin along it are out of
    reach, as for the z axis, where the guard refuses. Along x and along a
    tilted axis it did not run, and the curve was 5.3 times the peak off.
    Rounding can carry the Krylov space into those sectors, and the curve is
    then right, so the test asks that none is wrong. It does so for most
    starts on "python", which is left out"""
    def chain(iv):
        c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=iv)
        S = [axis[0]*c.Sx[i] + axis[2]*c.Sz[i] for i in range(4)]
        h = 5.*sum(S) + 3.*S[0]
        for i in range(3):
            h = h + 30.*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                         + c.Sz[i]*c.Sz[i+1])
        c.set_hamiltonian(h)
        c.maxm, c.nsweeps, c.cutoff = 16, 20, 1e-14
        return c
    # T- at 13.6 GHz and the line at 19.9 GHz
    f = np.linspace(12.5, 20.4, 301)
    kw = dict(tip=axis, T=.03, T1=100., T2=50., f_ref=20., rabi=1e-4, **UNITS)
    a = chain(3).get_esr_spectrum(f, **kw)[1]
    try:
        b = chain(iv).get_esr_spectrum(f, mode="DMRG", submode="KRYLOV",
                                       nstates=6, **kw)[1]
    except ValueError as err:
        assert "submode=None" in str(err)
    else:
        assert error(a, b) < 1e-6
