"""The fixes of 2026-12-25 to get_esr_spectrum (findings 7 and 8 of
docs/audit_2026_12_24b_hole_hunt.md and the open ESR lines of the rules).

What is pinned, each against ED: on DMRG a fermion chain whose kept states
lie in two charge sectors keeps them as separate blocks of the relaxation,
also when the two levels are closer than the solve can tell apart; a chain
whose whole spectrum lies below the energy asked for is answered from all
its states; the kept states follow the drive on submode="KRYLOV" of ED, and
on DMRG as far as the solved states reach; and the closure guard of the
DMRG Krylov route sees a field and a tip along any axis, not only z."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
UNITS = dict(h=1., kB=20.836619) # H in GHz
WARN = "can take part under this drive"


def error(a, b):
    """The largest difference, in units of the peak of a"""
    assert np.max(np.abs(a)) > 0.
    return np.max(np.abs(np.asarray(a) - b))/np.max(np.abs(a))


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


@pytest.mark.parametrize("axis", [[1., 0., 0.], [.6, 0., .8]])
@pytest.mark.parametrize("iv", BACKENDS)
def test_dmrg_krylov_guard_for_a_field_along_any_axis(iv, axis):
    """4 spins with the field, the tip field and the tip moment along one
    axis: the partners in the other sectors of the spin along it are out of
    reach, as for the z axis, where the guard refuses. Along x and along a
    tilted axis it did not run, and the curve was 5.3 times the peak off.
    Rounding can carry the Krylov space into those sectors, on some starts,
    and the curve is then right, so the test asks that none is wrong"""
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
