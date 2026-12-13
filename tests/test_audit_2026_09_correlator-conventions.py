"""Regression tests for the 2026-09 audit's dynamical-correlator findings.

Three findings from `docs/audit_2026_09_hole_hunt.md`:

* **#5** -- the same submode name computed different quantities under
  `mode="ED"` and `mode="DMRG"`, and three of the routes sat off the
  convention the rest of them share.
* **#11** -- `submode="CVM_explicit"` returned exactly twice the spectral
  function it is documented to share with `submode="CVM"`, through an
  `np.abs()` that also discarded a phase.
* **#29** -- `kpmdmrg.general_kpm_moments`'s bare `raise` for a missing
  `X=`, surfacing as "RuntimeError: No active exception to reraise".

THE CONVENTION THESE TESTS PIN is stated once, in
`src/dmrgpy/dynamics.py`'s module docstring: every submode, on every
backend, returns the *complex* Lehmann density

    C_AB(w) = sum_n M_n * delta/(pi*((w-D_n)^2+delta^2)) = i(G^R-G^A)/(2pi)

with M_n = <GS|A|n><n|B|GS> and D_n = E_n-E_0. The durable statement of
it is the kernel-independent sum rule

    integral dw C_AB(w) = sum_n M_n = <GS|A B|GS>,

which no golden number can go stale against, and which the other common
convention -(1/pi) Im G^R cannot satisfy: its dispersive term
-Im(M_n)(w-D_n)/(pi*D) has principal-value tails reaching arbitrarily far
outside any finite window, and it integrates to Re<GS|A B|GS> plus a
window-dependent leftover (measured 0.13145 against the exact
0.11052176-0.27135291j on the chain used here).

Everything below is tested on an operator pair with a genuinely COMPLEX
M_n -- A = Cdag_0, B = C_2 on a chain with complex hoppings, i.e. an
ordinary off-diagonal Green's function. That is the point: for the
Hermitian pair A = B^dagger which every other test in tests/ uses, M_n is
real and the two conventions coincide exactly, so the whole family of
bugs is invisible.
"""

import numpy as np
import pytest

from dmrgpy import fermionchain


# ---------------------------------------------------------------- helpers

def complex_hopping_chain(n=4, itensor_version=3, seed=3):
    """Spinless fermions with a random complex Hermitian hopping matrix
    plus a nearest-neighbour interaction. The complex hoppings are what
    make <GS|A|n><n|B|GS> complex for an off-diagonal pair; without them
    H is real, its eigenvectors can be chosen real, and every convention
    agrees."""
    fc = fermionchain.Fermionic_Chain(n, itensor_version=itensor_version)
    rng = np.random.RandomState(seed)
    t = rng.random((n, n)) + 1j * rng.random((n, n))
    t = t + t.conj().T
    h = 0
    for i in range(n):
        for j in range(n): h = h + t[i, j] * fc.Cdag[i] * fc.C[j]
    for i in range(n - 1): h = h + 0.8 * fc.N[i] * fc.N[i + 1]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 30, 12
    return fc


def lehmann(chain, A, B):
    """(D_n, M_n): excitation energies and complex Lehmann weights
    <GS|A|n><n|B|GS>, from a full dense diagonalization done here with
    numpy -- deliberately no dmrgpy code in the reference itself."""
    ed = chain.get_ED_obj()
    h = np.array(ed.get_hamiltonian().todense())
    emu, vs = np.linalg.eigh(h)
    U = np.array(vs)
    Uh = np.conjugate(U.T)
    Ae = Uh @ np.array(ed.MO2matrix(A).todense()) @ U
    Be = Uh @ np.array(ed.MO2matrix(B).todense()) @ U
    return emu - emu[0], Ae[0, :] * Be[:, 0]


def density(D, M, es, delta):
    """The house convention evaluated exactly from (D_n, M_n)."""
    return np.array([np.sum(M * (delta / np.pi) / ((w - D) ** 2 + delta ** 2))
                     for w in es])


ES = np.linspace(-1.0, 6.0, 40)   # pointwise comparison window
DELTA = 0.15

# Wide window / sharp broadening, for the sum rule: the integral only
# converges to <A B> once the Lorentzian tails are inside the window.
ES_WIDE = np.linspace(-12.0, 18.0, 1500)
DELTA_WIDE = 0.05


# ----------------------------------------------- #5: one convention, all
#                                                  submodes, both modes

@pytest.mark.parametrize("mode,submode", [
    ("ED", "ED"),      # was Re[C_AB]: the Im(M_n) term was dropped outright
    ("ED", "INV"),     # was already on the convention
    ("ED", "CVM"),     # was already on the convention
    ("ED", "ROOTN"),   # was -(1/pi) Im G^R
    ("DMRG", "CVM"),   # was -(1/pi) Im G^R
])
def test_every_submode_returns_the_complex_lehmann_density(mode, submode):
    """Pointwise against an exact numpy Lehmann sum on an off-diagonal
    pair. Before the fix the five non-KPM rows split into two families
    3e-1 and 6e-1 apart, larger than the correlator's own peak (0.426)."""
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[2]
    D, M = lehmann(fc, A, B)
    ref = density(D, M, ES, DELTA)
    _x, y = fc.get_dynamical_correlator(mode=mode, submode=submode,
                                        name=[A, B], es=ES, delta=DELTA)
    y = np.asarray(y, dtype=np.complex128)
    # The ED routes are exact here; mode="DMRG" submode="CVM" is limited
    # by its own solver tolerance (self.cvm_tol, 1e-5 of ||b|| by
    # default), which is what the looser bound tracks -- both are five
    # orders of magnitude below the 3e-1/6e-1 the two conventions differ
    # by on this pair. submode="KPM" is deliberately absent: it is on the
    # same convention but with a Chebyshev, not Lorentzian, kernel, so
    # only the sum rule below can pin it quantitatively.
    tol = 2e-5 if mode == "DMRG" else 1e-6
    assert np.max(np.abs(y - ref)) < tol, \
        "%s/%s is off the complex Lehmann density by %.3e" \
        % (mode, submode, np.max(np.abs(y - ref)))


@pytest.mark.parametrize("mode,submode", [("ED", "KPM"), ("DMRG", "KPM")])
def test_sum_rule(mode, submode):
    """integral dw C_AB(w) = <GS|A B|GS>, complex. Kernel-independent, so
    this covers KPM (whose kernel is a Chebyshev expansion, not a
    Lorentzian) on exactly the same footing as the resolvent submodes,
    and it is the reason the complex density -- not -(1/pi) Im G^R -- is
    the house convention: only the density satisfies it."""
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[2]
    _D, M = lehmann(fc, A, B)
    exact = np.sum(M)   # = <GS|A B|GS>, completeness
    _x, y = fc.get_dynamical_correlator(mode=mode, submode=submode,
                                        name=[A, B], es=ES_WIDE,
                                        delta=DELTA_WIDE)
    got = np.trapezoid(np.asarray(y, dtype=np.complex128), ES_WIDE)
    # 2e-3 absolute: the Lorentzian submodes lose ~6e-4 to the finite
    # window, which is the only error left once the convention is right.
    assert abs(got - exact) < 2e-3, \
        "%s/%s integrates to %s, not <A B>=%s" % (mode, submode, got, exact)


def test_finite_temperature_sum_keeps_the_imaginary_part():
    """dynamical_correlator_finite_T shares dynamical_sum's kernel and
    carried the identical `-out.imag` defect. At a temperature far below
    the gap (0.122 here) it must reproduce the T=0 answer exactly,
    imaginary part included."""
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[2]
    _x, y0 = fc.get_dynamical_correlator(mode="ED", submode="ED",
                                         name=[A, B], es=ES, delta=DELTA)
    _x, yT = fc.get_dynamical_correlator(mode="ED", submode="ED", T=1e-3,
                                         name=[A, B], es=ES, delta=DELTA)
    assert np.max(np.abs(np.asarray(yT).imag)) > 0.5
    assert np.max(np.abs(np.asarray(yT) - np.asarray(y0))) == pytest.approx(
        0.0, abs=1e-6)


def test_dmrg_rootn_is_on_the_convention_too():
    """The last route that was still returning -(1/pi) Im G^R:
    `rootndmrg.rootn_correction_vector` ran the fractional-resolvent
    recursion once, at +i*eta, where `algebra/rootn.py`'s ED
    implementation of the same submode name runs it at both signs and
    returns i(G^R-G^A)/(2*pi). Measured on this pair before the fix,
    mode="DMRG" submode="ROOTN" sat 5.720e-01 from the density (peak
    0.6135) and 4.8e-08 from the old convention, i.e. one submode name
    meant two different observables depending on `mode=`; it is now
    8.2e-07 from the density, which is the MPS/Lanczos error the
    mode="ED" route (7.9e-16) does not pay.

    It gets its own test rather than a row in
    test_every_submode_returns_the_complex_lehmann_density because it is
    the expensive one: N sequential Lanczos subspaces of dimension nkry,
    each step a truncated MPO application, now twice over -- hence the
    reduced N=6/nkry=16 here."""
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[2]
    D, M = lehmann(fc, A, B)
    es = ES[::8]   # five of the 40 points: the cost is per frequency
    ref = density(D, M, es, DELTA)
    _x, y = fc.get_dynamical_correlator(mode="DMRG", submode="ROOTN",
                                        name=[A, B], es=es, delta=DELTA,
                                        N=6, nkry=16)
    assert np.max(np.abs(np.asarray(y) - ref)) < 1e-5


def test_cvm_explicit_takes_an_off_diagonal_pair():
    """Its A^dagger == B guard was a bare `raise`: "RuntimeError: No
    active exception to reraise", after a bare print(). It then raised
    NotImplementedError naming the submode, which this test pinned. The
    guard is gone (2026-09-25b audit, finding 16): the routine inverted
    (z-H) against A^dagger|GS> and dotted with B|GS>, the adjoint pair's
    density, which is why it had to refuse every other pair; it now
    inverts against B|GS> and dots with A^dagger|GS>, which is C[A,B]
    for any pair, so this complex-weight pair gets its own density."""
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[2]
    D, M = lehmann(fc, A, B)
    ref = density(D, M, ES, DELTA)
    _x, y = fc.get_dynamical_correlator(submode="CVM_explicit",
                                        name=[A, B], es=ES, delta=DELTA)
    assert np.max(np.abs(np.asarray(y) - ref)) < 1e-4*np.max(np.abs(ref))


# ------------------------------------------- O1: the two real-time routes
#
# submode="TD"/"TDZ" were the routes finding #5 deliberately left off the
# convention, recorded as open item O1. A real-time run only produces
# C(t) for t>=0, and a one-sided transform of that is a resolvent, not a
# density. The missing half is the conjugate of the forward half of the
# ADJOINT pair (B^dagger,A^dagger), which the same machinery computes:
# see timedependent.lehmann_density_from_one_sided. Everything here is on
# the same complex-M_n pair as the rest of this file, because the fix and
# the bug are both invisible on a Hermitian one.

TD_DELTA = 0.4    # 6/TD_DELTA/TD_DT = 150 steps covers ES to ~0.25%
TD_DT = 0.1


@pytest.mark.parametrize("mode,submode,tol", [
    ("DMRG", "TD", 1e-4),    # was 1.16e-01, then 2.57e-04, now 3.2e-05
    ("ED", "TD", 1e-4),      # was 2.76e-01, the A,B order of evolution_DC
    ("DMRG", "TDZ", 1e-3),   # was 1.13e-01, then 3.31e-02 (the FFT grid,
                             # 2026-09-24 audit finding 7), now 5.4e-04
])
def test_real_time_submodes_return_the_complex_lehmann_density(mode, submode,
                                                               tol):
    """Pointwise against the same exact Lehmann sum every other submode
    is held to. The TDZ bound is looser because TDZ runs at predict=False,
    so it sits at the 5.4e-04 finite-window floor it shares with TD at
    predict=False, against an exact peak of 0.2313; the 3.31e-02 once
    recorded here as its contour's own error was the FFT grid of the
    frequency stage (2026-09-24 audit, finding 7), and the contour itself
    is about 1e-06. What all three rows pin is that the returned array is
    the density and not the one-sided transform."""
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[2]
    D, M = lehmann(fc, A, B)
    assert np.max(np.abs(M.imag)) > 0.1, "this pair must have complex weights"
    ref = density(D, M, ES, TD_DELTA)
    _x, y = fc.get_dynamical_correlator(mode=mode, submode=submode,
                                        name=[A, B], es=ES, delta=TD_DELTA,
                                        dt=TD_DT)
    y = np.asarray(y, dtype=np.complex128)
    assert np.max(np.abs(y - ref)) < tol, \
        "%s/%s is off the complex Lehmann density by %.3e" \
        % (mode, submode, np.max(np.abs(y - ref)))


def test_the_fast_path_is_right_on_a_self_adjoint_pair_that_is_not_a_b():
    """The short-circuit returns Re F, and Re F is the density only when
    every M_n is real. A = B = Sz_0 cannot discriminate: it is symmetric
    under everything. (Cdag_0, C_0) can -- it is a self-adjoint pair with
    A != B, on the same complex-hopping chain, where M_n = |<n|C_0|GS>|^2
    is real for a reason (the pair) rather than by accident (the
    Hamiltonian). So this pins both halves at once: that the fast path
    fires, and that it is correct where it fires."""
    from dmrgpy.multioperatortk import canonical
    fc = complex_hopping_chain()
    A, B = fc.Cdag[0], fc.C[0]
    assert canonical.is_dagger_pair(A, B)
    D, M = lehmann(fc, A, B)
    assert np.max(np.abs(M.imag)) < 1e-10, "this pair must have real weights"
    ref = density(D, M, ES, TD_DELTA)
    _x, y = fc.get_dynamical_correlator(mode="DMRG", submode="TD",
                                        name=[A, B], es=ES, delta=TD_DELTA,
                                        dt=TD_DT)
    y = np.asarray(y, dtype=np.complex128)
    assert np.max(np.abs(y.imag)) == 0.0
    assert np.max(np.abs(y - ref)) < 1e-3


# ---------------------------------- O2: what `delta` means under KPM
#
# Both solvers expand the same spectral density in Chebyshev polynomials,
# but each used to pick its own rescaling window AND its own moment
# count, so one submode name produced two visibly different curves. They
# now share algebra/kpm.py's polynomials_for_broadening, which sets the
# count from the Jackson kernel's own resolution so that the line comes
# out at FWHM = 2*delta, the width the resolvent submodes give.

def test_kpm_moment_count_is_calibrated_to_the_requested_broadening():
    """The relation the count is derived from, on its own: the Jackson
    kernel turns a delta peak at the band centre into a line of FWHM
    JACKSON_FWHM_FACTOR*half_width/npol, so asking for 2*delta must
    return the npol that solves that."""
    from dmrgpy.algebra.kpm import (polynomials_for_broadening,
                                    JACKSON_FWHM_FACTOR)
    for half, delta in [(3.0, 0.05), (1.4, 0.02), (10.0, 0.1)]:
        npol = polynomials_for_broadening(half, delta)
        assert abs(JACKSON_FWHM_FACTOR * half / npol - 2 * delta) \
            < 0.02 * 2 * delta
    # n_scale multiplies, so it buys a proportionally sharper line
    assert polynomials_for_broadening(3.0, 0.05, n_scale=3) == \
        3 * polynomials_for_broadening(3.0, 0.05)
    # and a delta comparable to the bandwidth is floored rather than
    # collapsed to a handful of moments, which stops being a spectrum
    assert polynomials_for_broadening(0.7, 0.6) == 16
