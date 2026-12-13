"""The Lindblad chain, from the fifth hunt of
docs/audit_2026_12_13_hole_hunt.md."""
import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.lindblad import Lindblad_Chain


def two_spins(case):
    """Two spins with a Heisenberg H, and collective dephasing ("A") or
    collective decay ("B"): both keep a decoherence-free subspace, whose
    coherences are modes lambda = +-i w with real part 0."""
    sc = spinchain.Spin_Chain([2, 2], itensor_version="python")
    H = (sc.Sx[0]*sc.Sx[1] + sc.Sy[0]*sc.Sy[1] + sc.Sz[0]*sc.Sz[1]
         + 0.3*(sc.Sz[0] + sc.Sz[1]))
    if case == "A":
        jumps = [0.7*(sc.Sz[0] + sc.Sz[1])]
    else:
        sm = lambda i: sc.Sx[i] - 1j*sc.Sy[i]
        jumps = [0.7*(sm(0) + sm(1))]
    return sc, Lindblad_Chain(sc, jumps, H=H)


@pytest.mark.parametrize("case", ["A", "B"])
@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_a_degenerate_steady_state_is_finite_and_warned(case, mode):
    """Both chains have several steady states. An imaginary mode tied with
    the zero set at rounding sorted first and was divided by its own trace,
    about 1e-16 (<S^z_0> = inf on ED), and on DMRG a combination of the
    degenerate steady states came back (2.57 - 1.33i), both silently. The
    steady state now carries a trace, and a warning says it is not
    unique."""
    sc, lc = two_spins(case)
    kw = dict(mode="ED") if mode == "ED" else dict(mode="DMRG", nk=20,
                                                    dt=2.0)
    with pytest.warns(RuntimeWarning, match="not unique"):
        val = lc.steady_state_vev(sc.Sz[0], **kw)
    assert abs(lc._spectrum[0][0]) < 1e-6
    assert np.isfinite(val)


def test_ed_refuses_start():
    """mode="ED" diagonalizes L in full, so start= was ignored: a seeded
    DMRG run gave S^z_tot = 0.5 and ED -0.5 for the same call."""
    sc, lc = two_spins("A")
    with pytest.raises(ValueError, match="start="):
        lc.get_spectrum(mode="ED", start=([0, 1], [1, 0]))
