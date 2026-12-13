"""Regression tests for the 2026-09 audit's entropy/parity/infinite-chain
findings (#17, #22, #31, #35, #36).

`docs/audit_2026_09_hole_hunt.md` records the symptom, the reproduction and
the reviewer's analysis for each. They share a shape with the 2026-08 file
next door: a call either crashed where an equivalent one worked, or told
the user something that is not what the code does.

Chains are deliberately tiny -- ED is exact at this size and is the
reference wherever one is needed.
"""

import numpy as np
import pytest

from dmrgpy import fermionchain


# ---------------------------------------------------------------- helpers

def interacting_chain(n=4, itensor_version=3, mode=None):
    """Spinless hopping chain with a nearest-neighbour interaction, so the
    correlation matrix is not the trivial free-fermion one."""
    fc = fermionchain.Fermionic_Chain(n, itensor_version=itensor_version)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
    for i in range(n - 1):
        h = h + 0.8 * fc.N[i] * fc.N[i + 1]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 20, 8
    if mode is not None: fc.mode = mode
    return fc


# ------------------------------------- #22: a typo'd mode string names the options

def test_mistyped_mode_strings_name_the_valid_options():
    """Each of these ended its if/elif chain in a bare `raise` outside any
    except block, so a typo came back as "RuntimeError: No active
    exception to reraise" -- naming neither the argument nor its accepted
    values."""
    fc = interacting_chain(n=4)
    wf = fc.get_gs()
    with pytest.raises(ValueError, match="ctmode"):
        wf.get_four_correlation_tensor(ctmode="sweeep")
    with pytest.raises(ValueError, match="dmmode"):
        fc.get_correlation_matrix(dmmode="fasst")
    with pytest.raises(ValueError, match="fpmode"):
        wf.get_fermionic_parity(fpmode="fulll")
    # `basis` is the same documented enumeration one branch away, and was
    # worse than a bad message: a typo fell into the `else` and silently
    # returned the electron-basis matrix
    with pytest.raises(ValueError, match="basis"):
        fc.get_correlation_matrix(basis="nambu")
    # the valid values still work
    assert np.isfinite(complex(wf.get_fermionic_parity(fpmode="full")).real)
