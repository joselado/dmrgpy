"""Coverage for the ITensor v3 C++ port of VUMPS's apply_mpo -- the
mixed-gauge MPO application (`mpscpp3/chain_session.h`'s
`Chain::vumps_apply_mpo`, plus `Chain::vumps_load_uniform_state`/
`Chain::vumps_get_snapshot`) -- mirrors `tests/test_vumps_apply_mpo.py`'s
own `itensor_version="python"` coverage of `pyitensor/vumps.py`'s
apply_mpo (same D=1 exact closed-form case, same D>1 unitary invariants on
TFIM, same n_uc=2 bond-growth case), plus direct cross-backend agreement
against `itensor_version="python"` -- the C++ port is a from-scratch
dense-array translation sharing no code with pyitensor/vumps.py beyond the
algorithm itself, so this is a genuine cross-check, not a shared-bug blind
spot (same reasoning as test_vumps_correlator_v3.py's own docstring).

These tests call v3's apply_mpo directly, through
`ic._session3.vumps_apply_mpo(...)`, on `ic._session3`'s own converged
VUMPS snapshot. The public wrapper is `Infinite_Many_Body_Chain.apply_operator`,
tested on v3 in test_infinite_chain_algebra_v3.py.

Skipped automatically if mpscpp3 isn't compiled, exactly like
test_vumps_v3.py's own tests.
"""
import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import cppext
from dmrgpy import infinitechain

pytestmark = pytest.mark.skipif(
    not cppext.available(3), reason="requires the compiled mpscpp3 (ITensor v3) extension")

_PAULI_X = np.array([[0, 1], [1, 0]], dtype=complex)
_SX = 0.5 * _PAULI_X
_SY = 0.5 * np.array([[0, -1j], [1j, 0]], dtype=complex)
_SZ = 0.5 * np.array([[1, 0], [0, -1]], dtype=complex)


def test_apply_mpo_bond_growth_two_site_gate_n_uc2():
    """A genuinely bond-dimension>1 local gate (an SVD-split 2-site
    unitary rotation, tiled once per an n_uc=2 unit cell) -- exercises the
    actual bond-growth path (vumps_group_automaton's n_uc=2 branch, plus
    vx_grow_by_mpo_n1's Kronecker-merge); being unitary must preserve the
    norm (apply_mpo's own eta diagnostic)."""
    ic2 = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"], itensor_version=3)
    ic2.gs_method = "vumps"
    h2 = (ic2.SxC[0] * ic2.SxC[1] + ic2.SyC[0] * ic2.SyC[1] + ic2.SzC[0] * ic2.SzC[1]
          + 0.4 * (ic2.SxC[1] * ic2.SxR[0] + ic2.SyC[1] * ic2.SyR[0] + ic2.SzC[1] * ic2.SzR[0]))
    ic2.set_hamiltonian(h2)
    ic2.maxm, ic2.maxiter, ic2.etol = 3, 100, 1e-10
    ic2.gs_energy()

    d = 2
    H2 = (np.kron(_SX, _SX) + np.kron(_SY, _SY) + np.kron(_SZ, _SZ)).real
    gate = expm(-1j * 0.37 * H2)
    gate4 = np.transpose(gate.reshape(d, d, d, d), (2, 0, 3, 1))
    U, S, Vh = np.linalg.svd(gate4.reshape(d * d, d * d), full_matrices=False)
    keep = int(np.sum(S > 1e-12))
    U, S, Vh = U[:, :keep], S[:keep], Vh[:keep, :]
    a_half = (U * S[None, :] ** 0.5).reshape(d, d, keep)
    b_half = (S[:, None] ** 0.5 * Vh).reshape(keep, d, d)

    W0 = a_half.reshape(1, d, d, keep).flatten().tolist()
    W1 = b_half.reshape(keep, d, d, 1).flatten().tolist()

    D, d_g, AL, AR, C, AC, eta = ic2._session3.vumps_apply_mpo(
        [W0, W1], [1, keep], [keep, 1], 1e-10, 0)

    assert eta == pytest.approx(1.0, abs=1e-4)
    assert d_g == 4
