"""Regression coverage for the generalized-eigenvalue DMRG solver
H|psi>=lambda*A|psi> (A Hermitian positive definite): pyitensor's
dmrg_generalized() (src/dmrgpy/pyitensor/dmrg.py) and its ITensor v3
C++ port (Chain::gs_energy_generalized, mpscpp3/chain_session.h), and the
live Julia one (mpsjulialive/generalized.jl's get_gs_generalized, the same
algorithm against ITensorMPS.jl's own dmrg()/Sweeps/add()) -- see any of
those docstrings for the self-consistent Lagrange-multiplier algorithm.
All three are
exposed identically as Many_Body_Chain.gs_energy_generalized(), so every
accuracy test below is parametrized over itensor_version in ("python", 3,
"julia_live") and runs against all of them; the v3 and julia_live cases
are skipped automatically when the compiled extension resp. a Julia
toolchain isn't available (mirrors how the rest of this suite handles a
missing compiler -- see _helpers.py's own versions= kwarg for the same
idea applied to plain gs_energy()).

Same test problem/ground-truth convention as test_arpacktk_iram.py's
mode-2 (ARPACK generalized eigenproblem) tests, so all three solvers are
directly comparable -- see also
examples/groundstate/dmrg_generalized_benchmark for a head-to-head
wall-time/accuracy comparison across all three.
"""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain
from dmrgpy.multioperator import identity as mo_identity

from _helpers import julia_live_param, setup_backend

ITENSOR_VERSIONS = [
    "python",
    pytest.param(3, marks=pytest.mark.skipif(
        not cppext.available(3), reason="ITensor v3 extension not compiled")),
    julia_live_param(),
]
NO_V3 = [
    "python",
    julia_live_param(),
]


def _generalized_fermion_problem(n=4, seed=2):
    """A*x = lambda*M*x: A a Hermitian interacting fermion Hamiltonian,
    M = 1 + 0.5*sum(N_i) a Hermitian positive-definite weight operator
    (diagonal, eigenvalues in [1, 1+0.5n], never zero)."""
    rng = np.random.RandomState(seed)
    fc = fermionchain.Fermionic_Chain(n)
    a = 0
    for i in range(n - 1):
        a = a + rng.random() * (fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i])
    for i in range(n - 1):
        a = a + rng.random() * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    m = 1
    for i in range(n):
        m = m + 0.5 * fc.N[i]
    fc.set_hamiltonian(a)
    return fc, a, m


def _generalized_ground_truth(fc, a, m):
    Amat = fc.get_ED_obj().MO2matrix(a)
    Mmat = fc.get_ED_obj().MO2matrix(m)
    Amat = Amat.toarray() if hasattr(Amat, "toarray") else np.array(Amat)
    Mmat = Mmat.toarray() if hasattr(Mmat, "toarray") else np.array(Mmat)
    return np.sort(sla.eigh(Amat, Mmat, eigvals_only=True))


def _setup(fc, itensor_version, maxm=40, nsweeps=12, cutoff=1e-12):
    setup_backend(fc, itensor_version)
    fc.maxm = maxm
    fc.nsweeps = nsweeps
    fc.cutoff = cutoff
    return fc


@pytest.mark.parametrize("itensor_version", ITENSOR_VERSIONS)
def test_gs_energy_generalized_matches_ed(itensor_version):
    """The generalized-eigenvalue DMRG ground state must agree with
    scipy.linalg.eigh's generalized Hermitian-definite eigensolver (the
    same ground truth test_arpacktk_iram.py's mode-2 tests use)."""
    fc, a, m = _generalized_fermion_problem(n=4, seed=2)
    w = _generalized_ground_truth(fc, a, m)
    _setup(fc, itensor_version)
    lam = fc.gs_energy_generalized(m)
    assert abs(lam - w[0]) < 1e-6


@pytest.mark.parametrize("itensor_version", NO_V3)
def test_gs_energy_generalized_identity_matches_plain_dmrg(itensor_version):
    """A = identity must reduce the generalized problem exactly to the
    chain's own plain ground-state energy <H> (dmrg_generalized()'s own
    docstring: A=Id makes lambda the ordinary Rayleigh quotient, i.e.
    plain DMRG)."""
    fc_plain, a_plain, _ = _generalized_fermion_problem(n=4, seed=3)
    _setup(fc_plain, itensor_version)
    e_plain = fc_plain.gs_energy()

    fc_gen, a_gen, _ = _generalized_fermion_problem(n=4, seed=3)
    _setup(fc_gen, itensor_version)
    lam = fc_gen.gs_energy_generalized(mo_identity())
    assert abs(lam - e_plain) < 1e-6


@pytest.mark.parametrize("itensor_version", NO_V3)
def test_gs_energy_generalized_lam0_hint_does_not_change_result(itensor_version):
    """A caller-supplied starting lambda estimate (lam0) is only meant to
    speed up convergence, not change the converged answer -- a poor
    lam0 (0.0, far from the true eigenvalue) must still converge to the
    same lambda as the default (data-driven) starting guess."""
    fc, a, m = _generalized_fermion_problem(n=4, seed=2)
    w = _generalized_ground_truth(fc, a, m)
    _setup(fc, itensor_version, nsweeps=16)
    lam = fc.gs_energy_generalized(m, lam0=0.0)
    assert abs(lam - w[0]) < 1e-4


def test_gs_energy_generalized_lam0_complex_nan_is_treated_as_unset():
    """End-to-end regression test for the same finding, on the pyitensor
    backend: passing a complex-typed NaN as lam0 to the *Hermitian*
    solver (whose own Rayleigh quotient is real-valued, so a real caller
    would only ever pass a bare float) must still be treated as "unset"
    and converge normally, not silently corrupt the run with a NaN shift.
    itensor_version=3 only, not both: the C++ binding's own lam0
    parameter is statically typed as a real float (SupportsFloat), so a
    complex lam0 there is a TypeError at the pybind11 boundary -- a
    correct, structurally-enforced rejection, not the duck-typing gap
    this test targets on the pure-Python side."""
    fc, a, m = _generalized_fermion_problem(n=4, seed=2)
    w = _generalized_ground_truth(fc, a, m)
    _setup(fc, "python")
    lam = fc.gs_energy_generalized(m, lam0=complex(float('nan'), 0.0))
    assert abs(lam - w[0]) < 1e-4


def test_gs_energy_generalized_requires_supported_backend():
    """The generalized solver only exists on itensor_version 'python', 3
    and 'julia_live' so far (implemented in pyitensor first, later ported
    to v3 and to the live Julia session) -- mpscpp2 (itensor_version=2)
    has no such path, so this must fail loudly rather than silently doing
    the wrong thing there."""
    fc, a, m = _generalized_fermion_problem(n=4, seed=2)
    fc.setup_cpp(version=2)
    with pytest.raises(NotImplementedError):
        fc.gs_energy_generalized(m)


@pytest.mark.parametrize("itensor_version", [julia_live_param()])
def test_gs_energy_generalized_dispatches_non_hermitian_by_backend(itensor_version):
    """A non-Hermitian self.hamiltonian is no longer rejected outright --
    it dispatches to a dedicated non-Hermitian solver (nhdmrg.py's
    nhdmrg_generalized(), now implemented on both itensor_version="python"
    and 3 -- see tests/test_nhdmrg_generalized.py for its own correctness
    coverage). This only checks the dispatch itself succeeds on both
    backends, not the returned value's correctness. Uses a genuinely
    diagonalizable non-Hermitian H (hopping + h.c. + a staggered
    imaginary potential, same construction as test_nh_dmrg.py's
    nh_fermion_chain) rather than a single bare directional hopping term
    -- that simpler-looking construction is actually defective (no
    complete biorthogonal eigenbasis at all), which made
    nhdmrg_generalized() correctly raise its own <psi_L|A|psi_R>~0 guard
    rather than "not raise" as this test expects."""
    n = 4
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * (-1) ** i * 0.3 * fc.N[i]
    fc.set_hamiltonian(h)
    _setup(fc, itensor_version, nsweeps=4)  # dispatch check only, keep it cheap
    fc.gs_energy_generalized(mo_identity())  # must not raise


@pytest.mark.parametrize("n,sector", [(4, None), (5, 2)])
def test_gs_energy_generalized_on_ed(n, sector):
    """The dense solve gives the lambda and the state of DMRG, in the full
    space and in a conserved sector."""
    out = []
    for mode in ("DMRG", "ED"):
        fc, a, m = _generalized_fermion_problem(n=n, seed=2)
        _setup(fc, "python")
        if sector is not None:
            fc.set_conserved_sector(Nf=sector)
        lam = fc.gs_energy_generalized(m, mode=mode)
        assert fc.generalized_certificate["converged"]
        assert fc.lam_generalized == lam
        # the state of the chain is now the generalized eigenvector
        ha, am = fc.vev(a, mode=mode).real, fc.vev(m, mode=mode).real
        assert ha/am == pytest.approx(lam, abs=1e-6)
        out.append([lam, ha, am])
    assert out[0] == pytest.approx(out[1], abs=1e-5)
    # another number than the one of H alone, so the metric counts
    assert abs(out[1][0] - fc.gs_energy(mode="ED")) > 1e-2


@pytest.mark.skipif(not cppext.available(3),
                    reason="ITensor v3 extension not compiled")
def test_gs_energy_generalized_of_two_sites_on_v3():
    """v3's two-site dmrg() aborts the process below 3 sites, so the solve
    of a short chain goes to ED, as every other ground state does."""
    lams = []
    for version in (3, "python"):
        fc, a, m = _generalized_fermion_problem(n=2, seed=2)
        _setup(fc, version)
        lams.append(fc.gs_energy_generalized(m))
    assert lams[0] == pytest.approx(lams[1], abs=1e-6)


def test_gs_energy_generalized_refuses_a_singular_metric_on_ed():
    fc, a, m = _generalized_fermion_problem(n=4, seed=2)
    fc.mode = "ED"
    with pytest.raises(RuntimeError, match="not positive"):
        fc.gs_energy_generalized(fc.N[0])
