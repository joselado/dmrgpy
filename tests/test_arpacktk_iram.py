"""Regression coverage for algebra/arpacktk.py's Implicitly Restarted
Arnoldi Method (IRAM, ported from ARPACK), the default MPS Arnoldi
solver used by get_excited_states (non-Hermitian, n>=2) and by
degeneracy.py's eigenvalue_degeneracy. Before this file existed, none of
that code path had any pytest coverage at all -- a real crash/silent-
wrong-answer bug in mpsiram_shift_invert would have shipped silently
through run_tests.py staying green (found and fixed via manual stress
testing, see the PR history).
"""
import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain
from dmrgpy.algebra import arnolditk
from dmrgpy.algebra.arpacktk import mpsiram, mpsiram_shift_invert
from dmrgpy.algebra.arpacktk import mpsiram_generalized, generalized_excited_states


@pytest.fixture(autouse=True)
def _isolate_shared_global_state():
    """Two pieces of shared, module/process-global state this file must
    not leak or depend on:

    arnolditk.arnoldimode -- the module-level flag arpacktk.py's
    random_state()/toMPO() read to pick ED vs DMRG. Tests here set it to
    exercise both modes; without saving/restoring it, whatever the last
    test in this file left it set to would leak into every other test
    file that runs after it (this file has no control over execution
    order).

    numpy's global RNG -- edtk/edchain.py's State.random_state() (the ED
    IRAM start-vector generator) draws from np.random.random() directly,
    not a seeded local generator, so how many prior np.random calls
    happened anywhere earlier in the process (other tests, or even
    earlier iterations of the same IRAM run) affects the exact numerical
    trajectory and hence convergence precision -- confirmed directly: a
    recursive multi-state test passed in isolation but failed when run
    after other tests in this file consumed different amounts of the
    global stream. Seeding it fresh before every test makes each test's
    outcome depend only on its own random draws, not on execution order."""
    original = arnolditk.arnoldimode
    np.random.seed(12345)
    yield
    arnolditk.arnoldimode = original


def _heisenberg_chain(n=6, seed=1):
    rng = np.random.RandomState(seed)
    sc = spinchain.Spin_Chain(["S=1/2" for _ in range(n)])
    h = 0
    for i in range(n - 1):
        h = h + rng.random() * sc.Sx[i] * sc.Sx[i + 1]
        h = h + rng.random() * sc.Sy[i] * sc.Sy[i + 1]
        h = h + rng.random() * sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    return sc, h


def _staggered_fermion_chain(n=6, seed=4):
    """Interacting fermion chain with a staggered imaginary potential --
    non-Hermitian, complex spectrum, exact complex-conjugate degenerate
    ground state (used elsewhere in this repo, e.g.
    examples/non_hermitian/nhdmrg_VS_ED_VS_arnoldi)."""
    rng = np.random.RandomState(seed)
    fc = fermionchain.Fermionic_Chain(n)
    mh = np.zeros((n, n), dtype=complex)
    for i in range(n - 1):
        mh[i, i + 1] = 1.0
        mh[i + 1, i] = 1.0
    for i in range(n):
        mh[i, i] = 1j * (-1) ** i
    h = 0
    for i in range(n):
        for j in range(n):
            h = h + mh[i, j] * fc.Cdag[i] * fc.C[j]
    for i in range(n - 1):
        h = h + (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_hamiltonian(h)
    return fc, h


def test_mpsiram_simultaneous_multi_eigenvalue_ed():
    """A genuine nev=3 simultaneous block search (not one-at-a-time)."""
    sc, h = _heisenberg_chain(n=6, seed=1)
    arnolditk.arnoldimode = "ED"
    es_ed = np.sort(np.array(sc.get_excited(mode="ED", n=3)).real)
    es, wfs = mpsiram(sc, h, which="SR", nev=3, tol=1e-6)
    assert len(es) == 3
    for e_iram, e_ed in zip(sorted(es.real), es_ed):
        assert abs(e_iram - e_ed) < 1e-4


def test_mpsiram_non_hermitian_conjugate_pair_ed():
    fc, h = _staggered_fermion_chain(n=6, seed=4)
    arnolditk.arnoldimode = "ED"
    es_ed = np.array(sorted(fc.get_excited(mode="ED", n=6), key=lambda x: x.real))
    es, wfs = mpsiram(fc, h, which="SR", nev=1, tol=1e-6)
    assert abs(es[0].real - es_ed[0].real) < 1e-4
    assert min(abs(es[0] - x) for x in es_ed) < 1e-4


def test_mpsiram_shift_invert_finds_nearest_eigenvalue_ed():
    sc, h = _heisenberg_chain(n=6, seed=1)
    arnolditk.arnoldimode = "ED"
    es_ed = np.sort(np.array(sc.get_excited(mode="ED", n=6)).real)
    target = es_ed[2] + 0.01
    es, wfs = mpsiram_shift_invert(sc, h, e=target, nev=1, delta=1e-6, maxn=40)
    closest = es_ed[np.argmin(np.abs(es_ed - target))]
    assert abs(es[0].real - closest) < 1e-3


def test_excited_states_non_hermitian_default_matches_ed():
    """get_excited_states' non-Hermitian route (excited.py's
    excited_states_non_hermitian, IRAM by default) must agree with ED."""
    fc, h = _staggered_fermion_chain(n=6, seed=4)
    es_ed = np.array(sorted(fc.get_excited(mode="ED", n=3), key=lambda x: x.real))
    es, wfs = fc.get_excited_states(n=3, purify=False)
    es_sorted = np.array(sorted(es, key=lambda x: x.real))
    for e_iram, e_ed in zip(es_sorted, es_ed):
        assert abs(e_iram.real - e_ed.real) < 1e-3


def test_eigenvalue_degeneracy_non_degenerate_target_ed():
    """degeneracy.py's eigenvalue_degeneracy (shift-invert IRAM, called
    recursively with deflation) targeted at a genuinely non-degenerate
    eigenvalue must report a degeneracy close to 1.

    Note: this deliberately avoids this model's own exact
    complex-conjugate ground-state pair as a target -- right
    eigenvectors of a non-Hermitian H need not be mutually orthogonal
    under the plain Hermitian inner product (confirmed directly here,
    |<v1|v2>| ~= 0.40 for that pair), so the .dot()-based deflation this
    routine relies on (identical to arnolditk's own wfskip mechanism) is
    only a heuristic, not a rigorous one, for resolving non-orthogonal
    degenerate clusters -- a pre-existing characteristic of the
    deflation approach itself, not specific to this solver."""
    from dmrgpy.degeneracy import eigenvalue_degeneracy
    fc, h = _staggered_fermion_chain(n=4, seed=3)
    arnolditk.arnoldimode = "ED"
    es_ed = np.array(sorted(fc.get_excited(mode="ED", n=6), key=lambda x: x.real))
    # the "-0.25" level in this model is an isolated, non-degenerate
    # eigenvalue (confirmed via the ED spectrum)
    target = es_ed[np.argmin(np.abs(es_ed.real - (-0.25)))].real
    deg = eigenvalue_degeneracy(fc, h, target, n=1, delta=5e-2)
    assert 0.8 < deg < 1.5


@pytest.mark.parametrize("itensor_version", ["python"])
def test_mpsiram_dmrg_mode_matches_ed(itensor_version):
    """Real MPS/MPO (pyitensor backend, no compiled extension needed)
    ground state via IRAM must agree with ED."""
    sc, h = _heisenberg_chain(n=4, seed=1)
    sc.setup_python()
    arnolditk.arnoldimode = "DMRG"
    es_ed = np.sort(np.array(sc.get_excited(mode="ED", n=1)).real)
    es, wfs = mpsiram(sc, h, which="SR", nev=1, tol=1e-6)
    assert abs(es[0].real - es_ed[0]) < 1e-4


def _generalized_fermion_problem(n=5, seed=2):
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
    import scipy.linalg as sla
    Amat = fc.get_ED_obj().MO2matrix(a)
    Mmat = fc.get_ED_obj().MO2matrix(m)
    Amat = Amat.toarray() if hasattr(Amat, "toarray") else np.array(Amat)
    Mmat = Mmat.toarray() if hasattr(Mmat, "toarray") else np.array(Mmat)
    return np.sort(sla.eigh(Amat, Mmat, eigvals_only=True))


def test_mpsiram_generalized_simultaneous_multi_eigenvalue_ed():
    fc, a, m = _generalized_fermion_problem(n=5, seed=2)
    arnolditk.arnoldimode = "ED"
    w = _generalized_ground_truth(fc, a, m)
    es, wfs = mpsiram_generalized(fc, a, m, which="SR", nev=3, tol=1e-6)
    for e_iram, e_true in zip(sorted(es.real), w[:3]):
        assert abs(e_iram - e_true) < 1e-4


def test_generalized_excited_states_recursive_ed():
    fc, a, m = _generalized_fermion_problem(n=5, seed=2)
    arnolditk.arnoldimode = "ED"
    w = _generalized_ground_truth(fc, a, m)
    es, wfs = generalized_excited_states(fc, a, m, nwf=3, which="SR",
            recursive=True, tol=1e-6)
    for e_iram, e_true in zip(sorted(es.real), w[:3]):
        assert abs(e_iram - e_true) < 1e-4


@pytest.mark.parametrize("itensor_version", ["python"])
def test_mpsiram_generalized_dmrg_mode_matches_ed(itensor_version):
    """Real MPS/MPO (pyitensor backend) mode-2 ground state must agree
    with the generalized-eigenvalue ED ground truth."""
    fc, a, m = _generalized_fermion_problem(n=4, seed=2)
    w = _generalized_ground_truth(fc, a, m)
    fc.setup_python()
    arnolditk.arnoldimode = "DMRG"
    es, wfs = mpsiram_generalized(fc, a, m, which="SR", nev=1, tol=1e-6)
    assert abs(es[0].real - w[0]) < 1e-4


@pytest.mark.parametrize("name", ["eig", "eigh"])
@pytest.mark.parametrize("real", [True, False])
def test_small_eigenproblem_after_a_failed_iteration(monkeypatch, name, real):
    """LAPACK does not converge once: the pairs of the second try have the
    accuracy of the first one, also next to a defective matrix, and a real
    matrix keeps its conjugate pairs. NaN is refused by name."""
    from dmrgpy.algebra import smalleig
    rng = np.random.default_rng(3)
    A = rng.normal(size=(8, 8))
    if not real: A = A + 1j*rng.normal(size=(8, 8))
    if name == "eigh": A = A + A.conj().T
    else: A[:, 0], A[0, 1] = 0., 1.; A[0, 0] = A[1, 1] = 0.3; A[2:, 1] = 0.
    f, calls = getattr(np.linalg, name), []
    ref = f(A)[0]
    def fails_once(B):
        calls.append(1)
        if len(calls) == 1:
            raise np.linalg.LinAlgError("Eigenvalues did not converge")
        return f(B)
    monkeypatch.setattr(np.linalg, name, fails_once)
    w, V = getattr(smalleig, name)(A)
    assert len(calls) == 2
    assert np.linalg.norm(A@V - V*w) < 1e-13*np.linalg.norm(A)
    # the double level of a defective matrix moves by sqrt(eps)
    assert all(np.min(np.abs(ref - x)) < 1e-6 for x in w)
    if real: assert np.array_equal(np.sort_complex(w), np.sort_complex(w.conj()))
    A[2, 2] = np.nan
    with pytest.raises(np.linalg.LinAlgError, match="NaN"):
        getattr(smalleig, name)(A)
