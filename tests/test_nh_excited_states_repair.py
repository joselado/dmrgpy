"""The Arnoldi route behind get_excited_states(n>1) for a non-Hermitian H,
after Phase 1 of docs/nh_eigensolver_plan.md: one search for n+6 levels,
H diagonalized in the span of the states found, the chain's sweep
parameters sent to the session, the residuals measured and a warning for
every state above the tolerance.

Two chains, as in the plan: the PT-symmetric XX chain, whose four lowest
levels share one real part and two of them are degenerate, and the
non-reciprocal fermion chain with H^T != H, whose lowest levels are a
complex pair followed by six levels within 0.031 in real part.
"""
import warnings

import numpy as np
import pytest
import scipy.linalg as dlg

from dmrgpy import spinchain, fermionchain, cppext
from dmrgpy.algebra import arnolditk, arpacktk, algebra
from _helpers import setup_backend, julia_live_param

SESSION_VERSIONS = [
    pytest.param(2, marks=pytest.mark.skipif(
        not cppext.available(2),
        reason="requires the compiled mpscpp2 (ITensor v2) extension")),
    pytest.param(3, marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
    pytest.param("python", id="python"),
]


@pytest.fixture(autouse=True)
def _restore_arnoldimode():
    original = arnolditk.arnoldimode
    yield
    arnolditk.arnoldimode = original


def pt_chain(n, version=None, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    if version is not None: setup_backend(sc, version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    for i in range(n):
        h = h + 1j * g * (-1)**i * sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc, h


def nonreciprocal_chain(n, version=None, tr=1.0, tl=0.6, gamma=0.7):
    fc = fermionchain.Fermionic_Chain(n)
    if version is not None: setup_backend(fc, version)
    h = 0
    for i in range(n - 1):
        h = h + tr * fc.Cdag[i] * fc.C[i + 1] + tl * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * gamma * (-1)**i * fc.N[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_hamiltonian(h)
    return fc, h


def dense(ch, h):
    m = ch.get_ED_obj().MO2matrix(h)
    return m.toarray() if hasattr(m, "toarray") else np.array(m)


def lowest(hm, n):
    w = dlg.eigvals(hm)
    return w[algebra.eigen_order(w)][:n]


def matched(es, ref, tol):
    """How many of es pair with a distinct member of ref within tol,
    degenerate copies counted."""
    left, count = list(ref), 0
    for e in es:
        d = [abs(e - x) for x in left]
        if d and min(d) < tol:
            left.pop(int(np.argmin(d)))
            count += 1
    return count


def vectors(wfs):
    return np.array([w.v / np.linalg.norm(w.v) for w in wfs]).T


@pytest.mark.parametrize("seed,make", [(1, nonreciprocal_chain), (0, pt_chain)],
                         ids=["1-nonreciprocal_chain", "0-pt_chain"])
def test_default_finds_the_four_lowest_levels_on_ed_vectors(make, seed):
    """The ED half of the gate of Phase 1: every returned state an
    eigenvector to 1e-6, the four lowest levels as a set, rank four. The
    recursive search of before returned two of four levels on the
    non-reciprocal chain, and Schur vectors with a residual of 0.3 to 0.6
    on both."""
    ch, h = make(10)
    hm = dense(ch, h)
    arnolditk.arnoldimode = "ED"
    np.random.seed(seed)
    es, wfs = ch.get_excited_states(n=4)
    X = vectors(wfs)
    for k in range(4):
        assert np.linalg.norm(hm @ X[:, k] - es[k] * X[:, k]) < 1e-6
    assert matched(es, lowest(hm, 4), 1e-6) == 4
    assert np.sum(np.linalg.svd(X, compute_uv=False) > 1e-6) == 4
    assert np.all(ch.excited_residuals < 1e-6)


def test_recursive_search_returns_eigenvectors_not_schur_vectors():
    """recursive=True with the diagonalization in the span: on the PT
    chain the second state had a residual of 0.28 for an eigenvalue right
    to 3e-9, since a deflated search returns the Schur vectors."""
    ch, h = pt_chain(10)
    hm = dense(ch, h)
    arnolditk.arnoldimode = "ED"
    np.random.seed(0)
    es, wfs = ch.get_excited_states(n=4, recursive=True)
    X = vectors(wfs)
    for k in range(4):
        assert np.linalg.norm(hm @ X[:, k] - es[k] * X[:, k]) < 1e-6
    # eigenvectors of a non-normal H are not orthogonal, Schur vectors are
    assert np.max(np.abs(np.triu(X.conj().T @ X, 1))) > 0.1


def test_search_as_large_as_the_space_does_not_hang():
    """A 4-site chain has 16 states: ncv=40 is capped at 16. Its Krylov
    space closes at 12, one direction per distinct level, and the search
    restarts from a random vector; the Arnoldi extension wrote 1 in place
    of 0 on the subdiagonal there, and two states had residuals of 7e-5
    and 6e-3. A search that exhausts the space raises in random_state
    rather than looping, and a request the space cannot hold raises
    ValueError."""
    ch, h = nonreciprocal_chain(4)
    hm = dense(ch, h)
    arnolditk.arnoldimode = "ED"
    np.random.seed(0)
    es, wfs = ch.get_excited_states(n=4)
    assert matched(es, lowest(hm, 4), 1e-10) == 4
    assert np.all(ch.excited_residuals < 1e-10)
    with pytest.raises(RuntimeError, match="random starts"):
        arnolditk.random_state(ch, orthogonal=[
            _basis_state(ch, k) for k in range(16)])
    with pytest.raises(ValueError, match="mode=.ED"):
        ch.get_excited_states(n=15)


def test_closed_krylov_space_then_implicit_restarts():
    """The 4-site chain with ncv=14: the Krylov space of one start closes
    at 12, the search restarts from a random vector with 0 on the
    subdiagonal, and then restarts implicitly, since 14 < 16."""
    ch, h = nonreciprocal_chain(4)
    hm = dense(ch, h)
    arnolditk.arnoldimode = "ED"
    np.random.seed(0)
    es, wfs = ch.get_excited_states(n=4, ncv=14)
    assert matched(es, lowest(hm, 4), 1e-8) == 4
    assert np.all(ch.excited_residuals < 1e-8)


def test_highly_degenerate_level_is_found_several_times():
    """A ferromagnet with a complex coupling on 6 sites, lowest level
    7-fold, ED vectors. One Arnoldi search holds one copy of a level and
    rounding brings the others in, so how many come is not fixed, but every
    state returned is an eigenstate. With a kept space that grew from one
    restart to the next the search ended with two copies and higher levels
    in place of the others."""
    sc = spinchain.Spin_Chain(["S=1/2"] * 6)
    h = 0
    for i in range(5):
        ss = sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
        h = h + (-1 + 0.5j) * ss - 0.5j * 0.25
    sc.set_hamiltonian(h)
    arnolditk.arnoldimode = "ED"
    for seed in range(3):
        np.random.seed(seed)
        es, _ = sc.get_excited_states(n=8, ncv=30)
        assert np.max(sc.excited_residuals) < 1e-6
        assert np.sum(np.abs(es + 1.25) < 1e-6) >= 3


def _basis_state(ch, k):
    w = ch.get_ED_obj().random_state()
    v = np.zeros_like(w.v)
    v[k] = 1.0
    w.v = v
    return w


def test_session_gets_the_bond_dimension_raised_after_a_first_call(monkeypatch):
    """Nothing on this route sent the chain's maxm to the session: with
    is_hermitian() answered from its cache, a maxm raised afterwards left
    the session at its old value. Read at the entry of the search, since
    the residual measured after it sends maxm on its own; the search
    itself does not run, the spy stops the call once it has read the
    session."""
    ch, h = pt_chain(6, "python")
    ch.is_hermitian(h)
    ch.maxm = 37
    seen = []
    def spy(self, *args, **kwargs):
        seen.append(self._session.maxm)
        raise RuntimeError("stop here")
    monkeypatch.setattr(arpacktk, "excited_states", spy)
    with pytest.raises(RuntimeError, match="stop here"):
        ch.get_excited_states(n=2)
    assert seen == [37]


def _session_case(first, version, label=None):
    """(first, version) with the skip mark of SESSION_VERSIONS and the id
    "first-version"."""
    v = {2: SESSION_VERSIONS[0], 3: SESSION_VERSIONS[1],
         "python": SESSION_VERSIONS[2]}[version]
    name = label if label is not None else str(first)
    return pytest.param(first, version, id="%s-%s" % (name, version),
                        marks=v.marks)


@pytest.mark.parametrize("seed,version", [
    _session_case(0, "python"), _session_case(0, 3), _session_case(1, "python"),
    _session_case(0, 2), _session_case(1, 2), _session_case(2, 2)])
def test_tied_level_cut_on_mps_keeps_the_ed_order(seed, version):
    """The four lowest levels of the PT chain share one real part. On MPS
    their energies carry an error of 1e-9 and more, far above eigen_order's
    1e-10 of |E|, so n=2 kept a pair set by noise; with the Ritz tie
    window it keeps the pair ED keeps, smallest imaginary part first."""
    ch, h = pt_chain(6, version)
    ref = ch.get_excited(mode="ED", n=2)
    ch.maxm = 64
    np.random.seed(seed)
    es = ch.get_excited(n=2)
    assert np.allclose(es, ref, atol=1e-6)


@pytest.mark.parametrize("make,version", [
    _session_case(nonreciprocal_chain, 3, "nonreciprocal_chain"),
    _session_case(pt_chain, "python", "pt_chain"),
    _session_case(pt_chain, 2, "pt_chain"),
    _session_case(nonreciprocal_chain, 2, "nonreciprocal_chain")])
def test_default_on_mps_without_truncation(make, version):
    """The MPS half, at 6 sites where maxm=64 truncates nothing, on every
    session backend: v3 and "python" take the exact sum, v2 the generic +
    and the residual by its apply and sum. The residual of every state
    below 1e-4 and the four lowest levels. At 10 sites on "python" and
    three seeds the residuals were 4e-6 to 1.5e-5
    (docs/nh_eigensolver_plan/checks_phase1_public.out)."""
    ch, h = make(6, version)
    hm = dense(ch, h)
    ch.maxm = 64
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        es, wfs = ch.get_excited_states(n=4)
    assert matched(es, lowest(hm, 4), 1e-4) == 4
    assert np.all(ch.excited_residuals < 1e-4)


@pytest.mark.parametrize("nsites,version", [
    pytest.param(6, 3, id="6-3"), pytest.param(8, "python", id="8-python"),
    pytest.param(6, "julia_live", id="6-julia_live",
                 marks=julia_live_param().marks),
    pytest.param(8, "julia_live", id="8-julia_live",
                 marks=julia_live_param().marks)])
def test_conserved_sector(version, nsites):
    """The PT chain at Sz=0, whose lowest pair is tied in real part with
    levels of Sz=+-1. On "python", whose dense SVDs leak into the other
    sectors, the search returned a level of Sz=+-1 until the
    diagonalization in the span kept only the directions of the sector.
    On v3 the 20 states
    of the sector at 6 sites are fewer than ncv=40, and the search raised
    until ncv was capped by the sector's dimension."""
    if version == 3 and not cppext.available(3):
        pytest.skip("requires the compiled mpscpp3 (ITensor v3) extension")
    ed, h = pt_chain(nsites)
    ed.set_conserved_sector(Sz=0)
    ref = ed.get_excited(mode="ED", n=2)
    ch, h = pt_chain(nsites, version)
    ch.set_conserved_sector(Sz=0)
    ch.maxm = 64
    np.random.seed(0)
    es = ch.get_excited(n=2)
    assert np.allclose(es, ref, atol=1e-6)
    # julia_live starts from a random MPS np.random does not seed, and its
    # residuals reach 1.4e-6: the library's tolerance on MPS is 3e-5
    bound = 3e-5 if version == "julia_live" else 1e-6
    assert np.all(ch.excited_residuals < bound)


def test_truncated_state_is_reported():
    """Under truncation the search stops on a Ritz bound of 1e-8 for a
    state with a residual of 0.1 (maxm=20, 10 sites): the measured
    residual is what the warning reads."""
    ch, h = pt_chain(8, "python")
    ch.maxm = 4
    np.random.seed(0)
    with pytest.warns(RuntimeWarning, match="maxm=4"):
        ch.get_excited_states(n=2)
    assert np.max(ch.excited_residuals) > 1e-3


def _galerkin(hm, X, es, mm=None):
    """max_k ||X^dag (H x_k - e_k M x_k)||: each returned pair is an
    eigenpair of H projected on the span of the returned states, which is
    what the diagonalization in the span guarantees whether or not the
    searches behind it converged."""
    if mm is None: mm = np.eye(len(hm))
    return max(np.linalg.norm(X.conj().T @ (hm @ X[:, k] - es[k] * (mm @ X[:, k])))
               for k in range(X.shape[1]))


def test_shift_invert_states_diagonalize_h_in_their_span():
    """shift_invert_excited_states deflates one state at a time too, and
    gets the same diagonalization in the span, ordered by the distance to
    the target. On this chain the two searches for the degenerate level
    converge, residual 1e-15 with and without the step, and the third
    stops at 9e-3 with and without it: a deflated search of this route can
    stop unconverged, which the step does not repair (a lead of
    docs/nh_eigensolver_plan.md)."""
    ch, h = pt_chain(6)
    hm = dense(ch, h)
    arnolditk.arnoldimode = "ED"
    np.random.seed(0)
    target = lowest(hm, 1)[0].real
    es, wfs = arpacktk.shift_invert_excited_states(ch, h, e=target, nwf=3,
            delta=1e-8, maxn=200)
    X = vectors(wfs)
    assert _galerkin(hm, X, es) < 1e-10
    assert np.all(np.diff(np.abs(es - target)) >= -1e-8)
    for k in range(2):
        assert np.linalg.norm(hm @ X[:, k] - es[k] * X[:, k]) < 1e-8
        assert abs(es[k] - target) < 1e-8


def _generalized_problem():
    fc = fermionchain.Fermionic_Chain(5)
    a = 0
    for i in range(4):
        a = a + fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.Cdag[i + 1] * fc.C[i]
    for i in range(5):
        a = a + 0.7j * (-1)**i * fc.N[i]
    m = 1
    for i in range(5):
        m = m + 0.5 * fc.N[i]
    fc.set_hamiltonian(a)
    return fc, a, m


@pytest.mark.parametrize("recursive", [False])
def test_generalized_states_diagonalize_a_in_their_span(recursive):
    """generalized_excited_states for a non-Hermitian A: the states
    diagonalized with the measured M, A y = lambda M y in their span. One
    search for three levels converges, residual 1e-14; the recursive one
    stops at 2e-2 already for its first state, with or without the step
    (the same lead as the shift-invert route)."""
    fc, a, m = _generalized_problem()
    am, mm = dense(fc, a), dense(fc, m)
    arnolditk.arnoldimode = "ED"
    np.random.seed(0)
    es, wfs = arpacktk.generalized_excited_states(fc, a, m, nwf=3,
            recursive=recursive, tol=1e-10, delta=1e-10, maxn=200)
    X = vectors(wfs)
    assert _galerkin(am, X, es, mm) < 1e-10
    if not recursive:
        w = dlg.eigvals(am, mm)
        for k in range(3):
            assert np.linalg.norm(am @ X[:, k] - es[k] * (mm @ X[:, k])) < 1e-8
        assert matched(es, w[algebra.eigen_order(w)][:3], 1e-8) == 3


@pytest.mark.parametrize("version", [julia_live_param()])
def test_default_on_julia_live(version):
    """The route runs on julia_live MPS, with the generic sums and
    mps_residual_norm."""
    ch, h = nonreciprocal_chain(6, version)
    hm = dense(ch, h)
    ch.maxm = 64
    np.random.seed(0)
    es, wfs = ch.get_excited_states(n=3)
    # a random Julia start, not seeded by np.random: the bound is the
    # library's tolerance on MPS, 3e-5, and not a match at 1e-6
    assert matched(es, lowest(hm, 3), 1e-5) == 3
    assert np.all(ch.excited_residuals < 1e-4)


def test_degeneracy_sends_the_bond_dimension(monkeypatch):
    """eigenvalue_degeneracy, the other public entry of the Arnoldi
    modules, sends the chain's maxm to the session too."""
    from dmrgpy.degeneracy import eigenvalue_degeneracy
    ch, h = pt_chain(4, "python")
    ch.is_hermitian(h)
    ch.maxm = 23
    seen = []
    search = arpacktk.shift_invert_excited_states
    def spy(self, *args, **kwargs):
        seen.append(self._session.maxm)
        raise RuntimeError("stop here")
    monkeypatch.setattr(arpacktk, "shift_invert_excited_states", spy)
    with pytest.raises(RuntimeError, match="stop here"):
        eigenvalue_degeneracy(ch, h, -1.0)
    assert seen == [23]


def test_constraint_keeps_only_the_sector():
    """arpacktk.rayleigh_ritz with the charge constraint, on ED vectors:
    in the span of an eigenvector of Nf=2 and one of Nf=3, lower in
    energy, with Nf=2 asked for, only the first comes back."""
    fc, h = nonreciprocal_chain(6)
    hm = dense(fc, h)
    arnolditk.arnoldimode = "ED"
    nm = dense(fc, sum(fc.N))
    w, v = np.linalg.eig(hm)
    nf = np.real(np.einsum("ik,ij,jk->k", v.conj(), nm, v)
                 / np.einsum("ik,ik->k", v.conj(), v))
    k2 = [k for k in np.argsort(w.real) if abs(nf[k] - 2) < 1e-8][0]
    k3 = [k for k in np.argsort(w.real) if abs(nf[k] - 3) < 1e-8][0]
    assert w[k3].real < w[k2].real
    states = []
    for k in (k2, k3):
        x = fc.get_ED_obj().random_state()
        x.v = v[:, k].copy()
        states.append(x)
    q = sum(fc.N) - 2
    es, wfs = arpacktk.rayleigh_ritz(fc, h, states, constraint=q * q)
    assert len(es) == 1
    assert abs(es[0] - w[k2]) < 1e-10
    es, wfs = arpacktk.rayleigh_ritz(fc, h, states)
    assert len(es) == 2 and abs(es[0] - w[k3]) < 1e-10


@pytest.mark.parametrize("nsites", [6, 8])
def test_python_sector_above_lower_sectors_is_refused_or_right(nsites):
    """Nf=2 on the non-reciprocal chain of 6 sites (8 in the full suite),
    whose lowest levels lie in other sectors: on "python" the search
    returned a level of Nf=3; now
    it returns the sector's levels or raises when the span holds fewer
    than n of them (the constraint itself is pinned by
    test_constraint_keeps_only_the_sector). v3 gives the sector's
    levels."""
    def chain(version):
        fc, h = nonreciprocal_chain(nsites, version)
        fc.set_conserved_sector(Nf=2)
        fc.maxm = 64
        return fc, h
    ed, _ = nonreciprocal_chain(nsites)
    ed.set_conserved_sector(Nf=2)
    ref = ed.get_excited(mode="ED", n=2)

    def same(es):
        # the second level is a complex pair, tied in Re up to the noise
        return (np.allclose(np.real(es), ref.real, atol=1e-6)
                and np.allclose(np.abs(np.imag(es)), np.abs(ref.imag),
                                atol=1e-6))
    np.random.seed(0)
    ch, h = chain("python")
    try:
        es = ch.get_excited(n=2)
    except RuntimeError as err:
        assert "states of the sector" in str(err)
    else:
        assert same(es)
    if cppext.available(3):
        ch, h = chain(3)
        assert same(ch.get_excited(n=2))


@pytest.mark.parametrize("version", [
    pytest.param(3, marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
    "python"])
def test_states_at_a_bond_dimension_that_truncates_the_krylov_space(version):
    """The Krylov vectors need more bonds than the levels: at maxm=20 of 32
    the search alone was 1e-3 off, and the resolvent steps at the end bring
    the levels to the accuracy that maxm allows."""
    n = 10
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    setup_backend(sc, version)
    sc.set_hamiltonian(sum(a[i] * a[i + 1] for a in (sc.Sx, sc.Sy, sc.Sz)
                           for i in range(n - 1)) + 0.3j * sc.Sz[0])
    sc.maxm = 20
    np.random.seed(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        es, wfs = sc.get_excited_states(n=4)
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import eigs
    h = csc_matrix(sc.get_ED_obj().get_hamiltonian())
    ref = eigs(h, k=10, sigma=-4.0)[0]
    ref = ref[np.argsort(np.round(ref.real, 8))][:4]
    for e in ref:
        assert np.min(np.abs(es - e)) < 1e-6
    assert np.max(sc.excited_residuals) < 1e-3


def test_no_level_is_skipped_at_a_small_bond_dimension():
    """Random complex couplings on 6 sites at maxm=4 of 8: the search alone
    has residuals of 5e-2, and the four lowest states of it, each brought to
    its level, skipped one of the four lowest levels (this draw, and 5 of 11).
    The other states of the search, and the states on the way, hold it."""
    n, rng = 6, np.random.default_rng(2)
    sc = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version="python")
    ops, h = (sc.Sx, sc.Sy, sc.Sz), 0
    for i in range(n - 1):
        for a in ops:
            for b in ops:
                h = h + 0.35 * (rng.normal() + 1j * rng.normal()) * a[i] * b[i + 1]
    for i in range(n):
        h = h + (rng.normal() * sc.Sz[i] + 0.5 * rng.normal() * sc.Sx[i]
                 + 0.5j * rng.normal() * sc.Sz[i])
    sc.set_hamiltonian(h)
    sc.maxm = 4
    ev = np.linalg.eigvals(dense(sc, h))
    ev = ev[np.argsort(ev.real)]
    np.random.seed(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        es, _ = sc.get_excited_states(n=4)
    assert matched(es, ev[:4], 3e-3) == 4
