"""Regressions for the hole hunt of 2026-12-10 (review of addBasis): the
global subspace expansion near an eigenstate.

The expansion (v3's Chain::global_subspace_expand, "python"'s
pyitensor/gse.py) takes its new directions from the eigenvectors of the
Krylov companions' density matrix, projected onto the complement of the
state's own basis. The truncation was relative to the trace of the
PROJECTED matrix. Near an eigenstate that matrix is rounding noise, its
eigenvectors mix the old basis into the new block, and they were kept:
A A^dagger came out 0.3 to 0.6 off the identity, the bonds grew past any
physical rank (24 at the first bond of a spin-1/2 chain), and the state
changed by up to 1-F = 0.14. Through `tevol_method="TDVP_GSE"` at the
default cutoff a 6-site spin-1 ground state evolved under its own H was
3e-2 to 1e-1 off ED in 4 of 8 runs on v3 and 1.9e-2 in 1 of 8 on
"python"; the 8-site spin-1/2 chain was 1e-6 to 2e-4 off in all of them.

Now no eigenvalue at or below a noise floor relative to the norm of the
unprojected matrix is kept, the new block is projected out of the old
basis twice, and the expansion checks 1-F and the isometries of its
answer, returning the input with an ExpansionWarning if either fails.
The cutoff stays relative to the projected matrix, so the genuine
directions of a converged ground state are kept and its edge bonds can
grow past the left space, exactly."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain
from dmrgpy.pyitensor import gse
from dmrgpy.timedependent import evolve_and_measure


V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not built"))
BACKENDS = ["python", V3]


def _case(*first, backend):
    """One case of a stacked parametrization, its id the values joined by -
    as pytest writes them, the backend last"""
    marks = V3.marks if backend == 3 else ()
    return pytest.param(*first, backend, marks=marks,
                        id="-".join(str(v) for v in first + (backend,)))


def ham(sc, hx=0.3):
    n = len(sc.Sx)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + hx*sc.Sx[i] + 0.1*(i+1)*sc.Sz[i]
    return h


def ground_state(backend, d, n, maxm=64):
    sc = spinchain.Spin_Chain([d]*n, itensor_version=backend)
    sc.set_hamiltonian(ham(sc))
    sc.maxm = maxm
    sc.nsweeps = 20
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = sc.get_gs().cpp_handle
    s = sc._session
    return sc, s, st, s.build_operator(sc.hamiltonian.to_terms())


def infidelity(s, a, b):
    F = abs(s.overlap(a, b))/np.sqrt(abs(s.overlap(a, a)*s.overlap(b, b)))
    return max(0.0, 1.0 - F)


def isometry_error(s, psi):
    # the expansion leaves the centre at site 1, so sites 2..N are
    # right-orthonormal: sum_{s,r} A[l,s,r] conj(A[l',s,r]) = delta
    errs = []
    for A in s.mps_site_arrays(psi)[1:]:
        M = A.reshape(A.shape[0], -1)
        errs.append(np.abs(M @ M.conj().T - np.eye(M.shape[0])).max())
    return max(errs)


def bonds(s, psi):
    return [A.shape[2] for A in s.mps_site_arrays(psi)][:-1]


def expand(s, H, st, order, cutoff):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = s.global_subspace_expand(H, st, order, cutoff)
    refused = [x for x in w if issubclass(x.category, gse.ExpansionWarning)]
    if hasattr(s, "take_gse_rejections"):
        refused += [None]*s.take_gse_rejections()
    return out, len(refused)


@pytest.mark.parametrize("d,n,backend", [
    _case(3, 6, backend=3), _case(2, 8, backend="python")])
def test_one_expansion_of_a_ground_state_is_exact(backend, d, n):
    # before: 1-F up to 0.12 (spin 1/2) and 0.1 (spin 1), A A^dagger up to
    # 0.6 off the identity, bonds [24, 24, 20, 14, ...] from [2, 4, 8, 14, ...]
    sc, s, st, H = ground_state(backend, d, n)
    for order in (2, 3):
        for cutoff in (1e-14, 1e-12, 1e-10, 1e-8):
            out, refused = expand(s, H, st, order, cutoff)
            assert refused == 0   # the construction is exact, not the fallback
            assert infidelity(s, st, out) <= 1e-12
            assert isometry_error(s, out) <= 1e-12
            for b, chi in enumerate(bonds(s, out), start=1):
                # the Krylov space of `order` vectors holds no more; growth
                # past d**b at the edge is exact and redundant
                assert chi <= min(order*d**b, d**(n-b))


@pytest.mark.parametrize("backend", [V3])
def test_expansion_of_a_truncated_ground_state_is_exact(backend):
    # maxm below the exact rank: before, 1-F = 7e-2 on v3 at 1e-14 with the
    # bonds unchanged, and 4.5e-2 on "python" at 1e-12
    sc, s, st, H = ground_state(backend, 2, 8, maxm=6)
    for order in (2, 3):
        for cutoff in (1e-14, 1e-12, 1e-8):
            out, refused = expand(s, H, st, order, cutoff)
            assert refused == 0
            assert infidelity(s, st, out) <= 1e-12
            assert isometry_error(s, out) <= 1e-12


def _tdvp_gse_errors(backend, d, n, nrep, quench=None, cutoff=None):
    nt, dt = 30, 0.05
    ed = spinchain.Spin_Chain([d]*n, itensor_version=backend)
    ed.set_hamiltonian(ham(ed))
    O = ed.Sz[0] + ed.Sx[n-1] + ed.Sz[n//2]
    h = None if quench is None else ham(ed, quench)
    ref = np.array(evolve_and_measure(ed, mode="ED", operator=O, h=h,
                                      nt=nt, dt=dt)[1])
    errs = []
    for _ in range(nrep):
        sc = spinchain.Spin_Chain([d]*n, itensor_version=backend)
        sc.set_hamiltonian(ham(sc))
        sc.tevol_method = "TDVP_GSE"
        if cutoff is not None:
            sc.tdvp_gse_cutoff = cutoff
        O = sc.Sz[0] + sc.Sx[n-1] + sc.Sz[n//2]
        h = None if quench is None else ham(sc, quench)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            v = np.array(evolve_and_measure(sc, mode="DMRG", operator=O, h=h,
                                            nt=nt, dt=dt)[1])
        errs.append(np.abs(v - ref).max())
    return errs


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("d,n", [(3, 6)])
def test_tdvp_gse_at_the_defaults_agrees_with_ed(backend, d, n):
    # the ground state evolved under its own H, from several random starts;
    # before: spin 1 was 3e-2 to 1e-1 off in 4 of 8 runs on v3 (1.9e-2 in
    # 1 of 8 on "python"), spin 1/2 1e-6 to 2e-4 off in every run. Plain
    # TDVP is 2e-10 off
    errs = _tdvp_gse_errors(backend, d, n, nrep=4)
    assert max(errs) < 1e-8, errs


@pytest.mark.parametrize("backend", [V3])
def test_tdvp_gse_weak_quench_at_a_small_cutoff(backend):
    # hx 0.3 -> 0.301 from the ground state, tdvp_gse_cutoff=1e-12: before,
    # 0.03 to 0.27 off ED on both backends
    errs = _tdvp_gse_errors(backend, 3, 6, nrep=2, quench=0.301, cutoff=1e-12)
    assert max(errs) < 1e-8, errs


def _spin_ops(spin):
    S = (spin - 1)/2
    m = np.arange(S, -S - 1, -1)
    sp = np.diag(np.sqrt(S*(S + 1) - m[1:]*(m[1:] + 1)), 1)
    return 0.5*(sp + sp.T), -0.5j*(sp - sp.T), np.diag(m)


def _site(o, i, n):
    out = np.array([[1.0]])
    for k in range(n):
        out = np.kron(out, o if k == i else np.eye(len(o)))
    return out


@pytest.mark.parametrize("eps,spin,n,backend", [
    _case(1e-4, 3, 5, backend=3), _case(1e-4, 2, 6, backend="python")])
def test_metts_expansion_on_a_polarized_start(backend, spin, n, eps):
    # A collapse in the Sx basis gives the state polarized along x, an
    # eigenstate of a Heisenberg ring in a field along x, and a near
    # eigenstate with a weak eps*Sz_0 on top. The ring skips a site at its
    # closing bond, so the sample takes two expansions of order 3. Before:
    # at eps=1e-4 the evolved sample was 1-F = 0.18 (spin 1/2, T=1) to
    # 0.99 (spin 1) off exp(-H/2T)|p> on "python"; now 2e-9 at most
    sx, sy, sz = _spin_ops(spin)
    sc = spinchain.Spin_Chain([spin]*n, itensor_version=backend)
    X, Y, Z = sc.Sx, sc.Sy, sc.Sz
    sc.set_hamiltonian(sum(X[i]*X[(i+1) % n] + Y[i]*Y[(i+1) % n]
                           + Z[i]*Z[(i+1) % n] for i in range(n))
                       + 0.4*sum(X[i] for i in range(n)) + eps*Z[0])
    Hd = sum(_site(a, i, n) @ _site(a, (i+1) % n, n)
             for i in range(n) for a in (sx, sy, sz))
    Hd = Hd + 0.4*sum(_site(sx, i, n) for i in range(n)) + eps*_site(sz, 0, n)
    s = sc._session
    s.set_sweep_params(sc.maxm, sc.nsweeps, sc.cutoff, sc.noise)
    s.set_hamiltonian(sc.hamiltonian.to_terms())
    vec = np.linalg.eigh(sx)[1][:, -1]
    p = s.product_mps([list(vec.astype(complex))]*n)
    pv = vec
    for _ in range(n-1):
        pv = np.kron(pv, vec)
    for T in (1.0, 0.3):
        w, U = np.linalg.eigh(Hd)
        exact = U @ (np.exp(-(w - w[0])/(2*T)) * (U.conj().T @ pv))
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            phi = s.metts_evolve(p, T, 0.05, 30, gse_order=3)
        assert not [x for x in rec
                    if issubclass(x.category, gse.ExpansionWarning)]
        if hasattr(s, "take_gse_rejections"):
            assert s.take_gse_rejections() == 0
        arrs = s.mps_site_arrays(phi)
        v = arrs[0]
        for A in arrs[1:]:
            v = np.tensordot(v, A, axes=([v.ndim - 1], [0]))
        v = v.reshape(-1)
        F = abs(np.vdot(exact, v))**2/(np.vdot(exact, exact).real
                                        * np.vdot(v, v).real)
        assert 1 - F <= 1e-8


def test_certificate_returns_the_input_and_warns(monkeypatch):
    # a new block that is not orthogonal to the old basis changes the
    # state; the certificate gives the input back and names the route.
    # A ground state truncated at maxm=6 has genuine directions to add.
    sc, s, st, H = ground_state("python", 2, 8, maxm=6)
    rng = np.random.default_rng(3)

    def skewed(U2, V1_mat):
        k = U2.shape[1]
        if k == 0:
            return U2
        W = U2 + 0.3*V1_mat.conj().T @ rng.normal(size=(V1_mat.shape[0], k))
        return W/np.linalg.norm(W, axis=0)

    monkeypatch.setattr(gse, "_orthogonalize", skewed)
    with pytest.warns(gse.ExpansionWarning, match="TDVP_GSE"):
        out = s.global_subspace_expand(H, st, 3, 1e-14, route="TDVP_GSE")
    assert bonds(s, out) == bonds(s, st)
    assert infidelity(s, st, out) <= 1e-14


def test_a_v3_session_count_is_read_once_and_warned():
    class Session:
        n = 2

        def take_gse_rejections(self):
            n, self.n = self.n, 0
            return n

    sess = Session()
    with pytest.warns(gse.ExpansionWarning, match="CLIK-MPS"):
        gse.warn_session_rejections(sess, "CLIK-MPS")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        gse.warn_session_rejections(sess, "CLIK-MPS")   # reset by the read
        gse.warn_session_rejections(object(), "METTS")  # "python": no count
