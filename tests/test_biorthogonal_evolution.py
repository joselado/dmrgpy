"""Biorthogonal real-time evolution, <L(t)|O|R(t)>/<L(t)|R(t)>.

R(t) = e^{-iHt} psi0 and L(t) = e^{-iH^dagger t} psi0, so the reference is
psi0^dagger e^{iHt} O e^{-iHt} psi0 / psi0^dagger psi0, from a dense expm of
the matrix of H. The overlap <L(t)|R(t)> is conserved exactly, and its
drift is the certificate (biorthogonalevolution.py,
docs/biorthogonal_tdvp_plan.md).
"""

import warnings

import numpy as np
import pytest
import scipy.linalg as dlg

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.biorthogonalevolution import BiorthogonalDriftWarning
from dmrgpy import timedependent


def _backend(version):
    marks = ()
    if version == 3:
        marks = pytest.mark.skipif(not cppext.available(3),
            reason="needs the compiled itensor_version=3 extension")
    return pytest.param(version, id="v3" if version == 3 else str(version),
                        marks=marks)


BACKENDS = [_backend("python"), _backend(3)]


def _start(sc, n):
    """A product start: the ground state of nonuniform tilted fields."""
    return sum((0.3 + 0.1*i)*sc.Sz[i] + (0.4 - 0.07*i)*sc.Sx[i]
               for i in range(n))


def _heisenberg_imaginary_field(sc, n, g=0.7j):
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
              + sc.Sz[i]*sc.Sz[i+1]
    return h + g*sc.Sz[0] + 0.5*sc.Sx[0]


def _ising_complex_field(sc, n, hx=0.5, k=0.3):
    h = 0
    for i in range(n - 1):
        h = h - sc.Sz[i]*sc.Sz[i+1]
    return h + sum((hx + 1j*k)*sc.Sx[i] for i in range(n))


MODELS = {"heisenberg": _heisenberg_imaginary_field,
          "ising": _ising_complex_field}


def _chain(version, n, model, maxm=64):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.maxm = maxm
    sc.set_hamiltonian(_start(sc, n))
    wf = sc.get_gs()
    sc.set_hamiltonian(MODELS[model](sc, n))
    return sc, wf


def _exact(n, model, op_site, nt, dt, normalized=False):
    """Dense reference on an ED chain with the same operators."""
    sc = spinchain.Spin_Chain([2]*n, mode="ED")
    ed = sc.get_ED_obj()
    h0 = ed.get_operator(_start(sc, n))
    h0 = h0.toarray() if hasattr(h0, "toarray") else np.array(h0)
    psi0 = np.linalg.eigh(h0)[1][:, 0].astype(complex)
    H = ed.get_operator(MODELS[model](sc, n))
    H = H.toarray() if hasattr(H, "toarray") else np.array(H)
    A = ed.get_operator(sc.Sz[op_site])
    A = A.toarray() if hasattr(A, "toarray") else np.array(A)
    U = dlg.expm(-1j*dt*H)
    Ud = dlg.expm(-1j*dt*H.conj().T)
    r = psi0.copy()
    l = psi0.copy()
    out = []
    for _ in range(nt):
        if normalized:
            out.append(np.vdot(r, A@r)/np.vdot(r, r))
        else:
            out.append(np.vdot(l, A@r)/np.vdot(l, r))
        r = U@r
        l = Ud@l
    return np.array(out)


@pytest.mark.parametrize("model", ["heisenberg", "ising"])
@pytest.mark.parametrize("version", BACKENDS)
def test_matches_exact_biorthogonal_evolution(version, model):
    n, nt, dt = 8, 21, 0.1
    sc, wf = _chain(version, n, model)
    ts, vals, rep = sc.evolve_and_measure_biorthogonal(
        sc.Sz[3], wf, nt=nt, dt=dt, info=True)
    ref = _exact(n, model, 3, nt, dt)
    # the error is the default cutoff=1e-12 summed over the steps, 1.0e-6
    # on the Ising chain on both backends, and the drift follows it
    # (6e-7); docs/biorthogonal_tdvp_plan.md has the cutoff scan
    assert np.max(np.abs(vals - ref)) < 1e-5
    assert rep["certificate"] < 1e-5
    assert not rep["hermitian"]


@pytest.mark.parametrize("model", ["heisenberg", "ising"])
def test_ed_route_matches_exact(model):
    n, nt, dt = 6, 21, 0.1
    sc = spinchain.Spin_Chain([2]*n, mode="ED")
    sc.set_hamiltonian(_start(sc, n))
    wf = sc.get_gs()
    sc.set_hamiltonian(MODELS[model](sc, n))
    ts, vals, rep = sc.evolve_and_measure_biorthogonal(
        sc.Sz[2], wf, nt=nt, dt=dt, info=True)
    assert np.max(np.abs(vals - _exact(n, model, 2, nt, dt))) < 1e-9
    assert rep["certificate"] < 1e-9
    assert rep["route"] == "ED"


def test_biorthogonal_is_not_the_normalized_observable():
    """On a non-Hermitian H the two observables differ, so a route that
    returned the normalized one would fail the tests above."""
    bio = _exact(6, "heisenberg", 2, 21, 0.1)
    nrm = _exact(6, "heisenberg", 2, 21, 0.1, normalized=True)
    assert np.max(np.abs(bio - nrm)) > 1e-2


@pytest.mark.parametrize("version", BACKENDS)
def test_hermitian_h_is_evolve_and_measure(version):
    n, nt, dt = 8, 15, 0.1
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.maxm = 64
    sc.set_hamiltonian(_start(sc, n))
    wf = sc.get_gs()
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
              + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    ts, vals, rep = sc.evolve_and_measure_biorthogonal(
        sc.Sz[2], wf, nt=nt, dt=dt, info=True)
    ts2, ref = timedependent.evolve_and_measure(
        sc, operator=sc.Sz[2], nt=nt, dt=dt, wf=wf)
    assert rep["hermitian"]
    assert np.allclose(ts, ts2)
    assert np.max(np.abs(vals - ref)) < 1e-8


@pytest.mark.parametrize("version", BACKENDS)
def test_first_value_is_the_start_expectation(version):
    sc, wf = _chain(version, 6, "ising")
    ts, vals = sc.evolve_and_measure_biorthogonal(sc.Sz[1], wf, nt=2,
                                                  dt=0.1)
    ref = sc.vev(sc.Sz[1], wf=wf)
    assert vals[0] == pytest.approx(ref, abs=1e-10)


def test_drift_above_the_bound_warns():
    """At maxm=2 the truncation breaks the conservation of <L|R>: on the
    Ising chain the error is 4.7e-3 and the drift 6.9e-3 by t=3."""
    sc, wf = _chain("python", 8, "ising", maxm=2)
    with pytest.warns(BiorthogonalDriftWarning, match="maxm"):
        ts, vals, rep = sc.evolve_and_measure_biorthogonal(
            sc.Sz[3], wf, nt=31, dt=0.1, info=True)
    assert not rep["converged"]
    assert rep["certificate"] > 1e-3


def test_start_state_is_required():
    sc, wf = _chain("python", 4, "ising")
    with pytest.raises(ValueError, match="start state"):
        sc.evolve_and_measure_biorthogonal(sc.Sz[1], None, nt=2, dt=0.1)


@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_python_matches_v3_at_larger_size():
    n, nt, dt = 20, 21, 0.05
    out = {}
    for version in ("python", 3):
        sc, wf = _chain(version, n, "ising", maxm=32)
        with warnings.catch_warnings():
            warnings.simplefilter("error", BiorthogonalDriftWarning)
            ts, vals, rep = sc.evolve_and_measure_biorthogonal(
                sc.Sz[10], wf, nt=nt, dt=dt, info=True)
        out[version] = vals
    assert np.max(np.abs(out["python"] - out[3])) < 1e-6


def test_ed_state_of_another_sector_is_refused():
    """Nf=2 and Nf=4 on 6 spinless sites both have 15 states, so only the
    sector check tells the two bases apart."""
    n = 6
    fc = fermionchain.Fermionic_Chain(n)
    fc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i]*fc.C[i+1]
    h = h + h.get_dagger()
    fc.set_conserved_sector(Nf=2)
    fc.set_hamiltonian(h)
    wf = fc.get_gs()
    fc.set_conserved_sector(Nf=4)
    fc.set_hamiltonian(h + 0.3j*fc.N[0])
    with pytest.raises(ValueError, match="sector"):
        fc.evolve_and_measure_biorthogonal(fc.N[2], wf, nt=3, dt=0.1)


def _paper_chain(sc, n, k):
    """arXiv:2609.15099, Eq. (S23), in Pauli operators: J=-1, h=0.5,
    alpha=6, imaginary field -ik along z."""
    h = 0
    for i in range(n):
        for j in range(i + 1, n):
            h = h - 4*sc.Sz[i]*sc.Sz[j]/abs(i - j)**6
    return h - sum(2*0.5*sc.Sx[i] + 2j*k*sc.Sz[i] for i in range(n))


@pytest.mark.parametrize("version", BACKENDS)
def test_paper_long_range_ising_matches_exact(version):
    """The paper's quench from |+>^L at L=8; the error is the time step
    (docs/biorthogonal_tdvp_plan.md, check 7)."""
    n, nt, dt, k = 8, 31, 0.05, 0.15
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.maxm = 16
    sc.set_hamiltonian(-sum(sc.Sx[i] for i in range(n)))
    wf = sc.get_gs()
    sc.set_hamiltonian(_paper_chain(sc, n, k))
    ts, vals = sc.evolve_and_measure_biorthogonal(2*sc.Sx[4], wf, nt=nt,
                                                  dt=dt)
    ed = spinchain.Spin_Chain([2]*n, mode="ED")
    dense = lambda o: ed.get_ED_obj().get_operator(o).toarray()
    H = dense(_paper_chain(ed, n, k))
    A = dense(2*ed.Sx[4])
    r = np.ones(2**n, dtype=complex)/np.sqrt(2**n)
    l = r.copy()
    U, Ud = dlg.expm(-1j*dt*H), dlg.expm(-1j*dt*H.conj().T)
    ref = []
    for _ in range(nt):
        ref.append(np.vdot(l, A@r)/np.vdot(l, r))
        r, l = U@r, Ud@l
    assert np.max(np.abs(vals - np.array(ref))) < 1e-4
