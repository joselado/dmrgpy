"""Small physics modules: the counts of a degenerate level, the sign of the
Berry phase, effective couplings that the manifold does not determine, the
mean-field loop of free spins, and the gap to a sector."""
import numpy as np
import pytest

from dmrgpy import (spinchain, fermionchain, degeneracy, topology, meanfield,
                    gap)
from dmrgpy import effectivehamiltonian as eh
from dmrgpy.algebra import arpacktk


def _heisenberg(n):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.SS(i, i+1) for i in range(n-1))
    sc.set_hamiltonian(h)
    return sc, h


def _levels(sc, h):
    M = np.asarray(sc.toMPO(h, mode="ED").SO.todense())
    return np.linalg.eigvalsh(M)


# ------------------------------------------------------------- degeneracies

@pytest.mark.parametrize("level,exact", [(0, 1), (1, 3)])
def test_pole_count_does_not_grow_with_the_space(level, exact):
    """The singlet ground state and the first triplet of eight spins"""
    sc, h = _heisenberg(8)
    es = _levels(sc, h)
    got = degeneracy.pole_eigenvalue_degeneracy(sc, h, es[level], delta=0.05)
    assert np.sum(np.abs(es-es[level]) < 0.05) == exact
    assert got == pytest.approx(exact, abs=1e-3)


@pytest.mark.parametrize("case,target,exact", [("dimer", 0.25, 3),
                                               ("split", -1.525, 1)])
def test_eigenvalue_degeneracy_counts_the_level_of_the_target(
        case, target, exact, monkeypatch):
    """The triplet above the singlet of a dimer, and one level of a pair
    split by five times delta. The eigensolver is replaced by the exact
    levels, so that only the count is tested."""
    sc, h = _heisenberg(2)
    if case == "split":
        h = 0.05*sc.Sz[0] + 3.0*sc.Sz[1]
        sc.set_hamiltonian(h)
    es = _levels(sc, h)
    es = es[np.argsort(np.abs(es-target))].astype(complex)
    monkeypatch.setattr(arpacktk, "shift_invert_excited_states",
                        lambda self, A, nwf=1, **k: (es[:nwf], [None]*nwf))
    got = degeneracy.eigenvalue_degeneracy(sc, h, target, delta=1e-2)
    assert got == pytest.approx(exact, abs=1e-6)


# -------------------------------------------------------------- Berry phase

@pytest.mark.parametrize("s2", [0.25, 0.4])
def test_berry_phase_sign(s2):
    """u = (cos, sin e^{2 pi i k}): gamma = i int <u|du> = -2 pi sin^2, and on
    a mesh -nk arg(cos^2 + sin^2 e^{2 pi i/nk})"""
    nk = 40

    def hk(k):
        u = np.array([np.sqrt(1-s2), np.sqrt(s2)*np.exp(2j*np.pi*k)])
        return -np.outer(u, u.conj())
    exact = -nk*np.angle(1-s2 + s2*np.exp(2j*np.pi/nk))
    got = topology.berry_phase_matrix(hk, nk=nk)
    assert np.exp(1j*got) == pytest.approx(np.exp(1j*exact), abs=1e-10)


def test_berry_phase_from_the_lowest_bands_only():
    rng = np.random.default_rng(3)
    a, b = [rng.normal(size=(6, 6)) + 1j*rng.normal(size=(6, 6))
            for _ in range(2)]

    def hk(k):
        m = a + b*np.exp(2j*np.pi*k)
        return m + m.conj().T
    full = topology.berry_phase_matrix(hk, nk=30)
    low = topology.berry_phase_matrix(hk, nk=30, max_waves=3)
    assert np.exp(1j*low) == pytest.approx(np.exp(1j*full), abs=1e-10)


# ------------------------------------------------------ effective couplings

def _two_ferro_dimers():
    """In the four lowest states Sz0 = Sz1 and Sz2 = Sz3, so the four
    products between the dimers are one matrix"""
    sc = spinchain.Spin_Chain(["S=1/2"]*4)
    sc.set_hamiltonian(-4.0*sc.Sz[0]*sc.Sz[1] - 4.0*sc.Sz[2]*sc.Sz[3]
                       + 0.4*sc.Sz[1]*sc.Sz[2])
    return sc


@pytest.mark.parametrize("reverse", [False, True])
def test_a_coupling_that_the_manifold_does_not_determine_is_refused(reverse):
    sc = _two_ferro_dimers()
    ops = list(eh.get_projection_operators(sc).items())
    with pytest.raises(ValueError, match="same matrix"):
        eh.get_effective_hamiltonian_couplings(
            sc, mode="ED", n=4, operators=dict(ops[::-1] if reverse else ops))


def test_the_same_coupling_is_unique_with_one_operator_per_dimer():
    sc = _two_ferro_dimers()
    coef = eh.get_effective_hamiltonian_couplings(
        sc, mode="ED", n=4, operators={"z2": sc.Sz[1], "z3": sc.Sz[2]})
    assert set(coef) == {("z2", "z3")}
    assert coef[("z2", "z3")] == pytest.approx(0.4, abs=1e-10)


def test_representation_is_the_matrix_of_the_operator():
    """A non-Hermitian operator, so that rows and columns are told apart"""
    sc, h = _heisenberg(4)
    _, ws = sc.get_excited_states(n=4, mode="ED")
    op = (sc.Sx[0] + 1j*sc.Sy[0])*sc.Sz[2] + 0.3*sc.Sy[3]
    ref = np.array([[wi.overlap(op*wj) for wj in ws] for wi in ws])
    assert np.max(np.abs(ref - ref.conj().T)) > 1e-3
    assert np.allclose(eh.get_representation(ws, op), ref, atol=1e-12)


# --------------------------------------------------------------- mean field

@pytest.mark.parametrize("backend", ["ED", "python"])
def test_meanfield_of_free_spins_is_the_loop_over_solves(
        backend, monkeypatch, tmp_path):
    """Spins 1/2 and 1 with exchange and a field in every direction: the
    moments known by hand, with one solve at the end, against one ED
    solve per iteration"""
    monkeypatch.chdir(tmp_path)  # get_magnetization writes a file
    solves = [0]
    build = meanfield._mean_field_hamiltonian

    def counted(*args):  # one mean-field Hamiltonian per solve
        solves[0] += 1
        return build(*args)
    monkeypatch.setattr(meanfield, "_mean_field_hamiltonian", counted)

    def run(mode):
        sc = spinchain.Spin_Chain(["S=1/2", "S=1", "S=1/2", "S=1"])
        h = sum(0.6*sc.SS(i, i+1) for i in range(3))
        h = h + sum(0.5*sc.Sx[i] + 0.2*sc.Sy[i] + 0.3*(-1)**i*sc.Sz[i]
                    for i in range(4))
        if mode == "DMRG":
            sc.setup_python()
        sc.set_hamiltonian(h)
        m0 = [[-0.1, 0.05, -0.4*(-1)**i] for i in range(4)]
        out = meanfield.spinchain_meanfield(sc, p=0.0, m0=m0, mix=0.5,
                                            maxite=12, mode=mode)
        return (np.array(out.get_magnetization(mode=mode)),
                out.gs_energy(mode=mode))
    m, e = run("ED" if backend == "ED" else "DMRG")
    assert solves[0] == 1
    monkeypatch.setattr(meanfield, "_product_state_moments",
                        lambda S, f, scale: None)
    mref, eref = run("ED")
    assert solves[0] > 2  # the reference is the loop over solves
    tol = 1e-9 if backend == "ED" else 1e-5
    assert np.max(np.abs(m-mref)) < tol
    assert e == pytest.approx(eref, abs=tol)


# ------------------------------------------------------------------- maxent

def test_maxent_follows_the_units_of_h_with_its_window():
    """H -> 3H sends the spectrum y(w) to y(w/3)/3, once bnds scales too"""
    w = np.linspace(-0.09, 4.99, 400)

    def curve(s):
        sc = spinchain.Spin_Chain(["S=1/2"]*6)
        sc.setup_python()
        sc.set_hamiltonian(sum(s*sc.SS(i, i+1) for i in range(5)))
        _, y = sc.get_dynamical_correlator(
            submode="maxent", name=(sc.Sz[0], sc.Sz[0]), es=s*w,
            bnds=(-0.1*s, 5.0*s))
        return s*np.real(y)
    y1, y3 = curve(1.0), curve(3.0)
    assert np.trapezoid(y1, w) == pytest.approx(0.25, rel=0.05)
    assert np.max(np.abs(y3-y1)) < 1e-3*np.max(y1)


# --------------------------------------------------------------- sector gap

def test_sector_gap_does_not_hold_the_penalty():
    """A reference 0.05 off the particle number: the gap is still
    E0(4) - E0(3), from the free-fermion levels"""
    n, mu = 5, 0.3
    fc = fermionchain.Fermionic_Chain(n)
    h = sum(-fc.Cdag[i]*fc.C[i+1] - fc.Cdag[i+1]*fc.C[i]
            for i in range(n-1)) - mu*sum(fc.N)
    fc.set_hamiltonian(h)
    levels = np.linalg.eigvalsh(-np.eye(n, k=1) - np.eye(n, k=-1)) - mu
    e0 = fc.gs_energy(mode="ED")
    assert e0 == pytest.approx(np.sum(levels[levels < 0]), abs=1e-10)
    got = gap._penalty_gap(fc, sum(fc.N), 3.05, e0, 1, 1.0, False, "ED")
    assert got == pytest.approx(levels[3], abs=1e-8)


def test_maxent_curve_does_not_depend_on_the_units():
    """The maximum-entropy density of s*H at s*w is that of H over s, and
    its integral is <S^z S^z> = 1/4."""
    from dmrgpy import spinchain
    out = []
    for s in (1.0, 30.0):
        sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version="python")
        h = 0
        for i in range(5):
            h = h + s*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                       + sc.Sz[i]*sc.Sz[i+1])
        sc.set_hamiltonian(h)
        x = np.linspace(-0.2, 6.0, 1500)
        y = sc.get_dynamical_correlator(submode="maxent",
                                        name=(sc.Sz[2], sc.Sz[2]), es=s*x)[1]
        out.append(s*np.real(y))
        assert np.sum(out[-1])*(x[1] - x[0]) == pytest.approx(0.25, rel=0.02)
    assert np.max(np.abs(out[0] - out[1])) < 1e-3*np.max(out[0])
