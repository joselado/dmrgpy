"""TASK in real arithmetic on every backend, its rounds and its scale, and
the EX sum from its reference state alone (taskdmrg.py, pyitensor/task.py,
dcex.py). References: ED, and two independent routes on one state."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, mps, spinchain, taskdmrg
from dmrgpy.pyitensor import task

DELTA = 0.15
ES = np.linspace(-0.5, 4.0, 91)
VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]


def heisenberg(sc, J=1.0):
    h = 0
    for i in range(sc.ns - 1):
        h = h + J*(sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1]
                   + sc.Sz[i]*sc.Sz[i + 1])
    return h


def chain(n, version, maxm=16):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, 20, 0.
    return sc


def curve(sc, A, B, **kw):
    return np.array(sc.get_dynamical_correlator(
        name=(A, B), es=ES, delta=DELTA, **kw)[1])


def lanczos_types(monkeypatch):
    """The type of the Krylov basis of every Lanczos from here on."""
    seen, lanczos = [], task.lanczos

    def spy(*args, **kwargs):
        out = lanczos(*args, **kwargs)
        seen.append(np.dtype(out[2].dtype))
        return out
    monkeypatch.setattr(task, "lanczos", spy)
    return seen


@pytest.mark.parametrize("version", VERSIONS)
def test_a_real_h_runs_in_reals_and_gives_ed(version, monkeypatch):
    """S_y starts are i times a real vector. In a field S^x_0 and S^y_1
    have a cross correlator with a phase of its own, which the real start
    must give back: without it the curve is off by a factor i."""
    sc = chain(6, version)
    sc.set_hamiltonian(heisenberg(sc) + 0.4*sc.Sz[0])
    sc.gs_energy()
    seen = lanczos_types(monkeypatch)
    pairs = [(sc.Sy[2], sc.Sy[2]), (sc.Sx[0], sc.Sy[1]), (sc.Sy[0], sc.Sx[1])]
    for A, B in pairs:
        ref = curve(sc, A, B, mode="ED", submode="ED")
        y = curve(sc, A, B, submode="TASK")
        assert np.max(np.abs(ref)) > 1e-2
        assert np.max(np.abs(y - ref)) < 1e-6
    assert set(seen) == {np.dtype(float)}


@pytest.mark.parametrize("version", VERSIONS)
def test_a_complex_h_still_gives_ed(version, monkeypatch):
    """A field along y with a Dzyaloshinskii-Moriya term along z: H is not
    real in this basis, and nothing of it may be dropped."""
    sc = chain(6, version)
    h = heisenberg(sc) + 0.4*sc.Sy[0]
    for i in range(sc.ns - 1):
        h = h + 0.3*(sc.Sx[i]*sc.Sy[i + 1] - sc.Sy[i]*sc.Sx[i + 1])
    sc.set_hamiltonian(h)
    sc.gs_energy()
    seen = lanczos_types(monkeypatch)
    for A, B in [(sc.Sy[2], sc.Sy[2]), (sc.Sx[0], sc.Sz[1])]:
        ref = curve(sc, A, B, mode="ED", submode="ED")
        y = curve(sc, A, B, submode="TASK")
        assert np.max(np.abs(ref)) > 1e-2
        assert np.max(np.abs(y - ref)) < 1e-6
    assert set(seen) == {np.dtype(complex)}


@pytest.mark.parametrize("version", VERSIONS)
def test_a_state_with_a_global_phase_runs_in_reals(version, monkeypatch):
    """The ground state of a real H times a phase, so that its arrays are
    complex: the rotation to a real gauge changes no correlator."""
    sc = chain(6, version)
    sc.set_hamiltonian(heisenberg(sc) + 0.4*sc.Sz[0])
    A, B = sc.Sx[0], sc.Sy[1]
    ref = curve(sc, A, B, mode="ED", submode="ED")
    sc.set_gs(sc.get_gs()*complex(np.exp(0.7j)))
    seen = lanczos_types(monkeypatch)
    y = curve(sc, A, B, submode="TASK")
    assert set(seen) == {np.dtype(float)}
    assert np.max(np.abs(y - ref)) < 1e-6


def test_the_real_mpo_of_a_correlator_loses_no_weak_channel():
    """Y Y + Z Z + eps X X on two sites, the shape of a deep hopping: with
    cut=False the weak term stays in the real MPO, or there is none."""
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1]).astype(complex)

    def tensors(eps):
        W1 = np.stack([Y, Z, eps*X], axis=-1)[None]
        W2 = np.stack([Y, Z, X], axis=0)[..., None]
        return [W1, W2]

    def weak(Ws):  # tr[(X x X) O]/4
        O = np.einsum("aijb,bklc->ijkl", *[np.asarray(W) for W in Ws])
        return np.einsum("ij,kl,jilk->", X, X, O)/4

    eps = 3e-13
    Ws = task.real_mpo(tensors(eps), tol=1e-13, cut=False)
    assert all(not np.iscomplexobj(np.asarray(W)) for W in Ws)
    assert abs(weak(Ws) - eps) < 1e-2*eps
    assert task.real_mpo(tensors(1e-15), tol=1e-13, cut=False) is None


def test_the_fused_apply_gives_the_curve_of_the_plain_one(monkeypatch):
    """One truncated state, the Krylov space of the start exhausted."""
    sc = chain(8, "python", maxm=6)
    sc.set_hamiltonian(heisenberg(sc) + 0.4*sc.Sz[0])
    sc.gs_energy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the state is truncated
        y = curve(sc, sc.Sx[3], sc.Sx[3], submode="TASK", nkry=200)
        monkeypatch.setattr(task, "FUSED_APPLY", False)
        ref = curve(sc, sc.Sx[3], sc.Sx[3], submode="TASK", nkry=200)
    assert np.max(np.abs(y - ref)) < 1e-8*np.max(np.abs(ref))


def test_a_round_that_adds_nothing_keeps_its_lanczos(monkeypatch):
    """With a tolerance that no change meets, the rounds go on until the
    space is full: one Lanczos per space, and the curve of ED."""
    sc = chain(6, "python")
    sc.set_hamiltonian(heisenberg(sc) + 0.4*sc.Sz[0])
    sc.gs_energy()
    A = sc.Sz[2]
    ref = curve(sc, A, A, mode="ED", submode="ED")
    monkeypatch.setattr(task, "EXPAND_TOL", 0.)
    seen = lanczos_types(monkeypatch)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = taskdmrg.get_poles(sc, name=(A, A), expand_bonds=4,
                               expand_rounds="auto", es=ES, delta=DELTA)
    assert p["rounds"]["stop"] == "nothing added"
    assert len(seen) == len(p["rounds"]["dimensions"])
    w = np.append(p["omega"], 0.)
    wt = np.append(p["weight"], p["elastic"])
    y = (DELTA/np.pi/((ES[:, None] - w)**2 + DELTA**2)) @ wt
    assert np.max(np.abs(y - ref)) < 1e-6


@pytest.mark.parametrize("version", VERSIONS)
def test_a_vanishing_correlator_is_zero_and_silent(version):
    """S^+ on a ferromagnet polarized up. The scale of the weights is that
    of the operators, so what is left is rounding and no sum rule fails."""
    sc = chain(5, version)
    h = heisenberg(sc, J=-1.0)
    for i in range(sc.ns):
        h = h - 0.5*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.gs_energy()
    Sp, Sm = sc.Sx[2] + 1j*sc.Sy[2], sc.Sx[2] - 1j*sc.Sy[2]
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        y = curve(sc, Sm, Sp, submode="TASK")
        p = taskdmrg.get_poles(sc, name=(2*sc.Sz[0], 3*sc.Sz[1]))
    assert np.max(np.abs(y)) < 1e-9
    assert p["scale"] == pytest.approx(6.)


@pytest.mark.parametrize("version", VERSIONS)
def test_ex_from_each_member_of_a_degenerate_ground_state(version,
                                                          monkeypatch):
    """The doublet of three spins, nex the whole space. EX on one cached
    basis must follow the member set with set_gs(), as TASK does on the
    same state, for a second pair and after a new H too. A pair costs the
    elements with the reference only, two per state."""
    sc = chain(3, version, maxm=8)
    pure = []
    for b in (0.5, -0.5):  # the two members, eigenstates of H without field
        sc.set_hamiltonian(heisenberg(sc)
                           + b*(sc.Sz[0] + sc.Sz[1] + sc.Sz[2]))
        pure.append(sc.get_gs().copy())
    sc.set_hamiltonian(heisenberg(sc))
    kw = dict(submode="EX", nex=8)
    calls, aMb = [], mps.MPS.aMb

    def count(self, *args, **kwargs):
        calls.append(1)
        return aMb(self, *args, **kwargs)

    curves = []
    for wf in pure:
        sc.set_gs(wf)
        curve(sc, sc.Sz[0], sc.Sz[0], **kw)  # the basis
        with monkeypatch.context() as m:
            m.setattr(mps.MPS, "aMb", count)
            del calls[:]
            y = curve(sc, sc.Sx[0], sc.Sy[1], **kw)
            assert len(calls) == 2*8
        ref = curve(sc, sc.Sx[0], sc.Sy[1], submode="TASK")
        assert np.max(np.abs(y - ref)) < 1e-6
        curves.append(y)
    assert np.max(np.abs(curves[0] - curves[1])) > 1e-2
    sc.set_hamiltonian(heisenberg(sc) + 0.4*sc.Sz[0] + 0.3*sc.Sx[2])
    sc.gs_energy()
    y = curve(sc, sc.Sx[0], sc.Sy[1], **kw)
    ref = curve(sc, sc.Sx[0], sc.Sy[1], mode="ED", submode="ED")
    assert np.max(np.abs(y - ref)) < 1e-6


def test_ex_on_ed_vectors_is_the_lehmann_sum():
    """Two pairs on one cached ED basis, nex the whole space."""
    sc = chain(4, "python")
    sc.set_hamiltonian(heisenberg(sc) + 0.4*sc.Sz[0])
    for A, B in [(sc.Sx[0], sc.Sy[1]), (sc.Sz[1], sc.Sz[2])]:
        y = curve(sc, A, B, mode="ED", submode="EX", nex=16)
        ref = curve(sc, A, B, mode="ED", submode="ED")
        assert np.max(np.abs(ref)) > 1e-2
        assert np.max(np.abs(y - ref)) < 1e-9
