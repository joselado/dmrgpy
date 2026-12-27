"""The block-sparse two-site TDVP of itensor_version="python"
(pyitensor/qntdvp.py) against ED and against the dense step, on models
that conserve S^z, the particle number, both spin numbers, and none."""

import numpy as np
import pytest

from dmrgpy import bosonchain, fermionchain, spinchain, timedependent
from dmrgpy.pyitensor import blocks, qntdvp


@pytest.fixture
def steps(monkeypatch):
    """The number of block steps taken, every one that can be."""
    count = [0]
    step = qntdvp.Evolver.step

    def counted(self, *args):
        count[0] += 1
        return step(self, *args)
    monkeypatch.setattr(qntdvp.Evolver, "step", counted)
    monkeypatch.setattr(qntdvp, "ENABLED", "always")
    return count


def _spins(anisotropic=False):
    """A spin 1/2 chain with a Dzyaloshinskii-Moriya term, H complex."""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.SS(i, i + 1)
        h = h + 0.4*(sc.Sx[i]*sc.Sy[i + 1] - sc.Sy[i]*sc.Sx[i + 1])
        if anisotropic:
            h = h + 0.3*sc.Sx[i]*sc.Sx[i + 1]
    for i in range(n):
        h = h + 0.2*(-1)**i*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc, sc.Sx[2] + 1j*sc.Sy[2], sc.Sz[4]


def _fermions():
    n = 6
    f = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - f.Cdag[i]*f.C[i + 1] - f.Cdag[i + 1]*f.C[i]
        h = h + 1.5*f.N[i]*f.N[i + 1]
    for i in range(n):
        h = h - (1 + 0.1*i)*f.N[i]
    f.set_hamiltonian(h)
    return f, f.Cdag[1], f.N[3]


def _hubbard(n=3):
    f = fermionchain.Spinful_Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - f.Cdagup[i]*f.Cup[i + 1] - f.Cdagup[i + 1]*f.Cup[i]
        h = h - f.Cdagdn[i]*f.Cdn[i + 1] - f.Cdagdn[i + 1]*f.Cdn[i]
    for i in range(n):
        h = h + 3*f.Nup[i]*f.Ndn[i] - (1.4 + 0.1*i)*(f.Nup[i] + f.Ndn[i])
        h = h - 0.2*f.Nup[i]
    f.set_hamiltonian(h)
    return f, f.Cup[0], f.Nup[1]


def _bosons():
    n = 4
    b = bosonchain.Bosonic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - b.Adag[i]*b.A[i + 1] - b.Adag[i + 1]*b.A[i]
    for i in range(n):
        h = h + 2*b.N[i]*b.N[i] - (3 + 0.1*i)*b.N[i]
    b.set_hamiltonian(h)
    return b, b.A[1], b.N[2]


def _evolve(chain, A, O, mode):
    chain.maxm = 64
    wf = A*chain.get_gs(mode=mode)
    return np.array(timedependent.evolve_and_measure(
        chain, operator=O, nt=12, dt=0.05, wf=wf, mode=mode)[1])


@pytest.mark.parametrize("model", [_spins, _fermions, _bosons])
def test_block_evolution_against_ed(model, steps):
    """<O(t)> after a local operator on the ground state."""
    got = _evolve(*model(), mode="DMRG")
    assert steps[0] >= 12 # and those of the error estimate of dt
    assert np.ptp(got.real) > 1e-2
    assert got == pytest.approx(_evolve(*model(), mode="ED"), abs=1e-5)


def test_a_step_after_an_expansion_keeps_its_directions(steps):
    """On the interleaved Hubbard chain the hopping skips a site, and the
    evolution expands the bonds by directions of zero weight, which the
    block form would drop."""
    got = _evolve(*_hubbard(), mode="DMRG")
    assert np.ptp(got.real) > 1e-3
    assert got == pytest.approx(_evolve(*_hubbard(), mode="ED"), abs=1e-5)


def test_mixed_charges_take_the_dense_step(steps):
    """Neither an H that conserves no charge nor a state that mixes them
    is projected on one charge."""
    got = _evolve(*_spins(anisotropic=True), mode="DMRG")
    assert got == pytest.approx(
        _evolve(*_spins(anisotropic=True), mode="ED"), abs=1e-5)
    sc, _, O = _spins()
    got = _evolve(sc, sc.Sx[2], O, "DMRG")
    assert got == pytest.approx(_evolve(sc, sc.Sx[2], O, "ED"), abs=1e-5)
    assert steps[0] == 0


def _heisenberg():
    n = 16
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.SS(i, i + 1) for i in range(n - 1)))
    return sc, sc.Sz[n//2], sc.Sz[2]


@pytest.mark.parametrize("model, maxm", [(_heisenberg, 32),
                                         (lambda: _hubbard(6), 24)])
def test_truncated_block_step_is_as_good_as_the_dense_one(model, maxm, steps):
    """At a bond dimension that truncates, both steps are equally far from
    a larger one. The Hubbard chain conserves two charges."""
    from dmrgpy.pyitensor.mpsalgebra import inner
    chain, A, O = model()
    chain.maxm = 60
    wf = (A*chain.get_gs()).cpp_handle
    s = chain._session

    def run(block, maxm):
        qntdvp.ENABLED = block # restored by the fixture
        s.set_sweep_params(maxm, 5, 1e-12, 0.0)
        return s.evolve_and_measure_tdvp(chain.hamiltonian.to_terms(),
                                         O.to_terms(), wf, 5, 0.1)[1]

    def error(a, b):
        return 1 - abs(inner(a, b))**2/abs(inner(a, a)*inner(b, b))

    ref, dense = run(False, 120), run(False, maxm)
    assert steps[0] == 0
    block = run("always", maxm)
    assert steps[0] == 5
    assert error(dense, ref) > 1e-9    # truncated
    assert error(block, ref) == pytest.approx(error(dense, ref), rel=0.2)


def test_a_product_state_reaches_the_block_step(monkeypatch):
    """A quench from a Neel state at a loose cutoff takes the block steps
    once its bonds have grown: what the conversion cuts, up to the cutoff
    on every bond, is no sign of mixed charges."""
    n = 12
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.maxm, sc.cutoff = 40, 1e-9
    h = sum(sc.SS(i, i + 1) for i in range(n - 1))
    sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
    wf = sc.get_gs()
    sc.set_hamiltonian(h)
    monkeypatch.setattr(qntdvp, "MIN_BOND", 12)
    monkeypatch.setattr(blocks, "matvec_costs", lambda *a: (0, 1))

    def run(block):
        monkeypatch.setattr(qntdvp, "ENABLED", block)
        return np.array(timedependent.evolve_and_measure(
            sc, operator=sc.Sz[0], nt=30, dt=0.1, wf=wf)[1])
    dense, count, step = run(False), [], qntdvp.Evolver.step
    monkeypatch.setattr(qntdvp.Evolver, "step",
                        lambda self, *a: (count.append(1), step(self, *a)))
    assert run(True) == pytest.approx(dense, abs=1e-4)
    assert 0 < len(count) < 30


@pytest.mark.parametrize("model", [_spins, _fermions])
def test_block_evolution_under_a_non_hermitian_h(model, steps):
    """The no-jump average and the biorthogonal one after a quench to an H
    with unequal local losses, against ED."""
    def curves(mode):
        c, _, O = model()
        c.maxm = 64
        wf = c.get_gs(mode=mode)
        n = c.Sz if model is _spins else c.N
        c.set_hamiltonian(c.hamiltonian + sum(
            (0.3*i - 0.4j*(-1)**i - 0.1j*i)*n[i] for i in range(6)))
        one = timedependent.evolve_and_measure(
            c, operator=O, nt=12, dt=0.1, wf=wf, mode=mode)[1]
        two = c.evolve_and_measure_biorthogonal(O, wf, nt=12, dt=0.1,
                                                mode=mode)[1]
        return np.array(one), np.array(two)
    got = curves("DMRG")
    assert steps[0] > 30
    for a, b in zip(got, curves("ED")):
        assert np.ptp(b.real) > 1e-2
        assert a == pytest.approx(b, abs=1e-5)
