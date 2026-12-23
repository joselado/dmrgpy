"""TASK on a state that is not an eigenstate of H, the inverse of a number,
and the sweeps of the variational correction vector at their cap, against
dense matrices and ED."""
import operator
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, taskdmrg
from dmrgpy.kondospectrumtk.taskkondo import energy_spread

VERSIONS = ["python", pytest.param(3, id="v3", marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the itensor_version=3 extension"))]
DELTA = 0.2
ES = np.linspace(-4.0, 4.0, 161)

SPIN = dict(x=np.array([[0, .5], [.5, 0]]), y=np.array([[0, -.5j], [.5j, 0]]),
            z=np.diag([.5, -.5]))


class Dense:
    """The spin operators of n sites as matrices, named as on a chain."""

    def __init__(self, n):
        def op(o, i):
            return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(n - 1 - i)))
        self.ns = n
        self.Sx, self.Sy, self.Sz = [[op(SPIN[c], i) for i in range(n)]
                                     for c in "xyz"]


def heisenberg(c, J=1.0, D=0.0):
    """D is a Dzyaloshinskii-Moriya coupling along z, which makes H
    complex, and the field makes the elastic weight nonzero."""
    mul = np.matmul if isinstance(c, Dense) else operator.mul
    h = 0.4*c.Sz[0] + 0.3*c.Sx[2]
    for i in range(c.ns - 1):
        j = i + 1
        for S in (c.Sx, c.Sy, c.Sz):
            h = h + J*mul(S[i], S[j])
        if D:
            h = h + D*(mul(c.Sx[i], c.Sy[j]) - mul(c.Sy[i], c.Sx[j]))
    return h


def field(c):
    """A staggered field with a transverse part: its ground state is a
    product state, nondegenerate, and no eigenstate of heisenberg()."""
    return sum((-1)**i*c.Sz[i] + 0.3*(i + 1)/c.ns*c.Sx[i]
               for i in range(c.ns))


def chain(n, version, maxm=16):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, 20, 0.
    return sc


def chain_in_the_state_of(sc, h0, h1):
    """H = h1 on the chain, in the ground state of h0."""
    sc.set_hamiltonian(h0)
    wf = sc.get_gs().copy()
    sc.set_hamiltonian(h1)
    sc.set_gs(wf)


def lehmann(h, psi, A, B):
    """The curve, the total weight and the first moment of <A d(w-H+<H>) B>
    in the state psi."""
    e, V = np.linalg.eigh(h)
    w = e - np.vdot(psi, h @ psi).real
    m = (psi.conj() @ A @ V)*(V.conj().T @ B @ psi)
    lor = DELTA/np.pi/((ES[:, None] - w[None, :])**2 + DELTA**2)
    return lor @ m, np.sum(m), np.sum(w*m)


def curve(sc, A, B, **kw):
    return np.array(sc.get_dynamical_correlator(
        name=(A, B), es=ES, delta=DELTA, submode="TASK", **kw)[1])


@pytest.mark.parametrize("D", [0.0, 0.5], ids=["real", "complex"])
@pytest.mark.parametrize("version", VERSIONS)
def test_task_on_a_state_that_is_not_an_eigenstate(version, D):
    """The ground state of another Heisenberg chain, and one of a field:
    the curve, the sum rule and the first moment of the dense Lehmann sum,
    for an adjoint pair and one with complex weights."""
    n = 5
    sc, d = chain(n, version), Dense(n)
    h1 = heisenberg(d, D=D)
    for start in (lambda c: heisenberg(c, J=0.5, D=-0.8), field):
        chain_in_the_state_of(sc, start(sc), heisenberg(sc, D=D))
        psi = np.linalg.eigh(start(d))[1][:, 0]
        assert np.linalg.norm(h1@psi - np.vdot(psi, h1@psi)*psi) > 0.1
        for (A, B), (a, b) in [((sc.Sz[1], sc.Sz[1]), (d.Sz[1], d.Sz[1])),
                               ((sc.Sx[0], sc.Sy[3]), (d.Sx[0], d.Sy[3]))]:
            ref, total, moment = lehmann(h1, psi, a, b)
            top = np.max(np.abs(ref))
            y = curve(sc, A, B, pad_bonds="full")
            assert np.max(np.abs(y - ref)) < 1e-4*max(top, 1e-2)
            p = taskdmrg.get_poles(sc, name=(A, B), delta=DELTA,
                                   pad_bonds="full")
            assert abs(np.sum(p["weight"]) + p["elastic"] - total) < 1e-5
            assert abs(np.sum(p["omega"]*p["weight"]) - moment) < 1e-5


def test_task_with_expanded_bonds_on_a_product_state():
    """expand_rounds="auto" from a product state, whose tangent space is
    small, reaches the curve of the dense sum."""
    n = 6
    sc, d = chain(n, "python"), Dense(n)
    chain_in_the_state_of(sc, field(sc), heisenberg(sc))
    psi = np.linalg.eigh(field(d))[1][:, 0]
    ref = lehmann(heisenberg(d), psi, d.Sz[2], d.Sz[2])[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        y = curve(sc, sc.Sz[2], sc.Sz[2], expand_bonds=16,
                  expand_rounds="auto")
    assert np.max(np.abs(y - ref)) < 3e-2*np.max(np.abs(ref))


@pytest.mark.parametrize("version", VERSIONS)
def test_task_on_a_supplied_ground_state_is_that_of_the_solve(version):
    """The same truncated ground state, solved and then set by hand. The
    elastic line is there in both."""
    sc = chain(8, version, maxm=8)
    sc.set_hamiltonian(heisenberg(sc))
    y = curve(sc, sc.Sz[1], sc.Sz[1])
    sc.set_gs(sc.get_gs().copy())
    z = curve(sc, sc.Sz[1], sc.Sz[1])
    assert np.max(np.abs(y - z)) < 1e-2*np.max(np.abs(y))


def test_poles_without_a_width_warn_on_such_a_state():
    """get_poles without delta takes the state as an eigenstate."""
    sc = chain(5, "python")
    chain_in_the_state_of(sc, field(sc), heisenberg(sc))
    with pytest.warns(RuntimeWarning, match="not an eigenstate"):
        taskdmrg.get_poles(sc, name=(sc.Sz[1], sc.Sz[1]), pad_bonds="full")


@pytest.mark.parametrize("version", VERSIONS)
def test_a_free_moment_is_no_reason_to_warn(version):
    """A free spin next to a truncated Heisenberg chain, its ground state
    set by hand. S^x of that spin only reaches the other member of the
    doublet, at zero energy, which says nothing about the state."""
    sc = chain(9, version, maxm=10)
    sc.set_hamiltonian(sum(S[i]*S[i + 1] for S in (sc.Sx, sc.Sy, sc.Sz)
                           for i in range(1, 8)))
    sc.set_gs(sc.get_gs().copy())
    assert energy_spread(sc) > 1e-5  # the state is truncated
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        p = taskdmrg.get_poles(sc, name=(sc.Sx[0], sc.Sx[0]))
    assert not any("not an eigenstate" in str(w.message) for w in wl)
    total = np.sum(p["weight"]) + p["elastic"]
    assert abs(total - 0.25) < 1e-6
    near = np.abs(p["omega"]) < 1e-2
    assert abs(np.sum(p["weight"][near]) + p["elastic"] - 0.25) < 1e-3


@pytest.mark.parametrize("version", VERSIONS + ["ED"])
def test_inverse_of_a_number(version):
    """A number is that number times the identity."""
    sc = chain(4, "python" if version == "ED" else version)
    sc.set_hamiltonian(heisenberg(sc))
    wf = sc.get_gs(mode="ED" if version == "ED" else "DMRG")
    for x in (2.5, 1.0 - 2.0j):
        y = sc.applyinverse(x, wf)
        assert abs(wf.dot(y) - 1.0/x) < 1e-10
        assert abs(y.dot(y) - 1.0/abs(x)**2) < 1e-10
    with pytest.raises(ZeroDivisionError):
        sc.applyinverse(0.0, wf)


@pytest.mark.parametrize("version", VERSIONS)
def test_variational_sweeps_that_end_while_moving_warn(version):
    """Three spinful orbitals with a long-range hopping at cvm_maxm=8, from
    a cold start. A weight that more sweeps change by more than
    cvm_weight_tol is not reported as converged, and where the truncation
    does not say so the warning names cvm_nsweeps."""
    n = 3
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    h = 0
    for C, Cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
        for i in range(n):
            for j in range(i + 1, n):
                t = (1.0 + 0.2*i)/(j - i)
                h = h + t*(Cd[i]*C[j] + Cd[j]*C[i])
    for i in range(n):
        h = h + 2.0*fc.Nup[i]*fc.Ndn[i] - (0.7 + 0.2*i)*(fc.Nup[i]+fc.Ndn[i])
        h = h + 0.2*(fc.Nup[i] - fc.Ndn[i])
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps, fc.cvm_maxm = 30, 20, 8
    fc.cvm_solver, fc.cvm_local_maxiter = "variational", 2000

    def run(nsweeps):
        fc.cvm_nsweeps = nsweeps
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            _, y, rep = fc.get_dynamical_correlator(
                name=(fc.Cdagdn[1], fc.Cdn[1]), es=np.array([0.8]),
                delta=0.27, submode="CVM", info=True)
        said = any("cvm_nsweeps" in str(w.message) for w in wl)
        return float(np.real(y[0])), rep, said

    ref, rep, said = run(40)
    assert not said
    y, rep, said = run(1)
    assert said and not rep["converged"][0]
    for k in (2, 3, 4, 6):
        y, rep, said = run(k)
        if abs(y/ref - 1) > fc.cvm_weight_tol:
            assert not rep["converged"][0]
            assert said or rep["truncation_loss"][0] > fc.cvm_weight_tol
