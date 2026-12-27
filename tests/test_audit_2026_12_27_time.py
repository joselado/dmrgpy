"""Evolution in real and in imaginary time (docs/audit_2026_12_27_hole_hunt.md,
findings 1, 20 and 30). The references are dense matrices written here."""
import warnings

import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import fermionchain, spinchain, timedependent

VERSIONS = [3, "python"]
SX = np.array([[0, 1], [1, 0]], dtype=complex)/2
SY = np.array([[0, -1j], [1j, 0]])/2
SZ = np.diag([.5, -.5]).astype(complex)


class Dense:
    """A matrix whose * is the matrix product, so that one function builds a
    Hamiltonian from the operators of a chain and from matrices"""
    def __init__(self, m): self.m = np.asarray(m, dtype=complex)

    def __mul__(self, o):
        return Dense(self.m @ o.m if isinstance(o, Dense) else self.m*o)

    def __rmul__(self, x): return Dense(x*self.m)

    def __add__(self, o):
        return Dense(self.m + (o.m if isinstance(o, Dense)
                               else o*np.eye(len(self.m))))
    __radd__ = __add__

    def __sub__(self, o): return self + (-1)*o

    def get_dagger(self): return Dense(self.m.conj().T)


def _kron(ops, n):
    out = np.eye(1, dtype=complex)
    for i in range(n):
        out = np.kron(out, ops.get(i, np.eye(2)))
    return Dense(out)


def _spins(n):
    return [[_kron({i: s}, n) for i in range(n)] for s in (SX, SY, SZ)]


def _fermions(n):
    a, z = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])
    c = [_kron({**{j: z for j in range(i)}, i: a}, n) for i in range(n)]
    return c, [x.get_dagger() for x in c]


def _product(h, psi, nt, dt):
    """The state after nt steps of exp(-i dt h(t in the middle)), with the
    norm of the start"""
    for k in range(nt):
        psi = expm(-1j*dt*h((k+.5)*dt).m) @ psi
        psi = psi/np.linalg.norm(psi)
    return psi


def _spin_model(X, Y, Z):
    """(H, a field that does not commute with it, a Hamiltonian for the
    start) of a chain with a Dzyaloshinskii-Moriya term, so a complex one"""
    n = len(X)
    h = sum(X[i]*X[i+1] + Y[i]*Y[i+1] + .7*Z[i]*Z[i+1]
            + .3*(X[i]*Y[i+1] - Y[i]*X[i+1]) for i in range(n-1))
    return (h, sum(Z) + .4*X[0],
            sum((-1)**i*Z[i] for i in range(n)) + .3*X[1])


def _fermion_model(C, D):
    """The same for fermions with complex hoppings, one over a site"""
    n = len(C)
    hop = sum(np.exp(.4j*i)*D[i]*C[i+1] for i in range(n-1))
    hop = hop + sum(.5*D[i]*C[i+2] for i in range(n-2))
    h = (hop + hop.get_dagger() + sum(.3*i*D[i]*C[i] for i in range(n))
         + .7*D[0]*C[0]*D[1]*C[1])
    N = sum(D[i]*C[i] for i in range(n))
    return h, N + .2*D[1]*C[1], h - 1.1*N


@pytest.mark.parametrize("version,method", [
    (3, "TDVP"), ("python", "TDVP"), (3, "TDVP_CBE"), (3, "TDVP_GSE"),
    (3, "TEBD")])
def test_the_phase_of_the_state_after_a_drive(version, method):
    """<psi(0)|psi(T)> after a ramp with a constant in h(t), with some steps
    of a constant h(t), and with loss, which keeps the norm (finding 30)"""
    n, nt, dt = 4, 10, .04
    for kind in ("spin", "fermion"):
        if kind == "spin":
            sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
            model, ops, mats = _spin_model, (sc.Sx, sc.Sy, sc.Sz), _spins(n)
        else:
            if method == "TEBD": continue  # no gates over a site
            sc = fermionchain.Fermionic_Chain(n, itensor_version=version)
            model, ops, mats = _fermion_model, (sc.C, sc.Cdag), _fermions(n)
        sc.tevol_method = method
        (h, v, p), (mh, mv, mp) = model(*ops), model(*mats)
        sc.set_hamiltonian(p)
        wf = sc.get_gs()
        g = np.linalg.eigh(mp.m)[1][:, 0]

        def drives(h, v):
            return [lambda t: h + (1.+2.*t)*v + 3.,
                    lambda t: h + v if t < .2 else 0.*v + 7.,
                    lambda t: h + (.5-.3j)*(1.+t)*v + (1.-.4j)]
        for ht, mt in zip(drives(h, v), drives(mh, mv)):
            out = timedependent.evolve_and_measure(
                sc, operator=ops[0][0]*ops[1][0], wf=wf, h=ht, nt=nt, dt=dt,
                return_wf=True)
            exact = np.vdot(g, _product(mt, g, nt, dt))
            assert abs(np.angle(exact)) > .1
            assert abs(wf.dot(out[2]) - exact) < 1e-4


def _late(H, psi, tau):
    """e^{-tau H} psi, normalized, from the levels that psi holds"""
    e, v = np.linalg.eig(H)
    c = np.linalg.solve(v, psi)
    keep = np.abs(c) > 1e-10*np.max(np.abs(c))
    e, v, c = e[keep], v[:, keep], c[keep]
    psi = v @ (c*np.exp(-tau*(e - np.min(e.real))))
    return psi/np.linalg.norm(psi)


@pytest.mark.parametrize("version", VERSIONS)
def test_a_level_that_the_start_does_not_hold(version):
    """Imaginary time of a non-Hermitian H, from starts that are odd under
    the reflection or the fermion parity, and from one with all the levels:
    the state is the exact one, or the call says that it is not (finding 20)"""
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)

    def spins(X, Y, Z, g):
        h = sum(X[i]*X[i+1] + Y[i]*Y[i+1] + .6*Z[i]*Z[i+1]
                for i in range(n-1)) + .37*sum(X)
        return h + .3j*(Z[0] + Z[n-1]) if g else h + .2*sum(Z)

    def fermions(C, D, g):
        a = sum(np.exp(.3j)*D[i]*C[i+1] for i in range(n-1)) + .25*C[0]*C[1]
        h = a + a.get_dagger() + sum(.8*D[i]*C[i]*D[i+1]*C[i+1]
                                     for i in range(n-1))
        return h + .4j*D[0]*C[0] if g else h

    def odd(X, Y, Z): return Z[0] - Z[n-1] + .3*(X[1] - X[n-2])
    def tilt(X, Y, Z): return .4*X[0] + .7*Z[1] + 1.
    def one(C, D): return C[1] + D[1] + .3*C[0]
    Ss, Sm, Fs, Fm = (sc.Sx, sc.Sy, sc.Sz), _spins(n), (fc.C, fc.Cdag), \
        _fermions(n)
    # chain, H, operators, matrices, start, [(tau, whether it leaves)]
    for c, h, S, M, A, runs in [
            (sc, spins, Ss, Sm, odd, [(25., False), (100., True)]),
            (sc, spins, Ss, Sm, tilt, [(100., False)]),
            (fc, fermions, Fs, Fm, one, [(120., True)])]:
        if version == "python":  # slower, one run
            if A is not odd: continue
            runs = runs[1:]
        c.set_hamiltonian(h(*S, False))
        wf = A(*S)*c.get_gs()
        g = A(*M).m @ np.linalg.eigh(h(*M, False).m)[1][:, 0]
        O, mO = S[1][1]*S[0][1], (M[1][1]*M[0][1]).m
        if c is sc: O, mO = S[0][1], M[0][1].m
        c.set_hamiltonian(h(*S, True))
        for tau, leaves in runs:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                y = c.evolve_imaginary_time_and_measure(O, wf, tau)[1][-1]
            psi = _late(h(*M, True).m, g, tau)
            right = abs(y - np.vdot(psi, mO @ psi)) < 1e-5
            assert right != leaves
            assert any("lowest level" in str(x.message) for x in w) == leaves
