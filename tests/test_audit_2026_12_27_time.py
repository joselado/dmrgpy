"""Evolution in real and in imaginary time (docs/audit_2026_12_27_hole_hunt.md,
findings 1, 20 and 30). The references are dense matrices written here."""
import warnings

import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import fermionchain, mpsinterop, spinchain, timedependent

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


def _vector(wf):
    """The dense vector of an MPS"""
    out = np.ones((1, 1), dtype=complex)
    for a in mpsinterop.export_arrays(wf):
        out = np.tensordot(out, a, axes=(1, 0)).reshape(-1, a.shape[2])
    return out[:, 0]


def _drives(h, x, z, dt):
    """{name: (h(t), whether the steps dt are good enough)} on 0 < t < 3,
    each one with a change of h(t) that is over before the last step or
    begins after the first one"""
    def bell(t, t0, s): return np.exp(-((t-t0)/s)**2)
    inside = 10.77*dt  # a quarter of a step after the middle of a step
    slow = 2*np.pi/3.
    return {
        "pulse": (lambda t: h + 5.*bell(t, 1.5, .25)*np.cos(12.*t)*x
                  + 5.*bell(t, 1.5, .25)*np.sin(5.*t)*z, dt < .1),
        "short pulse": (lambda t: h + 20.*bell(t, inside, .1*dt)*x, False),
        "period of half a step": (
            lambda t: h + .8*np.cos(4.*np.pi*t/dt)*x, False),
        "steps": (lambda t: h + (.6*x if .9 < t < 2.1 else 0.*x), True),
        "slow": (lambda t: h + .3*np.sin(slow*t)*x + .1*t*z, True),
        "constant": (lambda t: h + 0.*x, True)}


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("kind", ["spin", "fermion"])
def test_the_step_error_of_a_drive_inside_the_run(version, kind):
    """The estimate is above the error of the state, and a run with a
    changing h(t) that the steps do not follow is not converged (finding 1)"""
    n, dt = 4, .15
    if kind == "spin":
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        ops, mats, model = (sc.Sx, sc.Sy, sc.Sz), _spins(n), _spin_model
    else:
        sc = fermionchain.Fermionic_Chain(n, itensor_version=version)
        ops, mats, model = (sc.C, sc.Cdag), _fermions(n), _fermion_model

    def parts(S):  # H, a term that does not commute with it, another one
        h, v, p = model(*S)
        if kind == "spin": return h, sum(S[0]), sum(S[2]), p
        hop = sum(1j*S[1][i]*S[0][i+1] for i in range(n-1))
        return h, hop + hop.get_dagger(), v, p
    (h, x, z, p), (mh, mx, mz, mp) = parts(ops), parts(mats)
    sc.set_hamiltonian(p)
    wf = sc.get_gs()
    g = np.linalg.eigh(mp.m)[1][:, 0]
    O, mO = ops[0][0]*ops[1][0], mats[0][0]*mats[1][0]
    runs = [(name, dt) for name in _drives(h, x, z, dt)] + [("pulse", dt/4)]
    if version == "python": runs = runs[:3] + runs[4:5]  # slower
    for name, d in runs:
        nt = int(round(3./d))
        (ht, good), (mt, _) = [_drives(*a, d)[name]
                               for a in ((h, x, z), (mh, mx, mz))]
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, y, state, info = timedependent.evolve_and_measure(
                sc, operator=O, wf=wf, h=ht, nt=nt, dt=d, return_wf=True,
                info=True)
        m = 40 if d == dt else 10  # the exact evolution, in m parts a step
        exact, ref = g, []
        for k in range(nt):
            ref.append(np.vdot(exact, mO.m @ exact))
            exact = _product(lambda t: mt(k*d + t), exact, m, d/m)
        error = np.sqrt(max(0., 2. - 2.*abs(np.vdot(exact, _vector(state)))))
        assert error < info["step_error"] + 1e-5, name
        assert info["converged"] == good, name
        assert bool(w) != good, name
        if good: assert np.max(np.abs(y - ref)) < 6e-3, name
        elif d == dt: assert max(error, np.max(np.abs(y - ref))) > 1e-2, name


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
            runs = [(70., True)]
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


@pytest.mark.parametrize("loss", [0., 0.4])
def test_correlator_in_a_given_state_on_a_chain_that_never_solved(loss):
    """The origin of the energy of evolution_DC on ED is E0 also after
    set_gs(), with the imaginary part of E0 under a loss"""
    def chain():
        sc = spinchain.Spin_Chain(["S=1/2"]*3)
        h = 0.35*sc.Sz[0] + 0.2*sc.Sx[2] - 1j*loss*(sc.Sz[1] + 0.5)
        for i in range(2):
            h = h + (1. + 0.3*i)*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                                  + sc.Sz[i]*sc.Sz[i+1])
        sc.set_hamiltonian(h)
        return sc, h
    other, _ = chain()
    other.set_hamiltonian(other.Sx[0]*other.Sx[1] + 0.4*other.Sz[1]
                          + other.Sx[1]*other.Sx[2] + 0.1*other.Sz[0])
    w = other.get_gs(mode="ED")
    sc, h = chain()
    sc.set_gs(w)
    ts, cs = timedependent.evolution_DC(sc, name=(sc.Sx[0], sc.Sy[2]),
                                        mode="ED", wf0=w, nt=8, dt=0.1)
    ed = sc.get_ED_obj()
    H, A, B = [np.asarray(ed.MO2matrix(o).todense())
               for o in (h, sc.Sx[0], sc.Sy[2])]
    es = np.linalg.eigvals(H)
    v = ed.state_vector(w, "w").reshape(-1)
    H = H - es[np.argmin(es.real)]*np.eye(8)
    exact = [v.conj() @ A @ expm(1j*t*H) @ B @ v for t in ts]
    assert np.max(np.abs(cs - exact)) < 1e-8
