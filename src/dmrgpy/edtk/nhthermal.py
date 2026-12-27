"""Spectra and quenches of ED from the thermal state of a non-Hermitian H.

With H|R_n> = E_n|R_n>, <L_n|H = E_n<L_n| and <L_n|R_m> = delta_nm the thermal
state is e^{-H/T}/Z = sum_n p_n |R_n><L_n|, p_n = e^{-E_n/T}/Z, whose averages
are those of vev(O, T=T). The correlator of the pair (A,B) is the resolvent of
the commutator with H in it,

    G(z) = Tr[rho A (z - [H, .])^-1 B]
         = sum_nm p_n <L_n|A|R_m><L_m|B|R_n>/(z - E_m + E_n),

and the density is i(G(w + i delta) - G(w - i delta))/(2 pi), the one of
dynamics.py at T=0 with the left states as the bras. It integrates to
Tr[rho A B] when every |Im(E_m - E_n)| is below delta. For a Hermitian H it is
the Lehmann sum of thermaldynamics.py.

The sum takes the eigenvectors of each symmetry block. Next to an exceptional
point they are nearly parallel, and G(z) comes from the Sylvester equation
(z - H) Y + Y H = B of the Schur forms there, which needs no eigenvectors.
"""
import numpy as np
from scipy import sparse
from scipy.linalg import expm, schur
from scipy.linalg.lapack import ztrsyl

from ..algebra import algebra
from . import eigenblocks

# the condition number of the eigenvectors above which they are not used: the
# error of a residue is about its square times the rounding
CONDITION = 1e5
# numbers of an array of poles times frequencies
_CHUNK = 1 << 23


class _Block():
    """One symmetry block of H, at the indices idx: e, R and L = R^-1, or its
    Schur form when R is ill conditioned"""
    def __init__(self, idx, h):
        self.idx, self.h = idx, np.asarray(h, dtype=np.complex128)
        e, R = np.linalg.eig(self.h)
        self.e = e
        self.good = np.linalg.cond(R) < CONDITION
        if self.good: self.R, self.L = R, np.linalg.inv(R)
        else: self.t, self.q = schur(self.h, output="complex")


def _blocks(ed):
    h = ed.get_hamiltonian()
    parts = eigenblocks.find_blocks(h) or [np.arange(h.shape[0])]
    if max(len(b) for b in parts) > algebra.maxsize:
        raise NotImplementedError(
            "a non-Hermitian Hamiltonian at T>0 needs symmetry blocks of at "
            "most %d states on ED" % algebra.maxsize)
    return [_Block(b, m) for b, m in
            zip(parts, eigenblocks._dense_blocks(h, parts))]


def _cols(ed):
    """The indices of the states of ed in the whole space, all of them
    without a conserved sector (the thermal chain of a Spinon_Chain)"""
    if ed._sector_cols is not None: return ed._sector_cols
    return np.arange(ed.get_hamiltonian().shape[0])


class Ensemble():
    """The thermal state of the ED object ed at T. full is the ED object of
    the whole space when the operators leave the conserved sector of ed."""
    def __init__(self, ed, T, full=None):
        if not T > 0.:
            raise ValueError("a thermal state needs T > 0, got T=%r" % (T,))
        self.initial = _blocks(ed)
        self.final = self.initial if full is None else _blocks(full)
        self.dim = (ed if full is None else full).get_hamiltonian().shape[0]
        cols = np.arange(self.dim) if full is None else _cols(ed)
        self.places = [cols[b.idx] for b in self.initial]
        self.T = T
        # this checks that Z does not vanish
        self.rho = eigenblocks._exponentials(
            ed.get_hamiltonian(), [b.idx for b in self.initial], T)
        self.e0 = min(np.min(b.e.real) for b in self.initial)
        self.Z = sum(np.sum(np.exp(-(b.e - self.e0)/T)) for b in self.initial)

    def _pairs(self, a, b):
        """The blocks (i, idx, rho, f, a_if, b_fi) that both operators
        connect"""
        a, b = sparse.csr_matrix(a), sparse.csr_matrix(b)
        for i, idx, rho in zip(self.initial, self.places, self.rho):
            af, bf = a[idx].tocsc(), b[:, idx].tocsr()
            for f in self.final:
                x, y = af[:, f.idx], bf[f.idx]
                if x.nnz and y.nnz:
                    yield i, rho, f, x.toarray(), y.toarray()

    def resolvent(self, a, b, zs):
        """G(z) of the matrices a, b at the complex frequencies zs"""
        zs = np.asarray(zs, dtype=np.complex128)
        out = np.zeros(len(zs), dtype=np.complex128)
        for i, rho, f, x, y in self._pairs(a, b):
            if i.good and f.good:
                p = np.exp(-(i.e - self.e0)/self.T)/self.Z
                m = (p[:, None]*(i.L @ x @ f.R)*(f.L @ y @ i.R).T).reshape(-1)
                d = (f.e[None, :] - i.e[:, None]).reshape(-1)
                m, d = m[m != 0], d[m != 0]
                n = max(1, _CHUNK//max(1, len(m)))
                for k in range(0, len(zs), n):
                    out[k:k + n] += (1./(zs[k:k + n, None] - d)) @ m
                continue
            ti, qi = (i.t, i.q) if not i.good else schur(i.h, output="complex")
            tf, qf = (f.t, f.q) if not f.good else schur(f.h, output="complex")
            left = (qi.conj().T @ rho @ x @ qf).T # of Tr[left^T Y]
            c = qf.conj().T @ y @ qi
            one = np.eye(len(tf))
            for k, z in enumerate(zs):
                s, scale, info = ztrsyl(z*one - tf, ti, c)
                out[k] += np.sum(left*s)/scale
        return out

    def matrix(self, power=1.0):
        """rho^power times Z^power, on the space of the operators, from the
        indices of the initial states"""
        n = [len(b.idx) for b in self.initial]
        out = np.zeros((self.dim, sum(n)), dtype=np.complex128)
        for b, idx in zip(self.initial, self.places):
            m = expm(-(b.h - self.e0*np.eye(len(b.h)))*power/self.T)
            out[np.ix_(idx, b.idx)] = m
        return out


def state_correlator(ed, wf, name, delta=2e-2,
                     es=np.linspace(-1.0, 10.0, 600)):
    """(es, S(w)) of submode="ED" at T=0 for a non-Hermitian H and the state
    wf of the ED object ed: i(G(w + i delta) - G(w - i delta))/(2 pi) with
    G(z) = <wf|A (z + E_0 - H)^-1 B|wf>, E_0 = <wf|H|wf> and <wf| the conjugate
    of wf, as the resolvent submodes have it. It is the sum over all the
    levels with their right and left eigenvectors, and next to an exceptional
    point the solve with the Schur form."""
    from scipy.linalg import solve_triangular
    es = np.asarray(es, dtype=float)
    v = np.asarray(wf, dtype=np.complex128).reshape(-1)
    v = v/np.linalg.norm(v)
    e0 = np.vdot(v, ed.get_hamiltonian() @ v)
    A, B = (ed.get_operator(x) for x in name)
    bra, ket = np.conj(algebra.dagger(A) @ v), np.asarray(B @ v)
    out = np.zeros(len(es), dtype=np.complex128)
    for b in _blocks(ed):
        x, y = bra[b.idx], ket[b.idx]
        if not (np.any(x) and np.any(y)): continue
        if b.good:
            m, d = (x @ b.R)*(b.L @ y), b.e - e0
            for k, w in enumerate(es):
                out[k] += np.sum(m*(1./(w + 1j*delta - d)
                                    - 1./(w - 1j*delta - d)))
            continue
        x, y, one = x @ b.q, b.q.conj().T @ y, np.eye(len(b.t))
        for k, w in enumerate(es):
            for s in (1., -1.):
                z = w + s*1j*delta + e0
                out[k] += s*(x @ solve_triangular(z*one - b.t, y))
    return es, 0.5j*out/np.pi


SUBMODES = ("ED", "INV", "CVM", "CVM_explicit", "KPM")


def correlator(ed, name, T, submode="ED", delta=None, es=None, full=None,
               **kwargs):
    """(es, S(w)) of the pair name for the thermal state of the ED object ed.
    full is the ED object of the whole space for a pair that leaves the
    conserved sector of ed. submode="KPM" is the density per area of the
    complex plane at z = w + i delta, as at T=0 (nonhermitian/kpm.py)."""
    from ..cvm import check_delta
    if submode not in SUBMODES:
        raise NotImplementedError(
            "get_dynamical_correlator: submode=%r has no version for a "
            "non-Hermitian Hamiltonian at T>0 on ED, which has %s"
            % (submode, ", ".join(SUBMODES)))
    if submode == "KPM":
        delta = 1e-1 if delta is None else delta
        es = np.linspace(0., 5., 300) if es is None else np.asarray(es)
    else:
        delta = 2e-2 if delta is None else delta
        es = np.linspace(-1., 10., 600) if es is None else np.asarray(es)
        kwargs.pop("rtol", None) # of the Krylov solve of CVM at T=0
        if kwargs:
            raise TypeError("get_dynamical_correlator: unknown keyword(s) %s "
                            "at T>0" % ", ".join(sorted(kwargs)))
    check_delta(delta)
    ens = Ensemble(ed, T, full=full)
    if full is None: full = ed
    A, B = (full.get_operator(x) for x in name)
    if submode == "KPM":
        return es, _nhkpm(ens, ed, full, A, B, es + 1j*delta, **kwargs)
    es = np.asarray(es, dtype=float)
    return es, 0.5j*(ens.resolvent(A, B, es + 1j*delta)
                     - ens.resolvent(A, B, es - 1j*delta))/np.pi


def _nhkpm(ens, ed, full, A, B, zs, E_max=None, n=200, kernel="jackson"):
    """The non-Hermitian KPM of the commutator with H, a matrix on the doubled
    space, from B e^{-H/(2T)} to A^dagger e^{-H^dagger/(2T)}"""
    from ..algebra import kpm
    from ..nonhermitian.kpm import band_of_matrix, _bounded, check_moments
    h = sparse.csr_matrix(full.get_hamiltonian())
    # H - H^T has the levels E_m - E_n, and twice the widths of H
    E_max = _bounded(E_max, lambda: (2.*band_of_matrix(h)[0], 0.), zs, n,
                     float(np.imag(zs[0])))
    h0 = sparse.csr_matrix(ed.get_hamiltonian())
    half = ens.matrix(0.5)
    ket = B @ half
    # <L| = <1|e^{-H/(2T)}: the ket is its adjoint, on the same places
    left = np.zeros_like(half)
    cols = np.arange(ens.dim) if full is ed else _cols(ed)
    left[cols] = half[cols].conj().T
    bra = algebra.dagger(sparse.csr_matrix(A)) @ left
    L = (sparse.kron(h, sparse.identity(h0.shape[0]))
         - sparse.kron(sparse.identity(h.shape[0]), h0.T)).tocsc()
    ket, bra = np.asarray(ket).reshape(-1), np.asarray(bra).reshape(-1)
    return np.array([kpm.get_spec_kpm_nh(L, z, ket, bra, E_max, n=n,
                                         kernel=kernel, check=check_moments)
                     for z in zs])/ens.Z


def green_function(ed, es, delta, A, B, T, full=None):
    """G^R of get_gr at T>0 for a non-Hermitian H"""
    ens = Ensemble(ed, T, full=full)
    a, b = ((ed if full is None else full).get_operator(x) for x in (A, B))
    zs = np.asarray(es) + 1j*delta
    return ens.resolvent(a, b, zs) - ens.resolvent(b, a, -zs)


def density_matrix(ed, T):
    """e^{-H/T}/Z as a dense matrix"""
    ens = Ensemble(ed, T)
    out = np.zeros((ens.dim, ens.dim), dtype=np.complex128)
    for idx, r in zip(ens.places, ens.rho):
        out[np.ix_(idx, idx)] = r
    return out


def evolve_and_measure(ed, h, operator, T, nt, dt, A=None, full=None):
    """timedependent.thermal_evolve_and_measure for the thermal state of a
    non-Hermitian H: the trace of rho(t) = e^{-iht} rho(0) e^{ih^dagger t} is
    kept at its first value, and for a Hermitian h it stays there by itself"""
    rho = density_matrix(ed, T)
    if full is not None:
        out = np.zeros((full.sector_dimension(),)*2, dtype=np.complex128)
        out[np.ix_(_cols(ed), _cols(ed))] = rho
        ed, rho = full, out
    if A is not None:
        a = ed.MO2matrix(A)
        rho = np.asarray(a @ rho)
        rho = np.asarray(a.conj() @ rho.T).T # rho A^dagger
    many = isinstance(operator, (list, tuple))
    from ..timedependent import driven_hamiltonian
    if driven_hamiltonian(h): # Tr[U^dagger O U rho] with U(t) from 1
        from .timedependent import driven_series
        one = np.eye(rho.shape[0], dtype=np.complex128)
        out = driven_series(ed, h, [ed.MO2matrix(x) for x in (
            operator if many else [operator])] + [one], rho, one, dt, int(nt))
        n0 = np.trace(rho)
        if abs(n0) > 0.: out = out/out[:, -1:]*n0
        return dt*np.arange(int(nt)), (out[:, :-1] if many else out[:, 0])
    Os = [sparse.csr_matrix(ed.MO2matrix(x)).T
          for x in (operator if many else [operator])]
    hm = algebra.todense(ed.MO2matrix(h))
    step = expm(-1j*dt*np.asarray(hm))
    ts = dt*np.arange(int(nt))
    n0 = np.trace(rho)
    keep = not algebra.is_hermitian(ed.MO2matrix(h)) and abs(n0) > 0.
    out = np.zeros((len(ts), len(Os)), dtype=np.complex128)
    for k in range(len(ts)):
        out[k] = [O.multiply(rho).sum() for O in Os]
        rho = step @ rho @ step.conj().T
        if keep: rho = rho*(n0/np.trace(rho))
    return ts, (out if many else out[:, 0])


def evolution_DC(ed, name, T, nt=100, dt=0.01, full=None):
    """Tr[rho A e^{iHt} B e^{-iHt}] for a non-Hermitian H"""
    h0 = np.asarray(algebra.todense(ed.get_hamiltonian()))
    rho, big = density_matrix(ed, T), h0
    cols = np.arange(len(h0))
    if full is not None:
        big = np.asarray(algebra.todense(full.get_hamiltonian()))
        cols, ed = _cols(ed), full
    a, b = (sparse.csr_matrix(ed.MO2matrix(x)) for x in name)
    row = np.asarray((rho @ a[cols].toarray()))
    y = b[:, cols].toarray()
    up, down = expm(1j*dt*big), expm(-1j*dt*h0)
    ts = dt*np.arange(int(nt))
    out = np.zeros(len(ts), dtype=np.complex128)
    for k in range(len(ts)):
        out[k] = np.sum(row.T*y)
        y = up @ y @ down
    return ts, out


def distribution(ed, X, T, delta=2e-1, scale="auto", mode="full"):
    """The distribution of method="INV" at T>0: sum_k <k|rho|k> times a
    Lorentzian at x_k, over the eigenstates k of X"""
    from .distribution import _kpm_scale
    if mode != "full":
        raise ValueError("distribution_inversion: unknown mode %r" % mode)
    scale = _kpm_scale(X, scale, delta)
    es = np.linspace(-scale, scale, 5*int(scale/delta))
    x, u = np.linalg.eigh(np.asarray(algebra.todense(X)))
    p = np.sum(u.conj()*(density_matrix(ed, T) @ u), axis=0)
    return es, (delta/np.pi/((es[:, None] - x)**2 + delta**2)) @ p
