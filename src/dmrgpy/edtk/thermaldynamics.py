"""The dynamical correlator of ED at T>0 by the submodes of T=0.

With |Psi> = sum_n sqrt(p_n) |n>|n*>, p_n the Boltzmann weights, the thermal
correlator is the one of the state |Psi> under L = H - H^T, H^T on the second
space, as on DMRG (thermalmps.thermal_correlator): L|Psi> = 0, and
|m>|n*> has the energy E_m - E_n. In this basis L is diagonal and an operator
on |Psi> is the array sqrt(p_n) <m|B|n>, so each submode of T=0 runs on the
doubled space at the cost of one array operation per product with L. Its
kernel, its keywords and the meaning of delta are those of T=0.

KPM needs only the moments sum_k M_k T_j(x_k) of the poles (thermal_moments),
TD takes the real-time route on Doubled, an object with the calls of an
EDchain that this route uses, and ROOTN with nkry= runs its recursion. TDZ is TD without linear
prediction: its contour only keeps the bond dimension of an MPS low, and the
evolution is exact here. The submodes that converge to the Lorentzian sum
(INV, CVM, CVMimag, ROOTN, TASK) give the exact Lehmann sum of submode="ED".
"""
import numpy as np
from scipy import sparse

from ..algebra import algebra, kpm
from .dynamics import lehmann_terms
from .edchain import EDOperator, State

# the submodes whose result is the exact Lorentzian sum
EXACT = ("ED", "INV", "CVM", "CVM_explicit", "CVMimag", "TASK")
SUBMODES = EXACT + ("KPM", "TD", "TDZ", "ROOTN", "EX")


class Ensemble():
    """The thermal states of an ED object and the final states.

    initial: the eigenstates n with their energies from the lowest one and
    their weights p_n (BlockEigen.states). final: the BlockEigen of the
    states m, those of the same space, or those of the full space when an
    operator leaves the conserved sector of the thermal state. e0: the
    lowest energy of the thermal state."""
    def __init__(self, ed, T, full=None):
        from .eigenblocks import all_pairs
        if not T > 0.:
            raise ValueError("a thermal state needs T > 0, got T=%r" % (T,))
        be = all_pairs(ed)
        self.e0 = np.min(be.e)
        p = np.exp(-(be.e - self.e0)/T)
        self.initial = be.states(be.e - self.e0, p/np.sum(p),
                                 cols=None if full is None
                                 else ed._sector_cols)
        self.final = be if full is None else all_pairs(full)

    def bandwidth(self):
        """The width of the band of the final states"""
        return float(np.max(self.final.e) - np.min(self.final.e))

    def norm(self, op):
        """||O|Psi>||, the square root of Tr[rho O^dagger O]"""
        op = sparse.csc_matrix(op)
        return np.sqrt(sum(np.sum(np.abs(op[:, idx] @ v)**2 @ p)
                           for idx, v, _, p in self.initial))

    def poles(self, a, b):
        """(x, bra, ket) of the pair (a,b): the energies E_m - E_n, and
        sqrt(p_n) <n|a|m> and sqrt(p_n) <m|b|n>"""
        xs, bras, kets = [np.zeros(0)], [np.zeros(0)], [np.zeros(0)]
        for ei, p, ej, A, B in lehmann_terms(self.initial, self.final,
                                             self.e0, a, b):
            r = np.sqrt(p)[:, None]
            xs.append((ej[None, :] - ei[:, None]).reshape(-1))
            bras.append((r*A).reshape(-1))
            kets.append((r*B.T).reshape(-1))
        return tuple(np.concatenate(x) for x in (xs, bras, kets))


# -- KPM -----------------------------------------------------------------

def chebyshev_moments(x, M, n):
    """sum_k M_k T_j(x_k) for j = 0..n-1 and x_k in [-1,1], to rounding.

    With x = cos(t), T_j(x) = cos(j t). The angles are sorted into 4n bins
    of equal width, cos(j t) is expanded around the centre of its bin, where
    |j (t - centre)| < pi/8, so 16 terms reach rounding, and each term is one
    cosine or sine transform over the bins."""
    from math import factorial
    from scipy.fft import dct, dst
    nb = 4*n
    t = np.arccos(np.clip(x, -1., 1.))*nb/np.pi
    b = np.clip(t.astype(np.int64), 0, nb - 1)
    t = (t - b - 0.5)*np.pi/nb
    j = np.arange(n)
    out = np.zeros(n, dtype=np.complex128)
    parts = [(1., np.array(np.real(M), dtype=float))]
    if np.iscomplexobj(M) and np.any(np.imag(M)):
        parts.append((1j, np.array(np.imag(M), dtype=float)))
    for c, v in parts:
        for p in range(16):
            m = np.bincount(b, weights=v, minlength=nb)
            if p % 2 == 0: # sum over the bins of m cos(j centre)
                s = 0.5*dct(m, type=2)[:n]
            else: # and of m sin(j centre)
                s = np.concatenate([[0.], 0.5*dst(m, type=2)[:n - 1]])
            sign = (1., -1., -1., 1.)[p % 4]
            out += c*sign*s*j.astype(float)**p/factorial(p)
            v = v*t
    return out


def thermal_moments(ens, a, b, settings, delta=1e-1):
    """(mus, emin, emax, scale, n, delta), the KPM moments of the pair (a,b)
    in the form of kpmdmrg.dynamical_correlator_moments, on the window of
    the DMRG route: the band [-W, W] of L, W the bandwidth of H."""
    from ..kpmdmrg import BandEdge
    from .dynamics import check_kpm_settings, extrapolate_moments
    check_kpm_settings(settings)
    kpm_scale = getattr(settings, "kpm_scale", 0.7)
    n_scale = getattr(settings, "kpm_n_scale", 1)
    extrapolate = getattr(settings, "kpm_extrapolate", False)
    if extrapolate:
        delta = delta*settings.kpm_extrapolate_factor
    W = ens.bandwidth()
    half = max(2.*W, 10.*delta)*kpm_scale
    n = kpm.polynomials_for_broadening(half, delta, n_scale=n_scale)
    x, bra, ket = ens.poles(a, b)
    if np.any(np.abs(x) > half*(1. + 1e-12)):
        raise RuntimeError(kpm.KPM_DIVERGENCE_MESSAGE)
    mus = chebyshev_moments(x/half, bra*ket, n)
    if extrapolate:
        mus = extrapolate_moments(settings, mus,
                                  ens.norm(algebra.dagger(a))*ens.norm(b))
    return mus, BandEdge(-W, 0.), W, 1./half, n, delta


def _kpm(ens, a, b, settings, delta=1e-1, es=np.linspace(-1., 10, 400),
         kernel="jackson", hodc_order=6, hodc_eta=None):
    from ..kpmdmrg import dynamical_correlator_from_moments
    out = thermal_moments(ens, a, b, settings, delta)
    return dynamical_correlator_from_moments(
        *out[:5], es, kernel=kernel, delta=out[5], hodc_order=hodc_order,
        hodc_eta=hodc_eta)


# -- real time -----------------------------------------------------------

class Doubled():
    """The doubled space with the calls of an EDchain that the TD submode
    uses (timedependent.dynamical_correlator with mode="ED").

    The basis is |m>|n*> over the pairs of blocks that the operators and the
    identity connect. |Psi> is the ground state and L the Hamiltonian. An
    operator is defined by what it gives on |Psi> (_Applied)."""
    def __init__(self, ens, ops):
        self.ens = ens
        self.e0 = 0.
        dim = ens.final.dim
        one = sparse.identity(dim, format="csr")
        self.blocks = {}
        size = 0
        for O in [one] + [sparse.csr_matrix(o) for o in ops]:
            for i, (idx, v, e, _) in enumerate(ens.initial):
                rows = np.unique(sparse.coo_matrix(O[:, idx]).row)
                for c in np.unique(ens.final.label[rows]):
                    if (i, c) not in self.blocks:
                        self.blocks[(i, c)] = size
                        size += len(e)*len(ens.final.blocks[c])
        x = np.zeros(size)
        for (i, c), k in self.blocks.items():
            y = (ens.final.e[ens.final.levels[c]] - ens.e0)[:, None] \
                - ens.initial[i][2][None, :]
            x[k:k + y.size] = y.reshape(-1)
        self.hamiltonian = sparse.diags(x, format="csr")
        self.psi = self.on_state(one)

    def on_state(self, O):
        """O|Psi>, the array sqrt(p_n) <m|O|n>"""
        O = sparse.csc_matrix(O)
        out = np.zeros(self.hamiltonian.shape[0], dtype=np.complex128)
        for i, (idx, v, _, p) in enumerate(self.ens.initial):
            w = np.asarray(O[:, idx] @ (v*np.sqrt(p)))
            for c, rows in enumerate(self.ens.final.blocks):
                k = self.blocks.get((i, c))
                if k is None: continue
                y = np.conjugate(self.ens.final.U[c]).T @ w[rows]
                out[k:k + y.size] = y.reshape(-1)
        return out

    def get_gs(self): return State(self.psi, self)
    def get_gs_array(self): return self.psi
    def get_ED_obj(self): return self
    def get_hamiltonian(self): return self.hamiltonian
    def MO2matrix(self, O): return O # L, or an operator of the pair
    get_operator = MO2matrix


class _Applied(EDOperator):
    """An operator O of the physical space on Doubled, as O|Psi> and
    <Psi|O. SO is its matrix on the physical space."""
    __array_ufunc__ = None # v @ O comes to __rmatmul__
    def __init__(self, O, space):
        self.MBO, self.SO = space, sparse.csr_matrix(O)
    def _check(self, v):
        if not np.array_equal(v, self.MBO.psi):
            raise ValueError("this operator acts on the thermal state only")
    def __matmul__(self, v):
        self._check(v)
        return self.MBO.on_state(self.SO)
    def __rmatmul__(self, v):
        self._check(np.conjugate(v))
        return np.conjugate(self.MBO.on_state(algebra.dagger(self.SO)))
    def get_dagger(self): return _Applied(algebra.dagger(self.SO), self.MBO)


def tdz_keywords(kwargs):
    """The keywords of TD for a TDZ call: the contour (alpha0, n_max) has
    nothing to do in an exact evolution, and tmax gives the steps"""
    kwargs = dict(kwargs)
    kwargs.pop("alpha0", None)
    kwargs.pop("n_max", None)
    tmax = kwargs.pop("tmax", None)
    if tmax is not None and kwargs.get("nt") is None: # nt = periods/delta/dt
        kwargs["damping_periods"] = tmax*kwargs.setdefault("delta", 5e-2) \
                *(1. + 1e-9)
    kwargs.setdefault("predict", False)
    return kwargs


def _td(ens, a, b, **kwargs):
    from .. import timedependent
    space = Doubled(ens, [b, algebra.dagger(a)])
    return timedependent.dynamical_correlator(
        space, mode="ED", name=[_Applied(a, space), _Applied(b, space)],
        wf0=space.psi, e0=0., **kwargs)


# -- the resolvents --------------------------------------------------------

def _rootn(ens, a, b, nkry, N=8, delta=1e-1, es=np.linspace(-1., 10, 400)):
    """The root-N recursion at the Krylov dimension nkry: the poles are the
    space, and the thermal state one more dimension that a and b act on"""
    from ..algebra.rootn import rootn_correlator
    x, bra, ket = ens.poles(a, b)
    if len(x) == 0: return es, np.zeros(len(es), dtype=np.complex128)
    return es, rootn_correlator(sparse.diags(x, format="csr"), np.ones(1), 0.,
                                bra[None, :], ket[:, None], es, delta, N=N,
                                nkry=nkry)


def lehmann(ens, a, b, delta=2e-2, es=np.linspace(-1.0, 10.0, 600)):
    """The exact sum over the pairs of states"""
    from .dynamics import lehmann_density
    return es, lehmann_density(ens.initial, ens.final, ens.e0, a, b, es, delta)


def check_submode(submode):
    """Refuse a submode with no thermal version on ED"""
    if submode not in SUBMODES:
        raise NotImplementedError(
            "get_dynamical_correlator: submode=%r has no version on ED at "
            "T>0, which has %s" % (submode, ", ".join(SUBMODES)))


def correlator(ens, a, b, submode, settings, **kwargs):
    """(es, S(w)) of the pair of matrices (a,b) by the submode. settings
    holds the kpm_ settings of the chain."""
    if submode == "KPM": return _kpm(ens, a, b, settings, **kwargs)
    if submode == "TD": return _td(ens, a, b, **kwargs)
    if submode == "TDZ": return _td(ens, a, b, **tdz_keywords(kwargs))
    if submode == "ROOTN":
        nkry, N = kwargs.pop("nkry", None), kwargs.pop("N", 8)
        kwargs.setdefault("delta", 1e-1)
        kwargs.setdefault("es", np.linspace(-1., 10, 400))
        # the converged recursion is the exact sum
        if nkry is not None: return _rootn(ens, a, b, nkry, N=N, **kwargs)
    return lehmann(ens, a, b, **kwargs)
