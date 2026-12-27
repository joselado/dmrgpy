"""Relaxation of the ESR-STM master equation.

The rate from n to m is the Korringa rate of eq. 42 of arXiv:2606.27830,

    Gamma_{n->m} = g K[m, n] phi(E_n - E_m),  phi(x) = x/(1 - exp(-x/kT)),

so phi(x) = x for x >> kT (emission), x exp(-|x|/kT) for absorption, and
kT at x = 0. It obeys detailed balance at T, so the stationary populations
without drive are the Boltzmann ones. The scale g is fixed by T1, the
relaxation time of the tip spin, a free spin 1/2 on the tip site at the
energy eps0 = h f_ref: for that spin K = w/2 between its two states, w the
weight of the tip site in K (site_weights), and

    1/T1 = Gamma_up + Gamma_down = (g w/2) eps0 coth(eps0/2kT).

So T1 is that of the tip spin whatever its weight, and only the ratios of
the weights matter. A tip site of weight 0 relaxes only through the others,
and g is then fixed for a site of weight 1.

Every coherence rho_nm decays at gamma_nm = (Gamma_n + Gamma_m)/2 +
1/Tphi, Gamma_n the total rate out of n and Tphi the pure dephasing time,
which the free spin fixes too: 1/T2 = 1/(2 T1) + 1/Tphi.

These rates come from one jump operator for each site k and component a,

    L_ka = sum_mn sqrt(g w_k phi(E_n - E_m)) c(E_n - E_m) <m|S^a_k|n> |m><n|,

with nothing split between pairs of eigenstates (Relaxation). When S_k moves
n to n' and m to m', the coherence rho_nm goes to rho_n'm' at the rate
sum_ka L_ka[n', n] L_ka[m', m]^*. This transfer matters when the two lines
are closer than their width: for a tip spin next to a spin it is not coupled
to, the flip of the neighbour moves the coherence of the tip spin to its
partner line at the same frequency, and nothing is lost. Taking each jump
between one pair of eigenstates counted it as a loss, which lowered the line
of a free spin next to four others to 0.596 of the Bloch value
(docs/audit_2026_12_27_hole_hunt.md, finding 21). For lines split by
delta >> gamma the transfer averages out as (gamma/delta)^2, and what is left
is the rate equation of eq. 42. Three properties hold for any spectrum:

- The density matrix stays positive, since this is a Lindblad form.
- The Gibbs state is stationary. phi(-x) = exp(-x/kT) phi(x) makes the
  transfer obey detailed balance between coherences too, and the coherent
  term B of Relaxation.decay (of the size of a rate, between levels m, m'
  only through tanh((E_m - E_m')/4kT)) cancels what is left.
- It is the full Redfield equation of the same Korringa kernel (no Lamb
  shift) with sqrt(phi(x) phi(x')) for (phi(x) + phi(x'))/2: the two agree to
  1e-7 of the peak on two spins, and the second one is not positive.

A window on x - x' (a partial secular form) was measured too: it brings
nothing, and costs 1e-3 of the peak when it is 30 widths wide.

c(x)^2 = 1 - exp(-x^2/2 w0^2) removes the jumps at zero frequency, w0 the
width h/(pi T2) of a free-spin line. T2 is an input and holds the dephasing
by S^z_k of a free spin, so the diagonal elements of S^a_k do not enter
L_ka. Inside a level the diagonal and the off-diagonal elements of S^z_k are
the same noise in two bases, so both must go together, or two equal spins
with a vanishing exchange (eigenstates S and T0) would not give the line of
one free spin. The pure dephasing of rho_nm is (1/Tphi) c(E_n - E_m)^2 for
the same reason. For levels split by more than a few widths c = 1.

Rates are in 1/ns when T1 and T2 are in ns.
"""
import numpy as np


def phi(x, kT):
    """x/(1 - exp(-x/kT)), the thermal factor of a Korringa rate; max(x, 0)
    at kT = 0."""
    x = np.asarray(x, dtype=float)
    if kT == 0.:
        return np.maximum(x, 0.)
    out = np.empty_like(x)
    u = x/kT
    small = np.abs(u) < 1e-8
    out[small] = kT*(1. + 0.5*u[small])
    big = ~small
    out[big] = x[big]/(-np.expm1(-u[big]))
    return out


def korringa_scale(T1, eps0, kT, weight=1.):
    """g such that a free spin 1/2 with splitting eps0, on a site of weight
    `weight` in the Korringa kernel, relaxes in T1. A weight of 0 leaves g
    as for a site of weight 1."""
    if not eps0 > 0.:
        raise ValueError("the reference energy h*f_ref must be above zero, "
                         "got %r" % (eps0,))
    c = 1. if kT == 0. else 1./np.tanh(eps0/(2.*kT))
    g = 2./(T1*eps0*c)
    if weight > 0.:
        g = g/weight
    return g


def dephasing_rate(T1, T2):
    """1/Tphi = 1/T2 - 1/(2 T1), the pure dephasing of the free spin"""
    if not (T1 > 0. and T2 > 0.):
        raise ValueError("T1 and T2 must be positive, got %r and %r"
                         % (T1, T2))
    r = 1./T2 - 0.5/T1
    if r < -1e-12/T2:
        raise ValueError("T2 cannot exceed 2*T1 (T1=%g, T2=%g)" % (T1, T2))
    return max(r, 0.)


def rate_matrix(e, K, g, kT):
    """Gamma[m, n], the rate from n to m (zero diagonal)"""
    x = e[:, None] - e[None, :] # x[n, m] = E_n - E_m
    G = g*K*phi(x, kT).T # Gamma[m, n] = g K[m, n] phi(E_n - E_m)
    np.fill_diagonal(G, 0.)
    return G


class Relaxation():
    """The relaxation of the density matrix in the basis of the kept
    eigenstates of spec (spectrum.ESRSpectrum), for the scale g, the pure
    dephasing rate gphi and w0, the width in energy below which two levels
    are not resolved:

        D[rho] = sum_j L_j rho L_j^dag - E rho - rho E^dag - deph*rho,

    L_j the jump operators of the header. Gamma[m, n] = sum_j |L_j[m, n]|^2
    are the rates between the populations, out the total rate out of each
    state, deph[n, m] the pure dephasing and gam[n, m] the decay rate of
    rho_nm."""
    def __init__(self, spec, g, gphi, kT, w0):
        self.spec, self.g, self.kT = spec, g, kT
        e = spec.e
        self.x = e[None, :] - e[:, None] # x[m, n] = E_n - E_m
        far = -np.expm1(-0.5*(self.x/w0)**2) # c^2, exactly 1 for x >> w0
        self.Gamma = rate_matrix(e, spec.K, g, kT)*far
        self.out = self.Gamma.sum(axis=0)
        self.deph = gphi*far
        self.gam = 0.5*(self.out[:, None] + self.out[None, :]) + self.deph
        self._far = far
        self._E = None

    def jumps(self):
        """The jump operators L_j, one at a time: S^z_k, S^+_k and S^-_k of
        every site that relaxes, the last two with 1/sqrt(2), since
        sum_{a=x,y} S^a rho S^a = (S^+ rho S^- + S^- rho S^+)/2"""
        amp = np.sqrt(self.g*phi(self.x, self.kT)*self._far)
        for w, z, p in self.spec.site_operators():
            yield (np.sqrt(w)*amp)*z
            a = np.sqrt(0.5*w)*amp
            yield a*p
            yield a*(p.conj().T if np.iscomplexobj(p) else p.T)

    def decay(self):
        """E = N/2 + i B, N = sum_j L_j^dag L_j and B the Hermitian matrix
        B[m, n] = (i/2) tanh((E_m - E_n)/4kT) N[m, n], with which the Gibbs
        state is exactly stationary. At kT = 0 it is stationary without B."""
        if self._E is None:
            N = 0.
            for L in self.jumps():
                N = N + (L.conj().T if np.iscomplexobj(L) else L.T) @ L
            self._E = 0.5*N
            if self.kT > 0.:
                self._E = self._E*(1. + np.tanh(self.x/(4.*self.kT)))
        return self._E


def generator(Gamma):
    """R with dp/dt = R p: R[m, n] = Gamma[m, n], R[n, n] = -sum_m Gamma[m, n]"""
    R = Gamma.copy()
    R[np.diag_indices_from(R)] = -Gamma.sum(axis=0)
    return R


def stationary(e, kT):
    """The Boltzmann populations of the kept states, one-hot on the lowest at
    kT = 0 (the caller checks that it is not degenerate)"""
    if kT == 0.:
        p = np.zeros(len(e))
        p[np.argmin(e)] = 1.
        return p
    p = np.exp(-(e - np.min(e))/kT)
    return p/np.sum(p)


# Two states are connected by the relaxation when their rate is above
# BLOCK_TOL of the largest rate (the spin operators do not move charge, so
# the charge sectors of a fermion chain are separate blocks).
BLOCK_TOL = 1e-14


def blocks(Gamma):
    """Labels of the blocks of states the relaxation connects"""
    from scipy.sparse.csgraph import connected_components
    A = Gamma + Gamma.T
    big = np.max(A) if A.size else 0.
    adj = A > BLOCK_TOL*big if big > 0. else np.zeros_like(A, dtype=bool)
    return connected_components(adj, directed=False)[1]


def shifted_generator(R, p0, labels, e):
    """R - pi 1^T on every block the relaxation connects (zero between two
    blocks), pi the stationary populations of the block: p0 restricted and
    normalized, or its lowest state when p0 vanishes there"""
    M = np.zeros(R.shape)
    for b in np.unique(labels):
        idx = np.flatnonzero(labels == b)
        pb = p0[idx]
        if np.sum(pb) > 0.:
            pi = pb/np.sum(pb)
        else:
            pi = np.zeros(len(idx))
            pi[np.argmin(e[idx])] = 1.
        M[np.ix_(idx, idx)] = (R[np.ix_(idx, idx)]
                               - np.outer(pi, np.ones(len(idx))))
    return M


def resolvent(R, p0, labels, e, R1=None):
    """G, block diagonal over the blocks the relaxation connects: for a
    vector x with sum zero on every block, y = G x solves R y = x with sum
    zero on every block. On each block G = (R_B - pi_B 1^T)^{-1}, the
    inverse of R1 = shifted_generator(R, p0, labels, e), which is formed here
    when it is not given. The populations of a block
    stay at their weight in p0 under the drive, as long as the drive does
    not connect two blocks (the caller checks). Raises when a block has
    more than one stationary state."""
    if R1 is None:
        R1 = shifted_generator(R, p0, labels, e)
    n = len(p0)
    G = np.zeros((n, n))
    for b in np.unique(labels):
        idx = np.flatnonzero(labels == b)
        RB = R[np.ix_(idx, idx)]
        try:
            GB = np.linalg.inv(R1[np.ix_(idx, idx)])
        except np.linalg.LinAlgError:
            raise ValueError(_DISCONNECTED)
        if not np.all(np.isfinite(GB)):
            raise ValueError(_DISCONNECTED)
        if len(idx) > 1:
            x = np.zeros(len(idx))
            x[0], x[-1] = 1., -1.
            if np.linalg.norm(RB @ (GB @ x) - x) > 1e-6*np.linalg.norm(x):
                raise ValueError(_DISCONNECTED)
        G[np.ix_(idx, idx)] = GB
    return G


_DISCONNECTED = (
    "get_esr_spectrum: the relaxation does not connect every kept state to "
    "the others (the rate matrix has more than one stationary state). This "
    "happens with site_weights that leave a part of the system without "
    "relaxation, or at T=0 with a state that has no lower state reached by "
    "any S_k; give a weight to more sites or a small T.")
