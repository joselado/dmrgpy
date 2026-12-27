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

The pure dephasing time Tphi is fixed by the free spin too, 1/T2 =
1/(2 T1) + 1/Tphi. The noise behind it is local: it acts on every spin on its
own, through the same S^a_k as the Korringa bath, at zero frequency.

These rates come from one jump operator for each site k and component a,

    L_ka = sum_mn sqrt(w_k s(E_n - E_m)) <m|S^a_k|n> |m><n|,
    s(x) = g phi(x) c(x)^2 + (2/Tphi w_tip) h(x) (1 - c(x)^2),

with h(x) = 2/(1 + exp(-x/kT)), 1 at x = 0, and nothing split between pairs of eigenstates (Relaxation). When S_k moves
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
  shift) with sqrt(s(x) s(x')) for (s(x) + s(x'))/2: the two agree to
  1e-7 of the peak on two spins with resolved levels, and the second one is
  not positive. For levels split by about w0 they differ, by up to 2e-2 at
  equal weights and 0.3 at weights of 0.5 and 3.

A window on x - x' (a partial secular form) was measured too: it brings
nothing, and costs 1e-3 of the peak when it is 30 widths wide.

c(x)^2 = 1 - exp(-x^2/2 w0^2) separates the jumps at zero frequency, w0 the
width h/(pi T2) of a free-spin line. T2 is an input, so their strength is
that of Tphi and not g kT. When Tphi is that of the Korringa bath alone,
1/Tphi = g w_tip kT/2, s(x) is g phi(x) and this is the Redfield equation of
that bath. h(-x) = exp(-x/kT) h(x), as phi, keeps the Gibbs state, and h
stays finite at kT = 0. When kT is below w0 (0.3 mK at T2 = 50 ns), h would
turn two equal spins with a vanishing exchange into one-way jumps between S
and T0, and the line had 0.82 of the Bloch peak at T = 0. h and B take w0 for
kT there, but for the levels up to LOW widths above the lowest one, which
hold the population. Every coherence decays at

    gamma_nm = (Gamma_n + Gamma_m)/2 + sum_ka |L_ka[n, n] - L_ka[m, m]|^2/2,

Gamma_n the total rate out of n. The last term is 1/Tphi for a free spin. A
line of a coupled spin has another one, since its two states differ in the
S^a_k of several sites: 1/(2 Tphi) for T0 to T+ of two spins 1/2. The same
1/Tphi on every coherence was 10 to 20 percent off in the peak of two equal
spins with an exchange, with the Korringa bath alone. A site of weight 0
neither relaxes nor dephases.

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


# Levels up to LOW widths above the lowest one are at the temperature kT also
# in the noise at zero frequency
LOW = 40.


def _tanh(x, kT):
    """tanh(x/kT), the sign of x where kT = 0"""
    x, kT = np.broadcast_arrays(x, kT)
    cold = kT == 0.
    return np.where(cold, np.sign(x), np.tanh(x/np.where(cold, 1., kT)))


def elastic(x, kT):
    """h(x) = 2/(1 + exp(-x/kT)): the thermal factor of the noise at zero
    frequency, for two levels that are not resolved"""
    return 1. + _tanh(0.5*x, kT)


class Relaxation():
    """The relaxation of the density matrix in the basis of the kept
    eigenstates of spec (spectrum.ESRSpectrum), for the scale g, the pure
    dephasing rate gphi of a spin of weight 1 and w0, the width in energy
    below which two levels are not resolved:

        D[rho] = sum_j L_j rho L_j^dag - E rho - rho E^dag,

    L_j the jump operators of the header. Gamma[m, n] = sum_j |L_j[m, n]|^2
    are the rates between the populations (zero diagonal), S its square root
    with the diagonal of the L_j, out the total rate out of each state,
    deph[n, m] the pure dephasing and gam[n, m] the decay rate of rho_nm."""
    def __init__(self, spec, g, gphi, kT, w0):
        self.spec, self.g, self.kT = spec, g, kT
        e = spec.e
        self.x = e[None, :] - e[:, None] # x[m, n] = E_n - E_m
        far = -np.expm1(-0.5*(self.x/w0)**2) # c^2, exactly 1 for x >> w0
        # the temperature between levels that are not resolved
        low = e - np.min(e) <= LOW*w0
        self._t = np.where(low[:, None] & low[None, :], kT, max(kT, w0))
        self.s = g*phi(self.x, kT)*far \
            + 2.*gphi*elastic(self.x, self._t)*(1. - far)
        self.Gamma = spec.K*self.s
        self.S = np.sqrt(self.Gamma)
        np.fill_diagonal(self.Gamma, 0.)
        self.out = self.Gamma.sum(axis=0)
        self.deph = 0.
        for w, z, p in spec.site_operators():
            # x and y through S^+, as in jumps
            for d, f in ((np.real(np.diag(z)), gphi*w), (np.diag(p), gphi*w)):
                self.deph = self.deph + f*np.abs(d[:, None] - d[None, :])**2
        self.gam = 0.5*(self.out[:, None] + self.out[None, :]) + self.deph
        self._E = None

    def jumps(self):
        """The jump operators L_j, one at a time: S^z_k, S^+_k and S^-_k of
        every site that relaxes, the last two with 1/sqrt(2), since
        sum_{a=x,y} S^a rho S^a = (S^+ rho S^- + S^- rho S^+)/2"""
        amp = np.sqrt(self.s)
        for w, z, p in self.spec.site_operators():
            yield (np.sqrt(w)*amp)*z
            a = np.sqrt(0.5*w)*amp
            yield a*p
            yield a*(p.conj().T if np.iscomplexobj(p) else p.T)

    def decay(self):
        """E = N/2 + i B, N = sum_j L_j^dag L_j and B the Hermitian matrix
        B[m, n] = (i/2) tanh((E_m - E_n)/4kT) N[m, n], with which the Gibbs
        state is stationary (_t is the temperature)."""
        if self._E is None:
            N = 0.
            for L in self.jumps():
                N = N + (L.conj().T if np.iscomplexobj(L) else L.T) @ L
            self._E = 0.5*N*(1. + _tanh(0.25*self.x, self._t))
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
