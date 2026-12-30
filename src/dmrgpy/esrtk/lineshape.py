"""The steady state of the driven rate equation and its readout.

With the drive Omega V cos(w t) and every line resolved (the secular
approximation, a rotating-wave approximation per transition), the
populations obey

    (R + W(w)) p = 0,   sum p = 1,

R the relaxation of rates.py and W the driven rates, the golden rule with
a Lorentzian, for every pair n (upper), m (lower):

    W_nm(w) = (Omega^2/2) |V_nm|^2 gamma_nm/((w - w_nm)^2 + gamma_nm^2).

It is solved in one of two forms at each frequency, the cheaper one. On the
states (Lines.solve_states, or Lines.iterate_states when many are kept),
with L = -W and R1 = R - pi 1^T on every block the relaxation connects
(rates.shifted_generator), it is one linear system of the size of the kept
states,

    (L(w) - R1) p = p0,

since R p = L p, R p0 = 0 and the weight of p in a block is that of p0. On
the pairs (Lines.solve), writing W = -sum_p w_p a_p a_p^T with
a_p = e_n - e_m, and y_p = p_n - p_m, it is y = y0 + K diag(w) y,
K = A^T G A, G = rates.resolvent. There a pair is solved
exactly (it saturates) when its saturation parameter s_p = -w_p K_pp, which
is Omega_R^2 T1 T2/(1 + (w - w_nm)^2 T2^2) for a two-level system, is above
SAT_TOL at that frequency; the others enter at first order in their w_p,
with the populations the saturated pairs leave. It is the cheaper form when
few pairs saturate and many states are kept. The change of the populations
is G A diag(w) y in both. Lines.iterate_states takes this last relation as a
fixed point for p - p0, with G at hand, the few pairs near resonance
eliminated exactly and the others iterated to rounding. For one spin 1/2
this is the Bloch steady state. The coherence of each pair follows its populations,

    rho_nm = -(Omega/2) V_nm y_p/(w - w_nm + i gamma_nm)   (times e^{-iwt}),

and the readout of the current, in units of G_j a V_DC, is

    dI = sum_k (p_k - p0_k) D_kk + (V_RF/V_DC) Re[e^{i phase} sum rho_nm D_mn].

Two lines closer than their width are not independent: the relaxation moves
the coherence of one to the other. Lines looks for such pairs, and when there
is one the steady state is that of coupled.py, which solves the coherences,
the populations and the readout above as one linear system. Without the
transfer the line of a free spin next to four others was 0.596 of the Bloch
value.

Frequencies f are in GHz and angular frequencies w = 2 pi f in rad/ns.
"""
import warnings

import numpy as np

from . import coupled, rates

# A pair is driven only when |V_nm|^2 is above V_TOL of the largest one.
V_TOL = 1e-20
# On the MPS routes a pair of states that the relaxation does not connect is
# driven only above CROSS_TOL of the largest |V_nm|^2: below it the element
# is the rounding of the solve (1e-18 to 3e-16 on two levels of different
# electron number), and above it the steady state is not defined and the call
# raises.
CROSS_TOL = 1e-12
# A pair outside the window [f_min, f_max] is kept when it is closer to it
# than MARGIN of its full widths; the tail of a Lorentzian at MARGIN widths
# is 1/(4 MARGIN^2) of its peak.
MARGIN = 1000.
# The states kept end WINDOW_MARGIN full widths above the top of the window,
# counted from the highest state that can carry population (esrstm). A line
# just above a band of WINDOW_MARGIN free-spin widths 1/(pi T2) leaves a DC
# tail inside the window of (1 + xi^2)/(4 WINDOW_MARGIN^2) of its own peak,
# xi^2 its saturation parameter (5.0e-2 at xi = 14 on one spin at T = 0), so
# mode="ED" counts the band in the power-broadened width of the strongest
# line instead (band_margin), which brings the tail back to about
# 1/(4 WINDOW_MARGIN^2) = 3e-4. Among the kept states, pairs are kept up to
# MARGIN widths.
WINDOW_MARGIN = 30.
# mode="DMRG" keeps the band of free-spin widths, and warns when it keeps
# less than BAND_WARN of band_margin above the window, counted from the
# highest state that can carry population: a line just above the kept band
# then leaves up to 1/(4 (BAND_WARN WINDOW_MARGIN)^2) = 1.1e-3 of its peak in
# the window, four times the bound above, and when the kept part is
# negative a whole line out of a populated state can be missing.
BAND_WARN = 0.5


def band_margin(T1, T2, rabi, vnorm):
    """The band kept above the window, in GHz: WINDOW_MARGIN full widths of
    the strongest line with its power broadening, sqrt(1 + xi^2)/(pi T2),
    with xi^2 = (4 pi rabi vnorm)^2 T1 T2 the saturation parameter of a
    two-level line with |V_nm| = vnorm, the operator norm of V. It is an
    estimate: a line whose states relax more slowly than the tip spin
    (a slow relaxation path) has a larger xi."""
    xi2 = (4.*np.pi*rabi*vnorm)**2*T1*T2
    return WINDOW_MARGIN*np.sqrt(1. + xi2)/(np.pi*T2)


# The homodyne part of a line is dispersive, with a tail 1/detuning that
# a sum over the kept states cuts off wherever emax happens to end: it
# moved by 1e-2 to 4e-2 of the DC line when the window was zoomed onto a
# line (6 and 12 Heisenberg spins). Each line's coherence is therefore
# multiplied by homodyne_taper, 1 up to HOMODYNE_INNER free-spin widths
# from its resonance and 0 beyond WINDOW_MARGIN, a smoothstep in between.
# The far dispersive background is left out: it would need every state up
# to the exchange scale and the counter-rotating terms, and experiments
# subtract a smooth background anyway.
HOMODYNE_INNER = 15.
# A line is read, for the position warning and for the energy errors the
# DMRG Krylov route keeps, when its position, give or take the error bound
# of its two energies, comes within READ_MARGIN half widths 1/(2 pi T2) of
# a free spin of the window; a line further out adds only a tail.
READ_MARGIN = 5.


def homodyne_taper(det, T2, unit=None):
    """The factor of a coherence at a detuning |det| (rad/ns) from its
    resonance: 1 up to HOMODYNE_INNER widths, 0 beyond WINDOW_MARGIN, and a
    smoothstep in between. The width is unit (rad/ns, full width, a number
    or an array like det), by default 2/T2, that of a free spin; Lines
    passes the larger of that and the power-broadened width of each line,
    so that a saturated line is not cut inside itself (a review of
    2026-11-21: at xi = 22 on one spin the Bloch homodyne part is still 65%
    of its peak 30 free-spin widths out)."""
    if unit is None:
        unit = 2./T2
    x1 = HOMODYNE_INNER*unit
    x2 = WINDOW_MARGIN*unit
    t = np.clip((np.abs(det) - x1)/(x2 - x1), 0., 1.)
    return 1. - t*t*(3. - 2.*t)
# In the pair form, pairs with a saturation parameter above SAT_TOL at a
# frequency are solved exactly there; the error of the others is of order
# SAT_TOL of their own small contribution.
SAT_TOL = 1e-6
# The state form is taken at a frequency when PAIR_COST times the number of
# saturated pairs times the number of driven pairs is above the cube of the
# number of kept states. The pair form gathers K between the two sets of
# pairs, roughly 50 to 90 ns per element, and the state form is one solve,
# roughly 0.2 ns per state cubed at 256 states (one core). The driven pairs
# are those of the window, so a zoom can change the form a point is solved
# in, and the point then moves by the error of the pair form (SAT_TOL).
PAIR_COST = 400.
# In the state form, from ITER_FROM kept states on, the solve is an iteration
# with products of the stored resolvent and a vector (Lines.iterate_states).
# Pairs with a saturation parameter above ITER_NEAR are eliminated exactly,
# and the others contract it by about the sum of theirs. It ends when the
# correction of p - p0 is below ITER_TOL of it, or at its rounding floor when
# that is below ITER_FLOOR. A step that does not reduce the correction by
# ITER_SHRINK, or near pairs in number above ITER_PAIRS of the states, sends
# the frequency to the dense solve.
ITER_FROM = 128
ITER_NEAR = 1e-4
ITER_TOL = 1e-12
ITER_FLOOR = 1e-10
ITER_SHRINK = 0.2
ITER_PAIRS = 0.25
# Two states closer than DEG_TOL of the width of the kept spectrum (and
# 1e-15 in absolute) are degenerate.
DEG_TOL = 1e-10
# A matrix element below COUPLING_TOL of the largest one does not couple
COUPLING_TOL = 1e-10
# The position bound of a line is compared with its half width for the lines
# with a weight above WARN_WEIGHT of the strongest
WARN_WEIGHT = 1e-3


class Lines():
    """Everything about the kept spectrum that does not depend on the
    frequency: rates, populations, pairs, resolvent. tip_weight is the
    weight of the tip site in the Korringa kernel spec.K, by which the scale
    of the rates is divided, so that T1 and T2 are those of the tip spin
    (rates.korringa_scale)."""
    def __init__(self, spec, f, h, kT, T1, T2, rabi, p_cut, f_ref,
                 tip_weight=1.):
        f = np.asarray(f, dtype=float)
        if f.ndim != 1 or len(f) == 0:
            raise ValueError("f must be a one-dimensional array of frequencies")
        self.spec = spec
        e = spec.e
        self.kT = kT
        self.T2 = float(T2)
        self.fmin, self.fmax = float(np.min(f)), float(np.max(f))
        # f_ref: the frequency at which a free spin 1/2 relaxes in T1
        self.f_ref = float(f_ref)
        self.g = rates.korringa_scale(T1, h*self.f_ref, kT, weight=tip_weight)
        self.gphi = rates.dephasing_rate(T1, T2)
        if tip_weight > 0.: # that of the tip spin, as g
            self.gphi = self.gphi/tip_weight
        # two levels closer than the width of a free-spin line are not
        # resolved (rates.py, the header)
        self.rel = rates.Relaxation(spec, self.g, self.gphi, kT,
                                    h/(np.pi*self.T2))
        self.Gamma = self.rel.Gamma
        self.R = rates.generator(self.Gamma)
        self.out = self.rel.out # total rate out of each state
        self.p0 = rates.stationary(e, kT)
        self.w_n = 2.*np.pi*e/h # angular frequency of each level, rad/ns
        self.Omega = 4.*np.pi*rabi # Omega_R = Omega |V_nm|
        n = spec.dim
        up, lo = np.triu_indices(n, k=1)
        # sort each pair as (upper, lower)
        swap = e[up] < e[lo]
        u = np.where(swap, lo, up)
        l = np.where(swap, up, lo)
        width = max(np.max(e) - np.min(e), 0.)
        self.deg = DEG_TOL*width + 1e-15
        # on the MPS route two Ritz energies are only known to sigma_n +
        # sigma_m, so a pair closer than that counts as degenerate
        degp = np.full(len(u), self.deg)
        if spec.sigma is not None:
            degp = degp + spec.sigma[u] + spec.sigma[l]
        self.degp = degp
        v2 = np.abs(spec.V[u, l])**2
        vmax = np.max(v2) if len(v2) else 0.
        gam = self.rel.gam[u, l]
        fp = (e[u] - e[l])/h
        marg = MARGIN*gam/np.pi # MARGIN full widths, in GHz
        inwin = (fp >= np.min(f) - marg) & (fp <= np.max(f) + marg)
        cand = (e[u] - e[l] > degp) & (v2 > V_TOL*vmax) & inwin & (vmax > 0.)
        self.labels = rates.blocks(self.Gamma)
        if spec.route != "ED":
            cand &= ((self.labels[u] == self.labels[l])
                     | (v2 > CROSS_TOL*vmax))
        # the states that can carry population: the populated ones and every
        # state a driven pair reaches from them
        pop = self.p0 > p_cut*np.max(self.p0)
        while True:
            act = cand & (pop[u] | pop[l])
            new = pop.copy()
            new[u[act]] = True
            new[l[act]] = True
            if np.array_equal(new, pop): break
            pop = new
        self._scatter = None # work array of iterate_states
        self._check_degenerate(u, l, pop)
        self.u, self.l = u[act], l[act]
        self.v2 = v2[act]
        self.gam = gam[act]
        self.w_p = self.w_n[self.u] - self.w_n[self.l]
        self.f_p = fp[act]
        self.y0 = self.p0[self.u] - self.p0[self.l]
        self.Vul = spec.V[self.u, self.l]
        self.Dlu = spec.D[self.l, self.u]
        self.Ddiag = np.real(np.diag(spec.D))
        self.npairs = len(self.u)
        if self.npairs:
            cross = self.labels[self.u] != self.labels[self.l]
            if np.any(cross):
                i = np.flatnonzero(cross)[0]
                raise ValueError(
                    "get_esr_spectrum: the drive connects the states %d and %d, "
                    "which the relaxation does not connect (different blocks "
                    "of the rate matrix, for instance two charge sectors), so "
                    "the steady state is not defined; give the relaxation a "
                    "path between them (site_weights)" % (self.l[i], self.u[i]))
            self.R1 = rates.shifted_generator(self.R, self.p0, self.labels, e)
            G = rates.resolvent(self.R, self.p0, self.labels, e, R1=self.R1)
            self.G = G
            gD = G.T @ self.Ddiag
            self.d = gD[self.u] - gD[self.l] # D^T G a_p
            self.Kdiag = (G[self.u, self.u] - G[self.u, self.l]
                          - G[self.l, self.u] + G[self.l, self.l])
            # the full width of each line at resonance with power
            # broadening, 2 gamma sqrt(1 + s) with the saturation parameter
            # s = -w_p K_pp (xi^2 of the Bloch formula for one spin), and the
            # width the homodyne taper counts in: never below a free spin's
            # (a line can be several pairs, coupled by the relaxation of a
            # spin that is not under the tip: coupled.Coupled.near)
            self.coupled = coupled.Coupled(self)
            self.gam_line = self.coupled.gam_line
            wres = 0.5*self.Omega**2*self.v2/self.gam_line
            own = np.maximum(-wres*self.Kdiag, 0.)
            p, q = self.coupled.near
            o = p != q
            p, q = p[o], q[o]
            with np.errstate(divide="ignore", invalid="ignore"):
                s = -wres[q]*self.y0[q]/self.y0[p]*(
                    G[self.u[p], self.u[q]] - G[self.u[p], self.l[q]]
                    - G[self.l[p], self.u[q]] + G[self.l[p], self.l[q]])
            s = np.where(np.isfinite(s), s, 0.)
            self.sres = np.maximum(
                own + np.bincount(p, s, minlength=self.npairs), own)
            self.hom_unit = np.maximum(
                2.*self.gam_line*np.sqrt(1. + self.sres), 2./self.T2)
        self.population = self._carrying()
        self.carry = self.population > p_cut
        # the energy of the highest of them, relative to the lowest state
        self.carry_top = float(np.max(e[self.carry]))

    @property
    def shift(self):
        """-pi 1^T on every block, R1 - R (rates.shifted_generator)"""
        return self.R1 - self.R

    def secular(self, w):
        """R1 + W(w), the matrix of the populations with the driven rates of
        the pairs at the angular frequency w"""
        wp = self.driven_rates(w)
        A = self.R1.copy()
        A[self.u, self.l] += wp # each pair of states is there once
        A[self.l, self.u] += wp
        i = np.arange(len(self.p0))
        A[i, i] -= (np.bincount(self.u, wp, minlength=len(i))
                    + np.bincount(self.l, wp, minlength=len(i)))
        return A

    def taper_unit(self):
        """The width homodyne_taper counts in, for the coherence between
        every two states: hom_unit for a driven pair, a free spin's 2/T2
        otherwise"""
        n = len(self.p0)
        unit = np.full((n, n), 2./self.T2)
        if self.npairs:
            unit[self.u, self.l] = self.hom_unit
            unit[self.l, self.u] = self.hom_unit
        return unit

    def _carrying(self):
        """The population that every kept state can carry under the drive,
        relative to the largest one: the thermal one, or what the driven
        pairs bring from a state that carries some, followed pair by pair.
        A pair moves s/(2(1 + s)) of the population of the state it comes
        from, s its saturation parameter at the frequency of the window
        closest to its resonance (the two-level value, half of it at full
        saturation). An estimate, which decides how far the kept band must
        reach (esrstm); the result does not use it."""
        pe = self.p0/np.max(self.p0)
        if self.npairs:
            dw = 2.*np.pi*np.maximum(np.maximum(self.fmin - self.f_p,
                                                self.f_p - self.fmax), 0.)
            s = self.sres*self.gam_line**2/(self.gam_line**2 + dw**2)
            t = 0.5*s/(1. + s)
            # a product of factors below 1/2 along each path, so this ends
            # after at most one pass per state
            for _ in range(len(pe)):
                new = pe.copy()
                np.maximum.at(new, self.u, pe[self.l]*t)
                np.maximum.at(new, self.l, pe[self.u]*t)
                if np.array_equal(new, pe): break
                pe = new
        return pe

    def _check_degenerate(self, u, l, pop):
        """Raise on two degenerate states that V, D or the relaxation couple,
        at least one of them populated or reached by a driven pair (pop):
        their populations and D_kk depend on the basis the eigensolver
        picked inside the level."""
        e = self.spec.e
        close = np.abs(e[u] - e[l]) <= self.degp
        if not np.any(close): return
        uu, ll = u[close], l[close]
        def coupled(M):
            M = np.abs(np.asarray(M))
            m = np.max(M) if M.size else 0.
            return M[uu, ll] > COUPLING_TOL*max(m, 1e-300)
        c = coupled(self.spec.V) | coupled(self.spec.D) | coupled(self.spec.K)
        c &= pop[uu] | pop[ll]
        if np.any(c):
            i = np.flatnonzero(c)[0]
            raise ValueError(
                "get_esr_spectrum: the states %d and %d are degenerate (energy "
                "%.6g, split by %.3g, below the tolerance %.3g, which on "
                "mode=\"DMRG\" includes the energy uncertainty of the two "
                "states) and coupled by the drive, the detection or the "
                "relaxation, so their populations depend on the basis inside "
                "the level. This is a zero field or a level crossing; ESR "
                "needs the levels split (method=\"floquet\" on a small system "
                "handles close levels, and on DMRG converge the states "
                "further, with a smaller cutoff first)" % (ll[i], uu[i], e[uu[i]], abs(e[uu[i]] - e[ll[i]]),
                              self.degp[close][i]))

    def K(self, rows, cols):
        """K[p, q] = a_p^T G a_q for the pairs rows x cols"""
        G = self.G
        ur, lr = self.u[rows], self.l[rows]
        uc, lc = self.u[cols], self.l[cols]
        return (G[np.ix_(ur, uc)] - G[np.ix_(ur, lc)]
                - G[np.ix_(lr, uc)] + G[np.ix_(lr, lc)])

    def driven_rates(self, w):
        """w_p, the driven rate of every pair at the angular frequency w"""
        dw = w - self.w_p
        return 0.5*self.Omega**2*self.v2*self.gam/(dw**2 + self.gam**2)

    def iterate_states(self, w, wp=None):
        """(y, wp), as solve_states, or None when the iteration does not
        serve this frequency. With d = p - p0 it solves

            d = G F(p0 + d),   F(p) = sum_q wp_q a_q (a_q^T p),

        F through the matrix of the rates between states. The near pairs N
        (ITER_NEAR) enter each step by the Woodbury form
        (1 - G F_N)^{-1} r = r + H (1/wp_N - K_NN)^{-1} a_N^T r, H the
        columns G a_q."""
        if self.npairs == 0:
            return np.zeros(0), np.zeros(0)
        u, l, G = self.u, self.l, self.G
        if wp is None: wp = self.driven_rates(w)
        n = len(self.p0)
        near = np.flatnonzero(-wp*self.Kdiag > ITER_NEAR)
        if len(near) > ITER_PAIRS*n: return None
        if self._scatter is None:
            # the pairs do not depend on w, and each one is there once
            self._scatter = (np.zeros((n, n)), l*n + u)
        T, flat = self._scatter
        T.reshape(-1)[flat] = wp
        out = T.sum(axis=0) + T.sum(axis=1)
        if len(near):
            un, ln = u[near], l[near]
            H = G[:, un] - G[:, ln]
            try:
                S = np.linalg.inv(np.diag(1./wp[near]) - (H[un] - H[ln]))
            except np.linalg.LinAlgError:
                return None
        d = np.zeros(n)
        last = np.inf
        while True:
            p = self.p0 + d
            r = G @ (out*p - T @ p - p @ T) - d # the residual of d
            if len(near):
                r = r + H @ (S @ (r[un] - r[ln]))
            size = np.max(np.abs(r))
            if size > 0.: size = size/np.max(np.abs(d + r))
            if not size <= max(ITER_SHRINK*last, ITER_FLOOR):
                return None # no contraction
            d = d + r
            if size <= ITER_TOL or size > ITER_SHRINK*last:
                break # converged, or at the rounding floor
            last = size
        return self.y0 + (d[u] - d[l]), wp

    def solve_states(self, w, wp=None):
        """(y, wp), as solve, from the populations of the kept states:
        (L(w) - R1) p = p0, with no pair at first order"""
        if self.npairs == 0:
            return np.zeros(0), np.zeros(0)
        u, l = self.u, self.l
        if wp is None: wp = self.driven_rates(w)
        n = len(self.p0)
        A = -self.R1
        A[u, l] -= wp # each pair of states is there once
        A[l, u] -= wp
        A[np.diag_indices(n)] += (np.bincount(u, wp, minlength=n)
                                  + np.bincount(l, wp, minlength=n))
        p = np.linalg.solve(A, self.p0)
        return p[u] - p[l], wp

    def steady(self, w):
        """(y, wp) at the angular frequency w by the cheaper of the two
        forms (PAIR_COST)"""
        if self.npairs == 0:
            return np.zeros(0), np.zeros(0)
        wp = self.driven_rates(w)
        near = np.count_nonzero(-wp*self.Kdiag > SAT_TOL)
        if PAIR_COST*near*self.npairs > float(len(self.p0))**3:
            if len(self.p0) >= ITER_FROM:
                out = self.iterate_states(w, wp)
                if out is not None: return out
            return self.solve_states(w, wp)
        return self.solve(w, wp)

    def solve(self, w, wp=None):
        """(y, wp): the population differences of the pairs and their driven
        rates at the angular frequency w, in the pair form"""
        if self.npairs == 0:
            return np.zeros(0), np.zeros(0)
        if wp is None: wp = self.driven_rates(w)
        s = -wp*self.Kdiag
        near = np.flatnonzero(s > SAT_TOL)
        far = np.flatnonzero(s <= SAT_TOL)
        y = self.y0.copy()
        if len(near):
            # y_N = y0_N + K_NN w_N y_N + K_NF w_F y_F, with the far pairs at
            # first order in their w_F: y_F = y0_F + K_FN w_N y_N
            KNN = self.K(near, near)
            rhs = self.y0[near].copy()
            A = np.eye(len(near)) - KNN*wp[near][None, :]
            if len(far):
                KNF = self.K(near, far)*wp[far][None, :]
                KFN = self.K(far, near)
                rhs += KNF @ self.y0[far]
                A -= (KNF @ KFN)*wp[near][None, :]
            yN = np.linalg.solve(A, rhs)
            y[near] = yN
            if len(far):
                y[far] = self.y0[far] + KFN @ (wp[near]*yN)
        return y, wp

    def signal(self, f, vrf_over_vdc=0., phase=0.):
        """(dc, homodyne) at the frequencies f (GHz)"""
        f = np.asarray(f, dtype=float)
        dc = np.zeros(len(f))
        hom = np.zeros(len(f))
        if self.npairs == 0:
            return dc, hom
        if not self.coupled.trivial:
            return self.coupled.signal(f, vrf_over_vdc, phase)
        ph = np.exp(1j*phase)
        for i, fi in enumerate(f):
            w = 2.*np.pi*fi
            y, wp = self.steady(w)
            dc[i] = np.sum(wp*y*self.d)
            if vrf_over_vdc != 0.:
                det = w - self.w_p
                # the taper is zero for every other pair
                m = np.flatnonzero(np.abs(det) < WINDOW_MARGIN*self.hom_unit)
                det = det[m]
                rho = -0.5*self.Omega*self.Vul[m]*y[m]/(det + 1j*self.gam[m])
                rho = rho*homodyne_taper(det, self.T2, self.hom_unit[m])
                hom[i] = vrf_over_vdc*np.real(ph*np.sum(rho*self.Dlu[m]))
        return dc, hom

    def poles(self, h):
        """The driven transitions, one entry per pair"""
        D = np.real(np.diag(self.spec.D))
        out = dict(frequency=self.f_p.copy(), upper=self.u.copy(),
                   lower=self.l.copy(), weight=self.v2.copy(),
                   form_factor=D[self.u] - D[self.l],
                   population_difference=-self.y0,
                   width=(self.gam_line if self.npairs
                          else self.gam)/np.pi) # FWHM in GHz at weak drive
        s = getattr(self.spec, "sigma_measured", self.spec.sigma)
        if s is not None: # the measured errors, partners included
            out["position_bound"] = (s[self.u] + s[self.l])/h
        return out

    def warn_positions(self, h):
        """On the MPS route, warn when the bound on the position of a strong
        line (sigma_n + sigma_m, which has an eigenvalue within it) is
        larger than its half width. Only lines read in the window count
        (READ_MARGIN): one further out adds only a tail, and on
        submode="KRYLOV" the states such a line ends on can be relaxation
        partners whose energies are not converged."""
        if self.spec.sigma is None or self.npairs == 0: return
        s = self.spec.sigma
        bound = (s[self.u] + s[self.l])/h
        strength = np.abs(self.v2*self.y0)
        rm = READ_MARGIN/(2.*np.pi*self.T2)
        near = ((self.f_p + bound >= self.fmin - rm)
                & (self.f_p - bound <= self.fmax + rm))
        strength = strength*near
        if not np.any(strength > 0.): return
        strong = strength > WARN_WEIGHT*np.max(strength)
        hw = 0.5*self.gam_line/np.pi
        bad = strong & (bound > hw)
        if np.any(bad):
            i = np.flatnonzero(bad)[np.argmax((bound/hw)[bad])]
            warnings.warn(
                "get_esr_spectrum(%s): the position of the line at %.6g GHz is "
                "bounded only to %.3g GHz by the error of the energies of its "
                "two states, more than its half width %.3g GHz; converge the "
                "states further (maxm, nsweeps or nkry) before reading line "
                "positions at that level" % (self.spec.route, self.f_p[i],
                                             bound[i], hw[i]),
                RuntimeWarning, stacklevel=4)
