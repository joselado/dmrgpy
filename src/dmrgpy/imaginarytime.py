"""Imaginary-time evolution of a state by implicit steps on a logarithmic
time grid.

Reference: J. P. Zima, E. M. Stoudenmire, S. R. White, O. Parcollet and
J. Kaye, "Fast Tensor Network Imaginary Time Evolution by Implicit
Stepping on Logarithmic Grids", arXiv:2606.02930.

The state psi(tau) = e^{-tau H} psi(0) is a sum of decaying exponentials
e^{-E_n tau}, so the energy scale that matters falls as tau grows, and a
grid with steps that grow exponentially resolves it: P panels with
endpoints 0, tau/2^(P-1), tau/2^(P-2), ..., tau, n uniform steps on each,
O(log(tau E_max)) steps in total against O(tau E_max) for uniform steps.
Long steps need an A-stable stepper, one whose discrete propagator stays
below one in modulus on every positive eigenvalue whatever the step size,
and only implicit ones are: here the implicit trapezoid rule (order 2),

    (1 + dtau/2 (H-s)) psi_k = (1 - dtau/2 (H-s)) psi_{k-1},

or the s-stage Gauss-Legendre rule (order 2s), whose propagator on a
linear equation is the diagonal Pade approximant Q(-z)/Q(z) of e^{-z},
applied here as the product of its s factors (1 + z/q_j)/(1 - z/q_j) over
the roots q_j of Q, each one linear solve. The paper solves its spectral
(Legendre collocation) variant as one coupled system per panel, whose
details it leaves to a later publication; the product form gives the same
end-of-step propagator. The shift s is the ground-state energy by default,
so that H - s >= 0 and every factor is A-stable. It has to sit at E0 and
not merely below it: neither rule is L-stable, the propagator of a mode
tends to (-1)^s once the step is long against its energy, so a shift a
distance m below E0 stops the projection once the steps exceed about
1/m, the ground state being sent to -1 with everything else. The energy
of the current state, the paper's choice for the Anderson model, is the
other option; it approaches E0 from above, and while it is still far
above it a long step can meet the pole of the trapezoid factor on the
states below it.

A start with no weight on the ground state (another S^z or particle
number) goes to E1, the lowest level it holds, and with the shift at E0
that level has z1 = dtau (E1-E0) > 0: past z1 = 2 the trapezoid factor
grows with the energy and favours the top of the sector. So
shift="ground" follows the lowest level that the state shows
(_GroundShift),

    l = max(E0, <H> - tau |d<H>/dtau|),

which is at or below E1 once <H> - E1 falls as 1/tau or faster, and stays
at E0 for a start that holds the ground state. In terms of z = dtau (E-s),
a step does one of three things.

- dtau (l-E0) <= 1/4: the rule above with s = E0. This is every step of a
  start that reaches the ground state in the usual way. A start with a small
  overlap falls to E0 late, when the steps are long: l is at E0 already while
  <H> is still far above it, at z = dtau (<H>-E0) of 5 and more, where R(z) is
  not e^{-z} any more. So a step is split into substeps with
  dtau (<H>-s) <= order/4 (here and in the next case). In all they are about
  4/order times the logarithm of that overlap, whatever the length of the
  chain. finish() estimates the error that is left (_step_error) and warns.
- Otherwise s = l, in substeps with dtau (l-E0) <= min(1, 4/nsteps). E1
  sits at z = 0 and E0 at -1 <= z < 0, away from the pole at z = -2, so
  both levels get e^{-z}, up to 10% in the exponent at z = -1 and
  z^3/12 in general, and a small weight on the ground state still takes
  over when it should.
- The ground state grows against the state by e^{<H>-E0} per unit of time,
  so after a growth of e^GROUND_GAIN in all, the start held it below
  e^-GROUND_GAIN: the state holds no ground state above the truncation, and
  what grows there is rounding. A product state of a long chain has such an
  overlap too, 2^-50 for 100 spins that turn into their field, and goes to
  the ground state all the same, so <H> has to stand still during a growth
  of e^STOOD_GAIN of it. That is a property of the start, so it
  holds for the rest of the run. A grid step in which the ground state
  would grow by more than that is stopped there. From then on a step is
  R(z) = 1/p_k(z), p_k the Taylor polynomial of e^z of the even order k
  (damped_step), with s = l, or the middle of E0 and <H>
  when l is below it, so that E0 is not favoured over a level at <H>.
  p_k has no real root, so R has no pole on either side; R goes to 0 for
  z -> +inf (the high levels of the sector) and for z -> -inf (the ground
  state), and is at most 2 at order 2 in between. Its error is z^3/6 at
  order 2, twice the trapezoid's. A level between E0 and l, which the
  state holds with a small amplitude a, still has to take over, and it
  grows only while its |z| is below about 2: by a factor e^1.7 or more
  per step of a panel at order 2, over all the panels, wherever the
  level is. So a panel has 8 such steps at order 2 (fewer at a
  higher order, whose steps grow more), and one level with a above about
  1e-5 is reached. A state that has to pass through several levels in
  turn, each a small admixture of the one before, can stop at one of them.
  Many sites with a small admixture each make such a state: 8 spins with
  an amplitude of 0.01 on their lower level hold the ground state with
  1e-16, and stopped 0.25 per site above it. So the overlap of the start
  with the ground state is read first (_held_amplitude). Where a small noise on
  the ground state does not change it, it is a number of the start and
  not an error, and the state is taken to hold no ground state only when that
  one has grown by more than its overlap allows.

  A panel has no more than these steps either, whatever nsteps is, since
  the rounding on the ground state, and on every level of another sector
  below l, grows with each of them. The exact evolution makes it grow as
  e^{tau (l-E0)}, so finer steps follow it better: with nsteps damped steps
  per panel, Sz = 2 of an 8-site Heisenberg chain ended in the ground state
  from nsteps = 12 on. These steps make a line of their own, and a time of
  the grid between two of its states is one damped step from the earlier
  one, which the line does not see.

A start that mixes charge sectors that H conserves is the one case where the
error on the other sectors is not rounding. The Schmidt vectors of such a
state have no definite charge, so every truncation puts a weight of up to the
cutoff into the other sectors, and a lower level there takes over in time: 6
fermions with N = 4 and a part of 1e-3 in N = 3 ended in the ground state, at
N = 2. The run compares the sectors of its end with those of its start and
warns (_SectorWatch).

A truncation drops an amplitude of about cutoff^(1/2), and its part on the lower
levels grows with them. For a start with a small overlap a this is an error of
about cutoff^(1/2)/a at the times where <H> falls, so the steps take a smaller
cutoff until the ground state has grown (_held_cutoff).

The extra substeps are about GROUND_GAIN max(1, nsteps/4) in number, and 8
per panel for the damped line, so the cost keeps growing as log(tau).

Each factor is a two-site sweep with local GMRES (pyitensor/implicit.py,
mpscpp3's Chain::implicit_step, mpsjulialive/implicit.jl), the state is
normalized after every step, and the cost of one step does not grow with
its size, so at fixed bond dimension the cost of reaching tau grows as
log(tau). mode="ED" is the exact e^{-tau H} on the same grid, the
reference.
"""

from math import factorial

import numpy as np


def gauss_legendre_roots(stages):
    """The roots q_j of Q(z) = sum_k c_k z^k, the denominator of the
    (stages, stages) Pade approximant e^{-z} ~ Q(-z)/Q(z), with
    c_k = (2s-k)! s! / ((2s)! k! (s-k)!). They lie in the left half-plane;
    stages=1 gives q = -2, the trapezoid rule."""
    s = int(stages)
    if s < 1:
        raise ValueError("gauss_legendre_roots: stages must be >= 1")
    c = [factorial(2*s-k)*factorial(s)/(factorial(2*s)*factorial(k)*factorial(s-k))
         for k in range(s+1)]
    return np.roots(c[::-1])


def step_factors(dtau, order=2):
    """The betas of one step of size dtau: x -> (1 + b(H-s))^-1 (1 - b(H-s)) x
    for each b, applied in turn. order=2 is the trapezoid rule (b = dtau/2),
    order=2s the s-stage Gauss-Legendre rule (b = -dtau/q_j)."""
    if order % 2 or order < 2:
        raise ValueError("imaginary-time order must be an even integer >= 2 "
                         "(got %r)" % (order,))
    if order == 2:
        return [complex(dtau/2.)]
    return [complex(-dtau/q) for q in gauss_legendre_roots(order//2)]


# The growth, as an exponent, of the ground state against the state, after
# which the state is taken to hold no ground state:
# e^-14 is an amplitude of 1e-6, the weight 1e-12 of the default cutoff.
# Rounding, 1e-16, is still at 1e-10 then.
GROUND_GAIN = 14.
# where the zero of a damped factor sits, in units of the range of H
FAR = 1e4
# the growth of the rounding above which a run warns (1e-3 in amplitude)
ROUNDING_GAIN = 30.
# <H> stands still when tau |d<H>/dtau| is below this part of <H> - E0, and
# the part of the growth that has to fall in such times
STILL = 0.1
STOOD_GAIN = 5.
# the relative noise on every site of the ground state that has to leave the
# overlap of the start with it as it is, for the overlap to be a number of the
# start: the ground state of a solve is off by 1e-6 to 1e-5 in amplitude, which
# is all of an overlap that a charge or another symmetry forbids
HELD_NOISE = 1e-4
# The amplitude of the ground state in the state below which the steps take a
# smaller cutoff, by the square of the ratio (_held_cutoff), and the least one.
# With 2e-8 and the cutoff of 1e-12, <H> of 9 spins was off by 7e-2 of a range of
# 8.6 at the times where it falls, and by 1e-4 so. It costs nothing there and 2 to 3
# times the run on 40 spins. Below 1e-20 the bonds fill with rounding, and <H> of 16
# spins does not get better.
HELD_AMPLITUDE = 1e-3
HELD_CUTOFF = 1e-20
# the weight of the ground state in the end of a run whose start has none, by
# that measure, above which it warns
GROUND_LEAK = 1e-2
# the weight at the end above which a run warns, in the charge sectors where
# the start has less than the cutoff
SECTOR_LEAK = 1e-6
# the ratio of the weights of two neighboring sectors down to which the
# second one is the tail of the first, 1/n on a chain of n spins 1/2
SECTOR_TAIL = 1e-3
# the rise of <H> above its minimum, in units of the range of H, above which
# a run warns: the exact evolution only lowers <H>
RISE_TOL = 1e-6
# the error of <H> from the length of the steps, in units of the range that <H>
# goes through, above which a run warns (_GroundShift._step_error). For free
# spins and two levels the estimate is within a factor of about 10 of the error
# where that is above 1e-3; on the damped line, from a state on three levels, it
# is up to 100 times larger, seldom smaller, so it warns later there
STEP_TOL, DAMPED_TOL = 0.01, 0.03


def _exponent_error(z, order, damped=False):
    """log|R(z)| + z of an array z, the error of the exponent of one step on
    the levels at z = dtau (E-s): R is the factor of step_factors or, with
    damped, of damped_step. A level that a step sends through zero counts as
    100"""
    z = np.asarray(z, dtype=float)
    if damped: # np.polyval takes the highest power first
        p = np.polyval([1./factorial(j) for j in range(order, -1, -1)], z)
        return z - np.log(p)
    R = np.prod([(1. - b*z)/(1. + b*z) for b in step_factors(1., order)],
                axis=0).real
    return np.where(R > 0., z + np.log(np.maximum(R, 1e-300)), 100.)


def damped_step(dtau, order, shift, scale):
    """One step R(z) = 1/p_k(z) of e^{-z}, z = dtau (H-shift), with p_k the
    Taylor polynomial of e^z of the even order k, as a list of (betas,
    shift) for implicit_step, one per root r of p_k. A factor of
    implicit_step has its pole at S - 1/b and its zero at S + 1/b, S its
    shift: the pole goes to shift + r/dtau and the zero to about twice
    FAR*scale above, where 1/b and S are real up to r/dtau. The zero is the
    evolution over a time 1/(2 FAR scale), scale being the range of H."""
    if order % 2 or order < 2:
        raise ValueError("imaginary-time order must be an even integer >= 2 "
                         "(got %r)" % (order,))
    roots = np.roots([1./factorial(j) for j in range(order, -1, -1)])
    far = FAR*max(scale, 1./dtau)
    return [([complex(1./(far - r/dtau))], shift+far) for r in roots]


class _GroundShift():
    """The steps of shift="ground", which follow the lowest level that the
    state shows (module docstring). begins(psi) is the state that the next
    step of the grid starts from, psi being the one at the last time, and
    advance(psi, dtau, step, energy) makes that step, with step(psi, betas,
    shift) the implicit step and energy(psi) the <H> of a normalized
    state."""
    def __init__(self, e0, nsteps, order, scale, held=None):
        self.e0 = e0
        # the growth that takes the ground state over, from the amplitude held
        # of it in the start (_held_amplitude, a logarithm)
        self.most = GROUND_GAIN if held is None else \
            max(GROUND_GAIN, STOOD_GAIN - held)
        self.order, self.scale, self.nsteps = order, scale, int(nsteps)
        # the largest dtau (l-E0) of one substep. It falls as 1/nsteps, as
        # the steps themselves, so that the error stays of order 2
        self.umax = min(1., 4./self.nsteps)
        # and the largest dtau (<H>-s), where the error of the exponent is
        # 2e-5 at order 8, 1e-3 at order 4 and 1e-2 at order 2
        self.zmax = 0.25*order*self.umax
        self.low = e0       # l, the lowest level the state shows
        self.tau = 0.
        self.gain = 0.      # the growth of the ground state, an exponent
        self.stood = 0.     # the part of gain while <H> stood still
        self.empty = False  # True once the state holds no ground state
        self.line = None    # the last state of the damped line, at self.tau
        self.end = 0.       # the last time of the grid
        self.warned = False
        self.rise = 0.      # the largest rise of <H> above its minimum
        # (dtau, number, shift, <H> before, <H> after) of the substeps of each
        # call of advance, before and on the damped line
        self.made, self.damped = [], []

    def start(self, energy):
        """<H> of the start"""
        self.energy = self.lowest = energy

    def begins(self, psi):
        return psi if self.line is None else self.line

    def advance(self, psi, dtau, step, energy):
        """The state after the next grid step dtau. The step is stopped where
        the ground state would have grown by more than e^GROUND_GAIN before
        the state is known to hold none, and it is damped from there; past
        that growth it is stopped at every further e^STOOD_GAIN. A
        ground state that has taken over in a part finishes the step at the
        shift it began with."""
        self.end, low, left = self.end + dtau, self.low, dtau
        while not self.empty:
            u = left*(self.low - self.e0)
            room = max(self.most - self.gain, STOOD_GAIN) + 0.01
            part = left*room/u if room < u else left
            steps, before = self._steps(part), self.energy
            for betas, s in steps: psi = step(psi, betas, s)
            self._measured(energy(psi), part, low)
            self.made.append((part/len(steps), len(steps), steps[0][1],
                              before, self.energy))
            left -= part
            if left <= 1e-9*dtau: return psi
            if not self.empty and self._fell(low): self.low = low
        # the damped line, 16/order steps per panel whatever nsteps is
        h = dtau*self.nsteps*self.order/16.
        while self.end - self.tau >= (1. - 1e-9)*h:
            self.low, before = self._damped_shift(h), self.energy
            s0 = self.low
            for betas, s in damped_step(h, self.order, self.low, self.scale):
                psi = step(psi, betas, s)
            self._measured(energy(psi), h, self.low)
            self.damped.append((h, 1, s0, before, self.energy))
        self.line = psi
        rest = self.end - self.tau
        if rest <= 1e-9*h: return psi
        for betas, s in damped_step(rest, self.order,
                                    self._damped_shift(rest), self.scale):
            psi = step(psi, betas, s)
        return psi

    def _steps(self, dtau):
        """The (betas, shift) of a step while the state may hold the ground
        state"""
        u = dtau*(self.low - self.e0)
        s, m = (self.e0, 1.) if u <= 0.25 else (self.low, u/self.umax)
        # while <H> falls, l is at E0 already and the state still far above
        m = max(m, dtau*(self.energy - s)/self.zmax)
        m = max(int(np.ceil(m - 1e-9)), 1)
        return [(step_factors(dtau/m, self.order), s)]*m

    def _damped_shift(self, dtau):
        """The shift of a damped step. p_k(-z) = p_k(z') at about z = z' + 2:
        from the middle of E0 and <H> plus 1/dtau up, the ground state is
        suppressed as much as a level at <H>"""
        middle = 0.5*(self.energy + self.e0) + 1./dtau
        return max(self.low, min(self.energy, middle))

    def _fell(self, low):
        """Whether <H> is nearer to E0 than to the level low"""
        return self.energy - self.e0 < 0.5*(low - self.e0)

    def _measured(self, energy, dtau, low):
        """Take <H> of the normalized state after a step dtau, which began at
        the level low"""
        self.lowest = min(self.lowest, energy)
        self.rise = max(self.rise, energy - self.lowest)
        self.tau += dtau
        drop = self.tau*max(0., (self.energy - energy)/dtau)
        self.energy, gain = energy, self.gain
        if self.empty:
            u = dtau*(low - self.e0)
            p = sum((-u)**j/factorial(j) for j in range(self.order+1))
            self.gain += max(0., -np.log(p))
        else:
            self.gain += dtau*(energy - self.e0)
        if drop <= STILL*(energy - self.e0): self.stood += self.gain - gain
        self.empty = self.empty or (self.gain >= self.most
                                    and self.stood >= STOOD_GAIN
                                    and not self._fell(self.low))
        if self.empty: self._check()
        self.low = max(self.e0, energy - drop)

    def _step_error(self, made, lowest, damped):
        """The largest error of <H> from the length of the steps made. The
        ratio of the weights of a level at <H> and of the lowest one is off by
        twice the difference of the errors of their exponents, summed over the
        steps so far. d<H>/dtau is minus twice the variance of H, which turns
        this into the error of <H>"""
        levels = np.array([x[3] for x in made])
        above = levels - lowest
        slip, off = np.zeros(len(made)), 0.
        for k, (h, m, s, before, after) in enumerate(made):
            slip += m*(_exponent_error(h*(levels - s), self.order, damped)
                       - _exponent_error(h*(lowest - s), self.order, damped))
            if above[k] <= 1e-6*np.max(above): continue
            rate = max(0., before - after)/(h*m)
            off = max(off, min(above[k], abs(slip[k])*rate/above[k]))
        return off

    def finish(self, maxm, stacklevel=4):
        """The checks of the whole run: warns when the steps were too long,
        and when <H> rose"""
        import warnings
        for made, lowest, damped in ((self.made, self.e0, False),
                                     (self.damped, self.lowest, True)):
            if not made: continue
            off = self._step_error(made, lowest, damped)
            span = self.made[0][3] - lowest # what <H> goes through in all
            if off <= max((DAMPED_TOL if damped else STEP_TOL)*span,
                          RISE_TOL*self.scale): continue
            cure = ("The start holds no ground state, and these long steps "
                    "keep it out. A conserved sector whose ground state is "
                    "the lowest level of the start, where there is one, needs "
                    "none of them"
                    if damped else "Raise nsteps (now %d) or order (now %d)"
                    % (self.nsteps, self.order))
            warnings.warn("evolve_imaginary_time: the steps are too long for "
                    "the times where <H> falls, with an error of <H> of about "
                    "%.1e there. The states at much longer times are not "
                    "affected. %s" % (off, cure), RuntimeWarning,
                    stacklevel=stacklevel)
        if self.rise <= RISE_TOL*self.scale: return
        warnings.warn("evolve_imaginary_time: <H> rose by %.1e above its "
                "minimum along the evolution, which the exact evolution never "
                "does. This is the size of the error in the energy at least: "
                "raise maxm (now %d), or nsteps (now %d) if that changes "
                "nothing" % (self.rise, maxm, self.nsteps),
                RuntimeWarning, stacklevel=stacklevel)

    def _check(self):
        """Warns when the rounding on the ground state has grown large"""
        if (self.warned or self.gain <= ROUNDING_GAIN
                or self.stood <= GROUND_GAIN): return
        self.warned = True
        import warnings
        warnings.warn("evolve_imaginary_time: the start has no weight on "
                "the ground state, and the rounding on it grew by e^%.0f, so "
                "the states at the longest times can fall to the ground "
                "state; use a higher order (now %d), or a conserved sector"
                % (self.gain, self.order), RuntimeWarning, stacklevel=6)


class _FixedShift():
    """The steps at one shift, or at the running energy of the session. A
    shift far from E0 damps the ground state more than the high levels in a
    long step (|R(z)| goes to 1), which shows as a rise of <H>."""
    def __init__(self, value, order, scale):
        self.value, self.order, self.scale = value, order, scale
        self.lowest, self.rise = np.inf, 0.

    def start(self, energy): self.lowest = energy

    def begins(self, psi): return psi

    def advance(self, psi, dtau, step, energy):
        psi = step(psi, step_factors(dtau, self.order), self.value)
        e = energy(psi)
        self.lowest = min(self.lowest, e)
        self.rise = max(self.rise, e - self.lowest)
        return psi

    def finish(self, maxm, stacklevel=4):
        """The check of the whole run: warns when <H> rose"""
        if not self.scale or self.rise <= RISE_TOL*self.scale: return
        import warnings
        warnings.warn("evolve_imaginary_time: <H> rose by %.1e above its "
                "minimum along the evolution, which the exact evolution never "
                "does. This is the size of the error in the energy at least. "
                "The given shift is too far from the ground-state energy for "
                "these steps: use shift=\"ground\", or raise nsteps or maxm "
                "(now %d)" % (self.rise, maxm),
                RuntimeWarning, stacklevel=stacklevel)


def _held_amplitude(wf, gs):
    """The logarithm of |<gs|wf>| of two normalized states, or None where it
    cannot be told from the error of the ground state gs: where a noise of
    HELD_NOISE on the sites of gs changes it. The overlap of a product state of
    tilted spins is a product of small factors, which stays, while an overlap
    that a symmetry forbids is a cancellation, which does not."""
    from .mpsinterop import export_arrays
    states = [export_arrays(x) for x in (gs, wf)]
    sites = [[], []]
    for j, arrays in enumerate(states): # the left sites orthonormal
        carry = np.ones((1, 1))
        for x in arrays:
            x = np.tensordot(carry, x, 1)
            q, carry = np.linalg.qr(x.reshape(-1, x.shape[2]))
            sites[j].append(q.reshape(x.shape[:2] + (-1,)))
    def amplitude(noise):
        env, out = np.ones((1, 1), dtype=complex), 0.
        for a, b in zip(*sites):
            if noise is not None:
                x = noise.normal(size=(2,) + a.shape)
                x = x[0] + 1j*x[1]
                a = a + (HELD_NOISE*np.linalg.norm(a)/np.linalg.norm(x))*x
            env = np.tensordot(a.conj(), np.tensordot(env, b, 1),
                               ((0, 1), (0, 1)))
            size = np.linalg.norm(env)
            if not size > 0.: return -np.inf
            env, out = env/size, out + float(np.log(size))
        return out
    out, rng = amplitude(None), np.random.default_rng(0)
    if not np.isfinite(out): return None
    if any(abs(amplitude(rng) - out) > 0.5 for _ in range(4)): return None
    return out


def _held_cutoff(cutoff, held, gain):
    """The cutoff of a step from a state that holds the ground state with the
    amplitude e^(held+gain): held of the start, None where it is not known, and
    gain the growth since then. A split drops an amplitude of cutoff^(1/2), and
    what it changes on the lower levels grows as they do."""
    if held is None: return cutoff
    a = float(np.exp(min(held + gain, 0.)))/HELD_AMPLITUDE
    return min(cutoff, max(cutoff*min(1., a*a), HELD_CUTOFF))


def _check_ground_leak(self, state, gs, stacklevel):
    """Warns when a start with no ground state ends with some of it"""
    end = _held_amplitude(state, gs)
    if end is None or np.exp(2.*end) <= GROUND_LEAK: return
    import warnings
    warnings.warn("evolve_imaginary_time: the final state has a weight of %.1e "
            "on the ground state, and the start one that cannot be told from "
            "zero. The truncation at cutoff=%.0e makes such a weight too, and "
            "it grows with time. If a symmetry keeps the start away from the "
            "ground state, stop at a shorter time or use a smaller cutoff"
            % (np.exp(2.*end), self.cutoff), RuntimeWarning,
            stacklevel=stacklevel)


def _stepper(self, shift, value, order, nsteps, held=None):
    """What chooses the factors of every grid step."""
    from .groundstate import coefficient_scale
    scale = coefficient_scale(_symbolic(self))[0]
    if not scale or not (isinstance(shift, str) and shift == "ground"):
        return _FixedShift(value, order, scale)  # scale 0: H is a constant
    return _GroundShift(value, nsteps, order, scale, held)


def _sector_weights(self, wf, name):
    """{charge: weight} of the state wf in every sector of the charge name.
    The weights come from a contraction that carries the charge of the sites
    so far, without a cancellation between sectors, so rounding is far below
    the cutoff."""
    from .mpsinterop import export_arrays
    from .multioperatortk.charge import chain_sites
    sites = chain_sites(self)
    env = {0: np.ones((1, 1), dtype=complex)}
    for i, A in enumerate(export_arrays(wf)):
        new = {}
        for st in range(A.shape[1]):
            c = sites.state_charge(i + 1, st + 1, (name,))[0]
            a = A[:, st, :]
            if not np.any(a): continue
            for q, E in env.items():
                x = a.conj().T @ (E @ a)
                new[q + c] = new[q + c] + x if q + c in new else x
        env = new
    weights = {q: float(np.trace(E).real) for q, E in env.items()}
    total = sum(weights.values())
    return {q: w/total for q, w in weights.items()}


# the weight of a sector that rounding alone fills: 1e-37 and less in a sum of
# product states, against 1e-15 where a truncation or a small tilt put it
EMPTY_SECTOR = 1e-28


def _held_sectors(weights, cutoff):
    """The sectors where a state of these weights has a part of its own:
    those above the cutoff, and from them on every next one with at least
    SECTOR_TAIL of the weight of the one before. The charge of a long chain
    in a product state or in a purification has a smooth distribution,
    whose ends are far below the cutoff (2^-40 for 40 spins) and which a
    field moves as a whole. A weight that comes from a truncation is a jump
    down."""
    order = sorted(q for q, w in weights.items() if w > 0.)
    held = {q for q in order if weights[q] > cutoff}
    for line in (order, order[::-1]):
        for p, q in zip(line, line[1:]):
            if p in held and weights[q] >= SECTOR_TAIL*weights[p]: held.add(q)
    return held


class _SectorWatch():
    """Warns when a run ends in charge sectors where its start had no weight
    above the cutoff.

    H keeps the weight of a state in every sector of a conserved charge out
    of the others, and so does the truncation of a state with one charge,
    whose Schmidt vectors have a charge each. Those of a state that mixes
    sectors do not, and each truncation then puts a weight of up to the
    cutoff into other sectors, not of 1e-32 as rounding does. It grows as
    e^{2 tau (E - E')} when their lowest level E' is lower. A weight below
    the cutoff in the start can come from the same truncation, in the sum
    that made it, so it does not count as held, except in the tail of the
    distribution of a long chain (_held_sectors)."""
    def __init__(self, chain, wf):
        self.chain, self.held = chain, {}
        self.empty = True # no weight outside, to rounding
        if getattr(chain, "conserved_sector", None): return
        from .mpsinterop import in_sector_storage
        from .multioperatortk.charge import conserved_qn_names
        if in_sector_storage(wf): return
        for name in conserved_qn_names(chain, chain.hamiltonian):
            weights = _sector_weights(chain, wf, name)
            self.held[name] = _held_sectors(weights, chain.cutoff)
            if any(w > EMPTY_SECTOR for q, w in weights.items()
                   if q not in self.held[name]): self.empty = False

    def leaks(self, wf):
        """Whether finish() warns"""
        return any(sum(w for q, w in _sector_weights(self.chain, wf,
                                                     name).items()
                       if q not in held) > SECTOR_LEAK
                   for name, held in self.held.items())

    def penalty(self, gap):
        """An operator that vanishes in the held sectors and is at least gap
        in the others, for charges with one held value a or two neighboring
        ones a and b, a multiple of (Q-a)(Q-b), or None when there is none, as
        for a start in three sectors"""
        try: Q = self.chain.get_sector_charge_operators()
        except NotImplementedError: return None
        W = None
        from .multioperatortk.charge import chain_sites
        sites = chain_sites(self.chain)
        for name, held in self.held.items():
            if name not in Q: continue
            charges = {0} # of all the states of the chain
            for i in range(self.chain.ns):
                here = {sites.state_charge(i+1, st+1, (name,))[0]
                        for st in range(sites.si(i+1).dim)}
                charges = {q + c for q in charges for c in here}
            a, b = min(held), max(held)
            out = [(q-a)*(q-b) for q in charges if q not in held]
            if not out or min(out) <= 0: continue
            # negative on a held charge between a and b, which it would favor
            if any((q-a)*(q-b) for q in held): continue
            X = (gap/min(out))*(Q[name] - a)*(Q[name] - b)
            W = X if W is None else W + X
        return W

    def left_out(self, stacklevel=3):
        """The warning of a run under penalty() from a start whose weight in
        the other sectors can be its own: a product state tilted by 1e-4 ends
        in the sector where all its spins are turned"""
        if self.empty: return
        import warnings
        warnings.warn("evolve_imaginary_time: the start has weights below "
                "cutoff=%.0e in sectors of %s where the energy is lower. They "
                "were taken as the error of a truncation and kept out of the "
                "evolution. If they belong to the state, evolve its part in "
                "each sector alone, best with set_conserved_sector"
                % (self.chain.cutoff, ", ".join(self.held)), RuntimeWarning,
                stacklevel=stacklevel)

    def finish(self, wf, stacklevel=3):
        for name, held in self.held.items():
            weights = _sector_weights(self.chain, wf, name)
            new = {q: w for q, w in weights.items() if q not in held}
            if sum(new.values()) <= SECTOR_LEAK: continue
            import warnings
            q = max(new, key=new.get)
            warnings.warn("evolve_imaginary_time: the final state has a "
                    "weight of %.1e in sectors of %s where the start has "
                    "less than cutoff=%.0e (mostly %s=%d). H conserves %s, "
                    "and a weight that small cannot be told from the error "
                    "of the truncation, which grows when the energy there "
                    "is lower: evolve the part of the start in each sector "
                    "alone, best with set_conserved_sector"
                    % (sum(new.values()), name, self.chain.cutoff, name, q,
                       name), RuntimeWarning, stacklevel=stacklevel)


def log_grid(tau, tau0, nsteps):
    """The step sizes of the logarithmic grid from 0 to tau: panels
    [0,t1], [t1,2t1], [2t1,4t1], ..., [tau/2,tau] with t1 = tau/2^(P-1) the
    largest such value at most tau0, and nsteps uniform steps on each.
    tau <= tau0 gives one panel."""
    tau, tau0 = float(tau), float(tau0)
    if tau <= 0.: raise ValueError("imaginary time tau must be > 0")
    if tau0 <= 0.: raise ValueError("tau0 must be > 0")
    if int(nsteps) < 1: raise ValueError("nsteps must be >= 1")
    P = 1 if tau <= tau0 else int(np.ceil(np.log2(tau/tau0) - 1e-12)) + 1
    t1 = tau/2.**(P-1)
    ends = [0.] + [t1*2.**j for j in range(P)]
    steps = []
    for a, b in zip(ends[:-1], ends[1:]):
        steps += [(b-a)/int(nsteps)]*int(nsteps)
    return np.array(steps)


def _symbolic(self):
    """H of the chain with its terms, also when it was set as an MPO"""
    from .multioperatortk.staticoperator import symbolic
    return symbolic(self.hamiltonian)


def _unit(H):
    """The largest coefficient of a MultiOperator, its energy unit, a
    constant left out."""
    return max([abs(t[0]) for t in H.op if any(f[0] != "Id" for f in t[1:])]
               +[0.])


def _plan(self, tau, tau0, nsteps, order):
    if self.hamiltonian is None:
        raise ValueError("evolve_imaginary_time: set a Hamiltonian first")
    H = _symbolic(self)
    if tau0 is None:
        u = _unit(H)
        tau0 = 0.01/u if u > 0. else 0.01
    steps = log_grid(tau, tau0, nsteps)
    step_factors(steps[0], order) # validates order
    return steps


def _check_dmrg(self):
    if self.itensor_version not in (3, "python", "julia_live"):
        raise NotImplementedError(
            "evolve_imaginary_time is implemented for itensor_version=3, "
            "'python' and 'julia_live' (got itensor_version=%r); use "
            "mode='ED' for a small chain" % (self.itensor_version,))
    if self.itensor_version == 3 and self.ns < 3:
        raise NotImplementedError("evolve_imaginary_time with "
                "itensor_version=3 needs at least 3 sites; use "
                "itensor_version='python' or mode='ED'")
    if self.itensor_version == "julia_live":
        # no session: the steps are mpsjulialive/implicit.jl's
        if self.ns < 2:
            raise NotImplementedError("evolve_imaginary_time with "
                    "itensor_version='julia_live' needs at least 2 sites; "
                    "use mode='ED'")
    elif not hasattr(getattr(self, "_session", None), "implicit_step"):
        raise NotImplementedError("evolve_imaginary_time needs the "
                "itensor_version=%r session, which is not available here "
                "(is the extension compiled?); use itensor_version='python' "
                "or mode='ED'" % (self.itensor_version,))


def _ground_pair(self):
    """(E0, the ground state), E0 the shift every factor needs. The
    chain's own e0 is that only when a plain ground-state solve produced
    it: after set_gs()/set_initial_wf() it is the energy of the state the
    caller set, and after gs_energy_generalized() that of the generalized
    eigenvector, both above E0, and a shift above E0 puts the pole of the
    trapezoid factor inside the spectrum once dtau (E_s - E0) reaches 2.
    In those cases the energy comes from a solve on a clone, which leaves
    the chain's state as it is."""
    from . import groundstate
    chain = self
    if groundstate.state_supplied(self) or \
            getattr(self, "lam_generalized", None) is not None:
        chain = self.clone()
        chain.set_hamiltonian(self.hamiltonian)
    return float(np.real(chain.gs_energy())), chain.wf0


def _ground_energy(self): return _ground_pair(self)[0]


def _shift(self, shift):
    """(value, from_energy) for the session: the ground-state energy for
    "ground", the running energy for "energy", or a number."""
    if isinstance(shift, str):
        if shift == "ground": return _ground_energy(self), False
        if shift == "energy": return 0., True
        raise ValueError("shift must be 'ground', 'energy' or a number "
                         "(got %r)" % (shift,))
    return float(shift), False


# On ED, the growth as an exponent of the ground state against the state,
# from which its rounding matters: 1e-16 e^23 = 1e-6
ED_GROWTH = 23.
# the overlap with an eigenvector below which it is rounding
ED_ZERO = 1e-12


def _ed_levels(Hm, v, taus, growth):
    """The normalized e^{-tau H} v at the times taus from the eigenvectors
    of H, without the levels that v holds only at rounding (ED_ZERO), or
    None when a symmetry block that v enters is too large to diagonalize:
    that warns where the lowest level of the blocks grew by e^ED_GROWTH.
    growth is the exponent of the level at zero, the ground state."""
    from .algebra import algebra
    from .edtk.eigenblocks import find_blocks
    from scipy.sparse.linalg import eigsh, eigs
    hermitian = algebra.ishermitian(Hm)
    def lowest(b): # the smallest real part of the levels of a block
        h = Hm[b][:, b]
        if len(b) > algebra.maxsize:
            if hermitian:
                return eigsh(h, k=1, which="SA",
                             return_eigenvectors=False)[0]
            return np.min(eigs(h, k=1, which="SR",
                               return_eigenvectors=False).real)
        if hermitian: return np.linalg.eigvalsh(h.toarray())[0]
        return np.min(np.linalg.eigvals(h.toarray()).real)
    blocks = [b for b in (find_blocks(Hm) or [np.arange(len(v))])
              if np.any(v[b])]
    if max(len(b) for b in blocks) > algebra.maxsize:
        # the entries of the other blocks are exact zeros, and stay so
        low = min(lowest(b) for b in blocks)
        growth = growth - float(taus[-1])*float(low)
        if growth > ED_GROWTH:
            import warnings
            warnings.warn("evolve_imaginary_time(mode='ED'): the start has "
                    "no weight on the lowest level of its symmetry block, "
                    "and the rounding on it grew by e^%.0f, so the states at "
                    "the longest times can fall to levels that the start "
                    "does not hold; H is too large to take the levels apart"
                    % growth, RuntimeWarning, stacklevel=5)
        return None
    parts = []
    for b in blocks:
        h = Hm[b][:, b].toarray()
        if not np.any(np.imag(h)): h = np.real(h)
        if hermitian:
            e, U = np.linalg.eigh(h)
            c = U.conj().T@v[b]
        else:
            e, U = np.linalg.eig(h)
            if np.linalg.cond(U) > 1e8: # close to an exceptional point
                import warnings
                warnings.warn("evolve_imaginary_time(mode='ED'): H has no "
                        "complete set of eigenvectors, so the states at the "
                        "longest times keep the rounding, which grew by "
                        "e^%.0f" % growth, RuntimeWarning, stacklevel=5)
                return None
            c = np.linalg.solve(U, v[b])
        keep = np.abs(c) > ED_ZERO
        if np.any(keep): parts.append((b, e[keep], U[:, keep]*c[keep]))
    e0 = min(np.min(e.real) for _, e, _ in parts)
    out = []
    for tau in taus:
        x = np.zeros(len(v), dtype=complex)
        for b, e, W in parts: x[b] = W@np.exp(-tau*(e-e0))
        out.append(x/np.linalg.norm(x))
    return out


def _ed(self, wf, steps, operators):
    """The exact normalized e^{-tau H} wf at every grid time, by
    expm_multiply, and the operators measured there. H is shifted by its
    ground-state energy, so that e^{-dtau (H-E0)} <= 1 does not overflow
    on a long step.

    The norm that a step takes from the state is the growth of the ground
    state in it, exactly. A start that holds the ground state at an
    amplitude a stops at a growth of 1/a, so past e^ED_GROWTH the start
    holds none, and rounding on it and on the levels next to it takes over
    in time. The run is then done from the eigenvectors (_ed_levels), and
    warns when H is too large for that."""
    import scipy.sparse as sparse
    from scipy.sparse.linalg import expm_multiply
    from .edtk.edchain import State
    ed = self.get_ED_obj()
    # refuses a state of another conserved sector
    v = np.array(ed.state_vector(wf, "evolve_imaginary_time"), dtype=complex)
    Hm = sparse.csr_matrix(ed.MO2matrix(self.hamiltonian))
    # for a non-Hermitian H the lowest real part
    e0 = float(np.real(self.gs_energy(mode="ED")))
    Hm = Hm - e0*sparse.identity(Hm.shape[0], format="csr")
    Om = [ed.MO2matrix(op) for op in operators]
    def measure(x): return [np.vdot(x, A@x) for A in Om]
    v = v/np.linalg.norm(v)
    start = v
    vals = [measure(v)]
    growth = 0.
    for dt in steps:
        # the norm after a time t is at least e^{-t <H-E0>}: no underflow
        m = max(1, int(np.ceil(dt*np.vdot(v, Hm@v).real/300.)))
        for _ in range(m):
            v = expm_multiply(-dt/m*Hm, v)
            norm = np.linalg.norm(v)
            growth -= np.log(norm)
            v = v/norm
        vals.append(measure(v))
    if growth > ED_GROWTH:
        states = _ed_levels(Hm, start, np.cumsum(steps), growth)
        if states is not None:
            v = states[-1]
            vals = vals[:1] + [measure(x) for x in states]
    return State(v, ed), np.array(vals)


# The amplitude on the lowest level above which the end of a run under a
# non-Hermitian H is compared with what the start held of it, and the amplitude
# in the start below which this is the size of its errors: a ground state of
# DMRG has 1e-5 and less of the levels of another parity
LEVEL_LEAK, LEVEL_START = 1e-3, 1e-4


def _lowest_pair(self):
    """(Re E0, <L|, |R>), the lowest level of a non-Hermitian H with its left
    and right states, None for a left state that the solve did not give. The
    chain keeps a state that the caller set."""
    from . import groundstate, mpsinterop
    chain = self
    if groundstate.state_supplied(self) or \
            getattr(self, "lam_generalized", None) is not None:
        chain = self.clone()
        chain.set_hamiltonian(self.hamiltonian)
    e0 = float(np.real(chain.gs_energy()))
    left = getattr(chain, "nh_left_wf", None)
    if left is None or getattr(chain, "_nh_left_for", None) is not chain.wf0:
        return e0, None, None
    return (e0, mpsinterop.native(self, left),
            mpsinterop.native(self, chain.wf0))


def _check_lowest_level(self, psi, steps, logs, mid, low):
    """Warns when the evolution of a non-Hermitian H ends with a part on the
    lowest level that is an error of the arithmetic and not of the start, as
    for a start of another reflection parity than that level.

    logs has the log of the norm that each step of e^{-tau (H-mid)} leaves, so
    the lowest level grows against the state by e^gain, with
    gain = -tau (E0-mid) - sum(logs). Its amplitude a at the end, read with the
    left state, was a e^{-gain} in the start. Below LEVEL_START this counts as
    an error when the state stood still on another level for a growth of
    e^STOOD_GAIN, as in _GroundShift, which a product state of a long chain
    does not do. low is a lower bound of Re E0, from the Hermitian part of H.
    With it most short runs need no solve; the others take one ground state."""
    steps, logs = np.asarray(steps), np.asarray(logs)
    taus = np.cumsum(steps)
    if taus[-1]*(mid - low) - np.sum(logs) < -np.log(LEVEL_START): return
    import warnings
    try:
        with warnings.catch_warnings(): # a check, not the result of the call
            warnings.simplefilter("ignore")
            e0, left, right = _lowest_pair(self)
    except (RuntimeError, ValueError, NotImplementedError): return
    if left is None: return
    gains = taus*(mid - e0) - np.cumsum(logs)
    amplitude = abs(left.dot(psi))/abs(left.dot(right))
    if not amplitude > LEVEL_LEAK: return
    held = amplitude*np.exp(-gains[-1]) # in the start
    if held > LEVEL_START: return
    energy = mid - logs/steps # the mean over each step. It can also rise, as
    # for two levels of one real part, whose norm oscillates
    drop = taus[1:]*np.maximum(-np.diff(energy), 0.)
    drop /= 0.5*(steps[1:] + steps[:-1])
    still = drop <= STILL*(energy[1:] - e0)
    if np.sum(np.diff(gains)[still]) < STOOD_GAIN: return
    # the amplitude follows the gain, back to where it was LEVEL_LEAK
    good = gains <= gains[-1] - np.log(amplitude/LEVEL_LEAK)
    warnings.warn("evolve_imaginary_time: the final state has an amplitude of "
            "%.1e on the lowest level of H, Re E = %.6g, which was %.0e in the "
            "start and grew by e^%.0f. So small a part is most often an error "
            "of the start, of the truncation or of rounding, and then the "
            "state leaves the levels that the start holds, for instance those "
            "of its reflection parity. The states up to tau = %.3g are not "
            "affected" % (amplitude, e0, held, gains[-1],
                          np.max(taus[good], initial=0.)),
            RuntimeWarning, stacklevel=5)


def _evolve_general(self, wf, steps, taus, operators):
    """evolve() for a non-Hermitian H on DMRG. The implicit steps need a real
    spectrum bounded below, so each interval of the grid is taken by the
    order-8 polynomial of the exponential, in the number of factors that its
    length and the norm of H ask for (mpsalgebra.exponential_general). The
    cost grows as tau and not as log(tau)."""
    from .mpsalgebra import exponential_general, general_band
    H = _symbolic(self)
    # the Hermitian and the anti-Hermitian part on their own, since the lower
    # edge of the first one is below the real part of every level
    (width, middle), (other, shift) = [general_band(self, 0.5*(H + x))
                                       for x in (H.get_dagger(),
                                                 -1.*H.get_dagger())]
    low = np.real(middle) - 0.5*width
    width, mid = width + other, middle + shift
    norm = wf.norm()
    if not norm > 0.:
        raise ValueError("evolve_imaginary_time: the initial state is zero")
    psi = wf*(1./norm)
    def measure(): return [psi.aMb(op, psi) for op in operators]
    vals = [measure()]
    watch, logs = _SectorWatch(self, psi), []
    for dt in steps:
        # a norm between e^{-GENERAL_GROWTH} and e^{GENERAL_GROWTH} in each
        parts = max(1, int(np.ceil(dt*width/GENERAL_GROWTH)))
        logs.append(0.)
        for _ in range(parts):
            psi = exponential_general(self, H - complex(mid), psi,
                                      dt=-dt/parts, band=(width, 0.))
            norm = psi.norm()
            logs[-1] += float(np.log(norm))
            psi = psi*(1./norm)
        vals.append(measure())
    watch.finish(psi, stacklevel=5)
    if not watch.leaks(psi): # another level of the sectors of the start
        _check_lowest_level(self, psi, steps, logs, float(np.real(mid)), low)
    vals = np.array(vals) if operators else np.zeros((len(taus), 0))
    return taus, vals, psi


# the largest exponent of the norm in one call of the polynomial steps
GENERAL_GROWTH = 200.


def evolve(self, wf, tau, operators=None, nsteps=4, tau0=None, order=8,
           shift="ground", nsweeps=1, tol=1e-10, krylov=10, maxiter=100,
           mode="DMRG", gse_order=None, _penalty=False):
    """Return (taus, values, state): the grid times, the operators measured
    on the normalized state at each of them (shape (len(taus), number of
    operators), empty without operators), and the normalized
    e^{-tau H} wf. Keywords as in Many_Body_Chain.evolve_imaginary_time.

    gse_order=None, the default, takes the global subspace expansions of
    timedependent.StartExpansion when a term of H skips a site and a bond of
    the start is below full: before each of the first two steps, and before
    a later one while a bond that such a term crosses is closed or, for a
    start with a closed bond, up to a time of one over the largest
    coefficient of H. The first steps of the logarithmic grid are so short
    that they carry a
    particle over one or two sites only, and a step, however long, reaches
    no further than its expansion, two applications of H. An integer sets
    the rule by hand, 0 for no expansion.

    gse_order > 1 enlarges the bonds of the state by a global subspace
    expansion of that Krylov order before each of the first GSE_STEPS
    steps, at GSE_CUTOFF, as a METTS sample does (pyitensor/metts.py's
    imaginary_time_evolve): the two-site sweep of a step sees a term of H
    only through the two sites it updates, so on a state whose bonds are
    closed (a product state, or the singlets of a purification) a term
    reaching across them acts as a mean field and never opens them
    (thermal.anneal_implicit, 2026-12-13 audit). mode="ED" is exact and
    ignores it.

    A start with weight in one or two neighboring charge sectors stays in
    them: when the truncation has moved the state into another one of lower
    energy, the evolution is done again, as _penalty=True, with a term in H
    that vanishes in the sectors of the start (_SectorWatch.penalty)."""
    from .mpsalgebra import wavefunction_mode
    from . import mps
    operators = list(operators) if operators is not None else []
    steps = _plan(self, tau, tau0, nsteps, order)
    taus = np.concatenate([[0.], np.cumsum(steps)])
    if mode == "ED" or wavefunction_mode(wf) == "ED":
        if wavefunction_mode(wf) != "ED":
            raise ValueError("evolve_imaginary_time(mode='ED') needs an ED "
                             "state (get_gs(mode='ED') or random_state(mode='ED'))")
        state, vals = _ed(self, wf, steps, operators)
        return taus, vals, state
    if mode != "DMRG":
        raise ValueError("mode must be 'DMRG' or 'ED' (got %r)" % (mode,))
    _check_dmrg(self)
    from . import mpsinterop
    wf = mpsinterop.native(self, wf)  # a state of this chain first
    if not self.is_hermitian(self.hamiltonian):
        return _evolve_general(self, wf, steps, taus, operators)
    held = gs = None
    if isinstance(shift, str) and shift == "ground":
        (value, gs), from_energy = _ground_pair(self), False
        if mpsinterop.kind(gs) is None or not wf.dot(wf).real > 0.: gs = None
        if gs is not None: held = _held_amplitude(wf, gs)
    else: value, from_energy = _shift(self, shift)
    auto, given_order = False, gse_order
    if gse_order is None:
        from .timedependent import _skips_a_site
        auto, gse_order = _skips_a_site(_symbolic(self)), 0
    nexpand = 0
    if int(gse_order) > 1: # off the import path of a plain evolution
        from .pyitensor.metts import GSE_STEPS, GSE_CUTOFF
        nexpand = GSE_STEPS
    if self.itensor_version == "julia_live":
        stepper = _stepper(self, shift, value, order, nsteps, held)
        return _evolve_julia(self, wf, steps, taus, stepper, from_energy,
                             operators, nsweeps, tol, krylov, maxiter,
                             gse_order=int(gse_order), nexpand=nexpand,
                             auto=auto, held=held)
    from .groundstate import send_hamiltonian
    session = self._session
    session.set_sweep_params(self.maxm, self.nsweeps, self.cutoff, self.noise)
    session.set_mpomaxm(max(self.maxm, self.mpomaxm))
    send_hamiltonian(self)
    norm = wf.dot(wf).real
    if norm <= 0.:
        raise ValueError("evolve_imaginary_time: the initial state is zero")
    psi = (wf*(1./np.sqrt(norm))).cpp_handle
    def measure(handle):
        state = mps.MPS(self, cpp_handle=handle)
        return [state.aMb(op, state) for op in operators]
    vals = [measure(psi)]
    # the MPO of H, for <H> and for the expansion of a given gse_order
    stepper = _stepper(self, shift, value, order, nsteps, held)
    Hop = self.toMPO(self.hamiltonian)
    def energy(handle):
        state = mps.MPS(self, cpp_handle=handle)
        return state.aMb(Hop, state).real
    stepper.start(energy(psi))
    watch = _SectorWatch(self, mps.MPS(self, cpp_handle=psi))
    start = None
    if auto:
        from .timedependent import StartExpansion, _below_full_bonds
        if _below_full_bonds(self, psi):
            start = StartExpansion(self, _symbolic(self), None,
                                   "evolve_imaginary_time")
            # <H> is taken out: a large constant in H hides the new
            # directions of H|psi> below the cutoff of the expansion
            state, Kop = mps.MPS(self, cpp_handle=psi), _symbolic(self)
            Kop = self.toMPO(Kop - float(state.aMb(Kop, state).real))
    def implicit(handle, betas, s):
        cutoff = _held_cutoff(self.cutoff, held, getattr(stepper, "gain", 0.))
        session.set_sweep_params(self.maxm, self.nsweeps, cutoff, self.noise)
        try:
            return session.implicit_step(handle, betas, float(s), from_energy,
                                         int(nsweeps), float(tol),
                                         int(krylov), int(maxiter))
        finally:
            session.set_sweep_params(self.maxm, self.nsweeps, self.cutoff,
                                     self.noise)
    for k, dt in enumerate(steps):
        psi = stepper.begins(psi)
        if start is not None:
            if start.stride(k, psi, taus[k]) is None: start = None
            else: psi = start.expand(Kop.cpp_handle, psi, stacklevel=5)
        if k < nexpand:
            if k == 0:  # <H> is taken out here too
                from .timedependent import expansion_operator
                Kgse = expansion_operator(self, _symbolic(self), psi)
            psi = session.global_subspace_expand(Kgse, psi,
                                                 int(gse_order),
                                                 float(GSE_CUTOFF), 0)
        psi = stepper.advance(psi, dt, implicit, energy)
        if operators: vals.append(measure(psi))
    state = mps.MPS(self, cpp_handle=psi).copy()
    # a start that holds the ground state holds its sectors too
    if held is not None:
        end = _held_amplitude(state, gs)
        if end is not None and end > -SECTOR_LEAK: watch.held = {}
    if not _penalty and watch.leaks(state):
        gap = 2.*abs(wf.aMb(self.hamiltonian, wf).real/norm
                     - _ground_energy(self))
        W = watch.penalty(gap)
        if W is not None:
            chain = self.clone()
            chain.set_hamiltonian(_symbolic(self) + W)
            _, vals, state = evolve(
                chain, wf, tau, operators, nsteps, tau0, order, shift,
                nsweeps, tol, krylov, maxiter, mode, given_order, True)
            state = mpsinterop.native(self, state).copy()
            watch.finish(state, stacklevel=4)
            watch.left_out(stacklevel=4)
            return taus, vals, state
    stepper.finish(self.maxm)
    if nexpand: # v3 counts the expansions its certificate refused
        from .pyitensor.gse import warn_session_rejections
        warn_session_rejections(session, "evolve_imaginary_time")
    if not _penalty: watch.finish(state, stacklevel=4)
    if not _penalty and gs is not None and held is None \
            and not watch.leaks(state):
        _check_ground_leak(self, state, gs, stacklevel=4)
    vals = np.array(vals) if operators else np.zeros((len(taus), 0))
    return taus, vals, state


def _evolve_julia(self, wf, steps, taus, stepper, from_energy, operators,
                  nsweeps, tol, krylov, maxiter, gse_order=0, nexpand=0,
                  auto=False, held=None):
    """evolve() on julia_live, which has no session: each step is
    mpsjulialive/implicit.jl's implicit_step, the port of
    pyitensor/implicit.py, on the MPO of the chain's Hamiltonian (built
    once) at the chain's maxm and cutoff. The first nexpand steps are
    preceded by the expansion of gse_order, tdvp.jl's start_expand, which
    takes <H> out itself. auto=True is the rule of gse_order=None in
    evolve(), by the same function."""
    from .mpsjulialive.juliasession import Main, jlconvert
    if auto:
        from . import timedependent as td
        from .mpsjulialive.timedependent import start_below_full
        from .vevtk.mettsvev import GSE_ORDER
        auto = start_below_full(self, wf)
        rule = td.StartExpansion(self, _symbolic(self), None,
                                 "evolve_imaginary_time")
        rule.low = bool(Main.some_bond_below_full(
            wf.jlmps, int(min(td.START_OPEN_STATES, self.maxm))))
    expanded = False
    if nexpand: from .pyitensor.metts import GSE_CUTOFF
    from .mpsjulialive.timedependent import warn_refused_expansions
    from .mpsjulialive.mpo import get_MPO
    from .mpsalgebra import _julia_mps
    H = get_MPO(self.hamiltonian, self)
    norm = wf.dot(wf).real
    if norm <= 0.:
        raise ValueError("evolve_imaginary_time: the initial state is zero")
    psi = (wf*(1./np.sqrt(norm))).jlmps
    def measure(jlmps):
        state = _julia_mps(self, jlmps)
        return [state.aMb(op, state) for op in operators]
    vals = [measure(psi)]
    def energy(jlmps): return complex(Main.aMb(jlmps, H, jlmps)).real
    stepper.start(energy(psi))
    watch = _SectorWatch(self, _julia_mps(self, psi))
    def implicit(jlmps, betas, s):
        betas = jlconvert(Main.Vector[Main.ComplexF64],
                          [complex(b) for b in betas])
        return Main.implicit_step(jlmps, H, betas, float(s),
                                  bool(from_energy), int(self.maxm),
                                  float(_held_cutoff(self.cutoff, held,
                                      getattr(stepper, "gain", 0.))),
                                  int(nsweeps), float(tol), int(krylov),
                                  int(maxiter))
    for k, dt in enumerate(steps):
        psi = stepper.begins(psi)
        if auto and k >= td.START_GSE_STEPS:
            # StartExpansion.stride, with every bond counted as crossed
            cap = self.maxm if rule.early(taus[k]) \
                else min(td.START_OPEN_STATES, self.maxm)
            auto = bool(Main.some_bond_below_full(psi, int(cap)))
        if auto:
            psi = Main.start_expand(H, psi, int(GSE_ORDER),
                                    float(td.START_GSE_CUTOFF),
                                    int(self.maxm))
            expanded = True
        if k < nexpand:
            psi = Main.start_expand(H, psi, int(gse_order), float(GSE_CUTOFF),
                                  int(self.maxm))
        psi = stepper.advance(psi, dt, implicit, energy)
        if operators: vals.append(measure(psi))
    stepper.finish(self.maxm, stacklevel=5)
    if expanded or nexpand: warn_refused_expansions("evolve_imaginary_time")
    vals = np.array(vals) if operators else np.zeros((len(taus), 0))
    state = _julia_mps(self, psi)
    watch.finish(state, stacklevel=5)
    return taus, vals, state


_PLAN_KEYWORDS = ("nsteps", "tau0", "order", "shift", "nsweeps", "tol",
                  "krylov", "maxiter")


def _implicit_available(self):
    """True when the automatic choices (metts_plan, and
    thermal.auto_anneal_method) may take the implicit steps on this chain:
    a v3 or "python" session or a julia_live chain (mpsjulialive/implicit.jl,
    since 2026-11-15: METTS at T=0.05 on 10 sites took 10 s against 521 s by
    TDVP, the same energy to 1e-5), no conserved sector, at least 3 sites on
    v3 and 2 on julia_live, and a Hermitian Hamiltonian.
    thermal.auto_anneal_method adds its own v3-only test."""
    if self.itensor_version not in (3, "python", "julia_live"): return False
    if getattr(self, "conserved_sector", None): return False
    if self.itensor_version == 3 and self.ns < 3: return False
    if self.itensor_version == "julia_live":
        if self.ns < 2: return False
    elif not hasattr(getattr(self, "_session", None), "implicit_step"):
        return False
    return bool(self.is_hermitian(self.hamiltonian))


def metts_step(self, dbeta_half_step=None):
    """The TDVP step of the METTS evolution to beta/2: dbeta_half_step
    itself, or by default 0.05 over the largest coefficient of H
    (_unit()), so that the answer does not depend on the units of H. An
    absolute 0.05 was one step of J*dtau = 5 at J=100 and T=10, where
    <H>/J came out 3.5 per cent high (2026-12-25 audit)."""
    if dbeta_half_step is not None: return float(dbeta_half_step)
    if self.hamiltonian is None: return 0.05 # refused by _plan
    # simplified: set_hamiltonian stores (H+H^dagger)/2 term by term, whose
    # largest coefficient is half the coupling
    u = _unit(_symbolic(self).simplify())
    return 0.05/u if u > 0. else 0.05


def metts_plan(self, T, itime=None, itime_options=None, dbeta_half_step=None):
    """The imaginary-time evolution a METTS sample takes to beta/2: None
    for TDVP steps of dbeta_half_step, or the implicit plan the sessions
    run (a list of betas per step of the logarithmic grid from 0 to
    1/(2T), and the solver keywords), with itime_options the keywords of
    evolve_imaginary_time.

    The implicit steps default to nsteps=8 here, against 4 in
    evolve_imaginary_time, so that their time-step error is that of the
    TDVP default. Measured on a 12-site Heisenberg chain from the Neel
    state against ED at tau = beta/2 (itensor_version=3): TDVP with
    dbeta_half_step=0.05 is off by 2.1e-5, 1.7e-6 and 5.9e-8 in the energy
    at beta/2 = 5, 10, 25, and the trapezoid rule with nsteps=8 by 2.0e-5,
    1.4e-5 and 4.6e-8, in 1.0, 1.2 and 1.6 s against 1.4, 2.8 and 7.3 s;
    with nsteps=4 it is 5 to 30 times less accurate at intermediate beta.

    dbeta_half_step=None is the default step of metts_step().

    itime=None (the default) takes the implicit steps whenever they can
    run here and their grid needs fewer linear solves than TDVP needs
    steps, and TDVP otherwise. One solve costs about one TDVP step, so
    this is the cheaper of the two at matched accuracy: TDVP at high T,
    where its few steps beat the panels of the grid, the implicit steps
    below T of about 0.12 in units of the largest coupling, where their
    number grows as log(beta) against beta."""
    if itime not in (None, "tdvp", "implicit"):
        raise ValueError("itime must be None, 'tdvp' or 'implicit' (got %r)"
                         % (itime,))
    opts = dict(itime_options or {})
    if itime == "tdvp":
        if opts:
            raise ValueError("itime_options= is not used with itime='tdvp'")
        return None
    unknown = sorted(set(opts) - set(_PLAN_KEYWORDS))
    if unknown:
        raise TypeError("itime_options: unknown keyword(s) %s; the known "
                        "ones are %s" % (unknown, list(_PLAN_KEYWORDS)))
    if itime is None and not _implicit_available(self):
        return None
    if itime == "implicit":
        _check_dmrg(self)
    order = opts.get("order", 2)
    beta_half = 1./(2.*T)
    if beta_half == 0.: return None # T=inf: one step of length zero
    steps = _plan(self, beta_half, opts.get("tau0"), opts.get("nsteps", 8),
                  order)
    if itime is None:
        ntdvp = max(1, int(np.ceil(beta_half
                                   / metts_step(self, dbeta_half_step))))
        if len(steps)*(order//2) >= ntdvp: return None
    value, from_energy = _shift(self, opts.get("shift", "ground"))
    return dict(steps=[step_factors(dt, order) for dt in steps],
                shift=value, shift_energy=from_energy,
                nsweeps=int(opts.get("nsweeps", 1)),
                tol=float(opts.get("tol", 1e-10)),
                krylov=int(opts.get("krylov", 10)),
                maxiter=int(opts.get("maxiter", 100)))


def session_plan_kwargs(self, plan):
    """The keywords a session's metts_vev/metts_dynamical_correlator take
    for a plan: implicit= on "python", the itime_* ones on v3."""
    if plan is None: return {}
    if self.itensor_version == "python": return dict(implicit=plan)
    return dict(itime_steps=plan["steps"], itime_shift=plan["shift"],
                itime_shift_energy=plan["shift_energy"],
                itime_nsweeps=plan["nsweeps"], itime_tol=plan["tol"],
                itime_krylov=plan["krylov"], itime_maxiter=plan["maxiter"])
