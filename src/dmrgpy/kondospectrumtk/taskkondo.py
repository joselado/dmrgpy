import numpy as np

# The T=0 Kondo spectrum from the tangent-space Krylov (TaSK) spectrum of
# arXiv:2510.07279, as a drop-in for edkondo.KondoSpectrum.
#
# conductance.py reads a spectrum object through six attributes only (e, p,
# Sx, Sy, Sz in the eigenbasis, T, kB, dim), so the exact second-order,
# third-order Kondo and potential-interference sums run unchanged once the
# full eigenbasis is replaced by a smaller one: the ground state plus the
# Ritz states of P(H-E0)P on the block Krylov space started from
# P S_a|GS>, a = x, y, z, with P the projector on the one-site tangent space
# of the ground-state MPS (pyitensor/task.py).
#
# Why this is the same approximation as the TaSK correlator and no worse:
# the three spin operators act on the one impurity site, so S_j|GS> and
# S_k S_j|GS> are both one-site changes of the ground state and lie in
# span{|GS>} + tangent space exactly. Every column <a|S|GS> is exact; the
# middle vertex <f|S_k|m> is taken between two tangent-space states, as
# <f|P S_k P|m>, which is exact for those states. What is approximate is
# only which states the sums run over: Ritz states of PHP instead of
# eigenstates of H, measured pole by pole by the two-site variance, and
# exact when the bond dimension saturates the Hilbert space and the Krylov
# space is exhausted. The occupied initial state is the ground state, so
# T>0 here is the temperature of the electrodes only (the thermal steps and
# the thermal Kondo log of conductance.py), which is the thermal state of
# the whole problem while kT is far below the lowest excitation; above
# that the constructor raises (WarmSample), and get_kondo_spectrum sums over
# the occupied eigenstates, each with a space of its own (thermaltask.py).
#
# Which Ritz states are eigenstates of PHP is measured, by the residual norm
# ||(PHP - e)|a>|| the block Krylov returns for each of them. It matters at
# T=0, where every pole is a sharp step of dI/dV: a pole with a residual is
# a quadrature node that stands for a group of eigenstates, its energy moves
# with nkry, and it moved between two solves of the same chain whose states
# had an overlap of 1 to 1e-15 (24-site S=1/2 chain, maxm=40, nkry=100: 21
# of the poles with weight converged, and dI/dV different by 3e-3 of its
# peak at the biases a pole had crossed, by 1.3e-2 against nkry=200). The
# converged poles agreed to 3e-13. convergence() reports it and
# get_kondo_spectrum warns. A larger nkry shrinks the open share (0.61 at
# 100, 0.09 at 400 on that chain) and does not close it on a long chain.

# A Ritz state counts as an eigenstate of PHP when its residual norm is
# below this fraction of the width of the spectrum; its energy is then
# right to the square of that over the gap to its neighbours.
CONVERGED_RESIDUAL = 1e-8
# get_kondo_spectrum warns when a pole that is not converged makes a step
# larger than this fraction of the total spectral weight of the spin, the
# value the spin part of the second-order dI/dV reaches once every pole is
# below |eV| (convergence(), "step").
UNCONVERGED_STEP = 1e-3
# The largest Boltzmann factor exp(-e1/kT) of the lowest pole above the
# ground state at which the sample still counts as being in its ground
# state; T>0 raises above it.
THERMAL_OCCUPATION = 1e-3
# The thermal step Theta has a derivative of full width 5.4 kT. Poles that
# are not converged do not matter once they are closer to each other than
# that: the sum over them is then a quadrature of a smooth function. On a
# 24-site chain at nkry=100 the steps are 9e-5 eV apart; at 0.3 K (width
# 1.4e-4 eV) the curve is within 1e-5 of the nkry=200 one and two solves
# agree to 9e-7, at 0.1 K (4.7e-5 eV) within 8e-4 and 2e-4, at T=0 within
# 1.3e-2 and 3e-3.
THERMAL_WIDTH = 5.4
# The three factors of zero_window: a pole counts as degenerate with the
# ground state below PARTNER_ERROR sigma^2/gap, and in no case above
# RESOLVED_SHARE of sigma or of the gap.
PARTNER_ERROR = 10.
RESOLVED_SHARE = 0.1


class WarmSample(ValueError):
    """The sample is not in the state (or the n_gs manifold) that a
    TaskKondoSpectrum runs from: another state is occupied at T."""


def zero_window(sigma, gap):
    """The energy below which a pole cannot be told from a state degenerate
    with the ground state, for a ground state of energy spread sigma =
    sqrt(<H^2>-<H>^2) and the next excitation at gap. The energy of the
    state is above the exact one by at most sigma^2/gap (Temple), and the
    partner, another truncated state, is off by a few times that, hence
    PARTNER_ERROR. The caps keep out a state that is a mixture of two split
    levels: its error is not truncation, and its sigma is of the order of
    the split."""
    return min(PARTNER_ERROR*sigma**2/gap, RESOLVED_SHARE*sigma,
               RESOLVED_SHARE*gap)


def energy_spread(chain):
    """sqrt(<H^2>-<H>^2) of the chain's ground state, gs_energy_fluctuation().
    That one needs the terms of H; for an H set as an MPO (v3 only) the
    session contracts <H H> - 2E<H> + E^2 with nothing compressed, down to
    the rounding of E^2."""
    from ..multioperatortk.staticoperator import StaticOperator
    H = chain.hamiltonian
    if not isinstance(H, StaticOperator):
        return float(chain.gs_energy_fluctuation())
    s, h, w = chain._session, H.cpp_handle, chain.get_gs().cpp_handle
    norm = s.overlap(w, w).real
    e0 = s.overlap_aMb_operator(w, h, w).real/norm
    var = s.operator_set_matrix_element([(1., [h, h]), (-2.*e0, [h])], e0*e0,
                                        w, w).real/norm
    return float(np.sqrt(abs(var)))


class TaskKondoSpectrum():
    """The ground state and the Ritz states that the impurity spin reaches,
    with the impurity Sx/Sy/Sz in that basis, in the shape of
    edkondo.KondoSpectrum at T=0. p is one-hot on the converged ground
    state, the DMRG route's own T=0 (get_kondo_spectrum's n_gs averages a
    degenerate manifold on top of it).

    order=2 builds only row and column 0 of Sx, Sy and Sz, the transitions
    out of the ground state, which is all conductance.second_order_dIdV
    reads (p is one-hot on row 0); the tangent-tangent block is zero and
    column_only is True, and the third-order sums refuse such a spectrum.
    connected_to_ground_state then sees the direct transitions only, the
    ones the second-order sum runs over. order=3 (the default) builds the
    full matrices.

    broadening (Gamma0 of the call; 0 leaves the poles as they are) bounds
    the poles that are checked for being the partner of a degenerate ground
    state, which a truncated solve leaves off zero, and member_split is the
    spread of the energies of the n_gs members, see _partners_to_zero.

    emax, max|eV| of the call, asks for the check of the tangent space
    (taskdmrg.session_spectrum), at order=2 for the transitions below it,
    and at order=3 for all of them, which are the intermediate states of the
    Kondo log at any bias, also at zero: on a state of
    small bond dimension the space can miss the spin flip, or the exchange
    that moves it, and it is then enlarged. space says which one the
    spectrum was built in and space_check what the check left; None, the
    default, builds in the plain space with no check.

    excited=True says that the state of the chain is one occupied eigenstate
    of a thermal sum (thermaltask.py), and not the ground state: the states
    below it are then lines like the others, and nothing is asked of T.

    occupation is the Boltzmann factor of an excited state above which the
    sample is warm (WarmSample)."""
    def __init__(self, chain, site, nkry=100, kB=8.617333262e-5,
                 degeneracy_tol=1e-9, T=0., n_gs=1, manifold_window=0.,
                 order=3, broadening=0., member_split=None, emax=None,
                 excited=False, occupation=THERMAL_OCCUPATION):
        from .. import taskdmrg
        taskdmrg._check_backend(chain, "get_kondo_spectrum(mode=\"DMRG\")")
        if isinstance(nkry, bool) or not isinstance(nkry, (int, np.integer)) or nkry < 1:
            raise ValueError("nkry must be a positive integer, got %r" % (nkry,))
        if not T >= 0.:
            raise ValueError("T must be >= 0, got %r" % (T,))
        if order not in (2, 3):
            raise ValueError("order must be 2 or 3, got %r" % (order,))
        self.chain = chain
        self.site = site
        self.T = float(T)
        self.kB = kB
        self.manifold_window = float(manifold_window)
        self.order = int(order)
        self.column_only = self.order == 2
        taskdmrg.ground_state(chain) # no session on julia_live
        ops = []
        for name in ("Sx", "Sy", "Sz"):
            op = getattr(chain, name)[site]
            ops.append((op.to_terms(), op.get_dagger().to_terms()))
        self.nkry = int(nkry)
        # On "python" the state of a real H is rotated to a real gauge
        # first, and imaginary_dropped is the part of the state, relative
        # to its norm, that this drops (0.0 for a state that is real as
        # exported, None when the complex gauge is kept; see
        # taskdmrg.real_gauge_state)
        info = {}
        if emax is not None:
            # the transitions that the sums read: at order=3 all of them,
            # as intermediate states, at any bias
            from .conductance import THETA_CUT
            emax = (np.inf if self.order == 3
                    else float(emax) + THETA_CUT*kB*self.T)
        e, mats, dim, res, self.imaginary_dropped = taskdmrg.session_spectrum(
                chain, ops, int(nkry), residual=True, column=self.column_only,
                gauge=True, emax=emax, check_info=info)
        self.space = info.get("space", "plain")
        self.space_check = info.get("check")
        e = np.asarray(e, dtype=float)
        self.residual = np.asarray(res, dtype=float)
        # A state degenerate with the ground state comes out of the Ritz
        # solve at +-1e-16 rather than at 0, and the zero-bias point then
        # reads the Theta0 step on one side or the other at random: on a
        # Kramers doublet the n_gs=2 average missed ED by 37% at eV=0, in 5
        # runs of 6, and agreed to 1e-15 everywhere else. Snapped to 0
        # within edkondo.KondoSpectrum's own degeneracy_tol, relative to
        # the bandwidth, so the step is read at Theta0(0) = 1/2 as on ED.
        width = max(np.max(np.abs(e)), 1e-300)
        e[np.abs(e) <= degeneracy_tol*width] = 0.
        # energy spread of the state (None: not needed) and the poles it
        # leaves open, see _partners_to_zero
        self.sigma, self.unresolved = None, np.zeros(0)
        self.excited = bool(excited)
        self.occupation = float(occupation)
        if np.any((e != 0.) & (np.abs(e) <= broadening)):
            self._partners_to_zero(e, mats, width, broadening, n_gs, member_split)
        # A Ritz energy of P(H-E0)P is the energy of an actual state, so one
        # below the snapping window means the state handed over is not the
        # ground state: on a near-degenerate doublet DMRG can stop at a
        # mixture of the two members, and the sums below then measured an
        # order-one deviation from ED (2026-10 audit, finding 3). The
        # exception is a state the impurity spin does not connect to the
        # ground state: on a state promoted from a conserved sector, P
        # commutes with the charge, rounding seeds a lower sector and the
        # Krylov space finds it at the bottom of the spectrum, with no
        # matrix element to anything the sums reach (Ne=21 next to an
        # Ne=20 sector 89 meV lower, on 7 orbitals of 20).
        if np.min(e) < 0. and not self.excited:
            import warnings
            below = np.flatnonzero(e < 0.)
            reached = connected_to_ground_state(mats)
            coupled = below[reached[below]]
            if len(coupled):
                warnings.warn(
                    "get_kondo_spectrum(submode=\"TASK\"): the tangent space "
                    "of the ground state reaches a state %.3g below it, so the "
                    "state DMRG converged to is not the ground state (an "
                    "accidental near-degeneracy, or an unconverged solve). "
                    "Converge further, or pass n_gs= for a degenerate manifold."
                    % (np.min(e[coupled]),), RuntimeWarning, stacklevel=4)
            else:
                warnings.warn(
                    "get_kondo_spectrum(submode=\"TASK\"): %d Ritz states "
                    "lie below the ground state (the lowest %.3g below it), "
                    "but the impurity spin does not connect them to it, so "
                    "they do not enter the spectrum: on a state promoted "
                    "from a conserved sector, rounding seeds a lower charge "
                    "sector. Row 0 is the ground state, not argmin(e)."
                    % (len(below), -np.min(e)), RuntimeWarning, stacklevel=4)
        self.e = e
        self.dim = len(self.e)
        self.tangent_dimension = dim
        self.p = np.zeros(self.dim)
        self.p[0] = 1.
        self.Sx, self.Sy, self.Sz = mats
        # states of the ground level that the average does not hold
        self.left_out = 0 if self.T > 0. or self.excited else max(0, int(
            np.sum(connected_to_ground_state(mats) & (e == 0.))) - n_gs)
        self.n_gs = n_gs
        if self.T > 0. and not self.excited:
            self._check_cold(mats, n_gs)
            self._check_hidden(n_gs)

    def _partners_to_zero(self, e, mats, width, broadening, n_gs, member_split):
        """Set to 0, in place, the poles within broadening of zero that are
        the partner of a degenerate ground state. At a truncated bond
        dimension the partner sits off zero by the error of the solve
        (1.5e-9 eV for J = 1 meV on 9 sites at maxm=10), and at T=0 the step
        of the spin flip was then closed, or open twice, at eV=0.

        A pole is a partner below zero_window. With n_gs>1 the caller
        declares a degenerate manifold, and the n_gs-1 poles closest to zero
        are its members up to sigma itself, the distance within which H has
        a level, unless the energies of the members are split by that much
        too. A splitting the solve resolves (a field) stays as it is. The
        poles left between the window and sigma go to self.unresolved, and
        so does a member of the declared manifold left above sigma."""
        reached = connected_to_ground_state(mats)
        reached[0] = False
        rows = np.flatnonzero(reached & (e != 0.) & (np.abs(e) <= broadening))
        if not len(rows): return
        rows = rows[np.argsort(np.abs(e[rows]))]
        sigma = self.sigma = energy_spread(self.chain)
        above = e[reached & (e > broadening)]
        window = np.full(len(rows), zero_window(
            sigma, float(np.min(above)) if len(above) else width))
        member = np.zeros(len(rows), dtype=bool)
        if n_gs > 1 and member_split is not None:
            free = max(n_gs - 1 - int(np.sum(reached & (e == 0.))), 0)
            member = np.abs(e[rows]) > 2.*member_split
            member[free:] = False
            window[member] = max(window[0], sigma)
        size = np.abs(e[rows])
        self.unresolved = e[rows[(size > window) & ((size <= sigma) | member)]]
        e[rows[size <= window]] = 0.

    def warn_left_out(self, stacklevel=5):
        """Warn at T=0 when the spin of the site connects the ground state to
        more degenerate states than n_gs averages over. The states of one spin
        multiplet all give the same dI/dV with an unpolarized tip, so a level
        that is one multiplet does not warn."""
        if not self.left_out or self._one_multiplet(): return
        import warnings
        warnings.warn(
            "get_kondo_spectrum(submode=\"TASK\"): the ground level holds at "
            "least %d degenerate states, and dI/dV is that of %d of them "
            "(n_gs=%d). It can depend on which one the solver finds. Pass "
            "n_gs= the number of states of the level (get_gs_degeneracy()) "
            "for the average over it, as mode=\"ED\" takes it."
            % (self.n_gs + self.left_out, self.n_gs, self.n_gs),
            RuntimeWarning, stacklevel=stacklevel)

    def _one_multiplet(self, tol=1e-3):
        """Whether the ground level is the 2S+1 states of one total spin S.
        The three components of one spin reach three partners at most, so a
        level where four states are seen can hold more, and is counted."""
        c = self.chain
        total = [sum(x for x in S if not isinstance(x, (int, float)))
                 for S in (c.Sx, c.Sy, c.Sz)]
        s2 = float(np.real(c.vev(sum(S*S for S in total))))
        g = self.n_gs + self.left_out
        if g >= 4:
            size = round(np.sqrt(4.*s2 + 1.))
            if size < g or abs(s2 - (size*size - 1)/4.) >= tol: return False
            from ..dynamicstk.groundlevel import members
            g = len(members(c)) # solved on a copy of the chain
        return abs(s2 - (g*g - 1)/4.) < tol # S(S+1) at 2S+1 = g

    def warn_unresolved(self, eVs, stacklevel=5):
        """Warn at T=0 when a bias lies below a pole that the solve cannot
        tell from zero (self.unresolved): its step is closed there, and it
        would be half open at eV=0 for a degenerate state."""
        if self.T > 0. or not len(self.unresolved): return
        size = np.abs(self.unresolved)
        if np.min(np.abs(np.asarray(eVs, dtype=float))) > np.max(size): return
        import warnings
        warnings.warn(
            "get_kondo_spectrum(submode=\"TASK\"): %d pole(s) between %.3g "
            "and %.3g lie within the energy spread %.3g of the ground state "
            "(the square root of its variance), or next to it in a manifold "
            "that n_gs= declares degenerate, so the solve does not tell a "
            "degenerate ground state from a split one, and dI/dV at "
            "|eV| <= %.3g depends on which it is. Raise maxm or nsweeps, or "
            "pass n_gs= for a degenerate manifold."
            % (len(size), np.min(size), np.max(size), self.sigma,
               np.max(size)), RuntimeWarning, stacklevel=stacklevel)

    def warn_space(self, stacklevel=5):
        """Warn when the space of the spectrum does not hold the
        transitions of the spin that the call reads, also after it was
        enlarged."""
        from .. import taskdmrg
        c = self.space_check
        if c is None or not taskdmrg.in_doubt(c): return
        import warnings
        warnings.warn(
            "get_kondo_spectrum(submode=\"TASK\"): the tangent space of the "
            "ground state, enlarged as far as its work limit allows, is not "
            "converged. It misses %.2g of the spectral weight of the spin, "
            "and the steps of dI/dV may sit at a wrong energy (variance of "
            "the poles times their weight, over their energy squared: %.2g). "
            "The ground state has a "
            "small bond dimension: set cutoff=0 on the chain, with maxm large "
            "enough, and solve again, or use mode=\"ED\" on a short chain."
            % (c["missing"], c["loose"]), RuntimeWarning,
            stacklevel=stacklevel)

    def _check_cold(self, mats, n_gs):
        """Raise unless the state the sums run from is the thermal state at
        self.T: no state the spin reaches may be occupied, beyond the
        degenerate manifold that n_gs declares.

        The members of a manifold are the poles within THERMAL_OCCUPATION
        kT of the ground state, whose Boltzmann factors are 1 to that
        accuracy, so the equal weights of n_gs are the thermal ones; at a
        truncated maxm the partner of a member is not at zero exactly
        (1.5e-9 eV on 9 sites at maxm=10), so with n_gs>1 the n_gs-1 poles
        closest to zero within manifold_window (Gamma0, the split
        get_kondo_spectrum accepts between members) are members too: with
        1e-3 kT alone the partner fell outside below 17 mK on that chain,
        and the call that T=0 and 0.1 K run was refused. The lowest pole above them
        enters with its residual subtracted: a Ritz energy is an upper
        bound, and a short Krylov space puts it too high (0.47 meV at
        nkry=3 for 0.29 meV on a 24-site chain), which would let a warm
        sample through."""
        e, kT = self.e, self.kB * self.T
        near = THERMAL_OCCUPATION * kT
        rows = np.arange(1, self.dim)
        reached = connected_to_ground_state(mats)[1:]
        partners = rows[np.abs(e[1:]) <= near]
        if len(partners) > n_gs - 1:
            raise WarmSample(
                "get_kondo_spectrum(mode=\"DMRG\", T=%g): %d more state(s) "
                "lie within %.3g of the ground state, so at this "
                "temperature the sample is in a manifold of %d states and "
                "not in the %d that n_gs=%d averages. Pass n_gs=%d, or use "
                "mode=\"ED\"." % (self.T, len(partners), near,
                                  len(partners) + 1, n_gs, n_gs,
                                  len(partners) + 1))
        # the members a truncated solve moved off zero, but no further
        # than the manifold window
        member = np.zeros(len(rows), dtype=bool)
        member[partners - 1] = True
        free = n_gs - 1 - len(partners)
        if free > 0 and self.manifold_window > near:
            cand = rows[(np.abs(e[1:]) <= self.manifold_window) & ~member]
            cand = cand[np.argsort(np.abs(e[cand]))][:free]
            member[cand - 1] = True
        below = rows[(e[1:] < -near) & reached & ~member]
        if len(below):
            raise ValueError(
                "get_kondo_spectrum(mode=\"DMRG\", T=%g): the spin of site "
                "%d reaches a state %.3g below the state DMRG converged to, "
                "which is then not the ground state, and no thermal "
                "spectrum follows from it. Converge the ground state "
                "further, or use mode=\"ED\"."
                % (self.T, self.site, -np.min(e[below])))
        above = rows[(e[1:] > near) & ~member]
        if not len(above):
            return
        k = above[np.argmin(e[above])]
        lowest, floor = e[k], max(e[k] - self.residual[k], 0.)
        if np.exp(-floor / kT) <= self.occupation:
            return
        bound = "T below %.3g" % (
            lowest / (self.kB * np.log(1. / self.occupation)))
        width = max(float(np.max(np.abs(e))), 1e-300)
        if self.residual[k] > CONVERGED_RESIDUAL * width:
            raise ValueError(
                "get_kondo_spectrum(mode=\"DMRG\", T=%g): the lowest pole, "
                "%.3g above the ground state, is not converged at nkry=%d "
                "(residual %.2g), so the lowest excitation is only known to "
                "be above %.3g, a Boltzmann factor of up to %.2g, above "
                "%.0e. Raise nkry, or use mode=\"ED\"."
                % (self.T, lowest, self.nkry, self.residual[k], floor,
                   np.exp(-floor / kT), self.occupation))
        raise WarmSample(
            "get_kondo_spectrum(mode=\"DMRG\", T=%g): the lowest "
            "excitation the spin of site %d reaches is %.3g above "
            "the ground state, a Boltzmann factor of %.2g at this "
            "temperature, above %.0e. The DMRG route keeps the "
            "sample in its ground state and only the electrodes at "
            "T, so it is not the thermal spectrum here; use "
            "mode=\"ED\" or itensor_version=\"python\" or 3, or %s."
            % (self.T, self.site, lowest, np.exp(-lowest / kT),
               self.occupation, bound))

    def _check_hidden(self, n_gs):
        """Raise WarmSample when a state that the spin does not reach is
        occupied, as the flip of a neighbour with an Ising coupling, or a
        singlet below the triplets (taskdmrg.tangent_levels). For a chain of
        spins without a sector only: a random start has every charge."""
        from .. import taskdmrg
        chain, kT = self.chain, self.kB * self.T
        if (getattr(chain, "conserved_sector", None)
                or any(not 2 <= s < 100 for s in chain.sites)):
            return
        e = taskdmrg.tangent_levels(chain, self.nkry)
        if n_gs > 1: # the members are not counted here
            e = e[e > max(THERMAL_OCCUPATION * kT, self.manifold_window)]
        if len(e) and np.exp(-max(e[0], 0.) / kT) > self.occupation:
            raise WarmSample(
                "get_kondo_spectrum(mode=\"DMRG\", T=%g): a state that the "
                "spin of site %d does not reach is %.3g above the ground "
                "state and occupied at this temperature; use mode=\"ED\" or "
                "itensor_version=\"python\" or 3, or a lower T."
                % (self.T, self.site, e[0]))

    def convergence(self, emax=np.inf):
        """How much of the spectrum below the excitation energy emax the
        Krylov space has converged. Returns a dict: "poles", the number of
        poles with weight there; "unconverged", how many of them have a
        residual norm above CONVERGED_RESIDUAL times the width of the
        spectrum (and, at T>0, lie further from their neighbours than the
        width of the thermal step, which does not resolve closer ones);
        "weight", the fraction of the spectral weight
        sum_k |<a|S_k|GS>|^2 in that window they carry; and "step", the
        largest of their weights over the total weight of every row, the
        poles above emax included. That is the size of the largest step of
        the second-order dI/dV whose position is not converged, relative
        to the value the spin part of that curve reaches once every pole
        is below |eV| (its plateau at U=0), and not relative to the
        largest value on the biases asked for: on a window that holds a
        small part of the weight it is smaller than that ratio, and with
        U larger, since the 4U^2 of the elastic term is not in it. At T>0 a step is
        smooth, and a pole that moves by d changes the curve by about
        d/(THERMAL_WIDTH kT) of its weight, so there each weight in "step"
        is scaled by min(1, d/(THERMAL_WIDTH kT)), with d = min(r, r^2/g)
        the distance from a Ritz energy with residual r to an eigenvalue
        of PHP, g being the distance to the nearest other Ritz energy.
        Measured against nkry=300 on one state at nkry=100: on a gapped
        20-site chain the size went from 4.1e-3 to 3.0e-5 at 0.1 K (true
        change 6.5e-8) and to 1.1e-4 at 0.05 K (7.0e-7), so the warning no
        longer fires; on a uniform 24-site chain it went from 3.7e-2 to
        1.5e-2 at 0.05 K (8.7e-4) and still fires. In both it stays above
        the true change."""
        w = sum(np.abs(M[:, 0]) ** 2 for M in (self.Sx, self.Sy, self.Sz))
        total = max(float(np.sum(w)), 1e-300)
        width = max(float(np.max(np.abs(self.e))), 1e-300)
        window = ((self.e != 0. if self.excited else self.e > 0.)
                  & (self.e <= emax) & (w > 1e-14 * total))
        loose = window & (self.residual > CONVERGED_RESIDUAL * width)
        if self.T > 0. and loose.any():
            # a thermal step does not resolve poles closer than its width.
            # The distance is the one to the third nearest pole with
            # weight: the three spin operators give up to three poles at
            # nearly the same energy, which are one step, not three
            ew = np.sort(self.e[w > 1e-14 * total])
            k = min(3, len(ew) - 1)
            apart = np.array([np.sort(np.abs(ew - x))[k] if k > 0 else np.inf
                              for x in self.e])
            loose &= apart > THERMAL_WIDTH * self.kB * self.T
        inside = max(float(np.sum(w[window])), 1e-300)
        step = w[loose]
        if self.T > 0. and loose.any():
            step = step * self._thermal_shift_factor(np.flatnonzero(loose))
        return {"poles": int(np.sum(window)),
                "unconverged": int(np.sum(loose)),
                "weight": float(np.sum(w[loose])) / inside,
                "step": float(np.max(step)) / total if loose.any() else 0.}

    def _thermal_shift_factor(self, rows):
        """For the Ritz states in rows, min(1, d/(THERMAL_WIDTH kT)): the
        part of its weight by which a thermal step moves when the pole
        moves by d. A Ritz energy with residual r is within r of an
        eigenvalue of PHP, a bound. It is within r^2/delta (Kato-Temple)
        when delta is the gap to the rest of the spectrum of PHP, which is
        not known here; d = min(r, r^2/g) takes for it the distance g to
        the nearest other Ritz energy, which can be larger (a loose pole
        standing for several eigenvalues), so d is an estimate and not a
        bound: on diag(-1, 1, 5) from the two starts (e1+e2)/sqrt(2) and e3
        it gives 0.2 for a true distance of 1. Measured on the 2026-11 hunt
        chains it stayed above the true change; only the size of the
        warning reads it, never dI/dV. A Ritz energy degenerate with
        another one gets d = r."""
        es = np.sort(self.e)
        r = self.residual[rows]
        g = np.array([np.sort(np.abs(es - self.e[k]))[1] if len(es) > 1
                      else np.inf for k in rows])
        quad = np.full(len(rows), np.inf)
        np.divide(r ** 2, g, out=quad, where=g > 0.)
        d = np.minimum(r, quad)
        return np.minimum(1., d / (THERMAL_WIDTH * self.kB * self.T))

    def warn_unconverged(self, emax, stacklevel=5):
        """Warn when a pole below emax whose position is not converged
        makes a step of dI/dV above UNCONVERGED_STEP of the total spectral
        weight of the spin (convergence(), "step")."""
        c = self.convergence(emax)
        if c["step"] <= UNCONVERGED_STEP:
            return c
        import warnings
        warnings.warn(
            "get_kondo_spectrum(submode=\"TASK\"): %d of the %d poles below "
            "max|eV| = %.3g are not converged at nkry=%d, and they carry "
            "%.2g of the spectral weight there. %s, so at the biases next "
            "to these poles the curve changes with nkry, and from one solve "
            "of the ground state to the next, by up to %.2g of the value "
            "its spin part reaches once every pole is below |eV|. A larger "
            "nkry makes this smaller; on a long chain at "
            "T=0 it does not remove it, and a temperature of the electrodes "
            "above the spacing of the poles does."
            % (c["unconverged"], c["poles"], emax, self.nkry, c["weight"],
               "At T=0 every pole is a sharp step of dI/dV" if self.T == 0.
               else "At T=%g the thermal step is narrower than their "
               "spacing and than how far they can still move" % self.T,
               c["step"]),
            RuntimeWarning, stacklevel=stacklevel)
        return c


def connected_to_ground_state(mats, tol=1e-8):
    """Which rows of the basis the operators in `mats` connect to row 0,
    the ground state, through any chain of matrix elements above tol times
    the largest one. A state outside that set has no amplitude in any of
    the conductance sums, whatever its energy."""
    A = sum(np.abs(M) for M in mats)
    A = (A + A.T) > tol*max(np.max(A), 1e-300)
    reached = np.zeros(len(A), dtype=bool)
    reached[0] = True
    front = [0]
    while front:
        new = np.flatnonzero(A[front].any(axis=0) & ~reached)
        reached[new] = True
        front = list(new)
    return reached
