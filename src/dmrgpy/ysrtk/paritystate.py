"""A ground state of definite fermion parity for the STM spectrum of a
magnetic impurity on a superconductor.

Every tunneling vertex X of ysr.tunneling_operators adds or removes one
electron, so it changes the total fermion parity, and on a ground state of
definite parity <GS|X|GS> = 0 exactly. The unrestricted DMRG solve that the
TASK correlator starts from does not know this. Near the singlet-doublet
transition the two parities are nearly degenerate, and a solve from a
random start can stop at a mixture a|even> + b|odd>. On that state the
elastic weight |<X^dag><X>| is nonzero, the subgap pole splits and moves,
and ysrcurrent.rate_parameters halves u2. stm_poles and rate_parameters
warn about it, but a warning does not give the right spectrum.

The cure is to solve inside one parity sector. The impurity sites each
hold exactly one electron (the penalty Upen of ysr.kondo_chain), so total
Sz fixes the parity: for S=1/2, 2Sz = 0 is even total parity (the
screened singlet, odd bath) and 2Sz = 1 odd (the free doublet). For a spin
S held as 2S sites the bath parity is (2Sz - 2S) mod 2, and with Dz or B
the lowest state of a parity can sit at any |2Sz| <= 2S+1. For N
surrogate spins 2Sz = N + N_bath mod 2. parity_ground_state solves the
lowest state of each 2Sz sector on a copy of the chain, with the warm
starts that keep the impurity charges right (ysr._seed_impurity_charge on
v3 for S > 1/2, surrogate._warm_sector_solve for several spins) and the
charge checks after the solve. It keeps the copy of the lowest sector and
calls promote_to_dense() on it: the state leaves the sector exactly, on
dense indices, and the chain hands it to every correlator
(groundstate.ground_state_on_session), so a charge-changing X can act on
it. ITensor Index identity is per session, so the state is used on the
copy that produced it; the copy is what is returned.

With mode="ED" nothing of this is needed. ED diagonalizes the full
Hamiltonian, so its ground state is an eigenstate of the parity unless the
two parities are exactly degenerate, a fine-tuned point. And an ED chain
with a sector set restricts every operator to that sector, which a
charge-changing X leaves. So on mode="ED" the sector energies are computed
the same way, and the returned chain is a plain copy of fc.

What was checked (tests/test_ysr_parity.py, runs on d22, BLAS pinned to
one thread). TASK works on the promoted state on both backends: on the
4-site chain (J=0.6, Delta=0.1, U = 0 and 0.3, maxm=60, nsweeps=15) the
spectrum agrees with ED (CVM) to 2.6e-11 (v3) and 8.2e-10 ("python"), with
an elastic weight of 0 (v3) or 2e-29 and a missing weight below 7e-16.
Near the transition (8 sites, Lambda=4, J = 0.6 A_Lambda, Delta=0.1,
U=0.3, maxm=60, nsweeps=15, v3) four plain solves from fresh chains all
stopped at a mixture, with elastic weights of 1.2e-2, 9.7e-5, 3.8e-3 and
3.6e-6 of the total, subgap poles split by up to 1e-3 Delta and placed
down to 0.0169 Delta, and u2 between 0.153 and 0.33378. In the parity
sector the elastic weight is 0, there is one pole per bias sign at
0.0190312 Delta (ED: 0.01903116 Delta), and rate_parameters gives
u2 = 0.333787 and v2 = 0.196261 with no warning, the values of a plain
solve that happened to converge at nsweeps=40. The two sector solves cost
about 9 s there, against 7 to 11 s for one plain solve. On a surrogate
dimer next to a parity crossing (L=3, J=0.671, Delta=0.1, first odd state
1.709e-3 above the ground state by ED), three plain solves at maxm=64,
nsweeps=20 were 9.4e-5 to 5.2e-4 above the ED energy on v3 and their dI/dV
off by 1.1e-2 to 4.0e-2 of the peak (7e-5 to 8.8e-4 on "python"); the
parity state is 3.4e-12 (v3) and 2.3e-11 ("python") of the peak from ED.
That dimer has J12 = t_b = 0, so its two spins do not interact. With
J12 = t_b = 0.01 (maxm=64, nsweeps=20) the parity route is off ED by
2.5e-6 of the peak on "python" and 4.5e-9 on v3, where one plain v3 run
was 2.9e-5 off; the plain "python" route is 5.8e-7 off. The "python"
sector solve used to be the slow one here, 1.06e-4 of the peak at
nsweeps=20: its local solves stopped relative to the scale of H plus the
charge penalty, about 2e3 times that of H, so the state kept an
admixture of about 1e-4 in amplitude (1.4e-8 in weight) of the first
excited state of its sector (see pyitensor/dmrg.py's dmrg(penalty=)).

parity="auto", the default of stm_poles, zaverage_stm_spectrum and
surrogate.get_stm_spectrum, pays for the sector solves only when they are
needed. The
plain ground state is solved and probed with two vevs per vertex
(parity_mixture: elastic = sum_X 2|<X>|^2, the elastic weight stm_poles
adds up, against the sum rule total = sum_X <X X^dag + X^dag X>), and
the sector route of parity=True is taken only when elastic > 1e-6 total,
the threshold of stm_poles' warning. Measured on d22 (BLAS on one
thread, run auto1). On the 8-site chain near the transition (v3, maxm=60,
nsweeps=15, U=0.3, nkry=100) the probe tripped on four fresh chains of
four, at 6.3e-6, 3.6e-5, 5.2e-2 and 4.9e-3 of the total, and every one
gave the single pole at 0.0190312 Delta of parity=True with elastic 0;
the plain route on four other fresh chains gave elastic weights of 1.3e-3
to 6.6e-2 of the pole weight and two poles each, between 0.0032 and
0.0189 Delta. One call took 11.5 to 12.8 s with "auto", 9.2 to 11.0 s with
True and 10.8 to 13.7 s with False, measured end to end (the stages
were not timed separately). On the 20-site chain (Lambda=4, rho J=0.15,
Delta=1e-3, maxm=128, nsweeps=20, v3) the plain state is not mixed, the
probe gives 7.5e-25 of the total in 0.07 s against 41 s for the solve,
and "auto" is the plain route. On the coupled surrogate dimer
(J12 = t_b = 0.01) the probe did not trip on either backend (9.4e-14
on "python", 3.2e-22 on v3), and "auto" was off ED by 4.9e-7 ("python")
and 1.1e-8 (v3) of the peak, in 25 s and 10 s, against 2.5e-6 and
5.0e-9 in 40 s and 24 s for True. On mode="ED" the probe is zero away
from an exact degeneracy, and a trip there warns and takes the sector
energies, as True does.

One thing the sector state changes besides the parity: TASK works in the
one-site tangent space of the state it gets, and that space is set by the
bond dimensions. A ground state of definite 2Sz has a smaller Schmidt rank
than the mixture of a degenerate pair +-2Sz that a plain solve returns.
For S=1, Dz=-0.05 and S=3/2, Dz=-0.04 (n=4 and 3, ground state at
2Sz = +-2) the tangent space of the sector state at the chain's cutoff
1e-12 was 562 and 205, against 786 and 297 for the plain state, and its
spectrum differed from ED by 8.7e-4 and 4.8e-2 of the peak at high
energy, while the subgap pole was exact (4e-10). With fc.cutoff = 0 the
tangent space fills the Hilbert space and the spectrum is ED's again
(2.6e-7 and 8e-11 on v3, 1.6e-7 and 2e-10 on "python"). This is the
tangent-space approximation of TASK, which a short chain hides by
saturating it; on a long chain both states are limited by maxm. The
chain's cutoff is used as it is; set fc.cutoff = 0 before the call to
saturate a short chain.
"""

import copy
import fractions

import numpy as np


# the threshold of parity="auto", that of the elastic-weight warning of
# zaverage.stm_poles: elastic > MIXTURE_TOL * total
MIXTURE_TOL = 1e-6


def check_parity(parity):
    """parity as given if it is False, True or "auto", else a ValueError.
    None is not an alias of either."""
    if isinstance(parity, (bool, np.bool_)):
        return bool(parity)
    if isinstance(parity, str) and parity == "auto":
        return parity
    raise ValueError("parity must be False, True or \"auto\", got %r"
                     % (parity,))


def parity_mixture(fc, operators, mode="DMRG"):
    """(elastic, total) of the tunneling vertices on the ground state of
    fc, the probe of parity="auto".

    elastic = sum_X 2 |<X>|^2 is the elastic weight that stm_poles adds up
    over the two orders (X^dag, X) and (X, X^dag), since |<X^dag><X>| =
    |<X>|^2 on a normalized state. total = sum_X <X X^dag + X^dag X> is the
    sum rule of the weights of both orders, what taskdmrg.get_poles
    computes as <A B>, so it holds the pole weights, the elastic weight
    and the weight the tangent space would drop. Each X changes the fermion
    parity, so elastic is exactly 0 on a state of definite parity and is
    the weight of the mixture otherwise (2|ab|^2 times matrix elements for
    a|even> + b|odd>). Two vevs per vertex on the state fc already holds
    (fc.vev solves it if there is none); no correlator is run."""
    elastic, total = 0.0, 0.0
    for X in operators:
        Xd = X.get_dagger()
        elastic += 2.0*abs(complex(fc.vev(X, mode=mode)))**2
        total += abs(complex(fc.vev(X*Xd + Xd*X, mode=mode)))
    return float(elastic), float(total)


def is_mixture(elastic, total):
    """True when the probe of parity_mixture trips: elastic above
    MIXTURE_TOL of total (or any elastic weight with total = 0)."""
    return elastic > MIXTURE_TOL*max(total, 1e-300)


def auto_parity_state(fc, operators, mode="DMRG"):
    """The route of parity="auto": the plain ground state of fc is solved
    (fc.gs_energy), probed with parity_mixture, and only on a mixture
    replaced by parity_ground_state.

    Returns (chain, pinfo, probe): chain is fc itself and pinfo None when
    the probe does not trip, else the copy and the info of
    parity_ground_state; probe is a dict with "elastic", "total",
    "tripped" and "E0_plain" (the energy of the plain solve). On mode="ED"
    the ground state has a definite parity unless the two parities are
    exactly degenerate, a fine-tuned point; the probe is the same there,
    and a trip takes the sector route as parity=True does. At Delta = 0
    there is no parity sector to solve (parity_ground_state raises), so
    the probe never trips there and a mixture is left to the elastic-weight
    warning of stm_poles."""
    e0 = float(np.real(fc.gs_energy(mode=mode)))
    elastic, total = parity_mixture(fc, operators, mode=mode)
    gapped = getattr(fc, "Delta_sc", 0.0) != 0.0
    probe = dict(elastic=elastic, total=total,
                 tripped=gapped and is_mixture(elastic, total), E0_plain=e0)
    if not probe["tripped"]:
        return fc, None, probe
    if fc.get_mode(mode=mode) == "ED":
        import warnings
        warnings.warn("parity=\"auto\": the ED ground state has an elastic "
            "weight %.3g of %.3g, so the two parities are degenerate here; "
            "taking the sector energies of parity_ground_state" % (elastic,
            total), RuntimeWarning, stacklevel=3)
    c, pinfo = parity_ground_state(fc, mode=mode)
    return c, pinfo, probe


def _is_surrogate(fc):
    # an Anderson level on a superconductor lists its site there too, but
    # its charge is free
    return hasattr(fc, "impurities") and not getattr(fc, "anderson", None)


def _number_of_spins(fc):
    from .. import ysr
    # a spin S counts as the 2S spins 1/2 that make its parity of 2Sz
    return (int(2*fc.spin) if ysr.one_superconductor(fc)
            else len(fc.impurities))


def _is_island(fc):
    return hasattr(fc, "island")


def default_sectors(fc):
    """The 2Sz sectors parity_ground_state solves by default, the ones of
    ysr.subgap_energies for a kondo_chain and of surrogate.sector_energies
    for a surrogate chain."""
    from .. import ysr
    if not ysr.conserves_sz(fc): # the two fermion parities are left
        return [0, 1]
    B = getattr(fc, "B_imp", 0.0)
    if _is_surrogate(fc) or ysr.one_superconductor(fc):
        N = _number_of_spins(fc)
        if B == 0.0:
            return ([0, 1] if getattr(fc, "Dz", 0.0) == 0.0
                    else list(range(0, N + 2)))
        return list(range(-(N + 1), N + 2))
    ni = int(2*getattr(fc, "spin", fractions.Fraction(1, 2)))
    if getattr(fc, "Dz", 0.0) == 0.0 and B == 0.0:
        return [0, 1]
    sectors = list(range(0, ni + 2))
    if B != 0.0:
        sectors = [-s for s in sectors[::-1] if s > 0] + sectors
    return sectors


def _solve_sector(fc, sz, mode):
    """(copy of fc solved in the sector 2Sz = sz, its energy, whether it
    was solved by DMRG)."""
    from .. import ysr
    c = copy.deepcopy(fc)
    ysr._set_spin_sector(c, sz)
    dmrg = c.get_mode(mode=mode) == "DMRG"
    if ysr.one_superconductor(fc): # several spins, every backend
        if dmrg:
            ysr._seed_impurity_charge(c, list(fc.penalized))
        e0 = c.gs_energy(mode=mode)
        ysr._check_impurity_charge(c, fc.penalized, mode)
        return c, float(np.real(e0)), dmrg
    if _is_surrogate(fc):
        from . import surrogate
        if dmrg:
            c, e0 = surrogate._sector_solve(c, sz)
            q = surrogate._impurity_charge_error(c, mode)
            if q > 1e-6:
                raise RuntimeError("parity_ground_state: sector 2Sz=%d, the "
                    "DMRG state has sum_i <(N_i-1)^2> = %.2e on the spin "
                    "sites; raise nsweeps or maxm" % (sz, q))
        else:
            e0 = c.gs_energy(mode=mode)
        return c, float(np.real(e0)), dmrg
    ni = int(2*getattr(fc, "spin", fractions.Fraction(1, 2)))
    if dmrg and (_is_island(fc) or (ni > 1 and c.itensor_version == 3)):
        ysr._seed_impurity_charge(c, ni) # island_chain: every backend
    e0 = c.gs_energy(mode=mode)
    # every impurity site holds one electron, also for one spin: a
    # "python" sector solve of kondo_chain(5, J=0.6, Delta=0.1) at 2Sz=0
    # stopped with the impurity empty, +3.27 above ED and no warning, in 8
    # of 400 draws under the bond-dimension ramp (2026-12-11). An Anderson
    # level has no such constraint and is not in fc.penalized
    ysr._check_impurity_charge(c, getattr(fc, "penalized", ni), mode)
    return c, float(np.real(e0)), dmrg


def parity_ground_state(fc, sectors=None, mode="DMRG"):
    """Ground state of fc solved inside its fermion-parity sector, on a
    copy of fc that is returned with the state promoted to dense indices,
    so that a correlator of a charge-changing operator (the tunneling
    vertex) starts from it. fc itself is left untouched.

    fc is a ysr.kondo_chain, one Anderson level on a superconductor
    (ysr.anderson_spin_chain(1, n, Delta=...)), several spins on one
    superconductor (ysr.spin_chain_on_metal with one spin on it, or
    ysr.anderson_spin_chain with one level) or a
    surrogate.surrogate_kondo_chain.
    sectors are the 2Sz values solved (default_sectors: [0, 1] at Dz = B =
    0, otherwise every 2Sz that can hold the lowest state of a parity).
    Each sector is solved on its own copy, the lowest is kept (on a
    degenerate multiplet the smallest |2Sz| within 1e-10 max(1, |E0|), the
    rule of ysr.subgap_energies; any member of a degenerate pair gives the
    same spin-summed spectrum), and its copy gets promote_to_dense().

    Returns (chain, info). info holds "sectors" (2Sz -> energy), "E0",
    "Sz_ground", "E_even" and "E_odd" (lowest energies of each total
    parity), "parity" ("even" or "odd", of the returned state), and for a
    kondo_chain "E_free", "E_screened" and "E_ysr" = E_free - E_screened as
    ysr.subgap_energies defines them; for a surrogate chain and several
    spins on one superconductor "E_bath_even" and "E_bath_odd"; for a
    ysr.island_chain "E_parity" = E_odd - E_even,
    the finite-size parity splitting of ysr.island_energies (its bath is a
    metal, so there is no E_ysr), with the charge check on every spin.
    With mode="ED" (or a chain that the dispatch sends to ED) the
    energies are the ED sector energies and the chain is a plain copy of
    fc, whose ED ground state already has a definite parity
    (module docstring). Raises at Delta = 0, where an Sz sector does not
    fix the particle number, and on a backend with no sectors
    (itensor_version 2, "julia_live")."""
    from .. import ysr
    if ysr.on_metal_leads(fc) and not ysr.one_superconductor(fc):
        raise ValueError("parity_ground_state takes one superconductor: on "
            "a chain of spin_chain_on_metal with several leads each lead "
            "keeps its own fermion parity, so a 2Sz sector alone does not "
            "fix the state, and with shared= it is not reliable")
    if getattr(fc, "Delta_sc", 0.0) == 0.0:
        raise ValueError("parity_ground_state needs a gap, Delta > 0: at "
            "Delta = 0 the particle number is conserved too, so an Sz "
            "sector alone does not fix the state, and a solve stays at the "
            "particle number it started from")
    if sectors is None:
        sectors = default_sectors(fc)
    sectors = sorted(set(int(s) for s in sectors))
    if not ysr.conserves_sz(fc) and sectors != [0, 1]:
        raise ValueError("H of this chain does not conserve S^z, so sectors "
                         "are the two parities, [0, 1]")
    if not any(s % 2 == 0 for s in sectors) or \
       not any(s % 2 == 1 for s in sectors):
        raise ValueError("sectors must contain both parities of 2Sz")
    ens, chains, dmrg = {}, {}, False
    for sz in sectors:
        c, e0, dmrg = _solve_sector(fc, sz, mode)
        ens[sz], chains[sz] = e0, c
    e0 = min(ens.values())
    tie = 1e-10*max(1.0, abs(e0)) # a degenerate multiplet: smallest |2Sz|
    szg = min((s for s, e in ens.items() if e <= e0 + tie),
              key=lambda s: (abs(s), s))
    info = dict(sectors=ens, E0=ens[szg],
                Sz_ground=szg if ysr.conserves_sz(fc) else None,
                parity="even" if szg % 2 == 0 else "odd")
    def lowest(cond):
        v = [e for s, e in ens.items() if cond(s)]
        return min(v) if v else None
    info["E_even"] = lowest(lambda s: s % 2 == 0)
    info["E_odd"] = lowest(lambda s: s % 2 == 1)
    if _is_surrogate(fc) or ysr.one_superconductor(fc):
        N = _number_of_spins(fc)
        info["E_bath_even"] = lowest(lambda s: (s - N) % 2 == 0)
        info["E_bath_odd"] = lowest(lambda s: (s - N) % 2 == 1)
    elif _is_island(fc): # a metal bath: a finite-size split, not E_ysr
        info["E_parity"] = info["E_odd"] - info["E_even"]
    else:
        ni = int(2*getattr(fc, "spin", fractions.Fraction(1, 2)))
        info["E_free"] = lowest(lambda s: s % 2 == ni % 2)
        info["E_screened"] = lowest(lambda s: s % 2 == (ni + 1) % 2)
        if info["E_free"] is not None and info["E_screened"] is not None:
            info["E_ysr"] = info["E_free"] - info["E_screened"]
    if not dmrg: # ED: the plain ground state has a definite parity
        return copy.deepcopy(fc), info
    c = chains.pop(szg)
    chains.clear()
    c.promote_to_dense()
    return c, info
