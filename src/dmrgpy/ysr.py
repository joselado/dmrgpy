"""A magnetic impurity on a superconducting substrate: the Kondo impurity
coupled to the Wilson chain of a BCS band, its subgap (Yu-Shiba-Rusinov)
states, and the STM spectrum dI/dV.

The substrate is a BCS band of half-width D with s-wave gap Delta,

    H_band = sum_k eps_k c^dag_k c_k
             + Delta sum_k (c^dag_{k up} c^dag_{-k dn} + h.c.),

the model of Zitko, Bodensiek and Pruschke, arXiv:1008.1734. The pairing
is diagonal in energy and the same for both spins, and the Wilson map is
one real orthogonal matrix O applied to both spins, so
sum_q a^dag_{q up} a^dag_{q dn} = sum_n f^dag_{n up} f^dag_{n dn} since
O O^T = 1. The Wilson chain of the BCS band is the normal Wilson chain of
wilsonchain.wilson_chain plus the uniform onsite pairing on every site
(tests/test_ysr.py checks it on the Bogoliubov-de Gennes Green function).

The mesh. On the default mean-energy mesh the chain has the low-energy
density of states rho/A_Lambda (lambda_factor), so the continuum J is
J*A_Lambda on the chain. kondo_chain(mesh="zp") takes the
representative-energy mesh of Zitko and Pruschke (arXiv:0810.4765, see
wilsonchain.py), whose density of states is rho at low energy and at the
band edge, and there the continuum J goes on the chain bare
(tests/test_ysr_mesh.py checks both on the classical YSR energy and on
the z-averaged density of states of the BdG chain).

The impurity is a spin 1/2, J S.s_0 with s_0 = f_0^dag (sigma/2) f_0,
held as a native spinful site with one electron on it: it has no hopping,
so its charge is conserved and a penalty Upen (N_imp - 1)^2 removes the
empty and doubly occupied states exactly. Total Sz is conserved too, and
since the impurity carries one electron, Sz = 0 (in 2*Sz units) holds the
states of even total parity (the screened singlet, whose bath holds the
bound quasiparticle and so an odd number of electrons) and Sz = 1 the odd
ones (the free doublet over the BCS vacuum, an even bath). So the energy
of the subgap state is a difference of two sector ground states, with no
excited-state solve.

A spin S > 1/2 with uniaxial anisotropy, J S.s_0 + D_z (S^z)^2 + B S^z,
is held as 2S such sites (sites 0 to 2S-1, the bath from site 2S on), each
with one electron, bound by a ferromagnetic Hund coupling
-J_H sum_{a<b} s_a.s_b = -(J_H/2) (S_imp^2 - 3S/2), S_imp = sum_a s_a.
Every physical term is a function of the vector S_imp, so it commutes
with S_imp^2 and the spin-S multiplet is an exactly decoupled block: J_H
only has to put it lowest, which it does once J_H S, the gap to the
multiplet S-1, exceeds the physical terms (tests/test_ysr_spin.py checks
<S_imp^2> = S(S+1) to roundoff on ED and DMRG). The impurity carries 2S
electrons, so the parity of the bath is (2 Sz - 2S) mod 2 in 2*Sz units:
the free spin over the BCS vacuum (bath even) has 2 Sz = 2S mod 2 and the
screened state, spin S-1/2 in one channel, the other parity. With D_z the
lowest state of a parity can sit at any |Sz| up to S+1/2, so
subgap_energies scans the sectors. This is the model of arXiv:1008.1734,
whose exchange is J S_imp.s with the same J for every S. No term changes
the charge of an impurity site, so a two-site solve keeps the impurity
charges of its starting state, and on itensor_version=3 a sector solve
starts from a short solve with a weak impurity-bath hopping
(_seed_impurity_charge); every solved state is checked to hold one
electron per impurity site.

A spin chain on a superconducting island (island_chain) is the same
encoding with a different bath: ns spins 1/2 on singly occupied native
sites, coupled by Js S_i.S_{i+1}, the last one Kondo coupled by JK to the
first of ni island sites with the pairing Delta put by hand, and the last
island site hopping by t_c onto a normal Wilson chain. The metal is
gapless, so the two parities are split by a finite-size level of the
Wilson chain, not by a subgap state, and island_energies reports that
splitting, E_parity = E_odd - E_even, against its value at JK=0; the
sector solves, the charge seeding and the parity state are the ones
above, with ns penalized sites.

A spin chain on a normal metal (spin_chain_on_metal) is that encoding
with no island: ns spins 1/2 and the Wilson chain of the metal, Kondo
coupled to any one spin of the chain, the one under the tip. The Wilson
chain comes after all the spins also when that spin is in the middle, so
the Kondo term is then long-range (docs/development.md 4.8i says why this
order and not one that alternates the spins with the Wilson sites). With
a list of spins every spin of the list has a Wilson chain of its own,
independent baths, placed by order= (_chain_on_metal), and
anderson_spin_chain makes the spins of the list Anderson levels that
hop onto their metal instead of Kondo spins, with the level's own
d^dag as the tip vertex.

The STM spectrum is the composite-operator form of
docs/kondo_higher_order_plan.md: at lowest order in the tip coupling the
tip electron enters through

    X_sigma^dag = sum_s' f^dag_{site,s'} [U delta + sigma.S]_{s' sigma}/2

(f at the substrate site under the tip, S the impurity spin, U the ratio
of direct to exchange tunneling), and with a normal tip at T=0

    dI/dV(V) ~ A(eV),  A(w) = sum_sigma [A^e_sigma(w) + A^h_sigma(-w)],
    A^e_sigma(w) = sum_n |<n|X_sigma^dag|GS>|^2 delta(w - (E_n - E_GS)),

and A^h the same with X_sigma. A superconducting tip is a convolution of
A(w) with the tip BCS density of states (tip_convolution).
"""

import copy
import fractions

import numpy as np

from . import capabilities
from . import fermionchain
from . import wilsonchain


def lambda_factor(Lambda):
    """Wilson's A_Lambda = (1+1/Lambda) ln(Lambda) / (2 (1-1/Lambda)).

    The logarithmic mesh has a smaller low-energy density of states than
    the continuum, by this factor: a coupling v on the chain acts on the
    impurity as v/A_Lambda in the continuum (the classical YSR energy of
    tests/test_ysr.py checks it to 5e-4 of Delta). So J*A_Lambda on the
    chain stands for J in the continuum. This is a property of the
    mean-energy mesh (mesh="mean" of wilsonchain.star_levels) only: on the
    representative-energy mesh (mesh="zp") the low-energy density of
    states is rho itself, and the continuum J goes on the chain bare
    (kondo_chain stores the factor that applies as fc.dos_factor)."""
    L = float(Lambda)
    if not L > 1.0:
        raise ValueError("Lambda must be larger than 1, got %r" % (Lambda,))
    return 0.5*(1.0 + 1.0/L)/(1.0 - 1.0/L)*np.log(L)


def two_spin(S):
    """2S as an integer, from "1/2", "3/2", 1, 1.5, ... (S >= 1/2)."""
    s2 = 2*fractions.Fraction(str(S))
    if s2.denominator != 1 or s2 < 1:
        raise ValueError("the impurity spin must be 1/2, 1, 3/2, ..., not %r"
                         % (S,))
    return int(s2)


def _spin_sizes(ns, S, levels=()):
    """2S of each of the ns spins of a chain on a metal: S for all of them, or
    one value per spin. An Anderson level (its label is in levels) is a spin
    1/2, which a number S leaves alone."""
    if np.ndim(S) == 0:
        s2 = two_spin(S)
        return [1 if i in levels else s2 for i in range(ns)]
    if len(S) != ns:
        raise ValueError("S must be one spin or one per spin of the chain, "
                         "%d, got %d values" % (ns, len(S)))
    out = [two_spin(s) for s in S]
    if any(out[i] != 1 for i in levels):
        raise ValueError("an Anderson level is a spin 1/2, so S must be 1/2 "
                         "on the spins of site, got %r" % (list(S),))
    return out


def _anisotropies(ns, Dz, levels=(), name="Dz"):
    """Dz (or E, with name) of each of the ns spins of a chain on a metal, as
    _spin_sizes"""
    if np.ndim(Dz) == 0:
        return [0.0 if i in levels else float(Dz) for i in range(ns)]
    if len(Dz) != ns:
        raise ValueError("%s must be a number or one value per spin of the "
                         "chain, %d, got %d values" % (name, ns, len(Dz)))
    if any(Dz[i] != 0.0 for i in levels):
        raise ValueError("an Anderson level has no anisotropy; %s must be 0 "
                         "on the spins of site" % name)
    return [float(x) for x in Dz]


def _dm_vectors(ns, DM):
    """The Dzyaloshinskii-Moriya vector of each of the ns-1 bonds of a chain
    of spins: DM is a number (the vector (0, 0, DM) on every bond), one vector
    for every bond, or one vector per bond, shape (ns-1, 3)."""
    if np.iscomplexobj(DM):
        raise ValueError("DM must be real, got %r" % (DM,))
    d = np.asarray(DM, dtype=float)
    if d.ndim == 0:
        d = np.array([0.0, 0.0, float(d)])
    if d.shape == (3,):
        d = np.tile(d, (max(ns - 1, 0), 1))
    if d.shape != (max(ns - 1, 0), 3):
        raise ValueError("DM must be a number, a vector of three components, "
                         "or one vector for each of the %d bonds, got the "
                         "shape %s" % (ns - 1, d.shape))
    return d


def _anisotropic_terms(fc, spins, s2, E, DM):
    """sum_i E_i ((S^x_i)^2 - (S^y_i)^2) + sum_i DM_i.(S_i x S_{i+1}) on the
    sites spins of fc. The first is zero on a spin 1/2."""
    h = 0
    for p, s, x in zip(spins, s2, E):
        if x != 0.0 and s > 1:
            h = h + x*(fc.Sx[p]*fc.Sx[p] - fc.Sy[p]*fc.Sy[p])
    for a, b, d in zip(spins, spins[1:], DM):
        S, R = ((fc.Sx[a], fc.Sy[a], fc.Sz[a]), (fc.Sx[b], fc.Sy[b], fc.Sz[b]))
        for k in range(3):
            if d[k] != 0.0:
                i, j = (k + 1) % 3, (k + 2) % 3
                h = h + d[k]*(S[i]*R[j] - S[j]*R[i])
    return h


def _record_anisotropies(fc, s2, Dz, E, DM):
    """fc.Dz, fc.E_aniso (one value per spin, or 0.0) and fc.DM (one vector
    per bond, or None), which the NRG and the sector tools read"""
    fc.Dz, fc.E_aniso = _recorded_Dz(s2, Dz), _recorded_Dz(s2, E)
    fc.DM = np.array(DM) if np.any(DM) else None


def conserves_sz(fc):
    """Whether H of a chain of this module keeps the total S^z: no transverse
    anisotropy, and every Dzyaloshinskii-Moriya vector along z"""
    DM = getattr(fc, "DM", None)
    return (np.all(np.asarray(getattr(fc, "E_aniso", 0.0)) == 0.0)
            and (DM is None or not np.any(DM[:, :2])))


def _metal_sites(nsites, spins, s2, kwargs, levels=()):
    """The chain of _chain_on_metal and _shared_metal_chain: native spinful
    sites, and with a spin above 1/2 a Mixed_Spin_Fermion_Chain, which holds
    every spin i (on the site spins[i], 2S = s2[i]) as a spin site, except the
    Anderson levels, the sites levels, which hold electrons."""
    if max(s2) == 1:
        return fermionchain.Spinful_Fermionic_Chain_Native(nsites, **kwargs)
    from .mixedchain import Mixed_Spin_Fermion_Chain
    label = {p: str(fractions.Fraction(x, 2)) for p, x in zip(spins, s2)
             if p not in levels}
    return Mixed_Spin_Fermion_Chain([label.get(i, "F") for i in range(nsites)],
                                    **kwargs)


def _recorded_Dz(s2, Dz):
    """fc.Dz: the anisotropies of the spins above 1/2 (a constant for 1/2),
    one per spin, or 0.0 when there is none"""
    out = [x if s > 1 else 0.0 for s, x in zip(s2, Dz)]
    return out if any(x != 0.0 for x in out) else 0.0


def spins_are_sites(fc):
    """True when the spins of a chain on a metal other than its Anderson levels
    are spin sites, which hold no electrons (_metal_sites with a spin above 1/2)."""
    return max(getattr(fc, "two_spins", None) or [1]) > 1


def impurity_spin(fc, imp=None):
    """(S^x, S^y, S^z) of the impurity, the sum of the spins of the sites
    imp (an int or a list). The default is fc.tip_spin when the chain has
    one (island_chain: the end spin, the one in contact with the island),
    else fc.impurity, else site 0."""
    if imp is None:
        imp = getattr(fc, "tip_spin", None)
    if imp is None:
        imp = getattr(fc, "impurity", 0)
    imps = list(np.atleast_1d(imp))
    out = []
    for Sa in (fc.Sx, fc.Sy, fc.Sz):
        s = Sa[int(imps[0])]
        for a in imps[1:]:
            s = s + Sa[int(a)]
        out.append(s)
    return tuple(out)


def kondo_chain(n, J=0.2, Delta=0.0, Lambda=2.0, D=1.0, B=0.0, z=0.0,
                Upen=None, S="1/2", Dz=0.0, JH=None, mesh="mean", E=0.0,
                **kwargs):
    """Kondo impurity of spin S, coupled by J S.s_0 to the first site of
    the Wilson chain of a BCS band, as a Spinful_Fermionic_Chain_Native.
    The impurity takes sites 0 to 2S-1 and the chain sites 2S to 2S+n-1.

    H = J S.s_0 + Dz (S^z)^2 + E ((S^x)^2 - (S^y)^2) + B S^z
        - JH sum_{a<b} s_a.s_b
        + Upen sum_a (N_a - 1)^2
        + sum_n eps_n N_n + sum_n t_n (f^dag_n f_{n+1} + h.c.)
        + Delta sum_n (f^dag_{n up} f^dag_{n dn} + h.c.)

    with S = sum_a s_a the impurity spin. J is the coupling on the chain,
    taken as given on both meshes. mesh is the Wilson mesh of the band,
    "mean" (default) or "zp" (wilsonchain.star_levels). On "mean" the
    chain has the low-energy density of states rho/A_Lambda, so pass
    J*lambda_factor(Lambda) to stand for J in the continuum; on "zp" it
    has rho, and the continuum J goes on the chain bare. The chain stores
    that factor as fc.dos_factor (lambda_factor(Lambda) or 1), the mesh as
    fc.mesh, the coupling as fc.J_chain, the last hopping |t_{n-1}| as
    fc.t_last (D for n=1) and the chain as fc.wilson_chain = (eps, t)
    with fc.wilson_params (Lambda, D, z, mesh); ysrtk.zaverage reads the
    first two. The band
    is flat on [-D, D], so rho = 1/(2D) and rho J is J/(2D). B is the field
    on the impurity only, Dz the uniaxial and E the transverse anisotropy, all
    in energy units (for S=1/2 Dz (S^z)^2 is a constant and the E term zero).
    With E the total S^z is not conserved, only its parity (conserves_sz). S
    is "1/2" (default), "1",
    "3/2", "2", ... or a number. Upen (default 2(D+|J|+|B|+2S(|Dz|+|E|))) only
    has to push the empty and the doubly occupied impurity sites above the
    singly occupied ones; JH (default the same, for S > 1/2) puts the spin-S
    multiplet of the 2S sites lowest, since JH S is its gap to S-1 and no
    physical term mixes the two. Extra keywords go to the chain. The chain
    stores fc.impurity = [0..2S-1], fc.spin = S (a Fraction), fc.channels =
    [[2S..2S+n-1]], fc.Delta_sc and fc.penalized = fc.impurity, the
    sites that hold one electron (groundstate.check_frozen_charge)."""
    if n < 1:
        raise ValueError("the Wilson chain needs at least one site")
    if np.iscomplexobj(Delta):
        raise ValueError("Delta must be real: with exchange coupling only, "
            "no term moves charge in or out of the bath, so the phase of its "
            "pairing is a gauge, and a complex Delta here would build a "
            "pairing term that is not Hermitian")
    ni = two_spin(S)
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                      mesh=mesh)
    if Upen is None:
        Upen = 2.0*(D + abs(J) + abs(B))
        if Dz != 0.0:
            Upen = Upen + 2.0*ni*abs(Dz)
        Upen = Upen + 2.0*ni*abs(E)
    if JH is None:
        JH = Upen
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n+ni, **kwargs)
    Sx, Sy, Sz = impurity_spin(fc, list(range(ni)))
    h = J*(Sx*fc.Sx[ni] + Sy*fc.Sy[ni] + Sz*fc.Sz[ni])
    h = h + B*Sz
    if Dz != 0.0:
        h = h + Dz*Sz*Sz
    if E != 0.0 and ni > 1:
        h = h + E*(Sx*Sx - Sy*Sy)
    for a in range(ni): # Hund coupling between the impurity sites
        for b in range(a+1, ni):
            h = h - JH*(fc.Sx[a]*fc.Sx[b] + fc.Sy[a]*fc.Sy[b]
                        + fc.Sz[a]*fc.Sz[b])
    for a in range(ni): # one electron on every impurity site
        na = fc.Nup[a] + fc.Ndn[a] - 1
        h = h + Upen*na*na
    for k in range(n):
        f = k + ni
        h = h + eps[k]*(fc.Nup[f] + fc.Ndn[f])
        if Delta != 0.0:
            h = h + Delta*(fc.Cdagup[f]*fc.Cdagdn[f] + fc.Cdn[f]*fc.Cup[f])
    for k in range(n-1):
        a, b = k + ni, k + ni + 1
        h = h + t[k]*(fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
                      + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])
    fc.set_hamiltonian(h)
    fc._built_hamiltonian = h # the H of the record (check_built_hamiltonian)
    fc.impurity = list(range(ni))
    fc.penalized = list(range(ni)) # one electron each, read by the solves
    fc.spin = fractions.Fraction(ni, 2)
    fc.channels = [list(range(ni, n+ni))]
    fc.Delta_sc = Delta
    fc.mesh = mesh
    fc.dos_factor = lambda_factor(Lambda) if mesh == "mean" else 1.0
    fc.J_chain = J
    fc.t_last = abs(t[-1]) if n > 1 else D
    fc.wilson_chain = (np.array(eps), np.array(t))
    fc.wilson_params = dict(Lambda=Lambda, D=D, z=z, mesh=mesh)
    fc.band_scale = _band_scale(D)
    fc.Dz = Dz
    fc.E_aniso = E if ni > 1 else 0.0
    fc.Upen, fc.JH = Upen, JH # read by nrgmps.twin_chain
    fc.B_imp = B
    fc.qp_gap = bath_quasiparticle_gap(eps, t, Delta)
    fc.reaches_gap = n > 1 and Delta != 0 and t[-1] < 0.1*abs(Delta)
    return fc


def _band_scale(D, chains=None):
    """The half bandwidth a builder records as fc.band_scale, the unit of
    the seed hopping of _seed_impurity_charge: D, or for Wilson chains
    given by hand (chains, a list of (eps, t)) twice their largest
    hopping, which stands in for it (D when they have none)."""
    if chains is not None:
        t = np.concatenate([np.abs(np.ravel(x[1])) for x in chains])
        if t.size and np.max(t) > 0.0:
            return 2.0*float(np.max(t))
    return float(D)


def check_built_hamiltonian(fc, where):
    """Raise a ValueError unless the Hamiltonian of fc is the one its ysr
    builder set (fc._built_hamiltonian): the same object, or a
    MultiOperator whose difference with it is zero in canonical form
    (MultiOperator.is_zero, a proof when it says so). The NRG routes that
    read the model from the record of the builder (nrgpairing.chain_model,
    the exact head of nrgmps, nrgmps.twin_chain and the tail of
    nrgmps.head_tail_poles) call it, so that a chain changed by
    set_hamiltonian after the build, or a chain with a record copied by
    hand, is refused instead of answered for the recorded model."""
    h0 = getattr(fc, "_built_hamiltonian", None)
    h = getattr(fc, "hamiltonian", None)
    if h0 is None:
        raise ValueError("%s rebuilds the model from what a ysr builder "
                         "recorded, and this chain carries no Hamiltonian "
                         "of a builder; use mode=\"ED\" or a DMRG submode"
                         % where)
    if h is h0:
        return
    from .multioperator import MultiOperator
    if isinstance(h, MultiOperator) and isinstance(h0, MultiOperator):
        if (h - h0).is_zero():
            return
    raise ValueError("%s rebuilds the model from what the builder of the "
                     "chain recorded, and the Hamiltonian of the chain is no "
                     "longer the one the builder set (set_hamiltonian after "
                     "the build), so the result would be that of the "
                     "recorded model; build the chain again with the new "
                     "parameters, or use mode=\"ED\" or a DMRG submode"
                     % where)


def bath_quasiparticle_gap(eps, t, Delta):
    """Lowest Bogoliubov energy of the Wilson chain alone. It is Delta
    once the chain reaches below Delta, and larger on a short chain, whose
    lowest level sits at about D Lambda^-n/2: then the continuum of dI/dV
    starts above Delta and the chain is too short for the gap. Delta is a
    number (uniform pairing) or one value per site (island_chain, whose
    pairing sits on the island only)."""
    n = len(eps)
    h = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    P = np.diag(np.broadcast_to(np.asarray(Delta, dtype=float), (n,)))
    H = np.block([[h, P], [P, -h]])
    return float(np.min(np.abs(np.linalg.eigvalsh(H))))


def subgap_energies(fc, mode="DMRG", nrestart=1, sectors=None,
                    observables=None):
    """Lowest energies of the two parity sectors of a kondo_chain, from
    Sz-sector solves on copies of fc (the chain itself is left untouched).
    anderson_spin_chain(1, n, Delta=...), one Anderson level on the
    superconductor, is taken too, with E_free the doublet of the level and
    E_screened its singlet, in whichever way it forms (Kondo, or the BCS
    mixture of the empty and the doubly occupied level).

    A spin_chain_on_metal of several spins on one superconductor (one spin
    of the chain on it), or an anderson_spin_chain with one level, is taken
    as well. Its two parities are those of the bath, 2Sz - ns mod 2 (a level
    counted with one electron), and the result has "E_bath_even" and
    "E_bath_odd" in place of E_free and E_screened, with E_ysr =
    E_bath_even - E_bath_odd and "ground_state" "even" or "odd".

    For S=1/2 these are E_even (Sz=0, the screened singlet) and E_odd (Sz=1
    in 2*Sz units, the free doublet). For any S, E_even and E_odd are the
    lowest energies with 2Sz even and odd, the total fermion parity, and
    E_free and E_screened the lowest energies with the bath even (2Sz = 2S
    mod 2, the free spin S over the BCS vacuum) and odd (the spin screened
    by a bound quasiparticle, to S-1/2 in one channel). So for S=1/2
    E_screened = E_even, and for integer S E_screened = E_odd.
    E_ysr = E_free - E_screened > 0 means a screened ground state, and
    |E_ysr| is the energy of the YSR excitation, the subgap pole of dI/dV
    (for S=1/2, E_ysr = E_odd - E_even).

    sectors are the 2Sz values solved. By default at Dz = 0 and B = 0 the
    lowest |2Sz| of each parity, since there the spin is isotropic and every
    multiplet has a member there; otherwise every 2Sz of each parity with
    |2Sz| <= 2S+1, both signs if B != 0, since with anisotropy the lowest
    state of a parity can sit at any |Sz| up to S+1/2. "sectors" in the
    result maps each 2Sz to its energy, and "Sz_ground" is the 2Sz of the
    lowest one, the smallest |2Sz| within 1e-10 of it on a degenerate
    multiplet (for S=1/2 "ground_state" is "singlet" or "doublet", for
    S > 1/2 "screened" or "free"). observables, a dict of name ->
    operator, are measured in the ground state of each sector and returned
    as "vevs"[name][2Sz].

    DMRG energies are upper bounds, so with nrestart > 1 each sector is
    solved nrestart times from fresh random starts and the lowest energy
    is kept; "spread" is the largest difference between the restarts of
    one sector, a measure of how far a single solve can be trusted. A
    sector solve can stop in a metastable state, for instance the
    singlet plus a free quasiparticle in the odd sector. On a chain that
    reaches well below Delta (fc.reaches_gap, the last hopping below
    Delta/10) the two parities differ by at most one quasiparticle far from
    the impurity, which costs fc.qp_gap = Delta, so a larger |E_ysr|
    flags it, with a warning. On a shorter chain there is no such bound:
    the lowest bath level is then strongly coupled to the impurity, and
    |E_ysr| can exceed Delta in the exact answer. Sectors of one parity are
    split by Dz and B, so their differences are not bounded by Delta.

    With a transverse anisotropy E, or a Dzyaloshinskii-Moriya coupling that
    is not along z, H keeps the fermion parity only. The two sectors are then
    those of the parity, under the keys 0 and 1 of 2Sz mod 2, sectors= is not
    taken and "Sz_ground" is None."""
    import warnings
    several = on_metal_leads(fc)
    if several and not one_superconductor(fc):
        raise ValueError("subgap_energies is for one gapped bath: on a "
            "chain of spin_chain_on_metal with several leads each lead "
            "keeps its own fermion parity, so a 2Sz sector alone does not "
            "fix the state, and with shared= it is not reliable. The "
            "exact NRG gives E_parity for spins on one "
            "superconductor (get_stm_spectrum(submode=\"NRG\", "
            "return_poles=True))")
    if hasattr(fc, "island"):
        raise ValueError("subgap_energies is for a gapped bath "
            "(kondo_chain): on an island_chain the bath is a metal, the two "
            "parities are split by a finite-size level of the Wilson chain "
            "and E_free - E_screened is not a subgap energy; use "
            "island_energies")
    if not several and len(getattr(fc, "impurities", ())) > 1:
        raise ValueError("subgap_energies is for one impurity spin: this "
            "chain holds %d (surrogate_kondo_chain), whose parity sectors do "
            "not fix the state of each spin; use "
            "ysrtk.surrogate.sector_energies" % len(fc.impurities))
    if getattr(fc, "Delta_sc", 0.0) == 0.0:
        raise ValueError("subgap_energies needs a gap, Delta > 0: at "
            "Delta = 0 the particle number is conserved too, so an Sz "
            "sector alone does not fix the state, and a solve stays at the "
            "particle number it started from")
    ni = int(2*getattr(fc, "spin", fractions.Fraction(1, 2)))
    if not conserves_sz(fc):
        if sectors is not None:
            raise ValueError("H of this chain does not conserve S^z (E, or a "
                             "DM vector not along z), so its only sectors are "
                             "the two fermion parities; leave sectors=None")
        sectors = [0, 1]
    elif sectors is None:
        if getattr(fc, "Dz", 0.0) == 0.0 and getattr(fc, "B_imp", 0.0) == 0.0:
            sectors = [0, 1]
        else:
            sectors = list(range(0, ni + 2))
            if getattr(fc, "B_imp", 0.0) != 0.0:
                sectors = [-s for s in sectors[::-1] if s > 0] + sectors
    sectors = sorted(int(s) for s in sectors)
    if not any((s - ni) % 2 == 0 for s in sectors) or \
       not any((s - ni) % 2 == 1 for s in sectors):
        raise ValueError("sectors must contain both parities of 2Sz")
    out = {}
    ens, spread, vevs = _sector_ground_energies(fc, sectors, mode, nrestart,
        observables, list(fc.penalized) if several else ni, ni > 1, several)
    def lowest(par):
        return min(e for s, e in ens.items() if s % 2 == par)
    out["E_even"], out["E_odd"] = lowest(0), lowest(1)
    free, bound = (("E_bath_even", "E_bath_odd") if several
                   else ("E_free", "E_screened"))
    out[free], out[bound] = lowest(ni % 2), lowest((ni + 1) % 2)
    out["E_ysr"] = out[free] - out[bound]
    out["spread"] = spread
    if several:
        out["ground_state"] = "odd" if out["E_ysr"] > 0 else "even"
    elif ni == 1:
        out["ground_state"] = "singlet" if out["E_ysr"] > 0 else "doublet"
    else:
        out["ground_state"] = "screened" if out["E_ysr"] > 0 else "free"
    out["sectors"] = ens
    e0 = min(ens.values())
    tie = 1e-10*max(1.0, abs(e0)) # a degenerate multiplet: smallest |2Sz|
    out["Sz_ground"] = min((s for s, e in ens.items() if e <= e0 + tie),
                           key=lambda s: (abs(s), s))
    if not conserves_sz(fc):
        out["Sz_ground"] = None
    if observables:
        out["vevs"] = vevs
    gap = getattr(fc, "qp_gap", 0.0)
    if getattr(fc, "reaches_gap", False) and abs(out["E_ysr"]) > gap*(1 + 1e-2):
        warnings.warn("subgap_energies: |E_ysr| = %.3e is "
            "larger than the lowest quasiparticle energy of the bath, %.3e, "
            "so one sector solve is not its ground state; raise maxm, "
            "nsweeps or nrestart" % (abs(out["E_ysr"]), gap))
    return out


def _set_spin_sector(c, sz):
    """The conserved sector 2S^z = sz of the chain c, or where H keeps only
    the parity of 2S^z the sector of that parity, sz mod 2: that of the
    electrons, since every electron and every spin 1/2 changes it."""
    if conserves_sz(c):
        c.set_conserved_sector(Sz=sz)
        return
    odd = 0 # the half-integer spins that are no electrons
    if spins_are_sites(c):
        level = set(getattr(c, "anderson", None) or ())
        odd = sum(s for p, s in zip(c.spin_sites, c.two_spins)
                  if p not in level)
    c.set_conserved_sector(Pf=(sz - odd) % 2)


def _sector_ground_energies(fc, sectors, mode, nrestart, observables, ni,
                            check_charge, seed_always=False):
    """Lowest energy of every 2Sz sector in sectors, each from nrestart
    solves (one on ED) on copies of fc, the loop of subgap_energies and
    island_energies. ni is the number of singly occupied penalized sites
    (sites 0..ni-1): on itensor_version=3 a DMRG sector solve with ni > 1
    first takes the warm start of _seed_impurity_charge, and with
    check_charge every solved state is checked to hold one electron per
    penalized site. ni may be the list of these sites (a chain of
    spin_chain_on_metal). With seed_always (island_chain, and such a chain)
    every DMRG sector
    solve, on every backend and for any ni, takes the warm start: on
    "python" a 16-site island chain (ns=4) stopped with a spin site empty or
    doubly occupied without it. Returns (energies, spread, vevs)."""
    spread, ens, vevs = 0.0, {}, {}
    for sz in sectors:
        es, cs = [], []
        for _ in range(nrestart if mode == "DMRG" else 1):
            c = copy.deepcopy(fc)
            _set_spin_sector(c, sz)
            if mode == "DMRG" and (seed_always or
                    (ni > 1 and c.itensor_version == 3)):
                _seed_impurity_charge(c, ni)
            es.append(c.gs_energy(mode=mode))
            if check_charge:
                _check_impurity_charge(c, ni, mode)
            cs.append(c)
        ens[sz] = min(es)
        spread = max(spread, max(es) - min(es))
        if observables:
            c = cs[int(np.argmin(es))]
            for name, op in observables.items():
                vevs.setdefault(name, {})[sz] = c.vev(op, mode=mode)
    return ens, spread, vevs


def _hop(fc, a, b):
    """The four-term spinful hopping between sites a and b."""
    return (fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
            + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])


def island_chain(ns, ni, n, Js=0.5, JK=0.5, Delta=0.1, t_island=0.5,
                 eps_island=0.0, t_c=0.5, Lambda=2.0, D=1.0, B=0.0, z=0.0,
                 Upen=None, mesh="mean", wilson=None, **kwargs):
    """A Heisenberg chain of ns spins 1/2 whose last spin is Kondo coupled
    to a superconducting island of ni sites, which leaks into a normal
    metal, the Wilson chain of n sites. One linear chain of ns+ni+n native
    spinful sites (Spinful_Fermionic_Chain_Native): spins 0..ns-1, island
    ns..ns+ni-1, Wilson chain ns+ni..ns+ni+n-1. With a0 = ns, a1 = ns+ni-1
    and w0 = ns+ni,

        H = Js sum_i S_i.S_{i+1} + JK S_{ns-1}.s_{a0} + B sum_i S^z_i
            + Upen sum_i (N_i - 1)^2                      (spin sites)
            + eps_island sum_k N_k + t_island sum_k (f^dag_k f_{k+1} + h.c.)
            + Delta sum_k (f^dag_{k up} f^dag_{k dn} + h.c.)   (island)
            + t_c (f^dag_{a1} f_{w0} + h.c.)
            + sum_m eps_m N_m + sum_m t_m (f^dag_m f_{m+1} + h.c.)  (metal)

    with s_a0 = f^dag_a0 (sigma/2) f_a0 and every spin a native site with
    one electron, as in kondo_chain. The pairing is put by hand on the
    island only, so the island gap is imposed, not self-consistent, and
    the metal softens it: there is no true subgap state on this chain,
    every "subgap" feature is a resonance whose width is the leak into the
    metal, and on a finite Wilson chain it is a few discrete poles.

    Js > 0 and JK > 0 are antiferromagnetic. B is a field on the spins
    only. The Wilson chain is wilsonchain.wilson_chain(n, Lambda, (-D, D),
    z, mesh), or wilson=(eps, t) by hand (n values and n-1). Couplings are
    taken as given. JK couples to the island, not to the Wilson chain, so
    no lambda_factor applies to it. t_c is a hopping into the metal, with
    hybridization Gamma = pi rho t_c^2 (rho = 1/(2D) on the flat band):
    on mesh="mean" the chain has the low-energy density of states
    rho/A_Lambda, so t_c*sqrt(lambda_factor(Lambda)) on the chain stands
    for t_c in the continuum (one square root); on mesh="zp" t_c goes bare.
    Checked on the occupation of a level at e_d << Gamma hopping onto a
    60-site chain, averaged over 8 twists: t_c sqrt(A_Lambda) gives 0.99
    of the continuum Gamma at Lambda = 2 and 4, bare t_c gives 1/A_Lambda
    of it (0.95 and 0.86).
    Upen (default 2(max(D, |t_island|, |eps_island|, |Delta|, |t_c|) + |JK|
    + |Js| + |B|)) only has to exceed the magnetic binding of a spin site,
    since no term moves charge on or off it; energy differences inside the
    one-electron block do not depend on it.

    Checked (tests/test_ysr_island.py, on d22): ns=1, ni=1 with the island
    taken as the first Wilson site gives kondo_chain at Delta=0 to
    roundoff; at JK=0 the energy is the Heisenberg chain plus the
    Bogoliubov-de Gennes ground state of island plus metal, and the island
    density of states is bdg_poles(*fc.bdg_params); sector energies and
    the STM spectrum agree between ED, "python" and 3. On 16 sites (ns=4,
    ni=2, n=10, maxm=64) "python" and 3 agree to 2e-7 in the sector
    energies; this is agreement between the backends, not accuracy: at
    JK=0 both are about 2e-6 above the exact energy at maxm=64
    (truncation). The STM spectrum at delta=0.03 to 1.5e-3 of its peak
    at nkry=300; 100 Lanczos steps were 1.5e-2 of the peak away from it,
    on both backends, and the default of TASK takes as many steps as the
    curve needs.

    Stored on the chain: fc.impurity = fc.penalized = [0..ns-1] (the
    penalized sites, which hold one electron),
    fc.spin = ns/2, which is the kondo_chain convention "2*fc.spin
    penalized sites" read by the sector solvers, NOT the total spin of the
    chain; fc.tip_spin = ns-1, the default spin of the tunneling vertex;
    fc.island, fc.wilson and fc.channels = [island, wilson] (the vertex
    takes its electron at channels[0][0] = a0); fc.Delta_sc, fc.Dz = 0,
    fc.B_imp, fc.J_chain = JK, fc.Js, fc.t_island, fc.eps_island, fc.t_c,
    fc.Upen, fc.mesh, fc.dos_factor, fc.t_last; fc.bdg_params = (eps,
    t, Delta) of island plus metal, the single-particle problem at JK=0;
    fc.qp_gap, its lowest Bogoliubov level (the cost of one quasiparticle,
    not Delta; at eps=0 it alternates with the parity of ni+n, and is
    much smaller when ni+n is odd, since then a zero mode is gapped only
    by its weight on the island); fc.island_gap, the same for
    the isolated island (at least |Delta|); fc.reaches_gap = False."""
    ns, ni, n = int(ns), int(ni), int(n)
    if ns < 1 or ni < 1 or n < 1:
        raise ValueError("island_chain needs ns >= 1 spins, ni >= 1 island "
                         "sites and n >= 1 Wilson sites")
    if wilson is None:
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                          z=z, mesh=mesh)
    else:
        eps, t = (np.asarray(x, dtype=float) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
    if Upen is None:
        scale = max(D, abs(t_island), abs(eps_island), abs(Delta), abs(t_c))
        Upen = 2.0*(scale + abs(JK) + abs(Js) + abs(B))
    a0, a1, w0 = ns, ns + ni - 1, ns + ni
    fc = fermionchain.Spinful_Fermionic_Chain_Native(ns + ni + n, **kwargs)
    h = 0
    for i in range(ns - 1): # Heisenberg chain
        h = h + Js*(fc.Sx[i]*fc.Sx[i+1] + fc.Sy[i]*fc.Sy[i+1]
                    + fc.Sz[i]*fc.Sz[i+1])
    e = ns - 1 # the end spin, Kondo coupled to the first island site
    h = h + JK*(fc.Sx[e]*fc.Sx[a0] + fc.Sy[e]*fc.Sy[a0] + fc.Sz[e]*fc.Sz[a0])
    for i in range(ns):
        if B != 0.0:
            h = h + B*fc.Sz[i]
        ni_ = fc.Nup[i] + fc.Ndn[i] - 1 # one electron on every spin site
        h = h + Upen*ni_*ni_
    for k in range(a0, a1 + 1): # the island
        if eps_island != 0.0:
            h = h + eps_island*(fc.Nup[k] + fc.Ndn[k])
        if Delta != 0.0:
            h = h + Delta*(fc.Cdagup[k]*fc.Cdagdn[k] + fc.Cdn[k]*fc.Cup[k])
        if k < a1:
            h = h + t_island*_hop(fc, k, k + 1)
    h = h + t_c*_hop(fc, a1, w0) # island to metal
    for m in range(n): # the Wilson chain, no pairing
        h = h + eps[m]*(fc.Nup[w0+m] + fc.Ndn[w0+m])
        if m < n - 1:
            h = h + t[m]*_hop(fc, w0 + m, w0 + m + 1)
    fc.set_hamiltonian(h)
    fc._built_hamiltonian = h # the H of the record (check_built_hamiltonian)
    fc.impurity = list(range(ns))
    fc.penalized = list(range(ns)) # one electron each, read by the solves
    fc.spin = fractions.Fraction(ns, 2)
    fc.tip_spin = ns - 1
    fc.island = list(range(a0, a1 + 1))
    fc.wilson = list(range(w0, w0 + n))
    fc.channels = [fc.island, fc.wilson]
    fc.Delta_sc = Delta
    fc.Dz = 0.0
    fc.B_imp = B
    fc.J_chain = JK
    fc.Js, fc.t_island, fc.eps_island, fc.t_c = Js, t_island, eps_island, t_c
    fc.Upen = Upen
    fc.mesh = mesh
    fc.dos_factor = lambda_factor(Lambda) if mesh == "mean" else 1.0
    fc.t_last = abs(t[-1]) if n > 1 else abs(t_c)
    eps_f = np.concatenate([np.full(ni, float(eps_island)), eps])
    t_f = np.concatenate([np.full(ni - 1, float(t_island)), [float(t_c)], t])
    Delta_f = np.concatenate([np.full(ni, float(Delta)), np.zeros(n)])
    fc.bdg_params = (eps_f, t_f, Delta_f)
    fc.band_scale = _band_scale(D, None if wilson is None else [(eps, t)])
    fc.qp_gap = bath_quasiparticle_gap(eps_f, t_f, Delta_f)
    fc.island_gap = bath_quasiparticle_gap(np.full(ni, float(eps_island)),
                                           np.full(ni - 1, float(t_island)),
                                           Delta)
    fc.reaches_gap = False
    return fc


def island_energies(fc, mode="DMRG", nrestart=1, sectors=None,
                    observables=None):
    """Lowest energies of the 2Sz sectors of an island_chain, from sector
    solves on copies of fc (the chain itself is left untouched), and the
    parity splitting E_parity = E_odd - E_even.

    Every spin site holds one electron, so 2Sz fixes the total fermion
    parity (2Sz mod 2, "even" or "odd") and the parity of island plus
    metal, (2Sz - ns) mod 2. The metal is gapless, so the two parities
    differ by the cost of one quasiparticle, the lowest Bogoliubov level of
    island plus metal, not Delta. At eps=0 it alternates with the parity
    of ni+n, and is much smaller when ni+n is odd (for ns=4, ni=2 at
    Lambda=2: 1.0e-1 at n=6, 7.5e-3 at n=7, 5.3e-2 at n=8). E_parity is a
    finite-size number that goes to zero with n, and fc.qp_gap is its value
    at JK=0 (+qp_gap for ns even, -qp_gap for ns odd). The ratio
    E_parity/qp_gap is the finite-size spectrum where the fixed point is
    read (end spin screened or free); "Sz_ground" and "parity_ground" are
    the robust statements. This is not a YSR energy.

    sectors (default [0, 1] at B=0, where the chain is isotropic and every
    multiplet has a member at the lowest |2Sz| of its parity; every 2Sz
    with |2Sz| <= ns+1, both signs, at B != 0) are the 2Sz solved. Every
    DMRG sector solve, on "python" and on 3, starts from the warm stage of
    _seed_impurity_charge (a weak hopping of every spin onto the first
    island site), and every solved state is checked to hold one electron
    per spin site. nrestart,
    "spread" and observables ("vevs"[name][2Sz]) are those of
    subgap_energies. Returns "sectors" (2Sz -> energy), "E_even", "E_odd",
    "E_parity", "Sz_ground" (the smallest |2Sz| within 1e-10 of the
    lowest), "parity_ground", "spread", "qp_gap" and "vevs". On "python"
    the restarts are identical (a seeded start and a seeded generator), so
    "spread" is 0 by construction there; it measures the start dependence
    on itensor_version=3 only. A warning
    says when the ground state is even and E_parity > 1.05 qp_gap: adding
    the lowest quasiparticle to the even state costs about qp_gap, so a
    larger splitting usually means the odd sector solve is not its ground
    state. The bound is heuristic once JK > 0: it holds only up to JK
    times the weight of that mode on a0, small for a mode at the far end
    of the Wilson chain and not small for n <= 2. An odd ground state can
    sit below the even one by more than qp_gap (the Kondo binding of the
    end spin, ratio -1.06 on ED at ns=2, ni=1, n=2, JK=1), so no warning
    is given on that side. At small Delta the island pairing is the only
    term that changes the particle number, and a sector solve can stall at
    the particle number it started from, which can get the ground-state
    parity wrong: compare with ED on a short chain. On "python" the
    restarts are identical, so raise nsweeps (at Delta=0.02 on 7 sites
    20 sweeps gave the wrong parity and 40 the right one); on 3,
    nrestart > 1 measures the start dependence."""
    import warnings
    if not hasattr(fc, "island"):
        raise ValueError("island_energies needs an island_chain; for a "
                         "kondo_chain use subgap_energies")
    if fc.Delta_sc == 0.0:
        raise ValueError("island_energies needs Delta != 0: at Delta = 0 "
            "the particle number is conserved too, and an Sz sector alone "
            "does not fix the state")
    ns = len(fc.impurity)
    if sectors is None:
        if fc.B_imp == 0.0:
            sectors = [0, 1]
        else:
            sectors = list(range(-(ns + 1), ns + 2))
    sectors = sorted(set(int(s) for s in sectors))
    if not any(s % 2 == 0 for s in sectors) or \
       not any(s % 2 == 1 for s in sectors):
        raise ValueError("sectors must contain both parities of 2Sz")
    ens, spread, vevs = _sector_ground_energies(fc, sectors, mode, nrestart,
                                                observables, ns, True, True)
    out = dict(sectors=ens, spread=spread, qp_gap=fc.qp_gap)
    out["E_even"] = min(e for s, e in ens.items() if s % 2 == 0)
    out["E_odd"] = min(e for s, e in ens.items() if s % 2 == 1)
    out["E_parity"] = out["E_odd"] - out["E_even"]
    e0 = min(ens.values())
    tie = 1e-10*max(1.0, abs(e0))
    out["Sz_ground"] = min((s for s, e in ens.items() if e <= e0 + tie),
                           key=lambda s: (abs(s), s))
    out["parity_ground"] = "even" if out["Sz_ground"] % 2 == 0 else "odd"
    if observables:
        out["vevs"] = vevs
    if out["E_parity"] > 1.05*fc.qp_gap:
        warnings.warn("island_energies: E_odd - E_even = %.3e is larger "
            "than the cost of one quasiparticle, %.3e, so the odd sector "
            "solve is likely not its ground state; raise maxm, nsweeps or "
            "nrestart" % (out["E_parity"], fc.qp_gap), RuntimeWarning)
    return out


def island_spin_correlations(fc, mode="DMRG"):
    """The (ns+1) x (ns+1) matrix <S_a.S_b> over the ns spins and the
    first island site a0 (last row and column), in the ground state of fc.
    <S_i.S_{i+1}> is -3/4 for an isolated singlet pair, and the last
    column measures how much the island electrons screen each spin; the
    diagonal is 3/4 on a spin site and 3/4 of the single occupancy on a0.
    Every entry is a scalar under spin rotation, so any member of a
    degenerate multiplet gives the same matrix."""
    sites = list(fc.impurity) + [fc.island[0]]
    m = len(sites)
    C = np.zeros((m, m))
    for a in range(m):
        for b in range(a, m):
            i, j = sites[a], sites[b]
            op = fc.Sx[i]*fc.Sx[j] + fc.Sy[i]*fc.Sy[j] + fc.Sz[i]*fc.Sz[j]
            C[a, b] = C[b, a] = np.real(fc.vev(op, mode=mode))
    return C


def spin_chain_on_metal(ns, n, site=None, Js=0.5, JK=0.5, Lambda=2.0, D=1.0,
                        B=0.0, z=0.0, Upen=None, mesh="mean", wilson=None,
                        order=None, Delta=0.0, shared=None, S="1/2", Dz=0.0,
                        E=0.0, DM=0.0, **kwargs):
    """A Heisenberg chain of ns spins 1/2 on a normal metal: the spin
    site (any of 0..ns-1, default the end spin ns-1) is Kondo coupled by
    JK to the first site of a Wilson chain of n sites, the metal under
    that spin. With site a list of spins, every spin of the list has a
    Wilson chain of its own, see "Several spins on the metal" below.
    ns+n native spinful sites (Spinful_Fermionic_Chain_Native):
    spins 0..ns-1, Wilson chain ns..ns+n-1, for every site. With w0 = ns,

        H = Js sum_i S_i.S_{i+1} + JK S_site.s_{w0} + B sum_i S^z_i
            + Upen sum_i (N_i - 1)^2                      (spin sites)
            + sum_m eps_m N_m + sum_m t_m (f^dag_m f_{m+1} + h.c.)  (metal)

    with s_w0 = f^dag_w0 (sigma/2) f_w0 and every spin a native site with
    one electron, as in kondo_chain and island_chain. With site = ns-1
    this is one linear chain (island_chain with one island site and no
    pairing, to roundoff). With a spin in the middle the geometry is a T
    junction, and the Wilson chain still comes after all the spins, so
    the Kondo term jumps over the spins site+1..ns-1. Keep this order: a
    cut between two of those spins carries the entropy of the spin bond
    plus that of the spins with the metal (0.5 to 0.8 on 7 and 15 spins
    at Js=0.5, JK=1), while every bond of the Wilson chain carries 1.2
    to 1.6. Alternating the spins with the Wilson sites, which makes
    every term of range 2, puts a Wilson bond on every spin bond: on 15
    spins and 21 Wilson sites with the metal on spin 7 it was 2.7e-3
    above the best energy at maxm=64, against 5e-5 for this order
    (docs/development.md 4.8i).

    Js > 0 and JK > 0 are antiferromagnetic. B is a field on the spins
    only. The Wilson chain is wilsonchain.wilson_chain(n, Lambda, (-D, D),
    z, mesh), or wilson=(eps, t) by hand (n values and n-1). JK is the
    coupling on the chain, as J in kondo_chain: on mesh="mean" pass
    JK*lambda_factor(Lambda) to stand for JK in the continuum, on
    mesh="zp" pass it bare (fc.dos_factor is the factor that applies).
    Upen (default 2(D + |JK| + |Js| + |B| + |Dz|)) only has to exceed the
    magnetic binding of a spin site, since no term moves charge on or off
    it. Extra keywords go to the chain.

    The total spin of the ground state depends on site. On 3 and on 7
    spins with n odd it is a singlet with the metal on an even spin (0,
    2, ...), which the metal screens, and a triplet with the metal on an
    odd spin, which points against the total spin of the chain, so its
    exchange with the metal acts as ferromagnetic (S_tot^2 = 0 and 2,
    measured). With ns+n odd it is a doublet. The spin-summed dI/dV is a
    scalar under spin rotation, so every state of a multiplet gives the
    same one.

    The metal has no gap, so the sector tools (subgap_energies,
    island_energies, parity_ground_state) raise on this chain, and a
    plain solve gives the ground state. get_stm_spectrum puts the tip on
    the spin site and takes the electron at the first Wilson site.

    Stored on the chain: fc.impurity = fc.penalized = [0..ns-1] (the
    penalized sites, which hold one electron),
    fc.spin = ns/2 (the convention of island_chain, not the total spin),
    fc.tip_spin = site, fc.wilson and fc.channels = [wilson], fc.J_chain
    = JK, fc.Js, fc.B_imp, fc.Dz = 0, fc.Delta_sc = 0, fc.Upen, fc.mesh,
    fc.dos_factor, fc.t_last (the last hopping, the energy resolution of
    the chain), fc.wilson_chain = (eps, t), fc.wilson_params (Lambda, D,
    z and mesh, None for wilson= by hand), fc.qp_gap (the lowest level
    of the Wilson chain alone, zero for n odd on a symmetric band) and
    fc.reaches_gap = False.

    Several spins on the metal. With site a list (or tuple, or array) of
    spins, each of them has its own Wilson chain of n sites, the same
    chain for all, and JK is a number or one value per spin of the list.
    The baths are independent: this is the model of spins far apart on
    the scale of the Fermi wavelength, where the metal under one spin
    does not see the other (on a common metal the number of channels is
    the rank of the coupling matrix instead, Eickhoff and Anders,
    arXiv:2008.09034). order sets where the chains go: "sides" (the
    default for several spins) puts the chains of the left half of the
    chain on its left end, reversed, and those of the right half on its
    right end, "comb" puts every chain right after its spin, and
    "linear" all the chains after all the spins, one after the other;
    see _chain_on_metal for the measurement behind the default.
    The positions are then no longer the labels: fc.spin_sites[i] is the
    site of spin i. The chain stores fc.contacts (the spins of the list,
    in order), fc.impurities (their sites) and fc.bath_sites (their
    Wilson chains, first site first), the names of
    ysrtk.surrogate.surrogate_kondo_chain, fc.channels = fc.bath_sites,
    fc.tip_spin = the site of the first spin of the list, fc.J_chain
    (one value per chain when there are several), fc.order and
    fc.anderson = []. get_stm_spectrum(fc, es, imp=fc.impurities[k])
    puts the tip on spin fc.contacts[k] and takes the electron at the
    first site of its own chain; a tip on a spin with no chain raises.
    submode="NRG" takes one or two chains. A list of one spin with
    order="linear" is the chain above, up to the order of the terms.

    Leads that differ, and superconducting leads. With site a list, D,
    Lambda and Delta are a number or one value per spin of the list, as
    JK, so every Wilson chain can be a different metal: wilson_chain(n,
    Lambda[k], (-D[k], D[k]), z, mesh) plus the uniform onsite pairing
    Delta[k] sum_m (f^dag_{m up} f^dag_{m dn} + h.c.) of kondo_chain on
    every site of chain k. site=[0, ns-1] (order "sides") is a spin chain
    between two semi-infinite leads, the left one reversed on the left end
    of the MPS and the right one on the right end. The leads couple to the
    spins by exchange only, which moves no charge in or out of a lead, so
    a phase of one pairing can be gauged away (f -> exp(i phi/2) f on that
    lead): the energy does not depend on it (Delta[k] -> -Delta[k] leaves
    the spectrum unchanged), and there is no Josephson coupling through
    the spins. Delta is real, and a complex one raises. Each lead keeps
    its own fermion parity. With JK on the mean mesh, pass JK[k]*lambda_factor(
    Lambda[k]). The chain stores fc.lead_Delta, fc.lead_D, fc.lead_Lambda
    (one value per spin of the list), fc.lead_chains (the (eps, t) of
    every chain) and fc.lead_qp_gap (the lowest Bogoliubov level of every
    chain alone); fc.Delta_sc is the largest |Delta[k]|, fc.qp_gap the
    smallest gap, fc.t_last the smallest last hopping, fc.dos_factor that
    of the leads when they share Lambda (None otherwise), and
    fc.wilson_chain and fc.wilson_params those of the leads when all are
    the same metal (None otherwise). With several leads the sector tools
    (subgap_energies, ysrtk.paritystate.parity_ground_state,
    ysrtk.surrogate.sector_energies) raise (see on_metal_leads), and with
    a nonzero Delta the STM spectrum takes submode="NRG",
    get_stm_spectrum(mode="ED", submode="CVM") on a short chain, or
    submode="TASK" with expand_bonds=8, expand_rounds="auto" on a chain of
    order="sides", or plain submode="TASK" with one lead; the other DMRG
    routes raise, also through zaverage.stm_poles and
    surrogate.get_stm_spectrum (see refuse_dmrg_on_paired_leads for the
    measurement). One spin with
    one lead, spin_chain_on_metal(1, n, site=[0]), is kondo_chain term for
    term and is not refused. D, Lambda and Delta per lead need
    site as a list, and wilson= by hand takes D and Lambda as numbers.

    Two spins on one metal. With site a list of two spins and shared=F,
    both spins sit on ONE metal, at r1 (the first of site) and r2,
    and F is the nonlocal ratio of the two points, the average of
    e^{ik.R} over the shell e_k = w (a number for a constant k, or a
    function of w, as sharedbath.nonlocal_ratio gives it; F = 0 is two
    independent metals, F = 1 one point). With e_k = e_-k the metal
    splits into two independent channels, even and odd, with densities
    of states rho (1 +- F(w)) and weights N_pm = (1/2D) int (1 +- F), and
    the metal orbital under spin i is exactly

        psi(r_1,2) = (sqrt(N_+) f_{+,0} +- sqrt(N_-) f_{-,0})/sqrt2,

    whatever JK of each spin, so the Kondo term of spin i is
    JK_i S_i.s(r_i) with the spin density of that orbital, and the RKKY
    coupling through the metal comes with the two chains. Each channel is
    a Wilson chain of n sites (wilson_chain of its density, so take
    mesh="zp" for a function F, where the twist average carries
    1 +- F(w) exactly; on mesh="mean" the A_Lambda of a flat band is only
    approximate where F varies), or wilson=((eps_+, t_+), (eps_-, t_-))
    by hand, with the weights of F. The even chain goes on the left end
    of the MPS, reversed, and the odd one on the right end (order
    "sides", the only one: on a dimer with 13 Wilson sites per channel,
    both channels after the spins site by site were 4e-2 above it at
    maxm 32 and 2e-3 at maxm 128, where sides is converged to 2e-4 at
    maxm 32, since every cut of an interleaved chain carries both
    channels; docs/development.md 4.8k). A channel of
    weight below SHARED_WEIGHT_TOL does not couple and is left out. The
    metal is one, so D, Lambda and Delta are numbers. With Delta it is a
    superconductor: an s-wave pairing Delta sum_r c^dag_{r up} c^dag_{r dn}
    keeps its form in any real basis of orbitals, so it is the same onsite
    Delta on every site of both chains. The chain
    stores what a chain of several spins stores, with fc.bath_sites the
    chains of the live channels, fc.metal_orbitals ({site: coefficient}
    of the orbital under each spin of site, in order, which
    tunneling_operators takes for a tip on that spin) and
    fc.shared_metal (F, the weights, the channels kept).

    Spins above 1/2. S is one spin for the whole chain or one per spin,
    and Dz (a number or one per spin) adds the uniaxial anisotropy
    sum_i Dz_i (S^z_i)^2, a constant for S = 1/2. With a spin above 1/2
    the chain is a Mixed_Spin_Fermion_Chain, where every spin is one spin
    site and needs no penalty (fc.penalized = []). fc.two_spins holds
    2S of every spin, fc.Dz the anisotropies when one is not zero, and
    fc.spin the sum of S. submode="NRG" runs its exact head there.
    spin_chain_on_metal(1, n, S=S, Dz=Dz) is kondo_chain(n, S=S, Dz=Dz)
    with the spin on one site instead of 2S.

    Spin-orbit coupling. E (a number or one per spin) adds the transverse
    anisotropy sum_i E_i ((S^x_i)^2 - (S^y_i)^2), zero for S = 1/2, and DM
    the Dzyaloshinskii-Moriya coupling sum_i DM_i.(S_i x S_{i+1}), with DM a
    number (along z), one vector, or one vector per bond. H is then complex.
    A DM along z keeps the total S^z. With E or another DM only the fermion
    parity is left (conserves_sz), and subgap_energies then solves the two
    parities. The NRG takes a DM along z between spins that have a metal
    each, and E on one spin, or on several without a DM; it refuses the other
    chains. fc.E_aniso and fc.DM hold them."""
    s2, Dzs = _spin_sizes(int(ns), S), _anisotropies(int(ns), Dz)
    Es, DMs = _anisotropies(int(ns), E, name="E"), _dm_vectors(int(ns), DM)
    large = (max(s2) > 1 or any(x != 0.0 for x in Dzs) or np.any(DMs))
    if shared is not None:
        if np.ndim(site) != 1:
            raise ValueError("shared= puts two spins on one metal: pass "
                             "site as a list of two spins")
        return _shared_metal_chain(ns, n, site, order, Js=Js, B=B,
                                   Lambda=Lambda, D=D, z=z, Upen=Upen,
                                   mesh=mesh, wilson=wilson, JK=JK,
                                   kwargs=kwargs, Delta=Delta, shared=shared,
                                   s2=s2, Dz=Dzs, E=Es, DM=DMs)
    if np.ndim(site) == 1:
        return _chain_on_metal(ns, n, site, order, Js=Js, B=B, Lambda=Lambda,
                               D=D, z=z, Upen=Upen, mesh=mesh, wilson=wilson,
                               JK=JK, kwargs=kwargs, Delta=Delta, s2=s2,
                               Dz=Dzs, E=Es, DM=DMs)
    if np.any(np.asarray(Delta) != 0.0) or np.ndim(D) > 0 or \
            np.ndim(Lambda) > 0:
        raise ValueError("Delta, and D or Lambda per lead, need site as a "
                         "list: pass site=[%s] for one spin on the metal, "
                         "or site=[0, ns-1] for a chain between two leads"
                         % ("ns-1" if site is None else site))
    if order is not None:
        raise ValueError("order= places several Wilson chains; with one "
                         "spin on the metal (site an int) the chain always "
                         "comes after the spins. Pass site as a list for "
                         "the general layout")
    if large: # one spin of the list, in the order of this function
        return _chain_on_metal(ns, n, [int(ns) - 1 if site is None else site],
                               "linear", Js=Js, B=B, Lambda=Lambda, D=D, z=z,
                               Upen=Upen, mesh=mesh, wilson=wilson, JK=JK,
                               kwargs=kwargs, s2=s2, Dz=Dzs, E=Es, DM=DMs)
    ns, n = int(ns), int(n)
    if ns < 1 or n < 1:
        raise ValueError("spin_chain_on_metal needs ns >= 1 spins and "
                         "n >= 1 Wilson sites")
    if site is None:
        site = ns - 1
    if site != int(site) or not 0 <= site < ns:
        raise ValueError("site must be one of the spins 0..%d, got %r"
                         % (ns - 1, site))
    site = int(site)
    if wilson is None:
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                          z=z, mesh=mesh)
    else:
        eps, t = (np.asarray(x, dtype=float) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
    if Upen is None:
        Upen = 2.0*(D + abs(JK) + abs(Js) + abs(B))
    w0 = ns
    fc = fermionchain.Spinful_Fermionic_Chain_Native(ns + n, **kwargs)
    h = 0
    for i in range(ns - 1): # Heisenberg chain
        h = h + Js*(fc.Sx[i]*fc.Sx[i+1] + fc.Sy[i]*fc.Sy[i+1]
                    + fc.Sz[i]*fc.Sz[i+1])
    # the Kondo term, long-range when site is not the end spin
    h = h + JK*(fc.Sx[site]*fc.Sx[w0] + fc.Sy[site]*fc.Sy[w0]
                + fc.Sz[site]*fc.Sz[w0])
    for i in range(ns):
        if B != 0.0:
            h = h + B*fc.Sz[i]
        ni_ = fc.Nup[i] + fc.Ndn[i] - 1 # one electron on every spin site
        h = h + Upen*ni_*ni_
    for m in range(n): # the Wilson chain
        if eps[m] != 0.0:
            h = h + eps[m]*(fc.Nup[w0+m] + fc.Ndn[w0+m])
        if m < n - 1:
            h = h + t[m]*_hop(fc, w0 + m, w0 + m + 1)
    fc.set_hamiltonian(h)
    fc._built_hamiltonian = h # the H of the record (check_built_hamiltonian)
    fc.impurity = list(range(ns))
    fc.penalized = list(range(ns)) # one electron each, read by the solves
    fc.spin = fractions.Fraction(ns, 2)
    fc.tip_spin = site
    fc.wilson = list(range(w0, w0 + n))
    fc.channels = [fc.wilson]
    fc.Delta_sc = 0.0
    fc.Dz = 0.0
    fc.B_imp = B
    fc.J_chain = JK
    fc.Js = Js
    fc.Upen = Upen
    fc.mesh = mesh
    fc.dos_factor = lambda_factor(Lambda) if mesh == "mean" else 1.0
    fc.t_last = abs(t[-1]) if n > 1 else D
    fc.wilson_chain = (np.array(eps), np.array(t))
    fc.wilson_params = (None if wilson is not None
                        else dict(Lambda=Lambda, D=D, z=z, mesh=mesh))
    fc.band_scale = _band_scale(D, None if wilson is None else [(eps, t)])
    fc.qp_gap = bath_quasiparticle_gap(eps, t, 0.0)
    fc.reaches_gap = False
    return fc


def anderson_spin_chain(ns, n, site=None, Js=0.5, ed=None, U=1.0, tD=0.2,
                        Lambda=2.0, D=1.0, B=0.0, z=0.0, Upen=None,
                        mesh="mean", wilson=None, order=None, Delta=0.0,
                        S="1/2", Dz=0.0, E=0.0, DM=0.0, **kwargs):
    """A Heisenberg chain of ns spins 1/2 on a normal metal in which the
    spin site (default the end spin ns-1) is an Anderson level: an
    orbital d with energy ed, repulsion U and hopping tD onto the first
    site of a Wilson chain of n sites, the metal under it,

        H = Js sum_i S_i.S_{i+1} + B sum_i S^z_i + Upen sum_{i != d} (N_i - 1)^2
            + ed N_d + U n_{d up} n_{d dn} + tD sum_s (d^dag_s f_{0 s} + h.c.)
            + sum_m eps_m N_m + sum_m t_m (f^dag_m f_{m+1} + h.c.),

    with S_d = d^dag (sigma/2) d in the Heisenberg term, so the exchange
    with the neighbours acts on the singly occupied level and vanishes on
    the empty and the doubly occupied one. The other spins are charge
    frozen, as in spin_chain_on_metal. ed defaults to -U/2, the particle
    hole symmetric point. The hybridization is Gamma = pi rho tD^2 with
    rho = 1/(2D); on mesh="mean" pass tD*sqrt(lambda_factor(Lambda)) to
    stand for tD in the continuum (the factor of island_chain's t_c), on
    mesh="zp" pass it bare. At U >> Gamma the level is a spin 1/2 Kondo
    coupled to the metal with J = 2 tD^2 (1/|ed| + 1/(ed+U)), 8 tD^2/U at
    ed = -U/2 (Schrieffer and Wolff), and the chain becomes
    spin_chain_on_metal with that JK.

    site may be a list: every spin of it is then an Anderson level with
    its own Wilson chain, and ed, U and tD are numbers or one value per
    spin of the list, and so are D and Lambda, the bandwidth and the mesh
    of each chain, as in spin_chain_on_metal; order is
    as in spin_chain_on_metal. Delta, a number or one value per spin of the
    list, is the uniform onsite pairing Delta sum_m (f^dag_{m up}
    f^dag_{m dn} + h.c.) of spin_chain_on_metal on every site of a chain:
    an Anderson level on a superconductor. It is real, since a level and
    its own lead exchange no charge with the rest of the chain, so the
    phase of its pairing is a gauge. The STM vertex
    of a tip on an Anderson site is d^dag_s (plus q f^dag_{0 s} for the
    direct path into the metal, get_stm_spectrum(q=)), so dI/dV is the
    spectral function of the level summed over spin, the ideal STM limit
    of Jacob, arXiv:1805.10624. On mesh="mean" pass
    q*sqrt(lambda_factor(Lambda)) to stand for q in the continuum, as for
    tD (a bare q acts as q/sqrt(A_Lambda), 7% low at Lambda = 4), and the
    spectral function of the level needs no fc.dos_factor. Stored on the chain as in
    spin_chain_on_metal with several spins (fc.spin_sites, fc.contacts,
    fc.impurities, fc.bath_sites, fc.channels, fc.tip_spin), plus
    fc.anderson (the sites of the levels), fc.ed, fc.U_d and fc.tD (one
    value per level), fc.penalized (the charge-frozen spins) and
    fc.J_chain = None. S, Dz and E are those of the spins other than the
    levels, and DM is the coupling of every bond, with the spin of the
    electrons of a level, as in spin_chain_on_metal. Extra keywords go to the chain."""
    levels = _metal_contacts(int(ns), int(ns) - 1 if site is None else site)
    return _chain_on_metal(ns, n, ns - 1 if site is None else site, order,
                           Js=Js, B=B, Lambda=Lambda, D=D, z=z, Upen=Upen,
                           mesh=mesh, wilson=wilson, kwargs=kwargs,
                           anderson=dict(ed=ed, U=U, tD=tD), Delta=Delta,
                           s2=_spin_sizes(int(ns), S, levels),
                           Dz=_anisotropies(int(ns), Dz, levels),
                           E=_anisotropies(int(ns), E, levels, "E"),
                           DM=_dm_vectors(int(ns), DM))


METAL_ORDERS = ("comb", "linear", "sides")
MISSING_RAISE = 0.1 # TASK on several Kondo baths raises above this missing
# share of the sum rule (Fable's choice of 2026-11-18, between the 0.02 of
# expand_bonds=8, expand_rounds=3 and the 0.62 to 0.95 of no expansion)
METAL_ORDER = "sides" # the default order for several Wilson chains
SHARED_ORDERS = ("sides",) # the order of the two channels of one metal
SHARED_WEIGHT_TOL = 1e-12 # a channel of one metal with less weight is left out


def _metal_contacts(ns, site):
    """The spins on the metal, as a list of labels in the order given."""
    out = []
    for s in np.atleast_1d(site):
        if s != int(s) or not 0 <= s < ns:
            raise ValueError("site must be one of the spins 0..%d, got %r"
                             % (ns - 1, s))
        out.append(int(s))
    if len(out) == 0:
        raise ValueError("site is an empty list: at least one spin must be "
                         "on the metal")
    if len(set(out)) != len(out):
        raise ValueError("site lists a spin twice: %r" % (list(site),))
    return out


def _metal_layout(ns, n, contacts, order):
    """The site of every spin and the sites of the Wilson chain of every
    contact (first Wilson site first), for the orders of METAL_ORDERS."""
    if order == "linear":
        spins = list(range(ns))
        baths = [list(range(ns + k*n, ns + (k + 1)*n))
                 for k in range(len(contacts))]
        return spins, baths
    if order == "comb":
        spins, own, p = [], {}, 0
        for i in range(ns):
            spins.append(p)
            p += 1
            if i in contacts:
                own[i] = list(range(p, p + n))
                p += n
        return spins, [own[c] for c in contacts]
    if order == "sides":
        left = sorted(c for c in contacts if 2*c < ns - 1)
        right = sorted((c for c in contacts if 2*c > ns - 1), reverse=True)
        for c in contacts: # the middle spin of an odd chain
            if 2*c == ns - 1:
                (left if len(left) < len(right) else right).append(c)
        nl, own = len(left), {}
        for k, c in enumerate(left): # depth k from the spins, reversed
            own[c] = [(nl - k)*n - 1 - m for m in range(n)]
        spins = [nl*n + i for i in range(ns)]
        r0 = nl*n + ns
        for k, c in enumerate(right):
            own[c] = [r0 + k*n + m for m in range(n)]
        return spins, [own[c] for c in contacts]
    raise ValueError("order must be one of %s, got %r" % (METAL_ORDERS, order))


def _per_contact(name, x, nc):
    x = np.asarray(x, dtype=float)
    if x.ndim > 1 or (x.ndim == 1 and len(x) != nc):
        raise ValueError("%s must be a number or one value per spin on the "
                         "metal (%d), got %r" % (name, nc, x))
    return np.broadcast_to(x, (nc,)).copy()


def _chain_on_metal(ns, n, site, order, Js, B, Lambda, D, z, Upen, mesh,
                    wilson, kwargs, JK=None, anderson=None, Delta=0.0,
                    s2=None, Dz=None, E=None, DM=None):
    """The builder behind spin_chain_on_metal with a list of spins and
    behind anderson_spin_chain: ns spins 1/2, the spins of site on the
    metal, each with its own Wilson chain, Kondo coupled by JK or, with
    anderson = dict(ed, U, tD), an Anderson level hopping onto it.

    Why "sides" for several chains. A cut of the MPS carries the sum of
    the entropies of what it separates. With the chains one after the
    other ("linear"), a cut inside one chain also separates every spin
    from the chains still to come, so its entropy grows with the number
    of chains. "sides" splits them between the two ends, and "comb" puts
    every chain right after its spin, where a cut inside a chain carries
    that chain and one bond of the spin chain, but every Heisenberg bond
    that jumps a chain costs bond dimension (2 to 4 times for one chain,
    docs/development.md 4.8i). Measured on 5 spins with 13 Wilson sites
    per chain (docs/new_methods/chains_on_metal/README.md section 2):
    at JK = 0.3 sides is the lowest at maxm 64 and 128 with 2, 3 and 4
    chains, and its largest bond entropy the smallest (1.79 against 2.35
    for comb with 4 chains); comb leads only at JK = 1 with 3 and 4
    chains. At JK = 0, where the exact energy is the Heisenberg chain
    plus free chains, comb stopped 0.177 (3 chains) and 0.36 (4 chains)
    above it at maxm 128, since two-site DMRG does not build a spin bond
    that jumps an uncoupled chain, so an explicit order="comb" with a
    contact of zero coupling warns."""
    ns, n = int(ns), int(n)
    if ns < 1 or n < 1:
        raise ValueError("a chain on a metal needs ns >= 1 spins and n >= 1 "
                         "Wilson sites")
    contacts = _metal_contacts(ns, site)
    nc = len(contacts)
    if order is None:
        order = METAL_ORDER if nc > 1 else "linear"
    if order not in METAL_ORDERS:
        raise ValueError("order must be one of %s, got %r"
                         % (METAL_ORDERS, order))
    Dl = _per_contact("D", D, nc)
    Ll = _per_contact("Lambda", Lambda, nc)
    if np.iscomplexobj(Delta):
        raise ValueError("Delta must be real: no term moves charge from one "
            "lead with its spin or level to another, so the phase of each "
            "pairing is a gauge")
    Pl = _per_contact("Delta", Delta, nc)
    if wilson is None:
        made = {} # one chain per distinct metal
        for k in range(nc):
            key = (Dl[k], Ll[k])
            if key not in made:
                made[key] = wilsonchain.wilson_chain(n, Lambda=Ll[k],
                                                     band=(-Dl[k], Dl[k]),
                                                     z=z, mesh=mesh)
        chains = [made[(Dl[k], Ll[k])] for k in range(nc)]
    else:
        if np.ndim(D) > 0 or np.ndim(Lambda) > 0:
            raise ValueError("wilson=(eps, t) by hand is one chain for "
                             "every lead, so D and Lambda must be numbers")
        eps, t = (np.asarray(x, dtype=float) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
        chains = [(eps, t)]*nc
    spins, baths = _metal_layout(ns, n, contacts, order)
    level = [spins[c] for c in contacts]
    if anderson is None:
        Jc = _per_contact("JK", JK, nc)
        andersons, scale = [], np.max(np.abs(Jc))
    else:
        Ud = _per_contact("U", anderson["U"], nc)
        ed = (-Ud/2.0 if anderson["ed"] is None
              else _per_contact("ed", anderson["ed"], nc))
        tD = _per_contact("tD", anderson["tD"], nc)
        andersons = list(level)
        scale = max(np.max(np.abs(ed)), np.max(np.abs(Ud)),
                    np.max(np.abs(tD)))
    weak = Jc if anderson is None else tD
    inner = np.array(contacts) < ns - 1 # a chain followed by a spin
    if order == "comb" and np.any((weak == 0.0) & inner):
        import warnings
        warnings.warn("order=\"comb\" with a spin of zero coupling to its "
                      "metal before the last spin: a Heisenberg bond that "
                      "jumps an uncoupled "
                      "Wilson chain is not built by two-site DMRG, and the "
                      "solve can stop far above the ground state (0.36 on "
                      "4 chains at JK = 0). comb was measured to lead only "
                      "at strong coupling; use order=\"sides\" (the "
                      "default)", RuntimeWarning, stacklevel=3)
    penalized = [p for p in spins if p not in andersons]
    s2, Dz, E = s2 or [1]*ns, Dz or [0.0]*ns, E or [0.0]*ns
    DM = _dm_vectors(ns, 0.0) if DM is None else DM
    if Upen is None: # an empty spin site saves its Dz/4 too
        Upen = 2.0*(np.max(Dl) + scale + abs(Js) + abs(B)
                    + np.max(np.abs(Dz)) + np.max(np.abs(E))
                    + np.max(np.linalg.norm(DM, axis=1), initial=0.0))
    fc = _metal_sites(ns + n*nc, spins, s2, kwargs, andersons)
    if max(s2) > 1: # spin sites hold no electron
        penalized = []
    def dot(a, b):
        return fc.Sx[a]*fc.Sx[b] + fc.Sy[a]*fc.Sy[b] + fc.Sz[a]*fc.Sz[b]
    h = 0
    for i in range(ns - 1): # Heisenberg chain
        h = h + Js*dot(spins[i], spins[i+1])
    for k in range(nc): # the coupling of each spin to its own metal
        p, w0 = level[k], baths[k][0]
        if anderson is None:
            h = h + Jc[k]*dot(p, w0)
        else:
            if ed[k] != 0.0:
                h = h + ed[k]*(fc.Nup[p] + fc.Ndn[p])
            if Ud[k] != 0.0:
                h = h + Ud[k]*fc.Nup[p]*fc.Ndn[p]
            h = h + tD[k]*_hop(fc, p, w0)
    for p, x in zip(spins, Dz):
        if B != 0.0:
            h = h + B*fc.Sz[p]
        if x != 0.0:
            h = h + x*fc.Sz[p]*fc.Sz[p]
    h = h + _anisotropic_terms(fc, spins, s2, E, DM)
    for p in penalized: # one electron on every charge-frozen spin
        q = fc.Nup[p] + fc.Ndn[p] - 1
        h = h + Upen*q*q
    for k, w in enumerate(baths): # the Wilson chains
        eps, t = chains[k]
        for m in range(n):
            if eps[m] != 0.0:
                h = h + eps[m]*(fc.Nup[w[m]] + fc.Ndn[w[m]])
            if Pl[k] != 0.0: # onsite pairing, as in kondo_chain
                h = h + Pl[k]*(fc.Cdagup[w[m]]*fc.Cdagdn[w[m]]
                               + fc.Cdn[w[m]]*fc.Cup[w[m]])
            if m < n - 1:
                h = h + t[m]*_hop(fc, w[m], w[m+1])
    fc.set_hamiltonian(h)
    fc._built_hamiltonian = h # the H of the record (check_built_hamiltonian)
    fc.impurity = list(spins)
    fc.spin_sites = list(spins)
    fc.penalized = penalized
    fc.contacts = list(contacts)
    fc.impurities = list(level)
    fc.bath_sites = [list(w) for w in baths]
    fc.channels = fc.bath_sites
    if nc == 1:
        fc.wilson = list(baths[0])
    fc.order = order
    fc.anderson = andersons
    fc.spin = fractions.Fraction(sum(s2), 2)
    fc.two_spins = list(s2)
    fc.tip_spin = level[0]
    fc.lead_Delta, fc.lead_D, fc.lead_Lambda = Pl, Dl, Ll
    fc.lead_chains = [(np.array(e), np.array(x)) for e, x in chains]
    fc.lead_mesh = None if wilson is not None else dict(z=z, mesh=mesh)
    fc.band_scale = _band_scale(np.max(Dl), None if wilson is None
                                else chains)
    fc.lead_qp_gap = np.array([bath_quasiparticle_gap(e, x, Pl[k])
                               for k, (e, x) in enumerate(chains)])
    fc.Delta_sc = float(np.max(np.abs(Pl)))
    _record_anisotropies(fc, s2, Dz, E, DM)
    fc.B_imp = B
    if anderson is None:
        fc.J_chain = float(Jc[0]) if nc == 1 else Jc
    else:
        fc.J_chain = None
        fc.ed, fc.U_d, fc.tD = ed, Ud, tD
    fc.Js = Js
    fc.Upen = Upen
    fc.mesh = mesh
    same = bool(np.all(Dl == Dl[0]) and np.all(Ll == Ll[0]))
    one_mesh = mesh != "mean" or bool(np.all(Ll == Ll[0]))
    fc.dos_factor = None # the factor depends on Lambda and the mesh only
    if one_mesh:
        fc.dos_factor = lambda_factor(Ll[0]) if mesh == "mean" else 1.0
    if same: # one metal for every lead: the attributes of one chain
        eps, t = chains[0]
        fc.wilson_chain = (np.array(eps), np.array(t))
        fc.wilson_params = (None if wilson is not None else
                            dict(Lambda=float(Ll[0]), D=float(Dl[0]), z=z,
                                 mesh=mesh))
    else: # no single value; the per-lead ones are fc.lead_*
        fc.wilson_chain = fc.wilson_params = None
    fc.t_last = float(min(abs(x[-1]) if n > 1 else Dl[k]
                          for k, (e, x) in enumerate(chains)))
    fc.qp_gap = float(np.min(fc.lead_qp_gap))
    fc.reaches_gap = bool(np.any(Pl != 0.0) and all(
        n > 1 and abs(x[-1]) < 0.1*abs(Pl[k])
        for k, (e, x) in enumerate(chains) if Pl[k] != 0.0))
    return fc


def _orbital_spin(fc, orb):
    """(s^x, s^y, s^z) of the orbital sum_j a_j c_j, orb = {site: a_j}
    with real a_j: s = psi^dag (sigma/2) psi."""
    cu = sum(a*fc.Cup[j] for j, a in orb.items())
    cd = sum(a*fc.Cdn[j] for j, a in orb.items())
    du = sum(a*fc.Cdagup[j] for j, a in orb.items())
    dd = sum(a*fc.Cdagdn[j] for j, a in orb.items())
    return (0.5*(du*cd + dd*cu), 0.5*(-1j*du*cd + 1j*dd*cu),
            0.5*(du*cu - dd*cd))


def _shared_layout(ns, n, live, order):
    """The sites of the spins and of the chains of the live channels
    (first Wilson site first) on one metal: the even chain on the left
    end, reversed, the odd one on the right end, or one chain after the
    spins when a channel has no weight."""
    if len(live) == 1:
        return list(range(ns)), [list(range(ns, ns + n))]
    left = [n - 1 - m for m in range(n)]
    spins = [n + i for i in range(ns)]
    right = [n + ns + m for m in range(n)]
    return spins, [left, right]


def _shared_metal_chain(ns, n, site, order, Js, B, Lambda, D, z, Upen, mesh,
                        wilson, kwargs, JK, Delta, shared, s2=None, Dz=None,
                        E=None, DM=None):
    """The builder behind spin_chain_on_metal(site=[a, b], shared=F): two
    spins on one metal, normal or superconducting, through its even and odd channels
    (docstring of spin_chain_on_metal; sharedbath for the split)."""
    from . import sharedbath
    ns, n = int(ns), int(n)
    if ns < 1 or n < 1:
        raise ValueError("a chain on a metal needs ns >= 1 spins and n >= 1 "
                         "Wilson sites")
    contacts = _metal_contacts(ns, site)
    if len(contacts) != 2:
        raise ValueError("shared= puts two spins on one metal, so site must "
                         "list two spins, got %r" % (list(site),))
    if np.ndim(D) > 0 or np.ndim(Lambda) > 0 or np.ndim(Delta) > 0:
        raise ValueError("shared= is one metal, so D, Lambda and Delta are "
                         "numbers")
    if np.iscomplexobj(Delta):
        raise ValueError("Delta must be real: the metal is one, so the phase "
                         "of its pairing is a gauge")
    Delta = float(Delta)
    order = SHARED_ORDERS[0] if order is None else order
    if order not in SHARED_ORDERS:
        raise ValueError("order of one metal must be one of %s, got %r"
                         % (SHARED_ORDERS, order))
    D, Lambda = float(D), float(Lambda)
    F = sharedbath._check_ratio(shared, D)
    weights = sharedbath.channel_weights(F, D)
    live = [k for k in (0, 1) if weights[k] > SHARED_WEIGHT_TOL]
    if wilson is None:
        if callable(F):
            def density(sign):
                return lambda w: max(1.0 + sign*float(F(w)), 0.0)
            chains = [wilsonchain.wilson_chain(n, Lambda=Lambda,
                                               band=(-D, D),
                                               dos=density(sign), z=z,
                                               mesh=mesh)
                      if k in live else None
                      for k, sign in enumerate((1.0, -1.0))]
        else:
            ch = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                          z=z, mesh=mesh)
            chains = [ch, ch]
    else:
        if len(wilson) != 2 or np.ndim(wilson[0][0]) != 1:
            raise ValueError("wilson= by hand on one metal is the pair "
                             "((eps_+, t_+), (eps_-, t_-)) of the even and "
                             "odd channels")
        chains = []
        for eps, t in wilson:
            eps, t = (np.asarray(x, dtype=float) for x in (eps, t))
            if len(eps) != n or len(t) != n - 1:
                raise ValueError("wilson=(eps, t) needs %d energies and %d "
                                 "hoppings per channel" % (n, n - 1))
            chains.append((eps, t))
    Jc = _per_contact("JK", JK, 2)
    spins, baths = _shared_layout(ns, n, live, order)
    first = dict(zip(live, [w[0] for w in baths]))
    orbitals = []
    for sign in (1.0, -1.0): # psi(r1) and psi(r2)
        orb = {}
        for k in live:
            a = np.sqrt(weights[k]/2.0)
            orb[first[k]] = a if k == 0 else sign*a
        orbitals.append(orb)
    s2, Dz, E = s2 or [1]*ns, Dz or [0.0]*ns, E or [0.0]*ns
    DM = _dm_vectors(ns, 0.0) if DM is None else DM
    if Upen is None: # an empty spin site saves its Dz/4 too
        Upen = 2.0*(D + np.max(np.abs(Jc)) + abs(Js) + abs(B)
                    + np.max(np.abs(Dz)) + np.max(np.abs(E))
                    + np.max(np.linalg.norm(DM, axis=1), initial=0.0))
    fc = _metal_sites(ns + n*len(live), spins, s2, kwargs)
    penalized = [] if max(s2) > 1 else list(spins)
    def dot(a, s):
        return fc.Sx[a]*s[0] + fc.Sy[a]*s[1] + fc.Sz[a]*s[2]
    h = 0
    for i in range(ns - 1): # Heisenberg chain
        h = h + Js*dot(spins[i], (fc.Sx[spins[i+1]], fc.Sy[spins[i+1]],
                                  fc.Sz[spins[i+1]]))
    level = [spins[c] for c in contacts]
    for k in range(2): # the Kondo term of each spin with the metal under it
        h = h + Jc[k]*dot(level[k], _orbital_spin(fc, orbitals[k]))
    for p, x in zip(spins, Dz):
        if B != 0.0:
            h = h + B*fc.Sz[p]
        if x != 0.0:
            h = h + x*fc.Sz[p]*fc.Sz[p]
    h = h + _anisotropic_terms(fc, spins, s2, E, DM)
    for p in penalized: # one electron on every spin site
        q = fc.Nup[p] + fc.Ndn[p] - 1
        h = h + Upen*q*q
    for k, w in zip(live, baths): # the Wilson chains of the channels
        eps, t = chains[k]
        for m in range(n):
            if eps[m] != 0.0:
                h = h + eps[m]*(fc.Nup[w[m]] + fc.Ndn[w[m]])
            if m < n - 1:
                h = h + t[m]*_hop(fc, w[m], w[m+1])
            if Delta != 0.0: # an s-wave pairing is the same in both channels
                h = h + Delta*(fc.Cdagup[w[m]]*fc.Cdagdn[w[m]]
                               + fc.Cdn[w[m]]*fc.Cup[w[m]])
    fc.set_hamiltonian(h)
    fc._built_hamiltonian = h # the H of the record (check_built_hamiltonian)
    fc.impurity = list(spins)
    fc.spin_sites = list(spins)
    fc.penalized = penalized
    fc.contacts = list(contacts)
    fc.impurities = list(level)
    fc.bath_sites = [list(w) for w in baths]
    fc.channels = fc.bath_sites
    fc.metal_orbitals = orbitals
    fc.shared_metal = dict(F=F, weights=weights,
                           channels=tuple(("even", "odd")[k] for k in live))
    fc.order = order if len(live) == 2 else "linear" # one chain after the spins
    fc.anderson = []
    fc.spin = fractions.Fraction(sum(s2), 2)
    fc.two_spins = list(s2)
    fc.tip_spin = level[0]
    kept = [chains[k] for k in live] # fc.lead_* hold one entry per live channel
    fc.lead_Delta = np.full(len(live), Delta)
    fc.lead_D = np.full(len(live), D)
    fc.lead_Lambda = np.full(len(live), Lambda)
    fc.lead_chains = [(np.array(e), np.array(x)) for e, x in kept]
    fc.lead_mesh = None if wilson is not None else dict(z=z, mesh=mesh)
    fc.band_scale = _band_scale(D, None if wilson is None else kept)
    fc.lead_qp_gap = np.array([bath_quasiparticle_gap(e, x, Delta)
                               for e, x in kept])
    fc.Delta_sc = abs(Delta)
    _record_anisotropies(fc, s2, Dz, E, DM)
    fc.B_imp = B
    fc.J_chain = Jc
    fc.Js = Js
    fc.Upen = Upen
    fc.mesh = mesh
    fc.dos_factor = lambda_factor(Lambda) if mesh == "mean" else 1.0
    same = len(kept) == 1 or (np.array_equal(kept[0][0], kept[1][0])
                              and np.array_equal(kept[0][1], kept[1][1]))
    if same: # one chain for the metal, as _chain_on_metal stores it
        fc.wilson_chain = fc.lead_chains[0]
        fc.wilson_params = (None if wilson is not None else
                            dict(Lambda=Lambda, D=D, z=z, mesh=mesh))
    else: # two chains that differ: the per-channel ones are fc.lead_chains
        fc.wilson_chain = fc.wilson_params = None
    fc.t_last = float(min(abs(x[-1]) if n > 1 else D for e, x in kept))
    fc.qp_gap = float(np.min(fc.lead_qp_gap))
    fc.reaches_gap = bool(Delta != 0.0 and n > 1
                          and fc.t_last < 0.1*abs(Delta))
    return fc


def on_metal_leads(fc):
    """True for a chain of _chain_on_metal (spin_chain_on_metal with a
    list of spins, anderson_spin_chain) other than one Kondo spin with one
    Wilson chain after it, spin_chain_on_metal(1, n, site=[0]), which is
    kondo_chain term for term, and one Anderson level with one Wilson
    chain after it, anderson_spin_chain(1, n). The sector tools of one
    impurity seed and check the charge of the sites 0..2S-1 and solve a
    total 2Sz sector, which takes the wrong sites when a chain sits before
    or between the spins and does not fix the parity of each lead when
    there are several. One spin and one level with one lead are measured
    against ED with pairing (subgap_energies, parity_ground_state and the
    TASK STM spectrum on v3 and "python"). On the others only the STM
    spectrum is, in the form that refuse_dmrg_on_paired_leads lets
    through."""
    if getattr(fc, "shared_metal", None) is not None:
        return True
    if getattr(fc, "order", None) not in METAL_ORDERS:
        return False
    return not (len(getattr(fc, "bath_sites", None) or ()) == 1
                and list(getattr(fc, "spin_sites", None) or ()) == [0])


def one_superconductor(fc):
    """True for a chain of on_metal_leads with one lead under one spin (or
    one Anderson level) of the chain. Only the total fermion parity is
    conserved there, so a 2Sz sector fixes it. Two spins with shared= are
    left out: a sector solve on their two channels stops in a different local
    minimum for each start (3e-3 apart on 14 sites, and maxm=100 above
    maxm=60)."""
    return (on_metal_leads(fc) and getattr(fc, "shared_metal", None) is None
            and len(getattr(fc, "bath_sites", None) or ()) == 1)


def refuse_dmrg_on_paired_leads(fc, mode="DMRG", where="get_stm_spectrum",
                                expanded=False):
    """Raise when the STM spectrum of a chain of spin_chain_on_metal with
    pairing (on_metal_leads and a nonzero fc.Delta_sc) is asked of a DMRG
    route that was not found right there. The one that was is TASK in
    order="sides" with its tangent space expanded until it converges
    (expanded, what get_stm_spectrum passes for expand_bonds= with
    expand_rounds="auto"). With a single lead get_stm_spectrum passes it in
    any order, also without expand_bonds, where TASK enlarges a space in
    doubt by itself. stm_poles does not, and there the one-site space misses
    the final states where a spin away from the lead changes too: 5e-3 of
    the peak on 2 spins in a field, the same for every start, with the whole
    sum rule there. Measured on 2 spins with 3 Wilson sites per
    lead: the linear order stops at an excited state 0.036 above the ground
    state in 9 of 12 solves on "python" and v3 (0.77 of the peak off ED),
    sides in none. Returns True on such a chain, where the caller checks
    the poles. Called before any solve by ysr.get_stm_spectrum,
    zaverage.stm_poles and surrogate.get_stm_spectrum."""
    if not (on_metal_leads(fc) and getattr(fc, "Delta_sc", 0.0) != 0.0
            and fc.get_mode(mode=mode) != "ED"):
        return False
    if expanded and (getattr(fc, "order", None) == "sides"
                     or one_superconductor(fc)):
        return True
    raise ValueError("%s: the DMRG routes are not verified on a chain of "
        "spin_chain_on_metal with pairing, other than one spin or one level "
        "on one lead, except ysr.get_stm_spectrum with order=\"sides\" in "
        "the builder (any order with one lead) and submode=\"TASK\", "
        "expand_bonds=8, expand_rounds=\"auto\" (not needed with one lead; the "
        "linear order stops in an excited state, and the plain tangent "
        "space misses a part of the spectrum); submode=\"NRG\", or "
        "mode=\"ED\" with submode=\"CVM\" on a short chain, are the other "
        "routes" % where)


def _tip_position(fc, imp):
    """The site of the tip spin, as impurity_spin resolves imp, or None
    when it is several sites (a spin S > 1/2 of kondo_chain)."""
    if imp is None:
        imp = getattr(fc, "tip_spin", None)
    if imp is None:
        imp = getattr(fc, "impurity", 0)
    imps = list(np.atleast_1d(imp))
    return int(imps[0]) if len(imps) == 1 else None


def _default_site(fc, site, imp=None):
    """The substrate site under the tip: site when given; with several
    Wilson chains (fc.bath_sites), the first site of the chain of the tip
    spin, which must have one; else the first site of fc.channels[0]."""
    if site is not None:
        return site
    baths = getattr(fc, "bath_sites", None)
    if baths is not None and len(baths) > 1:
        p = _tip_position(fc, imp)
        if p is None:
            raise ValueError("a tip on several sites at once has no single "
                             "chain under it on a chain with several Wilson "
                             "chains; pass site= by hand")
        imps = [int(a) for a in fc.impurities]
        if p not in imps:
            raise ValueError("the tip spin, site %r, has no Wilson chain of "
                             "its own: with several chains the electron is "
                             "taken at the first site of the chain of the "
                             "tip spin, so the tip must be on one of the "
                             "sites %s (or pass site= by hand)" % (p, imps))
        return baths[imps.index(p)][0]
    ch = getattr(fc, "channels", None)
    return ch[0][0] if ch else 1


def _impurity_hopping(fc, ni):
    """Hopping between every impurity site and the first bath site. ni is
    their number (sites 0..ni-1, the bath at ni) or the list of the
    impurity sites, with the bath of fc.bath_sites."""
    several = np.ndim(ni) > 0
    b = fc.bath_sites[0][0] if several else ni
    T = 0
    for a in (ni if several else range(ni)):
        T = T + (fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
                 + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])
    return T


SEED_HOPPING = 0.1 # the hopping of _seed_impurity_charge, in units of
# the half bandwidth (fc.band_scale): a change of units of H moves nothing


def _seed_impurity_charge(c, ni, t=None):
    """Starting state for a v3 sector solve of an impurity of 2S = ni
    sites (and for every DMRG sector solve of an island_chain, ni = ns,
    where site ni is the first island site, and of several spins on one
    superconductor, ni the list of their sites). No term of H changes the
    charge of an impurity site, not even a factor of one across a bond, so
    a two-site solve keeps the impurity charges of its start, and the
    in-sector start of itensor_version=3 is a product state that can
    leave an impurity site empty (a spin 3/2 then
    lands at S(S+1) = 2 and an energy Upen too high). We solve first with a
    weak hopping t between the impurity and the bath, which connects the
    charges, at a small bond dimension, and start the real solve there. t
    is SEED_HOPPING times the half bandwidth by default."""
    if spins_are_sites(c): # spin sites have no charge
        return
    if t is None:
        t = SEED_HOPPING*getattr(c, "band_scale", 1.0)
    h = c.hamiltonian
    maxm, nsweeps = c.maxm, c.nsweeps
    c.set_hamiltonian(h + t*_impurity_hopping(c, ni))
    c.maxm, c.nsweeps = min(maxm, 16), min(nsweeps, 4)
    from .groundstate import seed_solve
    with seed_solve(c): # a start, checked by the solve that follows
        c.gs_energy()
        wf = c.get_gs()
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = maxm, nsweeps
    c.set_initial_wf_guess(wf)


def _check_impurity_charge(c, ni, mode):
    """Every penalized site 0..ni-1 (the impurity sites of kondo_chain,
    the spins of island_chain) must hold one electron in a solved state.
    ni may also be the list of the penalized sites (the spins of
    anderson_spin_chain other than the Anderson levels)."""
    if spins_are_sites(c):
        return
    sites = range(ni) if np.ndim(ni) == 0 else ni
    w = sum(np.real(c.vev((c.Nup[a] + c.Ndn[a] - 1)*(c.Nup[a] + c.Ndn[a] - 1),
                          mode=mode)) for a in sites)
    if w > 1e-6:
        raise RuntimeError("the solved state has weight %.3e outside one "
            "electron per penalized spin site (an impurity site of "
            "kondo_chain or a spin of island_chain), so a spin site is "
            "empty or doubly occupied; raise nsweeps or Upen" % w)


def tunneling_operators(fc, imp=None, site=None, U=0.0, q=0.0):
    """The two tunneling vertices X_up^dag and X_dn^dag of the module
    docstring, for the impurity spin on imp (a site or a list of sites
    whose spins add up, default fc.tip_spin, else fc.impurity, else site
    0, see impurity_spin) and the substrate site site (default
    fc.channels[0][0], the first site of the Wilson chain of kondo_chain
    or the first island site of island_chain, else site 1; with several
    Wilson chains, fc.bath_sites, the first site of the chain of the tip
    spin). On an island_chain the electron is taken at that island site
    for every spin, since it is the only fermionic site a spin touches.

    A tip on an Anderson level (a site of fc.anderson, anderson_spin_chain)
    puts the electron on the level itself, X_s^dag = d^dag_s +
    q f^dag_{site s}, with q the direct tunneling into the metal relative
    to the level (0 by default, the ideal STM limit of the level's
    spectral function; on mesh="mean", q*sqrt(lambda_factor(Lambda))
    stands for q in the continuum); U belongs to the exchange vertex of a
    Kondo spin and raises there, as q does on a Kondo spin. On a chain of
    _chain_on_metal imp must be a spin (fc.spin_sites), since the
    positions are not the labels in its orders. On two spins on one metal
    (spin_chain_on_metal with shared=) the electron goes into the metal
    orbital under the tip spin, fc.metal_orbitals, a combination of the
    first sites of the even and odd chains, unless site is given."""
    p = _tip_position(fc, imp)
    spins = getattr(fc, "spin_sites", None)
    if spins is not None:
        for a in np.atleast_1d(fc.tip_spin if imp is None else imp):
            if int(a) not in spins:
                raise ValueError("imp=%r: site %d is not a spin of this "
                                 "chain, whose spins are on the sites %s "
                                 "(fc.spin_sites)" % (imp, int(a), spins))
    if p is not None and p in getattr(fc, "anderson", ()):
        if U != 0.0:
            raise ValueError("U is the potential scattering of the exchange "
                             "vertex of a Kondo spin; a tip on an Anderson "
                             "level takes q=, the direct tunneling into the "
                             "metal")
        X = [fc.Cdagup[p], fc.Cdagdn[p]]
        if q != 0.0:
            w0 = _default_site(fc, site, imp)
            X = [X[0] + q*fc.Cdagup[w0], X[1] + q*fc.Cdagdn[w0]]
        return X
    if q != 0.0:
        raise ValueError("q= is the direct tunneling into the metal of a tip "
                         "on an Anderson level (anderson_spin_chain); on a "
                         "Kondo spin the direct path is U=")
    S = impurity_spin(fc, imp)
    Sp, Sm = S[0] + 1j*S[1], S[0] - 1j*S[1]
    orbitals = getattr(fc, "metal_orbitals", None)
    if site is None and orbitals is not None:
        # one metal under two spins: the orbital at the tip spin
        if p not in fc.impurities:
            raise ValueError("the tip spin, site %r, is not on the metal: "
                             "on two spins on one metal the tip goes on one "
                             "of the sites %s (or pass site= by hand)"
                             % (p, list(fc.impurities)))
        orb = orbitals[list(fc.impurities).index(p)]
        cu = sum(a*fc.Cdagup[j] for j, a in orb.items())
        cd = sum(a*fc.Cdagdn[j] for j, a in orb.items())
    else:
        site = _default_site(fc, site, imp)
        cu, cd = fc.Cdagup[site], fc.Cdagdn[site]
    Xup = 0.5*(cu*(U + S[2]) + cd*Sp)
    Xdn = 0.5*(cu*Sm + cd*(U - S[2]))
    return [Xup, Xdn]


SYMMETRY_TOL = 1e-6 # an odd observable of the state, and the difference of
# two moments of the vertices in units of their sum, below which stm_twins
# reads the state as symmetric: they are of first order in what breaks the
# symmetry, as the curve is
SINGLET_TOL = 1e-9 # <(Sz_tot)^2> of a screened singlet, and the elastic
# weight of a state of definite parity in units of the sum rule


def stm_twins(fc, operators, U=0.0, mode="DMRG"):
    """The TASK correlators of the tip vertices operators = [X_up^dag,
    X_dn^dag] (tunneling_operators) that are copies of one another:
    {(s, kind): (s', kind')}, kind "e" for the pair (X_s, X_s^dag) of the
    electrons and "h" for (X_s^dag, X_s) of the holes, both at positive
    energy. A twin comes before its copies in the order (0, "e"), (0,
    "h"), (1, "e"), (1, "h"), and every entry is its own twin where no
    symmetry is found.

    Two symmetries are used, both products of one-site unitaries, so the
    one-site tangent space of a symmetric state maps onto itself and the
    copies are exact at any bond dimension. Particle-hole: f_{n up} ->
    i(-1)^n f^dag_{n dn}, f_{n dn} -> -i(-1)^n f^dag_{n up} leaves every
    spin, the hopping and the pairing as they are, and at U = 0 and
    eps_n = 0 takes the holes of spin s to the electrons of -s. The spin
    flip, at B = Dz = 0 and on a singlet, takes spin up to down.

    A symmetry is taken only when the record of kondo_chain with a gap
    says that H has it, H is still the recorded one, and the state shows
    it: a definite fermion parity, equal moments <X X^dag> and <X^dag X> of
    the copies, a vanishing odd charge (or spin) with a different weight on
    every site, and <(Sz_tot)^2> = 0 for the flip. Otherwise every
    correlator is run."""
    keys = [(s, kind) for s in (0, 1) for kind in ("e", "h")]
    twins = {k: k for k in keys}
    from . import taskdmrg
    wc = getattr(fc, "wilson_chain", None)
    if (len(operators) != 2 or wc is None
            or getattr(fc, "wilson_params", None) is None
            or not getattr(fc, "Delta_sc", 0.0)
            or any(hasattr(fc, k) for k in ("contacts", "island",
                                            "impurities"))
            or getattr(fc, "conserved_sector", None)
            or fc.itensor_version not in taskdmrg.BACKENDS
            or fc.get_mode(mode=mode) == "ED"):
        return twins
    ph = U == 0.0 and bool(np.max(np.abs(wc[0])) <= 1e-12*fc.band_scale)
    flip = (fc.B_imp == 0.0 and fc.Dz == 0.0
            and getattr(fc, "E_aniso", 0.0) == 0.0)
    if not (ph or flip):
        return twins
    try:
        check_built_hamiltonian(fc, "stm_twins")
    except ValueError:
        return twins
    def vev(op):
        return complex(fc.vev(op, mode=mode))
    m, elastic = {}, 0.0 # the sum rule of every correlator
    for s, X in enumerate(operators):
        Xd = X.get_dagger()
        m[s, "e"], m[s, "h"] = vev(Xd*X).real, vev(X*Xd).real
        elastic += 2.0*abs(vev(X))**2
    total = sum(m.values())
    if not elastic <= SINGLET_TOL*total: # a mixture of the two parities
        return twins
    def equal(pairs):
        return all(abs(m[a] - m[b]) <= SYMMETRY_TOL*total for a, b in pairs)
    # weights with no symmetry of their own, all of order one
    c = [1.0 + (0.6180339887*(j + 1)) % 1.0 for j in range(len(fc.Sz))]
    if ph and equal((((0, "e"), (1, "h")), ((1, "e"), (0, "h")))):
        odd = sum(c[j]*(fc.Nup[j] + fc.Ndn[j] - 1.0)
                  for w in fc.channels for j in w)
        ph = abs(vev(odd)) <= SYMMETRY_TOL
    else:
        ph = False
    if flip and equal((((0, "e"), (1, "e")), ((0, "h"), (1, "h")))):
        odd = sum(cj*sz for cj, sz in zip(c, fc.Sz))
        Sz = sum(fc.Sz[1:], fc.Sz[0])
        flip = (abs(vev(odd)) <= SYMMETRY_TOL
                and abs(vev(Sz*Sz)) <= SINGLET_TOL)
    else:
        flip = False
    if ph:
        twins[1, "h"], twins[1, "e"] = (0, "e"), (0, "h")
    if flip:
        twins[1, "e"], twins[1, "h"] = (0, "e"), (0, "h")
    if ph and flip:
        twins = dict.fromkeys(keys, (0, "e"))
    return twins


def _two_rounds_or_more(expand_rounds):
    """Whether expand_rounds of TASK runs a second round of the expansion,
    which brings back the composite vertex on a product state:
    expand_rounds="auto" (task.expansion_rounds) or an int of 2 or more."""
    from .pyitensor.task import auto_rounds
    return auto_rounds(expand_rounds) or (
        not isinstance(expand_rounds, str) and expand_rounds >= 2)


def get_stm_spectrum(fc, es, delta=None, imp=None, site=None, U=0.0, q=0.0,
                     submode="TASK", mode="DMRG", ground_level=None,
                     **kwargs):
    """dI/dV(eV) at the energies es, with a normal tip at T=0, in units of
    2 pi T0^2 per unit of tip density of states: A(w) of the module
    docstring, each pole broadened into a Lorentzian of half-width delta.

    The electron part A^e(w) and the hole part A^h(-w) are two dynamical
    correlators, (X, X^dag) and (X^dag, X), summed over the tip spin.
    submode and the remaining keywords go to get_dynamical_correlator. The
    ground state of fc is the one the correlator uses: on the free-doublet
    side at B=0 any member of the doublet gives the same spin-summed
    spectrum, since the sum over sigma is a scalar under spin rotation.
    With Dz != 0 the same holds within a degenerate pair +-Sz, since the
    spin-summed correlator conserves Sz and the two members differ in Sz.
    On TASK the correlators that a symmetry of the chain and of its state
    makes equal are run once (stm_twins).
    imp and site are as in tunneling_operators: for S > 1/2 the impurity
    spin is the total spin of the 2S impurity sites. With several Wilson
    chains (spin_chain_on_metal with a list of spins) imp picks the spin
    under the tip and the electron goes to the first site of its own
    chain. On an Anderson level (anderson_spin_chain) the vertex is
    d^dag_s + q f^dag_{0 s}, and dI/dV at q=0 is the spectral function of
    the level summed over spin.

    submode="NRG" (kondo_chain, spin_chain_on_metal and
    anderson_spin_chain at Delta = 0) is the numerical renormalization
    group of nrgmps instead,
    on the mesh of fc: a DMRG head and an NRG tail (head="dmrg", the
    default on one Wilson chain; spins 1/2, one spin S, or one level, in
    the linear order), or the exact start shell of the spins and the first Wilson
    site (head="exact", up to nrgspectral.MAX_START_SPINS spins), with
    the poles broadened on a logarithmic mesh rather than by delta; T > 0
    is allowed there. The exact head also takes a spin S > 1/2 with its
    anisotropy, an Anderson level, and two Wilson chains, one per
    spin on the metal, or two spins on one metal (shared=): it is the only
    head for two chains and with E= or DM=, and the default there, with
    ysrtk.metalnrg.KEEP states kept, and the default on fewer than five
    Wilson sites, where a DMRG head has nothing to hand over. The tip is on fc.tip_spin and the
    first Wilson site, so site must be None, and so must imp unless
    two spins are on the metal. See nrgmps.get_stm_spectrum,
    which also describes the keywords symmetric, su2 and join of the
    DMRG head that this submode passes on, and adaptive broadening, its
    default for nz >= 2. On a chain with a gap submode="NRG" is the exact start shell with the pairing
    (nrgpairing.chain_stm_spectrum, with the keywords nz, b, omega0, T,
    keep, stop_gap, su2, keep_check and return_poles): for spins 1/2 on one
    lead Route A of nrgpairing, the rotated frame at particle-hole symmetry, on the flat
    band the builder recorded, averaged over nz twists, and Route B, the
    physical chain with the labels (Q mod 2, 2Sz), on a lead given by
    hand (wilson=), which records no symmetric band, run once on its own
    sites. A spin S > 1/2, an Anderson level, two leads and two spins on one
    superconductor take Route B on the start shell of ysrtk.metalnrg. With
    one normal and one superconducting lead the spectrum has no gap, and the
    keywords are those of head="exact" on a metal. The
    subgap peaks come as a list or, at T = 0, as Lorentzians
    of half width delta (or delta_sub), with the default of the ED route,
    and the continuum broadened in xi = sqrt(w^2 - Delta^2). Another
    chain with a gap, or a chain whose Hamiltonian is no longer the one
    its builder set, raises and says why (nrgpairing.chain_model).

    ground_level: on ED (None, the default, or True) a degenerate lowest
    level is averaged over with equal weights, the T = 0 limit, which does
    not depend on the basis of the level; ED otherwise hands back one
    arbitrary member, and on a mirror-symmetric junction of 3 spins
    between two superconducting leads (JK = 2) the tip on the left and on
    the right spin then differed by 0.13 of the peak. A level degenerate
    only by spin rotation gives the same curve for every member, so the
    average changes it at roundoff only. A level of one member is set on
    a copy of the chain too, so a state just above it (a doublet 1e-6
    above a singlet near a YSR transition) is not averaged in. False
    takes the ground state of the chain as it is, and so does ED after
    set_gs. On DMRG, True raises (use get_kondo_spectrum's n_gs for a
    manifold there).

    Three keywords of submode="TASK" enlarge its tangent space, which
    misses part of the spectrum for a state with small bonds: a product
    state (J = 0 on the chain), or several spins each on its own metal.
    They do not change the state, and only one of the first two is taken:
    pad_bonds: None (default), an int or "full"; pads every bond with
        zero directions up to that size, "full" up to its structural
        bound, which gives the exact spectrum of a short chain.
    expand_bonds: None (default) or an int k; adds at most k directions
        per bond, taken from the two-site part of B|GS> and of the first
        Krylov step that the tangent space misses.
    expand_rounds: how many times expand_bonds is repeated from the
        expanded state (default 1); a product state needs 2."""
    es = np.asarray(es, dtype=float)
    if submode == "NRG":
        # experimental while its row of the capability table says so; a
        # chain with a gap takes Route A of nrgpairing, a row of its own
        paired = getattr(fc, "Delta_sc", 0.0) != 0.0
        # next to a normal lead the spectrum has no gap: the route of a metal
        gapped = paired and min(np.abs(getattr(fc, "lead_Delta", [1.0]))) > 0
        if paired:
            capabilities.warn_experimental(
                "stm.nrg_pairing",
                what="get_stm_spectrum(submode=\"NRG\") with a gap")
        else:
            capabilities.warn_experimental(
                "stm.nrg", what="get_stm_spectrum(submode=\"NRG\")")
        nchains = len(getattr(fc, "bath_sites", None) or ())
        several = (nchains > 1 or spins_are_sites(fc)
                   or getattr(fc, "DM", None) is not None
                   or not conserves_sz(fc)
                   or getattr(fc, "shared_metal", None) is not None)
        if site is not None or (imp is not None and not several):
            raise ValueError("get_stm_spectrum: submode=\"NRG\" puts the tip "
                             "on fc.tip_spin and the first Wilson site; imp "
                             "and site must be None (imp picks the spin on a "
                             "chain with several spins on the metal)")
        if mode != "DMRG":
            raise ValueError("get_stm_spectrum: submode=\"NRG\" takes no "
                             "mode=; use head=\"exact\" for the exact start "
                             "shell")
        if delta is not None and not gapped:
            raise ValueError("get_stm_spectrum: submode=\"NRG\" broadens on "
                             "a logarithmic mesh, with b=, not delta=")
        if delta is not None: # with a gap: the half width of a subgap line
            if "delta_sub" in kwargs:
                raise ValueError("get_stm_spectrum: give delta or delta_sub, "
                                 "not both: both are the half width of a "
                                 "subgap line")
            kwargs["delta_sub"] = delta
        if ground_level is not None:
            raise ValueError("get_stm_spectrum: submode=\"NRG\" takes the "
                             "density matrix of its own shells, not "
                             "ground_level=")
        if gapped: # Route A or B, from what the builder of fc recorded
            from . import nrgpairing
            return nrgpairing.chain_stm_spectrum(fc, es, U=U, q=q, imp=imp,
                                                 **kwargs)
        if several: # the exact start shell is the only head there
            from .ysrtk import metalnrg
            kwargs.setdefault("head", "exact")
            kwargs.setdefault("keep", metalnrg.KEEP)
            if kwargs["head"] == "dmrg":
                raise ValueError("get_stm_spectrum: submode=\"NRG\" has a DMRG "
                                 "head for spins 1/2 on one Wilson chain only, "
                                 "and this chain has %s; take "
                                 "head=\"exact\", the "
                                 "default here, or submode=\"TASK\""
                                 % ("two spins on one metal" if getattr(
                                     fc, "shared_metal", None) is not None
                                    else "%d, with 2S = %s" % (max(nchains,
                                        1), getattr(fc, "two_spins",
                                                    [int(2*fc.spin)]))))
            kwargs["imp"] = imp
        elif (len(fc.channels[0]) < 5 and kwargs.get("k0") is None
              and "m" not in kwargs):
            # too short to hand over 4 sites before its end, the default m
            kwargs.setdefault("head", "exact")
        from . import nrgmps
        return nrgmps.get_stm_spectrum(fc, es, U=U, q=q, **kwargs)
    from .pyitensor.task import auto_rounds
    paired = refuse_dmrg_on_paired_leads(fc, mode=mode, expanded=(
        submode == "TASK" and (
            auto_rounds(kwargs.get("expand_rounds", 1))
            if kwargs.get("expand_bonds") is not None
            else one_superconductor(fc) and not kwargs.get("pad_bonds"))))
    ed = fc.get_mode(mode=mode) == "ED"
    if ground_level not in (None, True, False):
        raise ValueError("ground_level must be None, True or False, got %r"
                         % (ground_level,))
    if ground_level and not ed:
        raise ValueError("get_stm_spectrum: ground_level=True averages the "
                         "lowest level on ED only; this call runs DMRG")
    # the mark of a set_gs() state lives on the ED object, and restart()
    # and set_hamiltonian() retire that object by has_ED_obj only, so the
    # mark is read only from a current one (2026-12-10 hole hunt)
    injected = (getattr(fc, "has_ED_obj", False)
                and getattr(getattr(fc, "ED_obj", None), "_injected_state", False))
    if ed and ground_level is not False and not injected:
        members = _ed_ground_level(fc)
        # the T = 0 average over the level, also for a level of one
        # member: the ED routes read an unset ground state as every state
        # within their absolute dex = 1e-5, which near a YSR transition
        # took the doublet into a singlet ground state with equal weight
        # (0.33 of the peak off, 2026-12-13 hole hunt)
        if members:
            c, out = copy.deepcopy(fc), 0.0
            for wf in members:
                c.set_gs(wf)
                out = out + get_stm_spectrum(c, es, delta=delta, imp=imp,
                        site=site, U=U, q=q, submode=submode, mode=mode,
                        ground_level=False, **kwargs)[1]
            return es, out/len(members)
    for k in ("return_poles", "variance"):
        if k in kwargs:
            raise ValueError("get_stm_spectrum returns the curve only, so "
                             "%s= is not taken; zaverage.stm_poles gives the "
                             "poles of the same vertices" % k)
    if delta is None:
        delta = 0.02*(np.max(es) - np.min(es))
    Jc = getattr(fc, "J_chain", None) # a number, or one per spin (surrogate)
    # the Wilson chains of _chain_on_metal (not the surrogate BCS baths,
    # which pairing and t_b do not leave with a charge of their own)
    nbath = len(getattr(fc, "contacts", None) or ())
    on_task = (submode == "TASK" and mode != "ED"
               and getattr(fc, "mode", None) != "ED"
               and kwargs.get("pad_bonds") != "full")
    plain = kwargs.get("expand_bonds") is None
    # with several Kondo baths the poles come back with their missing
    # weight, and a TASK space that lost a tenth of the sum rule raises
    check = on_task and bath_task_guard(fc, imp, plain, "get_stm_spectrum")
    check = check or paired
    # with neither pad_bonds nor expand_bonds TASK enlarges its space itself,
    # and warns when the weight is still missing
    if (on_task and nbath <= 1
            and not (plain and kwargs.get("pad_bonds") is None)
            and Jc is not None and np.all(np.asarray(Jc) == 0)
            and not (kwargs.get("expand_bonds") is not None
                     and _two_rounds_or_more(kwargs.get("expand_rounds", 1)))):
        import warnings
        warnings.warn("get_stm_spectrum: J = 0 on the chain, so the ground "
            "state is a product of the impurity and the bath, and the "
            "one-site tangent space of TASK misses the part of X|GS> that "
            "flips the impurity spin and adds an electron to the bath at "
            "once: the spectrum is incomplete, down to zero. Pass "
            "expand_bonds=4 with expand_rounds=2, or pad_bonds=\"full\" or "
            "mode=\"ED\" on a short chain, or use the BdG density of states "
            "of zaverage.bdg_chain_dos, for J = 0",
            RuntimeWarning)
    # the checked poles only: the pole check of every correlator reads them
    extra = dict(return_poles=True, variance="relevant") if check else {}
    out, lost, rule, elastic = np.zeros(len(es)), 0.0, 0.0, 0.0
    from . import taskdmrg
    loose, rounds = [], []
    ops = tunneling_operators(fc, imp=imp, site=site, U=U, q=q)
    # the correlators that are copies of one another by a symmetry of H and
    # of the state run once; every other call runs the four
    twins = {}
    if on_task and q == 0.0 and all(
            k == "nkry" or (k in ("pad_bonds", "expand_bonds") and v is None)
            for k, v in kwargs.items()):
        twins = stm_twins(fc, ops, U=U, mode=mode)
    # a run that serves the electrons and the holes is read on both grids
    mixed = any(a[1] != b[1] for a, b in twins.items())
    done = {}
    for s, X in enumerate(ops):
        Xd = X.get_dagger() # the operator that removes the electron
        for kind, name, x in (("e", (Xd, X), es), ("h", (X, Xd), -es[::-1])):
            key = twins.get((s, kind), (s, kind))
            grid = np.concatenate([es, -es[::-1]]) if mixed else x
            if key not in done:
                # the TASK pole check of the four correlators warns once,
                # below, with the hole poles at their bias -omega, and so
                # do the rounds of expand_rounds="auto"
                block = taskdmrg.collect_loose_poles()
                with block as found:
                    r = fc.get_dynamical_correlator(mode=mode,
                                submode=submode, name=name, es=grid,
                                delta=delta, **kwargs, **extra)
                rounds += block.rounds
                done[key] = (r, found)
            r, found = done[key]
            sign = 1.0 if x is es else -1.0
            c = np.real(r[1])
            if mixed: # this grid, and the lines at their height on it
                c = c[:len(es)] if x is es else c[len(es):]
                def tail(w, g): # of the Lorentzian at w, highest on g
                    return 1.0/(delta**2 + np.min(np.abs(g - w))**2)
                found = [dict(d, height=d["height"]*tail(d["omega"], x)
                              /tail(d["omega"], grid)) for d in found]
            loose += [dict(d, omega=sign*d["omega"]) for d in found]
            out = out + (c if x is es else c[::-1])
            if check:
                info = r[2]
                m = abs(info["missing_weight"])
                lost += m
                elastic += abs(info["elastic"])
                rule += abs(info["missing_weight"] + info["elastic"]
                            + complex(np.sum(info["weight"])))
    if check:
        check_missing_weight(lost, rule, "get_stm_spectrum")
    if paired:
        from .ysrtk.paritystate import is_mixture
        if is_mixture(elastic, rule):
            import warnings
            warnings.warn("get_stm_spectrum: %.2g of the sum rule of the tip "
                "is elastic, so the DMRG ground state mixes two states of "
                "opposite fermion parity that lie close in energy, and the "
                "subgap lines are those of the mixture; raise fc.nsweeps, or "
                "take submode=\"NRG\"" % (elastic/rule), RuntimeWarning,
                stacklevel=2)
    # a line counts against the summed curve, not against its own
    # correlator, where a weak channel would make it look large
    top = float(np.max(np.abs(out))) if len(out) else 0.0
    loose = [dict(d, share=d["height"]/top) for d in loose
             if top > 0.0 and d["height"] > taskdmrg.POLE_SHARE*top]
    taskdmrg.warn_unconverged_rounds(taskdmrg.worst_rounds(rounds),
                                     "get_stm_spectrum",maxm=fc.maxm)
    taskdmrg.warn_loose_poles(loose, "get_stm_spectrum", cure=(
        taskdmrg.LOOSE_POLE_CURE_ROUNDS
        if auto_rounds(kwargs.get("expand_rounds", 1)) else None))
    return es, out


GROUND_LEVEL_TOL = 1e-9 # relative width of the lowest ED level


@capabilities.experimental("stm.nrg_spin")
def get_spin_spectrum(fc, es, spins=None, T=0.0, charge=False, **kwargs):
    """The spectral function of the spins of a chain on a metal, and the
    cross spectra of every two of them, by the exact NRG, at the energies
    es: for every chain of kondo_chain, spin_chain_on_metal and
    anderson_spin_chain with one or two Wilson chains, also with spins above
    1/2, two metals, or two spins on one metal (shared=). The spin of an
    Anderson level is that of its electrons. chi''_ij(w)/pi is the
    commutator spectrum and kind="S" the correlation function, both those of
    nrgspectral.spin_correlations, which has this model for spins on one
    metal.

    spins picks the labels of the spins, 0..ns-1 (default all), and
    charge=True gives the charge pseudospin of the Anderson levels instead,
    (n-1)/2 and c^dag_up c^dag_dn (nrgspectral.impurity_charge_spectrum).
    The other keywords are nz (8 twists of the mesh of fc), b (0.3) and
    omega0 (the broadening), keep (metalnrg.KEEP states), n_tail (the sites
    of a Wilson chain) and kind ("chi" or "S").

    Returns (es, curves, info): curves {(i, j): {"zz", "pm", "mp",
    "total"}} for i <= j, and info with static ({(i, j): {component: the
    static susceptibility}}), curie, elastic, comb, half_rules and reached
    as in nrgspectral.spin_correlations, and keep_change, the change of the
    curves of one mesh at keep/2 (when states were cut), warned above
    metalnrg.KEEP_TOL. With a DM vector the spectra of two different spins
    are complex, those of S_i^dagger and S_j in the axes of fc. On superconducting leads, with one size of the gap, the
    spectrum is that of
    nrgpairing.gapped_spin_spectrum at T = 0: info["subgap"] holds the
    lines between bound states, drawn with the half width delta_sub when it
    is given, and info["edges"] where each continuum begins, and with charge
    info["means"] the mean of c^dag_up c^dag_dn. At T > 0, where the gaps may
    differ, a curve with a gap has the broadening of a metal, b of the
    energy, which smears the edges and the lines; static, curie and elastic
    do not depend on it."""
    from .ysrtk import metalnrg
    return metalnrg.spin_spectra(fc, es, spins=spins, T=T, charge=charge,
                                 **kwargs)


@capabilities.experimental("stm.nrg_pairing")
def get_anomalous_spectrum(fc, es, imp=None, U=0.0, q=0.0, **kwargs):
    """The anomalous spectrum of the tip vertices V_s of
    get_stm_spectrum(submode="NRG") on a chain whose leads are all
    superconducting, at the energies es: at T = 0

        F(w) = sum_n [<0|V_dn|n><n|V_up|0> delta(w - E_n + E_0)
                      + <0|V_up|n><n|V_dn|0> delta(w + E_n - E_0)]
               - (up <-> dn),

    with V_s the vertex that adds an electron of spin s. It is
    the part of the tunneling of a pair that goes through the impurity, next
    to dI/dV, which is the normal one summed over the spins. It is real and
    has both signs. On a spin 1/2 that is free (JK = 0) F is
    (Delta/w) (U^2 - 3/4)/(U^2 + 3/4) dI/dV, up to the sign of the gauge. The
    curve on es holds the continuum, and the subgap lines as Lorentzians of
    half width delta_sub, as in get_stm_spectrum, and the
    keywords are those of nrgpairing.chain_stm_spectrum (nz, b, omega0, T,
    keep, stop_gap, keep_check, delta_sub).

    Returns (es, F, info): info["subgap"] holds the energies and signed
    weights of the lines of every mesh, and info["runs"] the records of the
    two spectra whose difference is 4F."""
    from . import nrgpairing
    return nrgpairing.anomalous_spectrum(fc, es, imp=imp, U=U, q=q, **kwargs)


@capabilities.experimental("stm.nrg_cluster")
def get_impurity_thermodynamics(fc, T, **kwargs):
    """The entropy, the spin susceptibility and the specific heat that the
    spins of a chain on a metal add to it, at the temperatures T, by the
    exact NRG: for every chain of kondo_chain, spin_chain_on_metal and
    anderson_spin_chain with one or two Wilson chains, normal or
    superconducting, in a field and with an anisotropy.

    Returns a dict with T, S_imp, Tchi_imp (the variance of the total S^z,
    T chi/(g mu_B)^2, nan with a transverse anisotropy E) and C_imp, each the value of the whole system minus
    that of the metal alone, averaged over nz twists of the mesh of fc (4)
    and over the even and odd shells. The levels of the isolated impurity
    enter at T itself, and what the metal adds is interpolated in ln T
    between the shells. S_imp_z, Tchi_imp_z and C_imp_z hold the curve of
    each twist: one mesh oscillates in ln T (0.10 in C_imp of a resonant
    level at Lambda = 4), and the average over two or more removes most of
    it (0.01). mesh_error holds, for S_imp, Tchi_imp and
    C_imp, the estimated error of the finite chains and of the states cut
    (read its largest value over a range of T, since at one T it can pass
    through zero), and cut_entropy and cut_heat what the states cut hold.
    results has the rows of every shell. keep is the number of states kept
    (metalnrg.KEEP), and beta_bar sets the shell omega_N = beta_bar T that
    carries T (by default metalnrg.beta_bars: 1.5, and up to 2.1 at Lambda = 2
    where the states cut matter). At high T (above about 0.3 D for a wide
    level at Lambda = 2) the curve is that of short chains with every state
    kept, with no upper limit in T. A large impurity (two spins 1 with a
    metal each) leaves room for one or two sites per metal: the error is then
    large below about D, up to 2.4 times mesh_error, and the call warns. An
    impurity of more than 1024 states on one metal, or 64 on two (256 and 16
    with an E or a gap), has no such chain, and T above 0.35 D is refused.
    It warns above
    metalnrg.MESH_TOL, nrgthermo.CUT_ENTROPY_TOL and CUT_HEAT_TOL."""
    from .ysrtk import metalnrg
    return metalnrg.thermodynamics(fc, T, **kwargs)


def _ed_ground_level(fc):
    """The ED states of the lowest level of fc, the ones within
    GROUND_LEVEL_TOL max(1, |E0|) of E0, asking for more states until the
    level is closed."""
    from .excited import space_dimension
    dim = space_dimension(fc, mode="ED") # the ED readers refuse more
    n = 4
    while True:
        n = min(n, dim)
        es, ws = fc.get_excited_states(mode="ED", n=n)
        es = np.real(np.asarray(es))
        tie = GROUND_LEVEL_TOL*max(1.0, abs(es[0]))
        k = int(np.sum(es <= es[0] + tie))
        if k < len(es) or n == dim:
            return list(ws[:k])
        n *= 2


def bath_task_guard(fc, imp, plain, where):
    """The checks of a TASK solve of the tip vertices on a chain of
    _chain_on_metal with several Wilson chains, made before any solve by
    get_stm_spectrum and zaverage.stm_poles alike. Plain TASK (plain, no
    expand_bonds) on several Kondo baths raises unless the tip spin is
    the first of site= in order="linear", and warns there; on several
    Anderson levels it warns. Returns True on several Kondo baths, where
    the caller reads the missing weight of every vertex and passes it to
    check_missing_weight."""
    import warnings
    nbath = len(getattr(fc, "contacts", None) or ())
    kondo_baths = nbath > 1 and not getattr(fc, "anderson", None)
    if kondo_baths and plain and getattr(fc, "shared_metal", None):
        raise ValueError("%s: plain TASK was not measured on two spins on "
            "one metal (shared=), whose tip vertex holds the first sites of "
            "both channel chains; pass expand_bonds=8, expand_rounds=3 (the "
            "missing weight is checked), or submode=\"CVM\" with "
            "fc.cvm_solver=\"variational\", or mode=\"ED\" on a short "
            "chain" % where)
    if kondo_baths and plain:
        p = _tip_position(fc, imp)
        if not (getattr(fc, "order", None) == "linear"
                and p == fc.impurities[0]):
            raise ValueError("%s: plain TASK on a chain with "
                "%d Wilson chains misses most of the spectrum unless the "
                "tip spin is the first of site= in order=\"linear\": each "
                "chain keeps its own charge, and the one-site tangent space "
                "of any other layout cannot hold X^dag|GS> (62%% to 95%% of "
                "its weight missing with 15 and 21 Wilson sites in sides, "
                "and 3e-2 to 1e-1 of the peak against ED on short chains "
                "for the other tips). Build the chain again with "
                "site=[tip, others...] and order=\"linear\" (reorder a "
                "per-spin JK, D, Lambda and Delta with it), or pass "
                "expand_bonds=8, expand_rounds=3 and check the result "
                "against a stronger expansion or submode=\"CVM\" with "
                "fc.cvm_solver=\"variational\"" % (where, nbath))
        warnings.warn("%s: TASK with the tip spin first in "
            "order=\"linear\" was measured on two chains of up to 15 "
            "Wilson sites (nothing of X^dag|GS> missing, 1.7e-4 of the peak "
            "against ED on 3 sites); check it against a stronger expansion "
            "or submode=\"CVM\" with fc.cvm_solver=\"variational\". With "
            "three chains or more the linear order also costs about 1e-2 "
            "in the energy at maxm 128 (docs/new_methods/chains_on_metal)"
            % where, RuntimeWarning, stacklevel=3)
    elif nbath > 1 and plain: # Anderson levels: not measured
        warnings.warn("%s: this chain has %d Wilson chains, "
            "one per level on the metal; on several Kondo baths the "
            "one-site tangent space of TASK misses part of X^dag|GS>, and "
            "levels were not measured. Pass expand_bonds=8, "
            "expand_rounds=3 and check the result against a stronger "
            "expansion or against submode=\"CVM\" with "
            "fc.cvm_solver=\"variational\"" % (where, nbath),
            RuntimeWarning, stacklevel=3)
    return kondo_baths


def check_missing_weight(lost, rule, where):
    """Raise when the TASK space of the tip vertices on several Kondo
    baths misses more than MISSING_RAISE of their sum rule; lost is the
    summed |missing_weight| and rule the summed |missing + elastic +
    sum of weights| of every vertex."""
    if lost > MISSING_RAISE*rule:
        raise ValueError("%s: the TASK space misses %.3g of "
                         "the sum rule %.3g of the tip vertices on this "
                         "chain with several Wilson chains, above %g of it; "
                         "raise expand_bonds or fc.maxm, or use the linear "
                         "order with the tip spin first"
                         % (where, lost, rule, MISSING_RAISE))


def bcs_dos(e, Delta, gamma=0.0):
    """Dynes density of states Re[(e+i gamma)/sqrt((e+i gamma)^2-Delta^2)],
    normalized to 1 far from the gap. At gamma=0 it is the BCS density
    |e|/sqrt(e^2-Delta^2) for |e| > |Delta| and exactly zero inside the
    gap; the edge |e| = |Delta| itself, an integrable singularity, is given
    zero too."""
    if gamma == 0.0:
        e = np.asarray(e, dtype=float)
        a = np.abs(e)
        g = abs(float(Delta))
        if g == 0.0:
            return np.ones(np.shape(e))[()]
        out = np.zeros(np.shape(e))
        o = a > g
        out[o] = a[o]/np.sqrt((a[o] - g)*(a[o] + g))
        return out[()] if out.ndim == 0 else out
    w = np.asarray(e, dtype=complex) + 1j*gamma
    r = w/np.sqrt(w*w - Delta*Delta)
    return np.abs(np.real(r))


TIP_SUBCELLS = 16 # cells of tip_convolution per step of the grid of A


def _tip_primitives(u, Delta, gamma):
    """F and P, F' = rho_tip = bcs_dos(u, Delta, gamma) and P' = F, with
    F(0) = 0, for u >= 0 and Delta > 0: with z = u + i|gamma| and
    R = sqrt(z^2 - Delta^2),

        F = Re R,  P = Re[z R - Delta^2 ln((z + R)/Delta)]/2,

    also at gamma = 0, where F and P are zero inside the gap."""
    z = np.asarray(u, dtype=float) + 1j*abs(float(gamma))
    R = np.sqrt(z - Delta)*np.sqrt(z + Delta)
    return R.real, 0.5*(z*R - Delta**2*np.log((z + R)/Delta)).real


def _tip_weights(a, b, Delta, gamma):
    """The weights of A(a) and A(b) in the integral of rho_tip A over the
    cell [a, b], A linear on it: the two exact moments of rho_tip."""
    Fa, Pa = _tip_primitives(a, Delta, gamma)
    Fb, Pb = _tip_primitives(b, Delta, gamma)
    mean = (Pb - Pa)/(b - a)
    return mean - Fa, Fb - mean


def tip_convolution(es, A, Delta_tip, gamma=0.0, Vs=None):
    """dI/dV(V) for a superconducting tip with gap Delta_tip, from the
    sample spectrum A(w) on the uniform grid es, at T=0:

        I(V) = integral dw rho_tip(w - eV) A(w) [theta(eV - w) - theta(-w)],

    and dI/dV = [I(V + dw/2) - I(V - dw/2)]/dw, the mean of the derivative
    over one step dw of the grid, since on a metallic sample dI/dV itself
    diverges at the gap of the tip. Vs (default es inside the grid by
    Delta_tip) are the biases, at any place on the grid. With Delta_tip = 0
    this gives back A(eV). The grid must reach past max|V| for the integral
    to be complete; A outside es is taken as zero.

    The edge of rho_tip diverges as an inverse square root, so a sum over
    the grid is wrong by the place of the edge between two points. The
    integral is a product integration: A by a cubic spline through the
    grid (by a straight line where the spline undershoots below zero, next
    to a hard gap), linear on cells of dw/TIP_SUBCELLS, times the exact integral of
    rho_tip on each cell (_tip_primitives), with or without gamma. What is
    left is the interpolation of A, so es must resolve the lines of the
    sample: dw at most half of their half width delta."""
    es = np.asarray(es, dtype=float)
    A = np.asarray(A, dtype=float)
    gap = abs(float(Delta_tip))
    dw = es[1] - es[0]
    if not np.allclose(np.diff(es), dw):
        raise ValueError("tip_convolution needs a uniform grid es")
    if Vs is None:
        Vs = es[np.abs(es) < np.max(np.abs(es)) - gap]
    Vs = np.asarray(Vs, dtype=float)
    from scipy.interpolate import CubicSpline
    cubic = CubicSpline(es, A)

    def spline(x):
        y, line = cubic(x), np.interp(x, es, A)
        return np.where((y < 0.0) & (line >= 0.0), line, y)
    if gap == 0.0: # rho_tip = 1
        return Vs, np.where((Vs >= es[0]) & (Vs <= es[-1]), spline(Vs), 0.0)
    # A on the fine grid x0 + s j, zero outside es, over [-vmax, vmax]
    s = dw/TIP_SUBCELLS
    vmax = float(np.max(np.abs(Vs), initial=0.0)) + 0.5*dw
    lo = max(0, int(np.ceil((es[0] + vmax)/s))) + 2
    hi = max(0, int(np.ceil((vmax - es[-1])/s))) + 2
    x0 = es[0] - lo*s
    fine = es[0] + s*np.arange(TIP_SUBCELLS*(len(es) - 1) + 1)
    fine = np.concatenate([np.zeros(lo), spline(fine), np.zeros(hi)])
    # I(V) = sgn(V) int_0^|V| du rho_tip(u) A(V - sgn(V) u): the nodes u_k
    # are common to all biases, and the last cell, up to |V|, is shorter
    u = s*np.arange(int(np.ceil(vmax/s)) + 2)
    left, right = _tip_weights(u[:-1], u[1:], gap, gamma)

    def at(x, n, sign):
        """A at the n+1 points x, x - sign, ... of the fine grid."""
        j = int(np.floor(x))
        f = x - j
        if sign > 0:
            return ((1.0 - f)*fine[j-n:j+1] + f*fine[j-n+1:j+2])[::-1]
        return (1.0 - f)*fine[j:j+n+1] + f*fine[j+1:j+n+2]
    A0 = at(-x0/s, 0, 1)[0] # the end of every integral, w = 0

    def current(V):
        v, sign = abs(V), 1 if V > 0.0 else -1
        n = int(v/s) # whole cells
        a = at((V - x0)/s, n, sign)
        total = np.dot(left[:n], a[:n]) + np.dot(right[:n], a[1:])
        if v > u[n]:
            wl, wr = _tip_weights(u[n], v, gap, gamma)
            total = total + wl*a[n] + wr*A0
        return sign*total
    I1 = np.array([current(V + 0.5*dw) for V in Vs])
    I0 = np.array([current(V - 0.5*dw) for V in Vs])
    return Vs, (I1 - I0)/dw
