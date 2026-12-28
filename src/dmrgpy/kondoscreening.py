"""Screening of an impurity spin by the bath, from the ground state alone
(the NRG-MPS diagnostics of Stocker and Zilberberg, arXiv:2501.10746).

With P^sigma = n_sigma (1 - n_-sigma) the projector on the singly occupied
impurity with spin sigma, the paper defines

    M_imp = sum_sigma <P^s Sz_imp P^s>/<s|Sz|s>
    M_n   = sum_sigma <P^s Sz_n P^s>/<s|Sz|s>,   M_env = sum_n M_n

Since P^s commutes with Sz_n and P^up - P^dn = 2 Sz_imp, these are spin
correlators: M_imp = 4<Sz_imp^2>, the probability of single occupancy, and
M_n = 4<Sz_imp Sz_n>. A screened moment has M_imp close to 1 and
M_env = -M_imp. Note that M_env = -M_imp holds exactly in any ground state
with total Sz = 0, so in zero field the information is in M_imp, in how
M_n spreads over the chain and in how both respond to a field. In a field
M_n is not a connected correlator: it contains <Sz_imp><Sz_n>, so once the
field polarizes the bath (anderson_chain shifts the bath bands as well)
M_env turns positive instead of going to zero.

The Schmidt coefficients of the ground state projected on a singly
occupied impurity are the square roots of the eigenvalues of the normalized
single-occupancy block of the impurity density matrix. For one level it is
2x2, rho_ss' = <c^dag_s' c_s> with diagonal <P^s>: two equal values
1/sqrt(2) for a Kondo singlet, one value 1 for a polarized moment. For L
levels it is 2L x 2L, over the states with exactly one electron on the
impurity, rho_ab = <c^dag_b c_a prod_{c != a,b} (1 - n_c)>, and an SU(2L)
Kondo singlet gives 2L equal values 1/sqrt(2L).

For several levels, M_imp and M_n are given per level l, with Sz_l in
place of Sz_imp, and M_env per level and per channel when the bath is
given as a list of channels.

On a chain written in a Gaussian basis (Fermionic_Chain.set_gaussian_basis,
anderson_chain(basis="gaussian")), the impurity must be a fixed orbital of
the basis, and Sz_n of the original bath orbitals goes through the
rotation, so every number is the one of the site basis.

On a Mixed_Spin_Fermion_Chain the impurity can be a local moment, a spin
site of any S. M_imp = 4<Sz_imp^2> and M_n = 4<Sz_imp Sz_n> are the same
correlators (M_imp = 1 for a spin 1/2, and 4 S(S+1)/3 for a free spin S),
and with no charge to project out the Schmidt coefficients are those of the
state itself, from the reduced density matrix of the spin: 2S+1 equal values
for a fully screened spin, one value 1 for a polarized one.

All of them are expectation values, so they work on every backend and
with mode="ED" for a cross-check. On DMRG, a bond dimension that is too
small gives a state that breaks spin symmetry; in zero field this shows up
as M_env != -M_imp and as unequal Schmidt coefficients, the same signature
as an unscreened moment, so check both against a larger maxm.

When H moves no charge on or off the impurity orbitals (the spin sites of
kondo_chain(S="1"), a decoupled level) and the state holds a number of
electrons there other than one, the single-occupancy block is exactly zero,
and its trace is rounding noise of either sign (1e-32 on ED, 1e-16 on
DMRG). The Schmidt coefficients and rho are then returned as zeros, with a
warning. The charge is read from the terms of H (_impurity_charge_frozen),
not from the size of the trace: a level coupled by tD=1e-9 has a genuine
single occupancy of 1e-19.
"""

import warnings

import numpy as np


# the state holds one number of electrons on the impurity when the variance
# of that number, an integer, is below this
CHARGE_VARIANCE_TOL = 1e-8


def original_orbitals(self, imps, name):
    """None on a chain in the site basis. On a chain in a Gaussian basis
    (Fermionic_Chain.set_gaussian_basis), the map basis.rotate that writes
    an operator of the original orbitals in the chain's modes, after a
    check that every impurity orbital in imps is a fixed orbital of the
    basis, so that an operator on the impurity is measured as it is.
    kondo_screening and kondo_cloud go through it, since fc.channels lists
    original orbitals, and on the rotated chain the same indices are other
    modes."""
    basis = getattr(self, "gaussian_basis", None)
    if basis is None:
        return None
    if any(i not in basis.fixed for i in imps):
        raise ValueError("%s: the impurity orbitals %s must be fixed "
                         "orbitals of the chain's Gaussian basis (%s)"
                         % (name, list(imps), basis.fixed))
    return basis.rotate


def local_moments(self, imps, name):
    """Whether the impurity sites imps are the spin locations of a
    Mixed_Spin_Fermion_Chain. False for orbitals; spins and orbitals
    together raise."""
    kind = getattr(self, "kind", None)
    spins = [kind is not None and kind[i] == "spin" for i in imps]
    if any(spins) and not all(spins):
        raise ValueError("%s: the impurity %s holds spin sites and orbitals; "
                         "give one kind only" % (name, list(imps)))
    return all(spins)


def default_impurity(self):
    """The impurity sites that the builder of the chain stored, else the
    spin locations of a Mixed_Spin_Fermion_Chain, else orbital 0"""
    imps = getattr(self, "impurity", None)
    if imps is None:
        kind = getattr(self, "kind", None) or []
        imps = [i for i in range(len(kind)) if kind[i] == "spin"] or [0]
    return imps


def thermal_kwargs(T, name):
    """The keywords of vev() at the temperature T: none at T = 0"""
    if not T >= 0.0:
        raise ValueError("%s: T must be zero or positive, got T=%r"
                         % (name, T))
    return dict(T=float(T)) if T > 0.0 else {}


def _moment_screening(self, imps, sites, mode, hot):
    """M_imp, M_n and rho of each of the local moments imps of a mixed
    chain, rho in the order Sz = S, ..., -S"""
    from .correlator import sweep_vevs
    ops = [self.Sz[i]*self.Sz[j] for i in imps for j in [i] + sites]
    m = None if hot else sweep_vevs(self, ops, mode=mode)
    if m is None:
        m = [self.vev(op, mode=mode, **hot) for op in ops]
    m = 4.0*np.real(m).reshape(len(imps), len(sites) + 1)
    rhos = [self.get_rdm(i=self.phys_index[i], mode=mode, **hot)
            for i in imps]
    return list(m[:, 0]), list(m[:, 1:]), rhos


def _schmidt(rho):
    """The square roots of the eigenvalues of rho, descending"""
    lam = np.linalg.eigvalsh(0.5*(rho + rho.conj().T))[::-1]
    return np.sqrt(np.clip(lam, 0.0, None))


def kondo_screening(self, imp=None, bath=None, mode="DMRG", T=0.0):
    """Return a dict with M_imp, M_env, M_n, schmidt (descending) and rho
    (the normalized single-occupancy block, modes ordered level by level,
    up then down).

    imp is an impurity orbital or a list of them (one per level), bath a
    list of bath orbitals or a list of channels, each a list of orbitals.
    Both default to the layout anderson_chain stores (fc.impurity and
    fc.channels), and otherwise to orbital 0 and all the other orbitals.
    For a single orbital M_imp and M_env are numbers and M_n an array over
    the bath; for a list, M_imp[l], M_n[l] and M_env[l] (M_env[l][k] per
    channel k when bath is a list of channels).

    On a Mixed_Spin_Fermion_Chain imp can be a spin location or a list of
    them (by default every one of them), and the bath every other location.
    rho is then the density matrix of the spin, and for a list schmidt[l]
    and rho[l] are those of each spin.

    At a temperature T > 0 every number is the thermal average, and schmidt
    holds the square roots of the eigenvalues of rho, which are no longer
    the Schmidt coefficients of one state. M_env + M_imp is then
    4<Sz_imp Sz_tot>, not 0 in zero field: the moment left unscreened."""
    hot = thermal_kwargs(T, "get_kondo_screening")
    if imp is None:
        imp = default_impurity(self)
        imp = imp[0] if len(imp) == 1 else imp
    single = np.ndim(imp) == 0
    # -1 is the last orbital, which the default bath has to leave out
    imps = [range(len(self.Nup))[i] for i in np.atleast_1d(imp)]
    if bath is None:
        bath = getattr(self, "channels",
                       [[i for i in range(len(self.Nup)) if i not in imps]])
        bath = bath[0] if len(bath) == 1 else bath
    channels = bath if np.ndim(bath[0]) > 0 else None
    sites = [i for c in bath for i in c] if channels is not None else list(bath)
    moments = local_moments(self, imps, "get_kondo_screening")
    vev = lambda op: self.vev(op, mode=mode, **hot)
    rotate = original_orbitals(self, imps, "get_kondo_screening")
    # In the site basis P^up - P^dn = 2 Sz_imp gives M_n = 4<Sz_imp Sz_n>,
    # terms on two sites, so one sweep of the state gives every M_n. None
    # where the sweep does not serve (ED, v2, julia_live)
    swept = None
    if rotate is None and not moments and not hot:
        from .correlator import sweep_vevs
        swept = sweep_vevs(self, [self.Sz[i]*self.Sz[j] for i in imps
                                  for j in sites], mode=mode)
    if swept is None:
        szs = [self.Sz[j] if rotate is None else rotate(self.Sz[j])
               for j in sites]
    else:
        swept = 4.0*np.real(swept).reshape(len(imps), len(sites))
    mimp, mn = [], []
    if moments:
        mimp, mn, rho = _moment_screening(self, imps, sites, mode, hot)
    for l, i in enumerate([] if moments else imps):
        pup = self.Nup[i] - self.Nup[i]*self.Ndn[i] # P^up
        pdn = self.Ndn[i] - self.Nup[i]*self.Ndn[i] # P^dn
        mimp.append(np.real(vev(pup) + vev(pdn)))
        mn.append(swept[l] if swept is not None else
                  np.array([2.0*np.real(vev((pup - pdn)*sz)) for sz in szs]))
    if channels is None:
        menv = [np.sum(m) for m in mn]
    else:
        cut = np.cumsum([0] + [len(c) for c in channels])
        menv = [np.array([np.sum(m[cut[k]:cut[k+1]])
                for k in range(len(channels))]) for m in mn]
    if moments:
        schmidt = [_schmidt(r) for r in rho]
        if single:
            mimp, menv, mn = mimp[0], menv[0], mn[0]
            schmidt, rho = schmidt[0], rho[0]
        return {"M_imp": mimp, "M_env": menv, "M_n": mn,
                "schmidt": schmidt, "rho": rho}
    rho = single_occupancy_block(self, imps, mode=mode, T=T)
    w = np.real(np.trace(rho))
    n = _impurity_charge_frozen(self, imps, mode, hot)
    if n is not None: # exactly no single occupancy, w is rounding noise
        warnings.warn("get_kondo_screening: H moves no charge on or off the "
            "impurity orbitals %s and the state holds %d electrons there, so "
            "it has no single occupancy; schmidt and rho are zero"
            % (imps, n), RuntimeWarning, stacklevel=3)
        rho = np.zeros_like(rho)
        schmidt = np.zeros(len(rho))
    elif w > 0.0:
        rho = rho/w
        schmidt = _schmidt(rho)
    else: # no single occupancy, nothing to decompose
        schmidt = np.zeros(len(rho))
    if single:
        mimp, menv, mn = mimp[0], menv[0], mn[0]
    return {"M_imp": mimp, "M_env": menv, "M_n": mn,
            "schmidt": schmidt, "rho": rho}


def _impurity_charge_frozen(self, imps, mode, hot={}):
    """The number of electrons on the impurity orbitals imps when H
    conserves it and the state holds a single value other than one, else
    None. H conserves it when no term of H changes the charge Nf of the
    sites of those orbitals, read factor by factor with the charge tables
    of the site types (multioperatortk/charge.py); a term whose charge is
    not defined there, or an H that is not a MultiOperator, counts as not
    conserving, and the block is then read as it is."""
    from .multioperator import MultiOperator
    H = getattr(self, "hamiltonian", None)
    if not isinstance(H, MultiOperator):
        return None
    from .multioperatortk import charge
    from .pyitensor.sector import combine_terms, expand_xy_terms, op_charge
    if "Nf" not in charge.offered_qn_names(self):
        return None
    nimp = sum((self.Nup[i] + self.Ndn[i] for i in imps[1:]),
               self.Nup[imps[0]] + self.Ndn[imps[0]])
    on = {site for _, factors in nimp.to_terms() for _, site in factors}
    sites = charge.chain_sites(self)
    for _, factors in combine_terms(expand_xy_terms(sites, H.to_terms())):
        q = 0
        for name, site in factors:
            if site in on:
                c = op_charge(sites, name, site, ("Nf",))
                if c is None:
                    return None
                q += c[0]
        if q != 0:
            return None
    n1 = np.real(self.vev(nimp, mode=mode, **hot))
    n2 = np.real(self.vev(nimp*nimp, mode=mode, **hot))
    n = int(np.rint(n1))
    if n2 - n1**2 > CHARGE_VARIANCE_TOL or n == 1:
        return None # one electron, or a state that mixes the charges
    return n


def single_occupancy_block(self, imps, mode="DMRG", T=0.0):
    """<a|rho_imp|b> on the states with one electron on the impurity
    orbitals imps, modes ordered level by level, up then down. In a
    conserved sector an entry that changes a conserved charge (c^dag_dn
    c_up in an Sz sector) is an exact zero, read by correlator.sector_vevs
    without a measurement; outside a sector every entry is vev() as
    before."""
    from .correlator import sector_vevs
    c = [op for i in imps for op in (self.Cup[i], self.Cdn[i])]
    cd = [op for i in imps for op in (self.Cdagup[i], self.Cdagdn[i])]
    nm = [op for i in imps for op in (self.Nup[i], self.Ndn[i])]
    m = len(c)
    ops = []
    for a in range(m):
        for b in range(m):
            op = cd[b]*c[a] if a != b else nm[a]
            for k in range(m):
                if k != a and k != b:
                    op = op - op*nm[k] # times (1 - n_k)
            ops.append(op)
    hot = thermal_kwargs(T, "get_kondo_screening")
    return np.array(sector_vevs(self, ops, mode=mode, **hot),
                    dtype=complex).reshape(m, m)


class KondoScreeningMixin():
    """get_kondo_screening for a chain with spinful orbitals, and for the
    local moments of a mixed chain"""
    def get_kondo_screening(self, imp=None, bath=None, mode="DMRG", T=0.0):
        """Screening diagnostics of the impurity orbital imp in the ground
        state, or at a temperature T: M_imp, M_env, M_n, Schmidt
        coefficients. See kondoscreening.py"""
        return kondo_screening(self, imp=imp, bath=bath, mode=mode, T=T)
    def get_kondo_cloud(self, imp=None, lead=None, a=0.9, connected=False,
                        mode="DMRG", sum_rule_tol=1e-3, T=0.0):
        """Integrated spin correlation Sigma(x) and screening length xi_a
        of the impurity orbital imp along a real-space lead
        (arXiv:0906.2933), in the ground state or at a temperature T. See
        kondocloud.py"""
        from .kondocloud import kondo_cloud
        return kondo_cloud(self, imp=imp, lead=lead, a=a,
                           connected=connected, mode=mode,
                           sum_rule_tol=sum_rule_tol, T=T)
