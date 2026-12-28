"""The Kondo screening cloud of an Anderson impurity at the end of a
real-space tight-binding lead, as computed by Holzner, McCulloch,
Schollwoeck, von Delft and Heidrich-Meisner, PRB 80, 205114 (2009),
arXiv:0906.2933.

The model is the paper's eq. 2, a dot on site 0 and a lead on sites 1 to
L-1, so L counts every site, dot included:

    H = ed sum_s n_ds + B Sz_d + U n_dup n_ddn
        - t sum_{i=1}^{L-2} sum_s (c^dag_is c_i+1s + h.c.)
        - sqrt(2) t' sum_s (c^dag_1s d_s + h.c.),   Gamma = 2 t'^2/t

The paper writes the lead hopping sum up to L-1 but the total spin up to
site L-1; we follow the second, so the system has L sites and the sum rule
below closes at x = L-1.

The cloud is read off the integrated spin correlation, the paper's eq. 3,

    Sigma(x) = 1 + sum_{i=1}^x <S_d.S_i>/<S_d.S_d>

Sigma(0) = 1, and in a total-spin singlet <S_tot^2> = 0 gives
<S_d^2> = <(sum_i S_i)^2>, so sum_{i>=1} <S_d.S_i> = -<S_d^2> and
Sigma(L-1) = 0 exactly. That is why the paper uses an even L at half
filling: with L odd the ground state is a doublet and the sum rule fails.
In a field the paper uses the connected zz form,
(<Sz_d Sz_i> - <Sz_d><Sz_i>)/(<Sz_d Sz_d> - <Sz_d>^2). It has a sum rule
too: in an eigenstate of the total Sz, sum_{i>=1} of the connected
correlation is <Sz_d Sz_tot> - <Sz_d><Sz_tot> - mu = -mu, so Sigma(L-1) = 0
in a field as well. A doublet at zero field solved as a superposition of
its two members is not such an eigenstate, and there the sum is not
checked.

An impurity of several sites (kondo_chain with S > 1/2, the spin chain of
spin_chain_on_metal) is measured as the sum of their spins, S_d = sum_a
S_a over fc.impurity, against a lead without any of them. One site alone
would miss its correlation with the other impurity sites, which is part
of the sum rule.

The screening length is the paper's eq. 5, the first distance at which a
fraction a of the moment is screened,

    xi_a(L) = min{x : Sigma(x) <= 1-a},

with a = 0.9 the paper's choice. It depends on L, since the sum rule forces
full screening at x = L-1, and it saturates once L is larger than the
cloud. The reference length is eq. 4, xi_K^0 = hbar v_F/T_K with the
Bethe-ansatz (Haldane) Kondo temperature of the Anderson model,

    T_K = sqrt(U Gamma) exp(-pi |ed| |ed+U|/(2 U Gamma)),

and v_F = 2t at half filling. The paper finds xi_a = p(a) xi_K^0/(hbar v_F)
= p(a)/T_K in units of t and of the lattice constant, with p(0.9) = 6.7,
for U/Gamma above roughly 2. The scaling collapses of the paper (Sigma
against x/xi_K, xi_a(L)/xi_a against L/xi_a) are fits done on these
numbers and are left to the user.

Every quantity is an expectation value, so mode="ED" cross-checks it on a
short chain. The paper does not use a Wilson chain or a modified hopping
to reach small T_K, it uses long uniform leads (L up to 500, SU(2)
DMRG), so neither is offered here; the cloud then fits only for U/Gamma
of a few.
"""

import warnings

import numpy as np


def anderson_lead(L, ed=-0.5, U=1.0, Gamma=0.2, t=1.0, B=0.0,
                  chain="native", half_filling=False, **kwargs):
    """Anderson impurity on site 0 of a lead of L-1 sites (L sites in
    total), the paper's eq. 2, as a spinful fermion chain.

    Gamma = 2 t'^2/t is the hybridization, the dot couples to site 1 by
    sqrt(2) t' = sqrt(Gamma t). B is a field B Sz on the dot only.

    chain is "native" (Spinful_Fermionic_Chain_Native, one site of
    dimension 4 per orbital) or "interleaved" (Spinful_Fermionic_Chain,
    two spinless sites per orbital). Native is the default: at L=40 and
    equal maxm it gave a lower energy and a sum-rule error 16 times
    smaller on "python", at about twice the time.

    The paper works at half filling, N = L electrons, for every ed. At
    ed = -U/2 particle-hole symmetry puts the ground state there by
    itself. Away from it, pass half_filling=True, which sets the conserved
    sector Nf = L. Take L even: at half filling the ground state is then
    a singlet. The layout is stored as fc.impurity and fc.channels, which
    get_kondo_cloud and get_kondo_screening read. Extra keywords go to the
    chain."""
    from . import fermionchain
    if L < 2:
        raise ValueError("the lead needs at least one site, L >= 2")
    if Gamma < 0.0:
        raise ValueError("Gamma must be non-negative")
    if L % 2 == 1:
        warnings.warn("L = %d sites is odd: at half filling the ground state "
            "then has an odd number of electrons and is a doublet, not a "
            "singlet, and Sigma(L-1) = 0 does not hold; take L even" % L)
    cls = {"interleaved": fermionchain.Spinful_Fermionic_Chain,
           "native": fermionchain.Spinful_Fermionic_Chain_Native}
    if chain not in cls:
        raise ValueError("chain must be 'interleaved' or 'native'")
    fc = cls[chain](L, **kwargs)
    hop = lambda i, j: (fc.Cdagup[i]*fc.Cup[j] + fc.Cdagdn[i]*fc.Cdn[j]
                        + fc.Cdagup[j]*fc.Cup[i] + fc.Cdagdn[j]*fc.Cdn[i])
    h = ed*(fc.Nup[0] + fc.Ndn[0]) + U*fc.Nup[0]*fc.Ndn[0]
    if B != 0.0:
        h = h + B*fc.Sz[0]
    h = h - np.sqrt(Gamma*t)*hop(0, 1)
    for i in range(1, L-1):
        h = h - t*hop(i, i+1)
    fc.set_hamiltonian(h)
    if half_filling:
        fc.set_conserved_sector(Nf=L)
    fc.impurity = [0]
    fc.channels = [list(range(1, L))]
    return fc


def kondo_temperature(U, Gamma, ed=None):
    """T_K = sqrt(U Gamma) exp(-pi |ed||ed+U|/(2 U Gamma)), the Kondo
    temperature that the paper's eq. 4 uses (ed = -U/2 if not given)"""
    if ed is None:
        ed = -U/2.0
    return np.sqrt(U*Gamma)*np.exp(-np.pi*abs(ed)*abs(ed+U)/(2.0*U*Gamma))


def kondo_length(U, Gamma, ed=None, t=1.0):
    """xi_K^0 = hbar v_F/T_K with v_F = 2t, the paper's eq. 4, in units of
    the lattice constant"""
    return 2.0*t/kondo_temperature(U, Gamma, ed=ed)


def screening_length(sigma, a=0.9):
    """xi_a = min{x : Sigma(x) <= 1-a}, the paper's eq. 5, with sigma[x]
    = Sigma(x). Returns nan when Sigma never drops to 1-a."""
    below = np.nonzero(np.asarray(sigma) <= 1.0 - a)[0]
    return int(below[0]) if len(below) > 0 else np.nan


def _dot(self, i, j):
    """S_i.S_j with real coefficients, Sz Sz + (S+ S- + S- S+)/2; i and j
    are sites or lists of sites, whose spins are summed"""
    sp = lambda k: self.Cdagup[k]*self.Cdn[k]
    sm = lambda k: self.Cdagdn[k]*self.Cup[k]
    kind = getattr(self, "kind", None) # of a Mixed_Spin_Fermion_Chain
    out = None
    for a in np.atleast_1d(i):
        for b in np.atleast_1d(j):
            a, b = int(a), int(b)
            if kind is not None and "spin" in (kind[a], kind[b]):
                t = self.SS(a, b)
                out = t if out is None else out + t
                continue
            t = self.Sz[a]*self.Sz[b] + 0.5*(sp(a)*sm(b) + sm(a)*sp(b))
            out = t if out is None else out + t
    return out


def _summed(ops, sites):
    """ops[a] summed over the sites"""
    out = ops[sites[0]]
    for a in sites[1:]:
        out = out + ops[a]
    return out


def _sz_total_variance(self, mode):
    """<Sz_tot^2> - <Sz_tot>^2 of the state, zero in an eigenstate of the
    total Sz"""
    sz = _summed(self.Sz, list(range(len(self.Sz))))
    if self.get_mode(mode=mode) == "ED":
        return (np.real(self.vev(sz*sz, mode=mode))
                - np.real(self.vev(sz, mode=mode))**2)
    from . import vev as _vev
    return np.real(_vev.energy_variance(self, sz))


def kondo_cloud(self, imp=None, lead=None, a=0.9, connected=False,
                mode="DMRG", sum_rule_tol=1e-3, T=0.0):
    """Spin correlations between the impurity and the lead, the integrated
    correlation Sigma(x) and the screening length xi_a, see the module
    docstring.

    imp is the impurity orbital, or a list of them whose spins are summed,
    and lead the lead orbitals ordered by distance. Both default to the
    layout the chain stores: imp to every site of fc.impurity (to its
    first one when fc.channels has several, one per level, as the
    two-level anderson_chain), and lead to fc.channels[0] (else every
    other orbital) without the impurity sites. On a Mixed_Spin_Fermion_Chain
    imp can be spin locations, by default every one of them.
    On a chain in a Gaussian basis (set_gaussian_basis), lead lists
    original orbitals, measured through the rotation, and imp must be
    fixed orbitals, so the numbers are those of the site basis. a is a
    number or a list of numbers. connected=True takes the zz connected form
    the paper uses in a field. A warning says when |Sigma(L-1)| >
    sum_rule_tol: without connected, since then the state is not a
    singlet or the lead and the impurity miss part of the chain; with it,
    when the state is an eigenstate of the total Sz (its spread
    sqrt(<dSz_tot^2>/mu) is below sum_rule_tol), since then the lead and
    the impurity miss part of the chain.
    At a temperature T > 0 the averages are thermal. Sigma(L-1) is then
    <S_d.S_tot>/<S_d.S_d>, the part of the moment that stays unscreened,
    so it is not checked against 0, and xi_a is nan when Sigma never
    drops to 1-a.
    Returns a dict with
      x      distances 0..len(lead)
      SdSi   <S_d.S_i> over the lead (connected zz form if connected)
      SdSd   <S_d.S_d> (or <Sz_d^2> - <Sz_d>^2)
      Sigma  Sigma(x), Sigma[0] = 1
      xi     xi_a (one number, or a dict a -> xi_a)
      sum_rule  Sigma(len(lead)), zero in a singlet, and with connected
             in an eigenstate of the total Sz
      mu     <Sz_d^2> - <Sz_d>^2, the moment of the impurity
      nd     <n_d>, summed over the impurity sites"""
    ch = getattr(self, "channels", None)
    if imp is None:
        from .kondoscreening import default_impurity
        imps = [int(i) for i in default_impurity(self)]
        if ch is not None and len(ch) > 1:
            imps = imps[:1] # one level per channel: the level of channel 0
    else:
        # -1 is the last orbital, which the default lead has to leave out
        imps = [range(len(self.Sz))[i] for i in np.atleast_1d(imp)]
    if lead is None:
        lead = ch[0] if ch is not None else range(len(self.Sz))
        lead = [i for i in lead if i not in imps]
    lead = list(lead)
    from .kondoscreening import thermal_kwargs
    hot = thermal_kwargs(T, "get_kondo_cloud")
    vev = lambda op: np.real(self.vev(op, mode=mode, **hot))
    Szd = _summed(self.Sz, imps)
    szd = vev(Szd)
    sz2 = vev(Szd*Szd)
    mu = sz2 - szd**2
    # On a chain in a Gaussian basis the lead orbitals are the original
    # ones, measured through the rotation; the impurity is fixed. A rotated
    # S_i is a sum over all pairs of rotated modes, so one vev each.
    from .kondoscreening import original_orbitals
    rotate = original_orbitals(self, imps, "get_kondo_cloud")
    # One sweep on "python" and v3, over the orbitals on the interleaved
    # chain (correlator.sweep_vevs), else one vev each.
    from . import correlator
    m = len(lead)
    if rotate is not None:
        if connected:
            norm = mu
            szs = [rotate(self.Sz[i]) for i in lead]
            corr = np.array([vev(Szd*sz) - szd*vev(sz)
                             for sz in szs])
        else:
            norm = vev(_dot(self, imps, imps))
            corr = np.array([vev(rotate(_dot(self, imps, i))) for i in lead])
    elif connected:
        norm = mu
        both = None if hot else correlator.sweep_vevs(self, [Szd*self.Sz[i]
                for i in lead] + [self.Sz[i] for i in lead], mode=mode)
        if both is None:
            corr = np.array([vev(Szd*self.Sz[i]) - szd*vev(self.Sz[i])
                             for i in lead])
        else:
            both = np.real(both)
            corr = both[:m] - szd*both[m:]
    else:
        dots = None if hot else correlator.sweep_vevs(self,
                [_dot(self, imps, imps)]
                + [_dot(self, imps, i) for i in lead], mode=mode)
        if dots is None:
            norm = vev(_dot(self, imps, imps))
            corr = np.array([vev(_dot(self, imps, i)) for i in lead])
        else:
            dots = np.real(dots)
            norm, corr = dots[0], dots[1:]
    if norm <= 0.0:
        raise ValueError("the impurity carries no moment, <S_d^2> = 0, so "
                         "Sigma(x) is not defined")
    sigma = 1.0 + np.concatenate([[0.0], np.cumsum(corr)])/norm
    if np.ndim(a) == 0:
        xi = screening_length(sigma, a)
    else:
        xi = {ai: screening_length(sigma, ai) for ai in a}
    if not hot and not connected and abs(sigma[-1]) > sum_rule_tol:
        warnings.warn("Sigma(L-1) = %.2e, not 0: either the state is not a "
            "total-spin singlet (odd L, a filling away from N = L, a field, "
            "or a maxm too small), or the impurity %s and the lead do not "
            "cover every orbital of the chain; the sum rule does not close "
            "and xi_a is not the paper's" % (sigma[-1], imps))
    if not hot and connected and abs(sigma[-1]) > sum_rule_tol:
        spread = np.sqrt(max(_sz_total_variance(self, mode), 0.0)/norm)
        if spread <= sum_rule_tol: # an eigenstate of Sz_tot
            warnings.warn("connected Sigma(L-1) = %.2e, not 0, in an "
                "eigenstate of the total Sz: the impurity %s and the lead "
                "do not cover every orbital of the chain, so xi_a misses "
                "part of the correlation" % (sigma[-1], imps))
    nd = vev(_summed({i: self.Nup[i] + self.Ndn[i] for i in imps}, imps))
    return {"x": np.arange(len(lead)+1), "SdSi": corr, "SdSd": norm,
            "Sigma": sigma, "xi": xi, "sum_rule": sigma[-1], "mu": mu,
            "nd": nd}
