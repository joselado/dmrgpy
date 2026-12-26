"""The exact start shell of the NRG for every chain that the builders of
ysr put on a normal metal, for get_stm_spectrum(submode="NRG",
head="exact").

nrgspectral.spin_cluster_shell holds spins 1/2, one of them coupled by
exchange to one Wilson chain. The builders of ysr make more than that: a
spin S >= 1 with the anisotropy Dz (kondo_chain), an Anderson level in a
chain of spins (anderson_spin_chain), two spins or levels, each with
its own metal, and two spins on one metal through its even and odd
channels (spin_chain_on_metal with a list of spins, and with shared=).
Here the start shell is built for all of them from what the builder
recorded: the spins and the levels, and the first site of each of the
K = 1 or 2 Wilson chains, diagonalized exactly. The metal orbital
under the contact c is sum_k a[c, k] f_{k,0}, the unit matrix for leads
of their own and (sqrt(N_+) f_+ +- sqrt(N_-) f_-)/sqrt2 on one metal. The
rest is the NRG of nrgspectral, on the spin multiplets of nrgsu2 when no
field and no anisotropy breaks the spin symmetry.

With K = 2 the chains are those of the interleaved NRG: the chain of
channel k has the twist z + k/(2K) and the sites are added by the size of
their hopping (nrgspectral.merge_chains), with a cut after each, so every
site costs the four states it costs with one chain.
"""

import warnings

import numpy as np

from .. import nrgspectral, nrgsu2, wilsonchain
from ..nrgthermo import _shifted

MAX_DIM = 2048 # states of the start shell, which is dense
MAX_CHANNELS = 2 # three chains run in nrgspectral, but on three uncoupled
# spins at Lambda = 4 the zero bias value was still 60% off at keep = 2000
OMEGA_CHANNELS = 1e-12 # the last hopping of the default chains of K > 1,
# in units of D: the stop rule of the fixed point is for one chain only
KEEP = 2000 # the default states kept of ysr.get_stm_spectrum for K > 1: on
# two spins and two levels, each on a metal of its own and uncoupled, the
# mean of 4 meshes at Lambda = 4 is that of one spin or level alone within
# 1% at eV below the Kondo scale and 5% around it, but 18% low on the
# shoulder of the Hubbard peak of a level
KEEP_TOL = 0.05 # the change of the curve at keep/2 that warns, K > 1


GAP_STOP = 0.02 # next to a normal lead the chain of a superconducting one
# ends at this fraction of its gap


def needed(fc):
    """Whether the exact head of fc is built here: True for every chain
    but spins 1/2 with one Wilson chain after them, whose parameters
    nrgspectral.spin_cluster_shell takes."""
    from ..nrgmps import _layout
    if (getattr(fc, "anderson", None) or getattr(fc, "wilson_params", None)
            is None or getattr(fc, "shared_metal", None) is not None):
        return True
    if not hasattr(fc, "tip_spin") and getattr(fc, "spin", 0.5) > 0.5:
        return True # one spin S on 2S sites
    try:
        _layout(fc)
    except ValueError:
        return True
    return False


class Metal(object):
    """The model that the builder of fc recorded: spins, the 2S of every
    spin (0 for an Anderson level); contacts, the labels of those on the
    metal; J, one exchange per contact, or levels, one (ed, U, tD) per
    contact; Js, B, Dz; a[c, k], the metal orbital under contact c;
    and chains(n, z) of the K channels. hand holds the chains when they were
    given by hand (wilson=). delta holds the pairing of each chain, all zero
    on a normal metal."""

    def __init__(self, fc):
        ch = getattr(fc, "channels", None)
        if (getattr(fc, "surrogate", None) is not None
                or getattr(fc, "island", None) is not None or not ch
                or not (hasattr(fc, "lead_chains")
                        or getattr(fc, "wilson_chain", None) is not None)):
            raise ValueError(
                "submode=\"NRG\" with head=\"exact\" takes a chain of "
                "ysr.kondo_chain, ysr.spin_chain_on_metal or "
                "ysr.anderson_spin_chain")
        self.Js = float(getattr(fc, "Js", 0.0))
        self.B, self.Dz = float(fc.B_imp), float(getattr(fc, "Dz", 0.0))
        # the real pairing on every site of each of the K chains
        self.delta = [float(x) for x in getattr(
            fc, "lead_Delta", [getattr(fc, "Delta_sc", 0.0)])]
        self.levels, self.J = None, None
        self.K = len(ch)
        self.sites = None # the site of fc of each contact
        dos = [None]*self.K
        if hasattr(fc, "contacts"): # _chain_on_metal, _shared_metal_chain
            self.spins = [1]*len(fc.spin_sites)
            self.contacts = [int(c) for c in fc.contacts]
            self.sites = [int(p) for p in fc.impurities]
            tip = self.sites.index(int(fc.tip_spin))
        else:
            one = not hasattr(fc, "tip_spin") # kondo_chain, one spin S
            self.spins = ([int(2*fc.spin)] if one else [1]*len(fc.impurity))
            self.contacts = [0 if one else int(fc.tip_spin)]
            tip = 0
        self.tip = tip
        nc = len(self.contacts)
        if getattr(fc, "anderson", None):
            self.levels = [(float(e), float(u), float(t))
                           for e, u, t in zip(fc.ed, fc.U_d, fc.tD)]
            for c in self.contacts:
                self.spins[c] = 0
        else:
            self.J = [float(x) for x in np.broadcast_to(
                np.asarray(fc.J_chain, dtype=float), (nc,))]
        self.a = np.eye(nc)
        shared = getattr(fc, "shared_metal", None)
        if shared is not None:
            live = [("even", "odd").index(c) for c in shared["channels"]]
            w = np.array([shared["weights"][k] for k in live])
            signs = np.array([[1.0, 1.0], [1.0, -1.0]])[:, live]
            self.a = signs*np.sqrt(w/2.0)
            F = shared["F"]
            if callable(F):
                dos = [_density(F, 1.0 - 2.0*k) for k in live]
        if hasattr(fc, "lead_chains"):
            lead = fc.lead_mesh
            D, Lambda = fc.lead_D, fc.lead_Lambda
            hand = fc.lead_chains
        else:
            lead = fc.wilson_params
            hand = [fc.wilson_chain]
            D, Lambda = (([lead["D"]], [lead["Lambda"]]) if lead is not None
                         else (None, None))
        self.n = len(hand[0][0]) # Wilson sites per channel of fc
        self.hand = None if lead is not None else hand
        if lead is not None:
            self.z, self.mesh = float(lead["z"]), lead["mesh"]
            self.bands = [(float(d), float(L), r)
                          for d, L, r in zip(D, Lambda, dos)]
        if self.K > MAX_CHANNELS:
            raise ValueError("submode=\"NRG\" runs up to %d Wilson chains: "
                             "with more the states it would have to keep are "
                             "out of reach. This chain has %d; use "
                             "submode=\"TASK\" with expand_bonds"
                             % (MAX_CHANNELS, self.K))
        dim = int(np.prod([s + 1 if s else 4 for s in self.spins]))*4**self.K
        if dim > MAX_DIM:
            raise ValueError("the exact start shell of the NRG would hold %d "
                             "states, above %d; use submode=\"TASK\""
                             % (dim, MAX_DIM))

    @property
    def gap(self):
        """The smallest gap of the K chains, 0 when one of them is normal."""
        return min(abs(x) for x in self.delta)

    @property
    def coupled(self):
        """Whether a spin or a level is coupled to its metal."""
        return any(x != 0.0 for x in (
            self.J if self.levels is None else [t for _, _, t in self.levels]))

    @property
    def symmetric(self):
        """Whether H keeps the total spin, read from the parameters and
        not from the spectrum: a small field still polarizes a free
        moment on a long chain."""
        return self.B == 0.0 and (self.Dz == 0.0 or max(self.spins) <= 1)

    def default_sites(self, n_tail):
        """The Wilson sites per channel: n_tail, or for K > 1 those that
        reach OMEGA_CHANNELS D and for one chain nrgmps.max_sites."""
        from .. import nrgmps
        if n_tail is not None:
            if int(n_tail) < self.n:
                raise ValueError("n_tail=%d is shorter than the Wilson chains "
                                 "of fc, %d sites" % (n_tail, self.n))
            return int(n_tail)
        if self.K == 1:
            return max(self.n, nrgmps.max_sites(self.bands[0][1]))
        L = min(L for _, L, _ in self.bands)
        return max(self.n, int(np.ceil(2.0*np.log(1.0/OMEGA_CHANNELS)
                                       /np.log(L))))

    def chains(self, n, z, slopes=False):
        """(chains, eps, t, channels, derivatives, checks): the Wilson
        chain of every channel at the twist z, the sites after the first
        ones, merged by the size of their hopping when K > 1, and with
        slopes the derivatives (dz, seed) of spectral_poles."""
        if self.hand is not None:
            chains = [tuple(np.asarray(x, dtype=float) for x in w)
                      for w in self.hand]
            m = None
        else:
            extra = 3 if self.K > 1 else 0 # nrgspectral._interleaved_chains
            args = [dict(Lambda=L, band=(-D, D), dos=dos, z=za,
                         mesh=self.mesh) for (D, L, dos), za in
                    zip(self.bands, nrgspectral.channel_twists(z, self.K))]
            chains = [wilsonchain.wilson_chain(n + extra, **k) for k in args]
            m = self.K*(n - 1)
        eps, t, chan = nrgspectral.merge_chains(chains, m)
        dz, checks = None, None
        if slopes:
            d = [wilsonchain.wilson_chain_dz(n + extra, info=True, **k)
                 for k in args]
            dz = nrgspectral._site_dz([x[:2] for x in d], chan, False)
            checks = [x[2] for x in d]
        return (nrgspectral._used(chains, chan), eps, t,
                None if self.K == 1 else chan, dz, checks)

    def omega(self, chains):
        """The scale of the start shell, sqrt(Lambda)|t_0| of its largest
        channel (2|t_0| on chains given by hand)."""
        f = ([2.0]*self.K if self.hand is not None
             else [np.sqrt(L) for _, L, _ in self.bands])
        out = [x*abs(t[0]) for x, (_, t) in zip(f, chains) if len(t)]
        return max(out) if out and max(out) > 0.0 else 1.0


def _density(F, sign):
    """The density of states 1 +- F(w) of a channel of one metal."""
    return lambda w: max(1.0 + sign*float(F(w)), 0.0)


def _spin_matrices(s2):
    """S^z and S^+ of a spin s2/2, highest member first, and 2S^z."""
    m = 0.5*s2 - np.arange(s2 + 1)
    s = 0.5*s2
    Sp = np.diag(np.sqrt(s*(s + 1) - m[1:]*(m[1:] + 1)), 1)
    return np.diag(m), Sp, [int(round(2*x)) for x in m]


def start_shell(model, eps0, omega=1.0, tip=None, U=0.0, q=0.0):
    """The start shell (nrgspectral.StartShell) of model (a Metal) with the
    first site of every chain at the energy eps0[k]: H of the builder of
    fc, without the penalties, which are constants there, and the two
    vertices "up" and "dn" of ysr.tunneling_operators for a tip on the
    contact tip (default model.tip), with U on a spin and q on a level.
    The Jordan-Wigner order is the spins and the levels by label, then
    the Wilson sites; a spin holds no charge. The total S^+ goes with the
    shell when H keeps the total spin. With a gap (model.delta) the pairing
    Delta_k (f^dag_up f^dag_dn + h.c.) is on the first site of every chain k
    and the labels are (Q mod 2, 2Sz), those of Route B of nrgpairing."""
    tip = model.tip if tip is None else tip
    mod = 2 if any(x != 0.0 for x in model.delta) else None
    cl = nrgspectral._local_site()
    P4 = np.diag([1.0, -1.0, -1.0, 1.0])
    # (dimension, parity, [(Q, 2Sz)]) of every site
    fermion = (4, P4, list(zip(nrgspectral._NLOC, nrgspectral._S2LOC)))
    sites = []
    for s2 in model.spins:
        sites.append(fermion if s2 == 0 else
                     (s2 + 1, np.eye(s2 + 1),
                      [(0, m) for m in _spin_matrices(s2)[2]]))
    ns = len(sites)
    sites = sites + [fermion]*model.K
    dims = [x[0] for x in sites]

    def embed(o, i, string=False):
        left = np.eye(1)
        for j in range(i):
            left = np.kron(left, sites[j][1] if string else np.eye(dims[j]))
        return np.kron(np.kron(left, o), np.eye(int(np.prod(dims[i+1:]))))

    c = {i: {s: embed(cl[s], i, True) for s in (1, -1)}
         for i in range(len(sites)) if sites[i] is fermion}

    def orbital_spin(f):
        return (0.5*(f[1].T @ f[1] - f[-1].T @ f[-1]), f[1].T @ f[-1])

    def number(f):
        return f[1].T @ f[1] + f[-1].T @ f[-1]

    def dot(x, y):
        return x[0] @ y[0] + 0.5*(x[1] @ y[1].T + x[1].T @ y[1])

    S = []
    for i, s2 in enumerate(model.spins):
        S.append(orbital_spin(c[i]) if s2 == 0 else
                 tuple(embed(o, i) for o in _spin_matrices(s2)[:2]))
    f = [c[ns + k] for k in range(model.K)]
    dim = int(np.prod(dims))
    H = np.zeros((dim, dim))
    for i in range(ns - 1):
        if model.Js != 0.0:
            H = H + model.Js*dot(S[i], S[i+1])
    for i in range(ns):
        H = H + model.B*S[i][0]
        if model.Dz != 0.0:
            H = H + model.Dz*(S[i][0] @ S[i][0])
    psi = [{s: sum(x*f[k][s] for k, x in enumerate(row)) for s in (1, -1)}
           for row in model.a]
    for j, i in enumerate(model.contacts):
        if model.levels is None:
            H = H + model.J[j]*dot(S[i], orbital_spin(psi[j]))
            continue
        ed, Ud, tD = model.levels[j]
        H = H + ed*number(c[i]) + Ud*((c[i][1].T @ c[i][1])
                                      @ (c[i][-1].T @ c[i][-1]))
        for s in (1, -1):
            h = c[i][s].T @ psi[j][s]
            H = H + tD*(h + h.T)
    for k in range(model.K):
        H = H + eps0[k]*number(f[k])
        if model.delta[k] != 0.0:
            pair = f[k][1].T @ f[k][-1].T
            H = H + model.delta[k]*(pair + pair.T)
    i, w = model.contacts[tip], psi[tip]
    if model.levels is None:
        Sz, Sp = S[i]
        one = np.eye(dim)
        ops = {"up": 0.5*(w[1].T @ (U*one + Sz) + w[-1].T @ Sp),
               "dn": 0.5*(w[1].T @ Sp.T + w[-1].T @ (U*one - Sz))}
    else:
        ops = {"up": c[i][1].T + q*w[1].T, "dn": c[i][-1].T + q*w[-1].T}
    shift = {"up": (1, 1), "dn": (1, -1)}
    labels = [(0, 0)]
    for _, _, loc in sites:
        labels = [_shifted(a, x, mod) for a in labels for x in loc]
    info = dict(B=model.B, channels=model.K, U=U, q=q)
    extra = dict(c2=f[1] if model.K > 1 else None, mod=mod)
    if not model.symmetric:
        return nrgspectral._shell_from_dense(H, labels, f[0], ops, shift,
                                             omega, info=info, **extra)
    Splus = sum(x[1] for x in S) + sum(orbital_spin(x)[1] for x in f)
    return nrgsu2._dense_spin_shell(H, labels, f[0], ops, shift, Splus,
                                    omega, info, **extra)


def exact_poles(model, z, n=None, tip=None, U=0.0, q=0.0, keep=800, T=0.0,
                stop_tol=1e-4, stop_extra=6, adaptive=False,
                bins_per_decade=200):
    """The poles of the two vertices of start_shell on the chains of model
    at the twist z, n sites per channel (those of fc when they were given
    by hand), an NRGSpectrum of nrgspectral.spectral_poles, with chains
    and dz_checks. With one chain the pass ends at the fixed point
    (stop_tol, stop_extra), with several at the end of the chains; at
    T > 0 at T/100.

    Next to a normal lead a second one can be superconducting. Its sites
    after the first one carry the pairing too (Route B of nrgpairing), and
    its chain ends where its hopping falls below GAP_STOP of its gap: a
    site there is a pair of levels at the gap, which nothing couples to the
    scales below."""
    chains, eps, t, chan, dz, checks = model.chains(n, z, slopes=adaptive)
    paired = {}
    if any(x != 0.0 for x in model.delta):
        from ..nrgpairing import site_log_partition
        delta = np.asarray(model.delta)[[0]*len(eps) if chan is None
                                        else chan]
        keep_site = np.ones(len(eps), dtype=bool)
        for k in range(model.K):
            j = np.flatnonzero((np.asarray(chan) == k) & (np.abs(t)
                               < GAP_STOP*np.abs(delta)))
            if len(j):
                keep_site[j[0]:] &= np.asarray(chan)[j[0]:] != k
        eps, t, delta = eps[keep_site], t[keep_site], delta[keep_site]
        chan = [c for c, x in zip(chan, keep_site) if x]
        chains = nrgspectral._used(chains, chan)
        paired = dict(delta=delta, env_logz=site_log_partition(eps, delta))
    start = start_shell(model, [e[0] for e, _ in chains],
                        omega=model.omega(chains), tip=tip, U=U, q=q)
    kw = dict(keep=keep, T=T, bins_per_decade=bins_per_decade,
              stop_omega=T/100.0 if T > 0.0 else None, **paired)
    if model.K > 1:
        kw.update(step="interleaved", channels=chan)
    elif T == 0.0 and model.hand is None:
        kw.update(stop_tol=stop_tol, stop_extra=stop_extra)
    if adaptive:
        kw.update(adaptive=True, dz=dz[0], seed=dz[1])
    # behind the mark of stm.nrg_cluster: the caller has a row of its own
    run = (nrgspectral.spectral_poles if getattr(start, "Sp", None) is None
           else nrgsu2.spectral_poles.__wrapped__)
    if getattr(start, "Sp", None) is not None:
        start = nrgsu2.multiplets.__wrapped__(start)
    r = run(start, eps, t, **kw)
    r.chains, r.site_channels, r.dz_checks = chains, chan, checks
    return r


def tip_contact(fc, model, imp):
    """The contact under the tip: that of fc.tip_spin, or with several
    contacts the one on the site imp of fc."""
    if imp is None:
        return model.tip
    if model.sites is None or np.ndim(imp) != 0 or int(imp) not in model.sites:
        raise ValueError("submode=\"NRG\" puts the tip on a spin or a level "
                         "of the metal, one of the sites %s of the chain, got "
                         "imp=%r" % (model.sites or [fc.impurity], imp))
    return model.sites.index(int(imp))


def keep_check(es, A0, r, model, keep, curve, where, **kwargs):
    """The change of the curve A0 of one twist at keep/2, over its peak,
    warned above KEEP_TOL: with several chains a site falls by less in
    energy than with one, so the cut is the error that matters."""
    r2 = exact_poles(model, model.z if model.hand is None else 0.0,
                     keep=max(1, keep//2), **kwargs)
    peak = float(np.max(np.abs(A0), initial=0.0))
    change = float(np.max(np.abs(curve(r2) - A0)))/peak if peak > 0.0 else 0.0
    r.keep_change = change
    if change > KEEP_TOL:
        warnings.warn("%s: the curve of one mesh changes by %.2g of its peak "
                      "between keep=%d and %d; raise keep"
                      % (where, change, keep//2, keep), RuntimeWarning,
                      stacklevel=3)
    return change
