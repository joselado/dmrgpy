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

import copy
import warnings

import numpy as np

from .. import nrgspectral, nrgsu2, wilsonchain
from ..nrgthermo import _shifted
from .zaverage import twists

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
    from ..ysr import spins_are_sites
    if (getattr(fc, "anderson", None) or getattr(fc, "wilson_params", None)
            is None or getattr(fc, "shared_metal", None) is not None
            or getattr(fc, "DM", None) is not None or spins_are_sites(fc)):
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
    contact; Js, B; Dz, one per spin; a[c, k], the metal orbital under
    contact c; and chains(n, z) of the K channels. hand holds the chains when
    they were given by hand (wilson=). delta holds the pairing of each chain, all zero
    on a normal metal.

    dm holds the Dzyaloshinskii-Moriya coupling of every bond, along z. With
    the phase of Js + i dm the spin i + 1 turns around z against the spin i
    (angle, one per spin), each spin together with its metal. This leaves the
    transverse exchange |Js + i dm| next to Js S^z S^z, a real H. Only the
    transverse spectra of two different spins see the angles (rotate_pairs).

    E holds the transverse anisotropy of every spin, which couples two states
    whose 2S^z differs by four: the labels hold 2S^z modulo 4 then."""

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
        self.B = float(fc.B_imp)
        # the real pairing on every site of each of the K chains
        self.delta = [float(x) for x in getattr(
            fc, "lead_Delta", [getattr(fc, "Delta_sc", 0.0)])]
        DM = getattr(fc, "DM", None)
        if DM is not None and np.any(DM[:, :2]):
            raise ValueError(
                "the exact NRG of a chain of ysr labels its states by S^z, "
                "which a Dzyaloshinskii-Moriya coupling not along z does not "
                "conserve; use submode=\"TASK\", or mode=\"ED\" on a short "
                "chain")
        self.levels, self.J = None, None
        self.K = len(ch)
        self.sites = None # the site of fc of each contact
        dos = [None]*self.K
        if hasattr(fc, "contacts"): # _chain_on_metal, _shared_metal_chain
            self.spins = list(fc.two_spins)
            self.contacts = [int(c) for c in fc.contacts]
            self.sites = [int(p) for p in fc.impurities]
            tip = self.sites.index(int(fc.tip_spin))
        else:
            one = not hasattr(fc, "tip_spin") # kondo_chain, one spin S
            self.spins = ([int(2*fc.spin)] if one else [1]*len(fc.impurity))
            self.contacts = [0 if one else int(fc.tip_spin)]
            tip = 0
        self.tip = tip
        self.Dz = [float(x) for x in np.broadcast_to(
            getattr(fc, "Dz", 0.0), (len(self.spins),))]
        self.E = [float(x) for x in np.broadcast_to(
            getattr(fc, "E_aniso", 0.0), (len(self.spins),))]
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
        self.shared = shared is not None
        if shared is not None:
            live = [("even", "odd").index(c) for c in shared["channels"]]
            w = np.array([shared["weights"][k] for k in live])
            signs = np.array([[1.0, 1.0], [1.0, -1.0]])[:, live]
            self.a = signs*np.sqrt(w/2.0)
            F = shared["F"]
            if callable(F):
                dos = [_density(F, 1.0 - 2.0*k) for k in live]
            elif float(F) == 0.0 and getattr(fc, "lead_mesh", None):
                # two metals: the cut of the states cannot make an exchange
                # between spins that rotate on their own
                self.a, self.shared = np.eye(2), False
        self.dm = [0.0]*(len(self.spins) - 1) if DM is None else [
            float(x) for x in DM[:, 2]]
        # a bond without the coupling is not turned, whatever the sign of Js
        self.angle = np.append(0.0, np.cumsum(
            [np.arctan2(x, self.Js) if x != 0.0 else 0.0 for x in self.dm]))
        turned = [i for i, x in enumerate(self.E) if x != 0.0]
        if turned: # the axes of the first spin with an E stay
            self.angle = self.angle - self.angle[turned[0]]
            if np.max(np.abs(np.exp(2j*self.angle[turned]) - 1.0)) > 1e-12:
                raise ValueError(
                    "the exact NRG takes a transverse anisotropy E on one of "
                    "the spins only next to a Dzyaloshinskii-Moriya coupling: "
                    "with E on several no rotation of the spins makes H real; "
                    "use submode=\"TASK\", or mode=\"ED\" on a short chain")
        for w in self.a.T: # the spins on one channel turn together
            x = [self.angle[c] for c, y in zip(self.contacts, w) if y != 0.0]
            if len(x) > 1 and abs(np.exp(1j*(x[1] - x[0])) - 1.0) > 1e-12:
                raise ValueError(
                    "the exact NRG takes a Dzyaloshinskii-Moriya coupling "
                    "between spins that have a metal each: on one metal "
                    "(shared=) no rotation of the spins makes H real; use "
                    "submode=\"TASK\", or mode=\"ED\" on a short chain")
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
        return self.B == 0.0 and not any(self.dm) and not any(self.E) and (
            not any(x != 0.0 and s > 1 for x, s in zip(self.Dz, self.spins)))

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

    def twists(self, z):
        """The twist of each channel: those of the interleaved NRG for two
        metals, and one twist for the even and the odd channel of one metal.
        The exchange between the two spins goes through the difference of
        the channels, (G_+ - G_-)/2, and two meshes add a false one to it."""
        if self.shared:
            return [z]*self.K
        return nrgspectral.channel_twists(z, self.K)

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
                    zip(self.bands, self.twists(z))]
            chains = [wilsonchain.wilson_chain(n + extra, **k) for k in args]
            m = self.K*(n - 1)
        dz, checks = None, None
        eps, t, chan = nrgspectral.merge_chains(chains, m)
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


def start_shell(model, eps0, omega=1.0, tip=None, U=0.0, q=0.0,
                operators="tip", pair=0):
    """The start shell (nrgspectral.StartShell) of model (a Metal) with the
    first site of every chain at the energy eps0[k]: H of the builder of
    fc, without the penalties, which are constants there, and the two
    vertices "up" and "dn" of ysr.tunneling_operators for a tip on the
    contact tip (default model.tip), with U on a spin and q on a level.
    The Jordan-Wigner order is the spins and the levels by label, then
    the Wilson sites; a spin holds no charge. The total S^+ goes with the
    shell when H keeps the total spin. With a gap (model.delta) the pairing
    Delta_k (f^dag_up f^dag_dn + h.c.) is on the first site of every chain k
    and the labels are (Q mod 2, 2Sz), those of Route B of nrgpairing.
    operators="spins" gives S^z and S^+ of every spin or level i instead,
    "s<i>_Sz" and "s<i>_S+", and "charges" the charge pseudospin of every
    level, "s<i>_etaz" and "s<i>_eta+" (nrgspectral.impurity_charge_spectrum).
    pair = 1 or -1 (with a gap) turns the vertices V_up and V_dn into
    V_up + pair V_dn^dag and V_dn - pair V_up^dag, whose two spectra differ by
    four times the anomalous one (nrgpairing.anomalous_spectrum)."""
    tip = model.tip if tip is None else tip
    mod = 2 if any(x != 0.0 for x in model.delta) else None
    cmod = mod
    if any(model.E):
        mod = (cmod, 4)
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
        if model.dm[i] != 0.0: # in the turned axes of Metal
            H = H + model.Js*(S[i][0] @ S[i+1][0]) + np.hypot(
                model.Js, model.dm[i])*(dot(S[i], S[i+1])
                                        - S[i][0] @ S[i+1][0])
        elif model.Js != 0.0:
            H = H + model.Js*dot(S[i], S[i+1])
    for i in range(ns):
        H = H + model.B*S[i][0]
        if model.Dz[i] != 0.0:
            H = H + model.Dz[i]*(S[i][0] @ S[i][0])
        if model.E[i] != 0.0:
            Sp2 = S[i][1] @ S[i][1]
            H = H + 0.5*model.E[i]*(Sp2 + Sp2.T)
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
            cooper = f[k][1].T @ f[k][-1].T
            H = H + model.delta[k]*(cooper + cooper.T)
    i, w = model.contacts[tip], psi[tip]
    shift = {"up": (1, 1), "dn": (1, -1)}
    if operators == "spins":
        ops, shift = {}, {}
        for j, (Sz, Sp) in enumerate(S):
            new, by = nrgspectral.spin_operators(Sz, Sp, "s%d_" % j)
            ops.update(new), shift.update(by)
    elif operators == "charges":
        ops, shift = {}, {}
        for j in c:
            if j < ns: # (n - 1)/2 and c^dag_up c^dag_dn
                ops["s%d_etaz" % j] = 0.5*(number(c[j]) - np.eye(dim))
                ops["s%d_eta+" % j] = c[j][1].T @ c[j][-1].T
                # with a pairing the charge is known modulo two
                shift.update({"s%d_etaz" % j: (0, 0),
                              "s%d_eta+" % j: (0 if cmod else 2, 0)})
    elif model.levels is None:
        Sz, Sp = S[i]
        one = np.eye(dim)
        ops = {"up": 0.5*(w[1].T @ (U*one + Sz) + w[-1].T @ Sp),
               "dn": 0.5*(w[1].T @ Sp.T + w[-1].T @ (U*one - Sz))}
    else:
        ops = {"up": c[i][1].T + q*w[1].T, "dn": c[i][-1].T + q*w[-1].T}
    if pair:
        if cmod is None or operators != "tip":
            raise ValueError("pair= needs a gap and the vertices of a tip")
        ops = {"up": ops["up"] + pair*ops["dn"].T,
               "dn": ops["dn"] - pair*ops["up"].T}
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


def paired_chains(model, n, z, slopes=False):
    """model.chains with the pairing of its leads: (chains, eps, t,
    channels, derivatives, checks, paired), paired the keywords delta and
    env_logz of iterate, empty on normal metals. The chain of a
    superconductor next to a normal metal ends where its hopping falls below
    GAP_STOP of its gap: a site there is a pair of levels at the gap, which
    nothing couples to the scales below."""
    chains, eps, t, chan, dz, checks = model.chains(n, z, slopes=slopes)
    paired = {}
    if any(x != 0.0 for x in model.delta):
        from ..nrgpairing import site_log_partition
        delta = np.asarray(model.delta)[[0]*len(eps) if chan is None
                                        else chan]
        if chan is not None and any(x == 0.0 for x in model.delta):
            keep_site = np.ones(len(eps), dtype=bool)
            for k in range(model.K):
                j = np.flatnonzero((np.asarray(chan) == k) & (np.abs(t)
                                   < GAP_STOP*np.abs(delta)))
                if len(j):
                    keep_site[j[0]:] &= np.asarray(chan)[j[0]:] != k
            eps, t, delta = eps[keep_site], t[keep_site], delta[keep_site]
            chan = [c for c, x in zip(chan, keep_site) if x]
            chains = nrgspectral._used(chains, chan)
            if slopes: # the pairing itself does not move with the mesh
                dz = (tuple(np.asarray(x)[keep_site] for x in dz[0]), dz[1])
        paired = dict(delta=delta, env_logz=site_log_partition(eps, delta))
    return chains, eps, t, chan, dz, checks, paired


def exact_poles(model, z, n=None, tip=None, U=0.0, q=0.0, keep=800, T=0.0,
                stop_tol=1e-4, stop_extra=6, adaptive=False,
                bins_per_decade=200, operators="tip", pairs=None,
                stop_omega=None, pair=0):
    """The poles of the two vertices of start_shell on the chains of model
    at the twist z, n sites per channel (those of fc when they were given
    by hand), an NRGSpectrum of nrgspectral.spectral_poles, with chains
    and dz_checks. With one chain the pass ends at the fixed point
    (stop_tol, stop_extra), with several at the end of the chains; at
    T > 0 at T/100.

    Next to a normal lead a second one can be superconducting, with its
    pairing on every site (paired_chains, Route B of nrgpairing). operators
    and pair are those of start_shell, and pairs asks for the cross spectra
    (spectral_poles), stop_omega ends the pass at T = 0."""
    chains, eps, t, chan, dz, checks, paired = paired_chains(
        model, n, z, slopes=adaptive)
    start = start_shell(model, [e[0] for e, _ in chains],
                        omega=model.omega(chains), tip=tip, U=U, q=q,
                        operators=operators, pair=pair)
    if pairs is not None:
        paired["pairs"] = pairs
    kw = dict(keep=keep, T=T, bins_per_decade=bins_per_decade,
              stop_omega=T/100.0 if T > 0.0 else stop_omega, **paired)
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


def spin_spectra(fc, es, spins=None, T=0.0, nz=8, b=0.3, omega0=None,
                 keep=KEEP, n_tail=None, kind="chi", charge=False,
                 delta_sub=None):
    """The body of ysr.get_spin_spectrum: nrgspectral.spin_correlations on
    the start shell of a Metal."""
    from ..ysr import check_built_hamiltonian
    ns_ = nrgspectral
    ns_._check_kind(kind)
    check_built_hamiltonian(fc, "get_spin_spectrum")
    model = Metal(fc)
    if T < 0.0:
        raise ValueError("T must be >= 0, got %r" % (T,))
    if charge and model.levels is None:
        raise ValueError("charge=True needs a chain of Anderson levels: a "
                         "spin holds no charge")
    here = (sorted(model.contacts) if charge else range(len(model.spins)))
    labels = list(here) if spins is None else [int(i) for i in
                                               np.atleast_1d(spins)]
    if any(i not in here for i in labels) or len(set(labels)) < len(labels):
        raise ValueError("spins takes different labels of %s, got %r"
                         % (list(here), spins))
    if model.hand is not None and nz != 1:
        raise ValueError("a chain given by hand has one mesh: nz=1")
    es = np.asarray(es, dtype=float)
    sfx = ns_.ETA if charge else ns_.SPIN
    prefixes = ["s%d_" % i for i in labels]
    if model.hand is None:
        n = model.default_sites(n_tail)
    elif n_tail is None:
        n = model.n
    else:
        raise ValueError("a chain given by hand keeps its length: n_tail is "
                         "not read")
    # every pole of a long chain does not fit in the memory; the lines below a
    # gap and a chain given by hand keep their energies
    raw = T == 0.0 and (model.gap > 0.0 or model.hand is not None)
    run = dict(n=n, T=T, stop_tol=None, bins_per_decade=None if raw
               else 200, operators="charges" if charge else "spins",
               pairs=ns_.spin_pairs(prefixes, sfx) or None)
    zs = [0.0] if model.hand is not None else [
        (model.z + x) % 1.0 for x in twists(nz)]
    if model.gap > 0.0 and T == 0.0: # at T > 0 the kernel of a metal
        return _gapped_spectra(model, es, labels, prefixes, zs, run, b,
                               omega0, keep, kind, delta_sub, charge, n_tail)
    if delta_sub is not None:
        raise ValueError("delta_sub is the width of the lines below a gap, "
                         "at T = 0 with every lead superconducting")
    if T == 0.0 and model.B == 0.0 and any(
            x != 0.0 and abs(abs(x) - abs(d)) <= 1e-9*abs(x)
            for x, d in zip(model.E, model.Dz)):
        # the labels 2S^z modulo 4 do not hold the rotation around that axis,
        # and rounding splits a doublet that only the rotation protects
        warnings.warn("get_spin_spectrum: E = Dz is the uniaxial anisotropy "
                      "-2 E along y (E = -Dz: 2 E along x). A free moment "
                      "along that axis can be missed at T = 0 in "
                      "info[\"static\"] and info[\"curie\"]. When no other "
                      "spin has an axis and there is no DM, a chain with that "
                      "value as Dz and no E is the same model with the axis "
                      "along z", RuntimeWarning, stacklevel=4)
    res = [exact_poles(model, z, keep=keep, **run) for z in zs]
    cut_ratio = ns_._worst_cut(r.cut_ratio for r in res)
    ns_._warn_cut(cut_ratio, keep, "get_spin_spectrum", stacklevel=4)
    reached = ns_._chain_reaches(res, T, "get_spin_spectrum", stacklevel=4,
                                 name="n_tail")
    floor = ns_.FLOOR*max(r.omega_n[-1] for r in res)

    def spectra(results):
        out, Az = ns_._spin_average(es, results, prefixes, kind, T, b, omega0,
                                    floor, False, ns_.B_MIN, sfx)
        c2, A2, s2, cu2, e2 = ns_._pair_spectra(
            es, results, prefixes, labels, kind, T, b, omega0, floor,
            ns_.B_MIN, sfx)
        diag = {(i, i): p for i, p in zip(labels, prefixes)}
        stat = {k: ns_._static(results, p, T, sfx) for k, p in diag.items()}
        return ({**{k: out[p] for k, p in diag.items()}, **c2},
                {**{k: Az[p] for k, p in diag.items()}, **A2},
                {**{k: v[0] for k, v in stat.items()}, **s2},
                {**{k: v[1] for k, v in stat.items()}, **cu2},
                {**{k: ns_._elastic(results, p, sfx)
                    for k, p in diag.items()}, **e2})
    curves, Az, static, curie, elastic = spectra(res)
    change = None
    if keep is not None and cut_ratio is not None: # some shell was cut
        half = spectra([exact_poles(model, zs[0], keep=max(1, keep//2),
                                    **run)])[1]
        change = max(float(np.max(np.abs(half[k]["total"][0]
                                         - Az[k]["total"][0])))
                     for k in Az)
        top = max(float(np.max(np.abs(Az[k]["total"][0]))) for k in Az)
        change = change/top if top > 0.0 else 0.0
        if change > KEEP_TOL:
            warnings.warn("get_spin_spectrum: the curves of one mesh change "
                          "by %.2g of their peak between keep=%d and %d; "
                          "raise keep" % (change, keep//2, keep),
                          RuntimeWarning, stacklevel=4)
    # the twists cut different states, so a small keep shows in their comb
    # too: the warning above has then named what to raise
    comb = ns_._fixed_comb(es, {k: v["total"] for k, v in Az.items()},
                           {k: v["total"] for k, v in curves.items()}, T,
                           floor, nz, b, "get_spin_spectrum", reached=reached
                           and not (change is not None and change > KEEP_TOL))
    if not charge:
        rotate_pairs(model, labels, curves, Az, static, curie, elastic)
    return es, curves, dict(
        results=res, z=zs, A_z=Az, comb=comb, static=static, curie=curie,
        elastic=elastic, cut_ratio=cut_ratio, reached=reached, kind=kind,
        keep_change=change, half_rules=max(
            ns_._spin_half_check(res),
            ns_._cross_half_check(res) if len(labels) > 1 else 0.0))


def rotate_pairs(model, labels, *dicts):
    """Turn the transverse parts of the cross spectra of two spins back to
    the axes of the chain, in place: every dict of dicts holds {(i, j):
    {"zz", "pm", "mp", "total"}}, or without the total. S^+_i of the chain
    is exp(i angle_i) times that of the turned axes. A pair with an angle
    comes out complex, as the spectrum of S_i^dag and S_j of a complex H."""
    for i in labels:
        for j in labels:
            u = np.exp(1j*(model.angle[j] - model.angle[i]))
            if i == j or abs(u - 1.0) < 1e-12:
                continue
            for d in dicts:
                if (i, j) not in d:
                    continue
                v = dict(d[i, j])
                v["pm"] = u*np.asarray(v["pm"])
                v["mp"] = np.conj(u)*np.asarray(v["mp"])
                if "total" in v:
                    v["total"] = np.asarray(v["zz"]) + 0.5*(v["pm"] + v["mp"])
                d[i, j] = v


def _gapped_spectra(model, es, labels, prefixes, zs, run, b, omega0, keep,
                    kind, delta_sub, charge, n_tail):
    """spin_spectra on superconducting leads at T = 0, as
    nrgpairing.gapped_spin_spectrum: a line between two bound states, and a
    continuum in the energy of its quasiparticle above the smallest gap."""
    from .. import nrgpairing as np_
    ns_, gap = nrgspectral, model.gap
    sfx = ns_.ETA if charge else ns_.SPIN
    if np.ptp(np.abs(model.delta)) > ns_.GAP_EDGE*gap:
        # each lead keeps a parity of its own, and the shells are labelled by
        # that of all: the lowest quasiparticle of one lead would set the edge
        # of the spin on the other
        raise NotImplementedError(
            "get_spin_spectrum at T = 0 needs leads with one size of the gap, "
            "got %s; T > 0 takes any"
            % (np.abs(model.delta),))
    run = dict(run, stop_omega=np_.STOP_GAP*gap)
    if model.hand is None and n_tail is None:
        run["n"] = max(ns_._chain_length(run["stop_omega"], L, D)
                       for D, L, _ in model.bands)
    pairs = [(i, j) for a, i in enumerate(labels) for j in labels[a:]]
    name = dict(zip(labels, prefixes))

    def average(k):
        res = [exact_poles(model, z, keep=k, **run) for z in zs]
        views = [{(i, j): ((r, name[i]) if i == j else
                           (ns_._PairView(r, name[i], name[j], sfx), ""))
                  for i, j in pairs} for r in res]
        per = [np_._gapped_spin_curves(es, v, gap, kind, b, omega0,
                                       delta_sub, field=not model.symmetric,
                                       smod=4 if any(model.E) else None,
                                       sfx=sfx)
               for v in views]
        out = {p: {c: np.mean([x[0][p, c] for x in per], axis=0)
                   for c in ("zz", "pm", "mp", "total")} for p in pairs}
        return res, views, per, out
    res, views, per, curves = average(keep)
    end = max(float(r.omega_n[-1]) for r in res)
    if end > np_.SPIN_END*gap:
        warnings.warn("get_spin_spectrum: the Wilson chain ends at omega_N = "
                      "%.3g, %.3g times the gap, so the gap is not resolved; "
                      "raise n_tail" % (end, end/gap), RuntimeWarning,
                      stacklevel=5)
    change = None
    if keep is not None:
        half = average(max(1, keep//2))[3]
        top = max(float(np.max(np.abs(A["total"]))) for A in curves.values())
        change = max(float(np.max(np.abs(half[p]["total"]
                                         - curves[p]["total"])))
                     for p in pairs)/max(top, 1e-300)
        if not change <= np_.SPIN_KEEP_TOL:
            warnings.warn("get_spin_spectrum: the curves move by %.2g of "
                          "their peak between keep/2 and keep=%r; raise keep"
                          % (change, keep), RuntimeWarning, stacklevel=5)
    back = max(p[1]["background"] for p in per)
    if not back <= np_.INGAP_TOL:
        warnings.warn("get_spin_spectrum: %.2g of the weight lies below the "
                      "edge of the continuum and on no level of the last "
                      "shell; raise keep" % back, RuntimeWarning,
                      stacklevel=5)
    static, curie, elastic = {}, {}, {}
    for p in pairs:
        v = [x[p][0] for x in views]
        static[p], curie[p] = ns_._static(v, views[0][p][1], 0.0, sfx,
                                          stacklevel=6, warn=p[0] == p[1])
        elastic[p] = ns_._elastic(v, views[0][p][1], sfx)
    if not charge:
        rotate_pairs(model, labels, curves, static, curie, elastic)
    info = dict(results=res, z=zs, static=static, curie=curie,
                elastic=elastic, kind=kind, background=back, Delta=gap,
                keep_change=change, half_rules=max(
                    ns_._spin_half_check(res),
                    ns_._cross_half_check(res) if len(labels) > 1 else 0.0))
    if charge: # the pair amplitude of each level
        info["means"] = {i: float(np.mean([r.means[name[i] + sfx[1]]
                                           for r in res])) for i in labels}
    for key in ("E_sub", "E_parity", "edge", "edges", "subgap"):
        info[key] = [p[1][key] for p in per]
    return es, curves, info


def shell_reader(model, z, n, keep):
    """The shells of model (a Metal) at the twist z, with n sites per
    channel, as a nrgspectral._ShellReader"""
    chains, eps, t, chan, _, _, paired = paired_chains(model, n, z)
    start = start_shell(model, [e[0] for e, _ in chains],
                        omega=model.omega(chains))
    su2 = getattr(start, "Sp", None) is not None
    if su2:
        start = nrgsu2.multiplets.__wrapped__(start)
    return nrgspectral._ShellReader(
        start, chains, eps, t, chan, keep, su2=su2,
        step="pair" if chan is None else "interleaved",
        delta=paired.get("delta"), gaps=np.abs(model.delta))


def shell_rows(model, z, n, keep, beta_bar):
    """The rows of shell_reader, every shell at omega_N/beta_bar"""
    return shell_reader(model, z, n, keep).rows(beta_bar)


def isolated(model):
    """The impurity of model without the metal: a function of T that gives
    its entropy, the variance of its S^z and its specific heat"""
    alone = copy.copy(model)
    alone.delta = [0.0]*model.K
    if model.levels is None:
        alone.J = [0.0]*len(model.J)
    else:
        alone.levels = [(ed, U, 0.0) for ed, U, _ in model.levels]
    E = start_shell(alone, [0.0]*model.K).E # with K empty Wilson sites
    e = np.concatenate([np.ravel(v) for v in E.values()])
    sz = np.concatenate([np.full(np.size(v), 0.5*lab[1])
                         for lab, v in E.items()])
    e = e - np.min(e)

    def values(T):
        x = e/T
        p = np.exp(-x)
        Z = np.sum(p)
        p = p/Z
        return (np.log(Z) + p @ x - model.K*np.log(4.0),
                p @ sz**2 - (p @ sz)**2 - model.K/8.0,
                p @ x**2 - (p @ x)**2)
    return values


MESH_TOL = 0.02 # the error of the shells of a finite chain, in units of k_B,
# above which thermodynamics warns
CUT_REACH = np.array([16.0, 4.0, 6.0]) # the most that the states cut were seen
# to move S_imp, Tchi_imp and C_imp, in units of cut_entropy (the first two)
# and cut_heat, on resonant levels with 200 to 900 states


BETA_BAR = 1.5 # omega_N/T of the shell that carries the temperature T, unless
# the states cut ask for more (beta_bars)


def default_beta_bar(model):
    """The largest omega_N/T that beta_bars takes: BETA_BAR, and more below
    Lambda = 2.8, where the states cut enter C_imp (on a resonant level at
    Lambda = 2 and keep 800, 0.033 off with 1.5 and 0.002 with 2.1). More at a
    larger Lambda leaves the levels of the finite shell in the curve."""
    if model.hand is not None:
        return BETA_BAR
    return max(BETA_BAR,
               3.0*np.sqrt(2.0)/min(L for _, L, _ in model.bands))


def beta_bars(readers, Ts, top, period):
    """omega_N/T at each temperature, the same on every twist, since the
    average over the twists cancels the finite shells only then: BETA_BAR
    where the states cut before the shells that enter are negligible there
    (CUT_REACH times their certificates below 0.3 MESH_TOL), and otherwise the
    smallest value where they are, up to top (default_beta_bar).

    The first shells hold all their states, and with 2.1 at Lambda = 2 a T of
    0.3 D is on chains of one to three sites: C_imp of a Kondo spin with
    J = 0.8 is 0.23 off there, and 0.01 with 1.5."""
    if top <= BETA_BAR:
        return np.full(len(Ts), top)
    grid = np.geomspace(BETA_BAR, top, 5)
    lost = np.array([np.max([r.cut(Ts, b, period)[:, [0, 0, 1]]*CUT_REACH
                             for r in readers], axis=(0, 2)) for b in grid])
    y = np.log(np.maximum(lost, 1e-300)/(0.3*MESH_TOL)).T
    out = np.full(len(Ts), top)
    for i, v in enumerate(y):
        k = int(np.argmax(v <= 0.0))
        if v[k] <= 0.0: # the zero of ln(lost) between k - 1 and k
            out[i] = grid[k] if k == 0 else np.exp(np.interp(
                0.0, [v[k], v[k-1]], np.log([grid[k], grid[k-1]])))
    return out


FULL_STATES = 16384 # the most states of a chain that is kept whole
# (whole_chains), and a quarter of it with a pairing or an E, whose blocks are
# larger. With 4096, C_imp of a level with Gamma = 0.3 was 0.020 off at 0.28 D
RING = 0.2 # the part of the change on shorter chains that is always an error
NEAR = np.array([-0.5, -0.35, -0.175, 0.0, 0.175, 0.35, 0.5]) # in ln T
WHOLE_CHANGE = 0.1 # the error of such a chain over its change with the last
# site: 0.06 on a level with Gamma = 0.3 at Lambda = 2 and T = 0.27, and less
# at higher T


def whole_chains(model, zs, Ts):
    """The curves of the longest Wilson chains whose states are all kept, read
    at T itself, for the temperatures that they reach: (curves, one per twist,
    error, weight), or None where the impurity is too large. At high T there
    are few sites before omega_N = T, and one chain of any length above that
    is closer to the metal than the shells at omega_N = 1.5 T, which leave
    0.02 in C_imp. The error is WHOLE_CHANGE times the change with the last
    site of each metal, and with one or two twists half of the change with the
    twists in between. The weight goes from 0 to 1 over a factor of at most
    1.35 in T above the temperature where the error passes 0.3 MESH_TOL, and at
    the latest where the shells of thermodynamics end: a large impurity has too
    few sites for that error there, and the caller warns."""
    size = 4**model.K*int(np.prod([s + 1 if s else 4 for s in model.spins]))
    most = FULL_STATES//(4 if any(model.E) or any(model.delta) else 1)
    n = 1 + int(np.floor(np.log(most/size)/np.log(4.0)/model.K + 1e-9)
                ) if size <= most else 0
    if n < 2:
        return None
    hop = [t for z in zs for _, t in model.chains(n, z)[0]]
    # the shells of thermodynamics end at high
    high = min(np.max(np.abs(model.chains(max(n, 4), z)[2][2*model.K-2:]))
               for z in zs)/BETA_BAR
    if np.max(Ts) < min([high/1.35] + [abs(t[-1]) for t in hop if len(t)]):
        return None # no T above the last hopping
    readers = [shell_reader(model, z, n, None) for z in zs]
    last = len(readers[0].plan) - 1

    def read(T, j):
        return np.array([r.read(j, 1.0/T) for r in readers])

    def error(T):
        e = WHOLE_CHANGE*np.abs(np.mean(
            read(T, last) - read(T, last - model.K), axis=0))
        if any(model.E):
            e[1] = 0.0 # the moment of the labels 2S^z modulo 4 is no moment
        return e
    top = max(float(r.scales()[0]) for r in readers)
    low, tol = None, 0.3*MESH_TOL
    for T in top*np.geomspace(4.0, 0.01, 121): # from high T down
        if np.max(error(T)) > tol:
            break
        low = T
    if low is None or low > high:
        low = high/1.35
    fade = min(1.35, max(high/low, 1.0 + 1e-6))
    w = np.clip(np.log(Ts/low)/np.log(fade), 0.0, 1.0)
    curves, err = np.zeros((len(zs), len(Ts), 3)), np.zeros((len(Ts), 3))
    # one or two twists leave the oscillation of the mesh, which the twists
    # in between show with the other sign
    other = [shell_reader(model, (z + 0.5/len(zs)) % 1.0, n, None)
             for z in zs] if len(zs) <= 2 else []
    for i in np.flatnonzero(w > 0.0):
        curves[:, i], err[i] = read(Ts[i], last), error(Ts[i])
        if other:
            err[i] += 0.5*np.abs(np.mean(curves[:, i], axis=0) - np.mean(
                [r.read(last, 1.0/Ts[i]) for r in other], axis=0))
    return curves, err, w


def thermodynamics(fc, Ts, nz=4, keep=KEEP, beta_bar=None):
    """The body of ysr.get_impurity_thermodynamics: the shells of
    nrgspectral.channel_thermo on the start shell of a Metal, joined in
    ln T on top of the isolated impurity (nrgspectral._ShellReader.curve) and
    averaged over the twists.

    mesh_error compares the curve with those at beta_bar/sqrt(2) and at
    beta_bar sqrt(2) (_mesh_error). At high T the curve is that of chains with
    every state (whole_chains)."""
    from ..nrgthermo import _warn_cut_entropy, _warn_cut_heat
    from ..ysr import check_built_hamiltonian
    check_built_hamiltonian(fc, "get_impurity_thermodynamics")
    model = Metal(fc)
    Ts = np.atleast_1d(np.asarray(Ts, dtype=float))
    if np.any(Ts <= 0.0):
        raise ValueError("the temperatures must be positive")
    if model.hand is not None and nz != 1:
        raise ValueError("a chain given by hand has one mesh: nz=1")
    zs = [0.0] if model.hand is not None else [
        (model.z + x) % 1.0 for x in twists(nz)]
    whole = (whole_chains(model, zs, Ts) if model.hand is None
             and beta_bar is None else None)
    every = Ts
    if whole is not None: # the shells carry the rest, or one low T
        Ts = Ts[whole[2] < 1.0]
        if len(Ts) == 0:
            Ts = np.array([0.01*min(D for D, _, _ in model.bands)])
    top = default_beta_bar(model) if beta_bar is None else beta_bar
    n, low = model.n, min(top, BETA_BAR)
    if model.hand is None: # two periods of the shells below the lowest T
        for D, L, _ in model.bands:
            n = max(n, 6 + int(np.ceil(
                2.0*np.log(D*np.sqrt(2.0)/(low*np.min(Ts)))/np.log(L))))
    period = 2*model.K
    readers, ends, first = [], [], np.inf
    for z in zs:
        r = shell_reader(model, z, n, keep)
        om = r.scales()
        if len(om) < 2*period - 1:
            raise ValueError("a chain given by hand needs %d shells for "
                             "a curve in T, and this one has %d"
                             % (2*period - 1, len(om)))
        lo, hi = om[-period]/top, om[period-1]/low
        if np.min(Ts) < lo*(1 - 1e-9) or np.max(Ts) > hi*(1 + 1e-9):
            raise ValueError("the shells of this chain cover the "
                             "temperatures from %.3g to %.3g" % (lo, hi))
        readers.append(r)
        ends.append((lo, hi))
        first = min(first, om[period-1])
    bars = (beta_bars(readers, Ts, top, period) if beta_bar is None
            else np.full(len(Ts), float(beta_bar)))
    bare, root = isolated(model), np.sqrt(2.0)
    curves = [r.curve(Ts, bars, period, bare) for r in readers]
    cut = np.max([r.cut(Ts, bars, period) for r in readers], axis=0)
    y = np.mean(curves, axis=0)
    # the changes on longer and shorter chains, at Ts and next to them
    near = np.clip(np.outer(np.exp(NEAR), Ts), max(x for x, _ in ends),
                   min(x for _, x in ends)).ravel()
    many = np.tile(bars, len(NEAR))
    mid, longer, shorter = [
        np.mean([r.curve(near, many*x, period, bare) for r in readers], axis=0)
        for x in (1.0, 1.0/root, root)]
    longer, shorter = [np.abs(x - mid).reshape(len(NEAR), len(Ts), 3)
                       for x in (longer, shorter)]
    err, held = _mesh_error(
        longer, shorter, cut,
        np.max([r.cut(Ts, bars/root, period) for r in readers], axis=0),
        (nz == 1) & (Ts*bars*root <= first))
    if whole is not None:
        Ts, w, at = every, whole[2], whole[2] < 1.0
        mixed, e = np.array(whole[0])*w[None, :, None], whole[1]*w[:, None]
        lost, by = np.zeros((len(Ts), cut.shape[1])), np.zeros(e.shape, bool)
        if np.any(at):
            part = (1.0 - w[at])[:, None]
            mixed[:, at] += part*np.array(curves)
            e[at] += part*err
            lost[at], by[at] = part*cut, held
        curves, err, cut, held = mixed, e, lost, by
    _warn_cut_entropy(Ts, cut[:, 0], keep, "get_impurity_thermodynamics",
                      stacklevel=4)
    _warn_cut_heat(Ts, cut[:, 1], keep, "get_impurity_thermodynamics",
                   stacklevel=4)
    if any(model.E): # S^z is not conserved: its variance is not T chi
        curves, err = np.array(curves), np.array(err)
        curves[:, :, 1], err[:, 1] = np.nan, 0.0
        warnings.warn("get_impurity_thermodynamics: a transverse anisotropy E "
                      "does not conserve S^z, so Tchi_imp is not computed and "
                      "comes back as nan; S_imp and C_imp are not affected",
                      RuntimeWarning, stacklevel=4)
    _warn_mesh(Ts, err, held, len(zs), model, keep)
    if any(model.E):
        err[:, 1] = np.nan
    out = dict(T=Ts, results=[r.rows(top) for r in readers], mesh_error={},
               cut_entropy=cut[:, 0], cut_heat=cut[:, 1])
    for k, name in enumerate(("S_imp", "Tchi_imp", "C_imp")):
        out[name + "_z"] = np.array([c[:, k] for c in curves])
        out[name] = np.mean(out[name + "_z"], axis=0)
        out["mesh_error"][name] = err[:, k]
    return out


def _mesh_error(longer, shorter, cut, cut_longer, single):
    """(error, held) of the curves of thermodynamics, from their changes at
    the temperatures exp(NEAR) T, at beta_bar/sqrt(2) (longer), where every temperature is on longer chains
    with more states cut, and at beta_bar sqrt(2) (shorter). cut and
    cut_longer hold cut_entropy and cut_heat of the curves and of the longer
    chains. The error is the largest of

    - longer minus twice cut_longer: the finite chains, where the states cut
      do not hide them;
    - shorter, up to CUT_REACH times cut: the states cut from the curves
      themselves, which the shorter chains keep. held is True where this one
      is the largest;
    - with one twist (single, not above the first shells), half of shorter.
      One mesh oscillates in ln T, and at Lambda = 4 longer was up to 3.4
      times smaller than the error;
    - RING times the largest shorter next to T, up to the largest longer
      there: the finite chains where the longer ones have states cut.
      Without it an error of 0.04 in C_imp had 0.006 (Lambda = 2, a level
      with Gamma = 0.3 D, T of 0.1 to 0.3 D).

    At one T the first one can pass through zero."""
    ring = np.minimum(RING*np.max(shorter, axis=0),
                      np.max(longer[np.abs(NEAR) < 0.4], axis=0))
    here = int(np.argmin(np.abs(NEAR)))
    longer, shorter = longer[here], shorter[here]
    cut, cut_longer = cut[:, [0, 0, 1]], cut_longer[:, [0, 0, 1]]
    lost = cut_longer*np.array([2.0, 0.5, 2.0]) # a moment of 1/4 is ln 2 in S
    mesh = np.maximum(longer - lost, 0.5*shorter*single[:, None])
    mesh = np.maximum(mesh, ring)
    held = np.minimum(shorter, CUT_REACH*cut)
    return np.maximum(mesh, held), held > mesh


def _warn_mesh(Ts, err, held, nz, model, keep):
    """The warning of the mesh_error of thermodynamics above MESH_TOL."""
    bad = np.max(err, axis=1) > MESH_TOL
    if not np.any(bad):
        return
    i, k = np.unravel_index(np.argmax(err), err.shape)
    warnings.warn("get_impurity_thermodynamics: %s leave an error of about "
                  "%.2g in %s (MESH_TOL %g) between T = %.3g and %.3g; %s"
                  % ("the states cut by keep=%r" % keep if held[i, k] else
                     "the shells of a finite chain", err[i, k],
                     ("S_imp", "Tchi_imp", "C_imp")[k], MESH_TOL,
                     np.min(Ts[bad]), np.max(Ts[bad]),
                     "raise keep" if held[i, k] else
                     "a chain given by hand is one mesh, whose curve "
                     "oscillates in ln T" if model.hand is not None else
                     "raise nz, the average over the twists of the mesh"
                     if nz == 1 else "lower Lambda, or raise nz"),
                  RuntimeWarning, stacklevel=4)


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
