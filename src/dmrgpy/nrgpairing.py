"""The exact NRG of nrgspectral with a superconducting bath, Route A of
docs/nrg_pairing_plan.md: the rotated frame, at particle-hole symmetry.

The model. A Kondo spin or a spin cluster (the impurity of
nrgspectral.spin_cluster_shell) on the Wilson chain of a flat BCS band,
the model of ysr.kondo_chain and ysr.spin_chain_on_metal,

    H = H_imp + JK S_site.s_0 + sum_n t_n (f^dag_n f_{n+1} + h.c.)
        + Delta sum_n (f^dag_{n up} f^dag_{n dn} + h.c.).

The Nambu convention. Psi_n = (f_{n up}, f^dag_{n dn}) is the spinor of
site n, Delta is real, and the pairing is Delta sum_n Psi_n^dag tau_x
Psi_n, so the Bogoliubov-de Gennes (BdG) matrix of the bare chain is
h tau_z + Delta tau_x. The anomalous function of site n is the spectral
function of <<f_{n up}; f_{n dn}>>, the (1,2) element of the Nambu
spectral matrix, rho_F(w) = sum_ab (p_a + p_b) <a|f_up|b><b|f_dn|a>
delta(w - E_b + E_a). For one free site it is
(1/2)[delta(w - Delta) - delta(w + Delta)]. This module does not compute
it yet; its formula in the rotated frame is below.

The transformation. With s_n = (-1)^n, so s_0 = +1,

    f^dag_{n up} = (c^dag_{n up} + s_n c_{n dn})/sqrt2,
    f^dag_{n dn} = (c^dag_{n dn} - s_n c_{n up})/sqrt2.

It is canonical, and it maps the fermion parity of a site to itself, so
the Jordan-Wigner strings of the two frames are the same. Four identities
follow on one site and on one bond:

- The spin of a site is unchanged: f^dag_up f_dn = c^dag_up c_dn, and
  N_up - N_dn is the same in both frames. So JK S.s_0, every term of the
  impurity alone and a field are unchanged.
- The hopping between two sites of opposite s is unchanged; its anomalous
  terms cancel against their Hermitian conjugates.
- The pairing becomes a potential: f^dag_up f^dag_dn + h.c. =
  -s_n (N^c_n - 1).
- A potential becomes a pairing: N^f_n - 1 = s_n (c^dag_up c^dag_dn + h.c.).
  So an onsite energy eps_n of the band would break what follows.

With eps_n = 0 the chain of the c fermions is a normal chain,

    H = H_imp + JK S_site.s_0 + sum_n t_n (c^dag_n c_{n+1} + h.c.)
        + sum_n eps~_n N^c_n + C,   eps~_n = -Delta s_n,
        C = Delta sum_n s_n,

and its charge Q~ is conserved. We run the engine of nrgspectral on it,
unchanged, with the labels (Q~, 2Sz), Q~ the number of c electrons on
the chain sites. The engine energies are those of H - C, and C of a
shell counts the sites in it.

The full density matrix at T > 0. The engine counts every site after
shell n as four states at zero energy, which is right when the onsite
energies scale with omega_n. Here a later site k has the levels 0,
eps~_k, eps~_k and 2 eps~_k, with |eps~_k| = Delta at every n. So we
pass the staggered energies to spectral_poles as env_eps, and every
later site counts with (1 + exp(-eps~_k/T))^2. The engine energies put
an empty site at 0, the frame this factor takes, and the -1 of N - 1 is
in C. At Delta = 0 the factor is ln 4 per site and we pass nothing, so
the run is that of today. Without the factor, a spin on three Wilson
sites and a decoupled tail of one to six sites was up to 0.14 of the
peak off at T = 0.05 to 0.5 (keep 33), and 1e-15 with it. On five
coupled sites against keep=None the factor moves the error by at most
1.6e-2 of the peak, in either direction, below the error of the
truncation at Delta = 0 and the same keep, so there the two cannot be
told apart. What separates them is the change of the curve when sites
below T are added: at T = Delta/3, eight more sites moved it by 2e-3 of
the peak without the factor and by 3e-4 with it. At T = Delta/10 the
factor changes nothing we could see. The route on multiplets (nrgsu2)
has its own count and does not take env_eps yet: impurity_poles with
env_eps falls back to the abelian route, and Route A does not reach it.

The decision. Route A serves a particle-hole symmetric band. The flat
band of wilsonchain.wilson_chain(band=(-D, D)) is one by construction,
and that is the record we take the route from, never a tolerance. Its
eps_n are rounding (about 1e-15 of t_n), and we drop them. The largest
|eps_n|/|t_n| dropped goes to the info, and a value above EPS_ROUNDING
raises: that band needs Route B, which keeps the fermion parity only.
With wilson=(eps, t) given by hand there is no such record, and this
check of eps is the only guard. A complex hopping raises, since with
pairing its phase is not a gauge.

The vertex. The tip vertex of ysr.tunneling_operators on site 0, for the
tip spin a, with M = [U + sigma.S]/2,

    X^dag_a = sum_b f^dag_{0 b} M_{b a} = (A_a + B_a)/sqrt2,
    A_a = sum_b c^dag_{0 b} M_{b a},                  dQ~ = +1,
    B_a = c_{0 dn} M_{up a} - c_{0 up} M_{dn a},      dQ~ = -1.

A_a is the vertex of today written in c. Every eigenstate of the engine
has one Q~, so the cross terms of A and B vanish pair by pair. B^dag is
again a vertex of today: B^dag_up = -A_dn(-U) and B^dag_dn = A_up(-U).
The spectrum of an operator at w is that of its adjoint at -w, so

    A_X,a(w; U) = [A_a(w; U) + A_{-a}(-w; -U)]/2,

from one run with the four operators A_up and A_dn at U and at -U. For
the density of states of site 0 (operators="ldos") B^dag_up = c^dag_dn
and B^dag_dn = -c^dag_up, and two operators are enough. The sum rule
of X is half that of the four, since the cross terms change Q~ by two.
For one spin 1/2 it is the expectation value of
sum_a {X_a, X^dag_a} = U^2/2 + 3/8 - S.s_0, which is even in U and the
same in both frames. So it certifies that the Lehmann sum is complete,
not that the frame and the mirror are right; the dense test does that.
At Delta = 0 the half sum is the curve of today, by particle-hole
symmetry. The anomalous function of site n comes from the same spectra,
rho_F(w) = (s_n/2) [A_{c dn}(-w) - A_{c up}(w)] with A_{c s} that of
c^dag_{n s}. We checked it with dense matrices on every site of a Kondo
spin on three sites at T > 0, outside the tests, since it is not built.

What was checked (tests/test_nrg_pairing.py): with no truncation on
three Wilson sites, the spectrum with the constant, the poles of
X^dag_up and of X^dag_dn with U and a field, at T = 0 and T > 0, one
spin and two, and the sum rule are those of a dense diagonalization of
the physical H with the pairing written out, to 4e-14. A wrong sign of
the mirror or of the staggering moves the poles by 1e-2 to 1e-1 there.
The physical ground energy of every shell is that of the subchain, for
one to five sites, to 7e-15. The curve is that of ysr.get_stm_spectrum
(mode="ED") on ysr.kondo_chain with the gap, to 2e-14 of the peak.
Truncated, with a tail decoupled by t = 0, the result is that of the
chain without the tail at T = 0 and T > 0 to 1e-15, which tests the
environment factor. At Delta = 0 the shells are those of
nrgspectral.chain_poles on the same chain with eps = 0, bit for bit, and
under truncation the half sum is its curve to 3e-14 of the peak.
"""

import numpy as np

from . import nrgspectral, wilsonchain

EPS_ROUNDING = 1e-10 # Route A drops eps_n of the band up to this |eps_n|/|t_n|
# the engine operators whose spectra at w and at -w make X_a (module docstring)
MIRROR = {"tip": {"up": "dn(-U)", "dn": "up(-U)"},
          "ldos": {"up": "dn", "dn": "up"}}


def rotated_chain(eps, t, Delta, D=1.0):
    """The normal chain of the c fermions for the Wilson chain (eps, t) of
    a particle-hole symmetric band with the gap Delta: the onsite energies
    eps~_n = -Delta (-1)^n, the hoppings t, the constant
    C = Delta sum_n (-1)^n of all sites, and the largest |eps_n|/|t_n|
    dropped (t_n the larger hopping next to site n, D for a chain of one
    site, so that a tail decoupled by t = 0 keeps its scale). Raises when
    that ratio is above EPS_ROUNDING, which is not rounding."""
    eps, t = np.asarray(eps), np.asarray(t)
    if np.any(np.imag(t) != 0.0) or np.any(np.imag(eps) != 0.0):
        raise ValueError("the rotated frame needs a real chain: with "
                         "pairing the phase of a hopping is not a gauge")
    eps, t = np.real(eps).astype(float), np.real(t).astype(float)
    if len(eps) < 1 or len(t) != len(eps) - 1:
        raise ValueError("a Wilson chain of n sites has n energies and n-1 "
                         "hoppings, got %d and %d" % (len(eps), len(t)))
    ta = np.abs(t)
    ref = (np.maximum(np.append(ta, 0.0), np.append(0.0, ta)) if len(t)
           else np.array([abs(D)]))
    a = np.abs(eps)
    ratio = np.divide(a, ref, out=np.where(a > 0.0, np.inf, 0.0),
                      where=ref > 0.0)
    dropped = float(np.max(ratio))
    if not dropped <= EPS_ROUNDING:
        raise ValueError("the rotated frame (Route A) needs a particle-hole "
                         "symmetric band, eps_n = 0, but this chain has "
                         "|eps_n|/|t_n| = %.3g, above rounding (EPS_ROUNDING"
                         " = %g); such a band needs Route B of "
                         "docs/nrg_pairing_plan.md, which is not built yet"
                         % (dropped, EPS_ROUNDING))
    s = (-1.0)**np.arange(len(eps))
    Delta = float(Delta)
    # 0.0 - x: a zero gap gives +0.0, the eps of a normal chain to the bit
    return 0.0 - Delta*s, t.copy(), Delta*float(np.sum(s)), dropped


def pairing_shell(Delta, ns=1, site=None, Js=0.5, JK=0.2, B=0.0, U=0.0,
                  omega=1.0, operators="tip", project=None):
    """An internal building block of pairing_poles, which is the entry
    point: this shell does not see the chain, so the check of eps in
    rotated_chain does not apply to it.

    The start shell of Route A: nrgspectral.spin_cluster_shell of the
    spins and the first Wilson site, with its onsite energy -Delta, and
    for operators="tip" two more operators, A_up and A_dn at -U
    ("up(-U)", "dn(-U)"), next to those at U ("up", "dn"). The vertex is
    linear in U, so A_s(-U) = A_s(U) - U c^dag_{0 s}, formed block by
    block from the annihilators of the shell. The other keywords are
    those of spin_cluster_shell."""
    start = nrgspectral.spin_cluster_shell(
        ns=ns, site=site, Js=Js, JK=JK, B=B, U=U, eps0=0.0 - float(Delta),
        omega=omega, operators=operators, project=project)
    start.info.update(Delta=float(Delta), route="A")
    if operators != "tip":
        return start
    for name, s in (("up", 1), ("dn", -1)):
        blocks = dict(start.ops[name])
        for (lower, upper), M in start.F[s].items(): # c^dag_s = F[s]^T
            key = (upper, lower)
            blocks[key] = blocks.get(key, 0.0) - U*M.T
        anti = {lab: np.zeros((len(e), len(e))) for lab, e in start.E.items()}
        for (lo, li), M in blocks.items():
            anti[lo] += M @ M.T
            anti[li] += M.T @ M
        new = name + "(-U)"
        start.ops[new] = blocks
        start.shift[new] = start.shift[name]
        start.anti[new] = anti
    return start


def pairing_poles(ns=1, n=20, site=None, Js=0.5, JK=0.2, Delta=0.1,
                  Lambda=4.0, D=1.0, B=0.0, z=0.0, mesh="mean", wilson=None,
                  U=0.0, keep=400, T=0.0, operators="tip", project=None,
                  **kwargs):
    """Raw poles of the STM spectrum of ns spins on the Wilson chain of a
    flat BCS band with the gap Delta, by Route A (module docstring). The
    keywords are those of nrgspectral.chain_poles, with Delta added: the
    chain is wilsonchain.wilson_chain(n, Lambda, (-D, D), z, mesh), or
    wilson=(eps, t), and extra keywords go to nrgspectral.spectral_poles.
    The poles are raw (bins_per_decade=None), since the logarithmic mesh
    of |w| does not resolve the gap edge.

    With wilson= there is no record of the band, and the check of its eps
    (rotated_chain) is the only guard of the route. The full density
    matrix at T > 0 counts the staggered energies of the later sites
    (spectral_poles, env_eps).

    Returns omega, weight, info: the poles of
    sum_a A_X,a(w) = sum_a sum_ij (p_i + p_j) |<i|X^dag_a|j>|^2
    delta(w - E_i + E_j), the spectrum of nrgspectral.chain_poles with
    the physical vertex. info holds
    - route: "A", and Delta;
    - by_spin: {"up": (omega, weight), "dn": (omega, weight)}, each tip
      spin alone;
    - sum_rule: sum_a Tr[rho {X_a, X^dag_a}] on the start shell, and
      total, the sum of the weights, equal to it up to rounding;
    - constant: C of the last shell, Delta times the sum of (-1)^n over
      its sites, and E0: the physical ground energy of every shell, the
      engine's plus its C;
    - eps_dropped: the largest |eps_n|/|t_n| of the band dropped;
    - eps, t: the rotated chain, eps[0] = -Delta on site 0;
    - result: the nrgspectral.NRGSpectrum of the run with the engine
      operators (by_operator, spectrum and labels (Q~, 2Sz) of the last
      shell, relative to its ground energy, and the rest)."""
    if "bins_per_decade" in kwargs:
        raise ValueError("pairing_poles returns raw poles; the mesh of a "
                         "gapped bath is not built yet")
    for key in ("shells", "env_eps"):
        if key in kwargs:
            raise ValueError("pairing_poles builds the rotated chain and its "
                             "shells itself, so it does not take %s=" % key)
    if operators not in MIRROR:
        raise ValueError("operators must be one of %s, got %r"
                         % (sorted(MIRROR), operators))
    if wilson is None:
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                          mesh=mesh)
    else:
        eps, t = (np.asarray(x) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
    ec, t, _, dropped = rotated_chain(eps, t, Delta, D=D)
    omega = np.sqrt(Lambda)*abs(t[0]) if n > 1 and t[0] != 0 else D
    start = pairing_shell(Delta, ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
                          omega=omega, operators=operators, project=project)
    # the environment of the full density matrix (module docstring); at a
    # zero gap it is ln 4 per site, today's count, and nothing is passed
    env = ec[1:] if float(Delta) != 0.0 else None
    r = nrgspectral.spectral_poles(start, ec[1:], t, keep=keep, T=T,
                                   bins_per_decade=None, env_eps=env,
                                   **kwargs)
    by_spin = {}
    for a, m in MIRROR[operators].items():
        w1, W1 = r.by_operator[a]
        w2, W2 = r.by_operator[m]
        by_spin[a] = (np.concatenate([w1, -w2]),
                      0.5*np.concatenate([W1, W2]))
    om = np.concatenate([by_spin[a][0] for a in ("up", "dn")])
    wt = np.concatenate([by_spin[a][1] for a in ("up", "dn")])
    # each engine operator enters the half sums once ("tip") or twice
    uses = 2.0 if operators == "ldos" else 1.0
    C = float(Delta)*np.cumsum((-1.0)**np.arange(n))[:r.nshells]
    info = dict(route="A", Delta=float(Delta), by_spin=by_spin,
                total=float(np.sum(wt)),
                sum_rule=None if r.sum_rule is None else 0.5*uses*r.sum_rule,
                constant=float(C[-1]), E0=r.E0 + C, eps_dropped=dropped,
                eps=ec, t=t, result=r)
    return om, wt, info
