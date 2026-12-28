"""Spectral functions of a spin cluster on a Wilson chain by the numerical
renormalization group (NRG), with the complete basis of discarded states
and the full density matrix: the STM spectrum dI/dV of ysr.py at T = 0 and
T > 0. Milestones N0 and N1 of docs/nrg_mps_kondo_plan.md.

The model. ns spins 1/2 with a Heisenberg exchange Js, one of them (site)
Kondo coupled by JK to the first site of a Wilson chain,

    H = Js sum_i S_i.S_{i+1} + JK S_site.s_0 + B sum_i S^z_i
        + sum_n eps_n N_n + sum_n t_n (f^dag_n f_{n+1} + h.c.),

the Hamiltonian of ysr.spin_chain_on_metal, and for ns = 1 that of
ysr.kondo_chain at Delta = 0 (the spin is a bare doublet here, the chains
of ysr hold it as a penalized fermion site, whose low states are the
same). S= makes the spins larger, with the anisotropy Dz (S^z)^2. JK is
the coupling on the chain, as ysr takes it. The operators are
the tunneling vertices of ysr.tunneling_operators,

    X^dag_sigma = sum_s' f^dag_{0 s'} [U delta + sigma.S_site]_{s' sigma}/2,

and the result is

    A(w) = sum_sigma sum_ab (p_a + p_b) |<a|X^dag_sigma|b>|^2
                                        delta(w - E_a + E_b),

the spectral function of the anticommutator, which at T = 0 is
sum_sigma [A^e_sigma(w) + A^h_sigma(-w)] of ysr.py, the dI/dV of a normal
tip in units of 2 pi T0^2 per unit of tip density of states. At T > 0 it
is the spectrum of the sample at T; the thermal broadening by the Fermi
function of the tip is not included.

The iteration. The start shell is the spins with the Wilson site 0,
diagonalized exactly in blocks of the bath charge Q and 2 S^z_tot. Site
n+1 is added as in nrgthermo (its block Hamiltonian, with the
Jordan-Wigner sign (-1)^Q of the old state on f_{n+1}); every shell keeps
all its eigenvalues and eigenvectors, the lowest `keep` states are kept
(the cut moved up past near degenerate partners), and the rest are
discarded; the start shell is cut by `keep0`, by default `keep` as well. An operator on the first sites is carried as O x 1 into the
next product basis, with no sign. Together, the discarded states of every
shell and all states of the last one are a complete basis of the Fock
space of the whole chain (Anders and Schiller, cond-mat/0604517), in
which each state is approximated as an eigenstate with the energy of its
shell.

The density matrix. With the complete basis the density matrix is the
full one of Weichselbaum and von Delft (cond-mat/0607497),

    rho = sum_n sum_{s in D_n, e} 4^(N-n) exp(-E_s^n/T)/Z |s e; n><s e; n|,

e running over the 4^(N-n) states of the sites after shell n, and
Z = sum_n 4^(N-n) sum_{s in D_n} exp(-E_s^n/T). A backward pass gives its
reduced density matrix R^n on every shell: diagonal on the discarded
states, and on the kept ones the trace over the next site of R^{n+1}.
The count 4^(N-n) takes every later site at zero energy, which is right
when its onsite energy scales with omega_n. A chain whose onsite
energies do not, as the staggered energies of a gapped bath in the
rotated frame (nrgpairing), passes them as env_eps to spectral_poles,
and every later site k then counts with its own partition function
(1 + exp(-eps_k/T))^2 (_environment); env_logz gives the log of that
function for any site, as Route B of nrgpairing needs for a site with
a pairing. At
T = 0 rho is the equal mixture of the ground manifold of the last shell,
the states within deg_tol*omega_N of its ground energy, which on a
symmetric band can hold several values of Q.

The Lehmann sum. Since B = sum_n (P_n B P_n + P_n B Q_n + Q_n B P_n) for
the projectors P_n on the discarded states of shell n and Q_n on its kept
ones, every pair (a, b) of states of shell n that are not both kept
contributes one pole at E_a - E_b with the weight

    X^dag_ab [ (X^dag R^n)_ab + (R^n X^dag)_ab ],

the electron part and the hole part of the anticommutator. The weights of
the kept-discarded pairs carry the off-diagonal elements of R^n, so a
single weight can be negative. The sum of all weights is
sum_sigma Tr[rho {X_sigma, X^dag_sigma}] exactly, at any keep and T
(Peters, Pruschke and Anders, cond-mat/0607494): the result holds the sum
rule computed on the start shell from rho (sum_rule) next to the total
weight, and their difference is roundoff.

The poles of all shells are binned on a logarithmic mesh of |w|
(bins_per_decade), the poles below w_min into one bin at w = 0, and
broadened with the log-Gaussian kernel of ysrtk.zaverage.broaden_poles.
The twist average (nz meshes z = k/nz) is stm_spectrum.

From poles to a curve (curve). At T = 0 the curve below the last shell
is that of the kernel and not of the spectrum (it falls to 0.86 of the
plateau below omega_N), while past the fixed point the spectrum no
longer changes; so every |w| below FLOOR*omega_N is read at that energy,
with one floor for all the meshes of a twist average, since each mesh
read at its own omega_N sits at the same place of its comb (1.93 instead
of 1.00). At T > 0 the NRG keeps the weight inside |w| < T but not its
shape: on the free chain at T = 3.5e-4 the poles below 1e-7 carry 250
times too much weight, while the weight inside |w| < T is right to
0.15%, and the kernel with omega0 = T dips to 0.68 of a flat density
inside |w| < T for the exact density of states as well. STM measures
dI/dV = int dw A(w) [-f'(w - eV)] with the Fermi function of the tip,
which averages over that window, and this is what thermal_didv returns:
on the free chain it gives the exact density of states of the same
chains to 0.3% at every bias.

Long chains. At B = 0 the spectra of the blocks (Q, 2Sz) and (Q, -2Sz)
are set to their mean at every shell, as in nrgthermo, since roundoff
would otherwise split the two members of a free moment and act as a
field once omega_N falls below it.

What was checked (tests/test_nrgspectral.py): with no truncation the
poles are those of a dense diagonalization of the same model, at T = 0
and T > 0, one spin and several; with a decoupled tail (t = 0 after the
first sites) the truncated result is the untruncated one of the short
chain, which tests the backward pass and the kept-discarded terms; the
sum rule holds to roundoff at small keep; the poles of the tip vertex on
kondo_chain agree with its ED dynamical correlator; at J = 0 the spectrum
is (U^2/2 + 3/8) times the density of states per spin of the first site.
"""

import fractions
import warnings

import numpy as np

from . import capabilities, nrgdevice, wilsonchain
from .nrgthermo import (_NLOC, _S2LOC, _CLOC, _components,
                        _block_hamiltonian, _shifted)

LOG4 = np.log(4.0)


def _weight(M, X):
    """The Lehmann weights Re[conj(M) X] of the block M = <out|O|in> of
    an operator, X = M R_in + R_out M (or one half of it) with the
    density matrices R of the full density matrix. For a real M this is
    M*X, the same arrays (conj and real of a real array are the array
    itself), so a real run is the old one bit for bit. With a complex H
    (a pairing with a phase, iterate with a complex delta) R is complex
    Hermitian and the weight of one pole is conj(M_ab) (M R)_ab, whose
    imaginary parts cancel in the sum over a block, Tr(M^dag M R) being
    real; the real part is the average with the time-reversed run, which
    has the same spectrum."""
    return (M.conj()*X).real


def _shells_dtype(shells):
    """complex when the forward pass ran with a complex pairing (iterate
    marks every shell), else float."""
    return complex if getattr(shells[0], "complex", False) else float


DEG_TOL = 1e-4 # ground manifold at T = 0: within DEG_TOL*omega_N (module docstring)
MAX_START_SPINS = 10 # the start shell is dense, 4*2^ns states


class StartShell(object):
    """The first shell of the iteration, every eigenstate of it, by label
    lab = (Q, 2Sz).

    E: {lab: energies, ascending}. F: {s: {(lower, upper): matrix}} with
    <lower|f_{last s}|upper> between all states, f of the last site of the
    shell, s = +1 (up) or -1 (dn), upper = lower + (1, s). ops: {name:
    {(out, in): matrix}}, the creation-like operators whose spectra are
    computed, between all states, and shift: {name: (dQ, d2Sz)}, with
    out = in + shift. anti: {name: {lab: matrix}}, the anticommutator
    {O, O^dag} of each operator in the same basis, for the sum rule (None
    when it cannot be computed exactly on the shell). omega is the energy
    scale of the shell. The parity (-1)^Q must be the fermion parity of
    the shell, in the ordering in which the next sites come after it.

    F2 (None for one bath) is F of a second bath channel, the orbital
    that couples to a second Wilson chain: the shell then starts two
    channels, and iterate takes the sites of the two chains interleaved
    (iterate, "Two channels"). F3 (None for one or two baths, and only
    with F2) is F of a third bath channel, with a third Wilson chain
    (iterate, "Three channels").

    Sp (None when it is not known) is the total S^+ between the
    eigenstates, {(lab, up): <up|S^+|lab>} with up = lab + (0, 2). The
    route on spin multiplets (nrgsu2, impurity_poles with su2) needs it,
    and the abelian route does not read it.

    D (None by default) is dH/dx on the shell in its eigenbasis, {lab:
    matrix}, the seed of the slopes of adaptive broadening for a shell
    whose block holds Wilson sites (the hand-over shell of nrgmps and
    nrgclustermps, _shell_from_dense with dH); iterate(dz=) starts from it
    (_start_slopes).
    obs (None by default) are static observables of the shell, {name:
    {lab: matrix}}, Hermitian operators that keep the labels, between all
    states of each label; spectral_poles returns their expectation
    values by the full density matrix, Tr(R^0 O), as r.expectation (the
    Josephson current of nrgpairing.junction_poles).

    down (None by default) is set by fermion_impurity_shell when the spin
    flip is not a symmetry of the shell with its operators, as in a magnetic
    field (staggered also): {name of
    a spin-up operator: (blocks, shift, anti) of its spin-down partner},
    without the operators whose partner is not known. impurity_didv and
    nrgpairing.junction_poles sum both spins then, instead of twice the
    spin up."""

    def __init__(self, E, F, ops, shift, anti=None, omega=1.0, info=None,
                 F2=None, Sp=None, F3=None, D=None, obs=None):
        if F3 is not None and F2 is None:
            raise ValueError("a third bath (F3) needs a second one (F2)")
        self.E, self.F, self.ops, self.shift = E, F, ops, shift
        self.anti, self.omega = anti, float(omega)
        self.info = {} if info is None else info
        self.F2 = F2
        self.F3 = F3
        self.Sp = Sp
        self.D = D
        self.obs = obs
        self.down = None

    @property
    def channels(self):
        """The number of bath channels the shell starts, 1, 2 or 3."""
        return len(_baths(self))


def _baths(start):
    """The annihilators of the last site of each bath channel of a start
    shell (StartShell, or nrgsu2.SU2Start): [F], [F, F2] or
    [F, F2, F3]."""
    out = [start.F]
    for key in ("F2", "F3"):
        x = getattr(start, key, None)
        if x is None:
            break
        out.append(x)
    return out


def _local_site():
    """c_up, c_dn on |0>, |up>, |dn>, |up dn> (nrgthermo's basis)."""
    c = {}
    for s in (1, -1):
        m = np.zeros((4, 4))
        for (a1, a2), v in _CLOC[s].items():
            m[a1, a2] = v
        c[s] = m
    return c


def _heisenberg_cluster(ns, Js, B, S=None, Dz=0.0):
    """H of ns spins (Js S_i.S_{i+1} + B sum S^z_i + sum Dz_i (S^z_i)^2) in
    the product basis (index 0 = every spin up), its S^z_i and S^+_i, and
    2S^z of every basis state. The spins are 1/2 (S=None), or S, a number
    or one value per spin; Dz likewise."""
    s = _spin_values(ns, S)
    dims = [k + 1 for k in s] # s holds 2S_i
    d = [float(x) for x in np.broadcast_to(np.asarray(Dz, dtype=float), (ns,))]

    def spin(o, i):
        return np.kron(np.kron(np.eye(int(np.prod(dims[:i]))), o),
                       np.eye(int(np.prod(dims[i+1:]))))

    Sz, Sp = [], []
    for i in range(ns):
        m = 0.5*np.arange(s[i], -s[i] - 1, -2)
        j = 0.5*s[i]
        Sz.append(spin(np.diag(m), i)) # S^+|m> = sqrt(j(j+1) - m(m+1))|m+1>
        Sp.append(spin(np.diag(np.sqrt(j*(j + 1) - m[1:]*(m[1:] + 1)), 1), i))
    H = np.zeros(Sz[0].shape)
    for i in range(ns - 1):
        H = H + Js*(Sz[i] @ Sz[i+1] + 0.5*(Sp[i] @ Sp[i+1].T
                                            + Sp[i].T @ Sp[i+1]))
    for i in range(ns):
        H = H + B*Sz[i]
        if d[i] != 0.0:
            H = H + d[i]*(Sz[i] @ Sz[i])
    s2 = 2*np.sum([np.diag(o) for o in Sz], axis=0)
    return H, Sz, Sp, [int(round(x)) for x in s2]


def _spin_values(ns, S):
    """2S of each of the ns spins, from S=None (1/2), one value ("1", "3/2",
    a number) or one per spin; with 4 prod(2S_i + 1) states, the start shell
    must not be above that of MAX_START_SPINS spins 1/2."""
    many = isinstance(S, (list, tuple, np.ndarray))
    if many and len(S) != ns:
        raise ValueError("S holds %d values for %d spins" % (len(S), ns))
    out = []
    for x in (S if many else [0.5 if S is None else S]*ns):
        k = 2*fractions.Fraction(str(x))
        if k.denominator != 1 or k < 1:
            raise ValueError("S must be 1/2, 1, 3/2, ..., got %r" % (x,))
        out.append(int(k))
    if np.prod([k + 1.0 for k in out]) > 2**MAX_START_SPINS:
        raise ValueError("the start shell is dense, and the spins %s have "
                         "more than %d states"
                         % ([str(fractions.Fraction(k, 2)) for k in out],
                            2**MAX_START_SPINS))
    return out


def _anisotropic(ns, S, Dz):
    """Whether Dz splits a spin of the cluster (it is a constant at 1/2)"""
    d = np.broadcast_to(np.asarray(Dz, dtype=float), (ns,))
    return any(k > 1 and x != 0.0 for k, x in zip(_spin_values(ns, S), d))


def spin_cluster_shell(ns=1, site=None, Js=0.5, JK=0.2, B=0.0, U=0.0,
                       eps0=0.0, omega=1.0, operators="tip", project=None,
                       S=None, Dz=0.0):
    """The exact start shell: ns spins 1/2 (index 0 = up) and the first
    Wilson site, with the Hamiltonian of the module docstring restricted
    to them (eps0 the onsite energy of the Wilson site). S makes them
    larger spins (one value, or one per spin), with the anisotropy
    Dz (S^z)^2 of each, a number or one per spin. site (default
    ns-1, the end spin, as in ysr.spin_chain_on_metal) is the spin under
    the tip and the one Kondo coupled. operators="tip" gives the two
    vertices "up" and "dn" of ysr.tunneling_operators (X^dag_sigma, with
    U); "ldos" gives f^dag_{0 sigma}, the local density of states of the
    first Wilson site; "spin" gives "Sz" and "S+", S^z and S^+ of the
    spin site, whose spectra are those of the commutator (spectral_poles,
    spin_spectrum); "spins" gives S^z and S^+ of every spin i,
    "s<i>_Sz" and "s<i>_S+", for the cross spectra of spin_correlations
    (not with project). omega is the scale of the shell, for its
    truncation.

    project=k keeps only the k lowest states of the bare spin chain (the
    shortcut of the plan's section on where exact NRG stops: the cut
    states then take no part in the Kondo flow); S_site is projected onto
    them. None keeps all 2^ns."""
    ns = int(ns)
    if not 1 <= ns <= MAX_START_SPINS:
        raise ValueError("spin_cluster_shell: 1 <= ns <= %d, got %r"
                         % (MAX_START_SPINS, ns))
    if site is None:
        site = ns - 1
    if site != int(site) or not 0 <= site < ns:
        raise ValueError("site must be one of the spins 0..%d, got %r"
                         % (ns - 1, site))
    site = int(site)
    Hc, Sz, Sp, s2 = _heisenberg_cluster(ns, Js, B, S=S, Dz=Dz)
    Szs, Sps = Sz[site], Sp[site]
    if project is not None:
        if operators == "spins":
            raise ValueError("operators=\"spins\" does not take project=")
        Hc, Szs, Sps, s2 = _project_cluster(Hc, Szs, Sps, s2, int(project))
    return cluster_shell(Hc, s2, Szs, Sps, JK=JK, U=U, eps0=eps0,
                         omega=omega, operators=operators,
                         info=dict(ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
                                   eps0=eps0, operators=operators,
                                   project=project, S=S, Dz=Dz),
                         spins=list(zip(Sz, Sp)))


def _project_cluster(Hc, Sz, Sp, s2, k):
    """The k lowest eigenstates of the cluster Hamiltonian Hc, found in
    blocks of 2S^z (s2 the 2S^z of each basis state), and Sz, Sp and Hc
    written in them. The cut is not moved past degenerate partners: k has
    to close a multiplet, which is checked."""
    s2 = np.asarray(s2)
    E, vecs, lab = [], [], []
    for m in sorted(set(s2.tolist())):
        ix = np.where(s2 == m)[0]
        e, v = np.linalg.eigh(Hc[np.ix_(ix, ix)])
        for j in range(len(e)):
            u = np.zeros(len(s2))
            u[ix] = v[:, j]
            E.append(e[j])
            vecs.append(u)
            lab.append(int(m))
    order = np.argsort(E, kind="stable")
    E = np.asarray(E)[order]
    if not 1 <= k <= len(E):
        raise ValueError("project must be between 1 and %d" % len(E))
    if k < len(E) and E[k] - E[k-1] < 1e-10*max(1.0, abs(E[k])):
        raise ValueError("project=%d splits a degenerate multiplet of the "
                         "spin chain" % k)
    P = np.array([vecs[j] for j in order[:k]]).T
    return (np.diag(E[:k]), P.T @ Sz @ P, P.T @ Sp @ P,
            [lab[j] for j in order[:k]])


def cluster_shell(Hc, s2, Sz, Sp, JK=0.2, U=0.0, eps0=0.0, omega=1.0,
                  operators="tip", info=None, spins=None):
    """The start shell of any spin cluster: Hc its Hamiltonian in a basis
    of S^z eigenstates (s2 their 2S^z), Sz and Sp the S^z and S^+ of the
    spin under the tip, which is also the one coupled by JK S.s_0 to the
    first Wilson site (onsite energy eps0). operators, omega: see
    spin_cluster_shell; operators="spins" needs spins, the pairs
    (S^z, S^+) of every spin of the cluster in the basis of Hc."""
    ops_all = _spin_ops_all(operators, spins)
    m = Hc.shape[0]
    I4 = np.eye(4)
    cl = _local_site()
    c = {s: np.kron(np.eye(m), cl[s]) for s in (1, -1)}
    nloc = c[1].T @ c[1] + c[-1].T @ c[-1]
    szl = 0.5*(c[1].T @ c[1] - c[-1].T @ c[-1])
    spl = c[1].T @ c[-1] # s^+ = f^dag_up f_dn
    S_z, S_p = np.kron(Sz, I4), np.kron(Sp, I4)
    S_m = S_p.T
    H = np.kron(Hc, I4) + eps0*nloc
    H = H + JK*(S_z @ szl + 0.5*(S_p @ spl.T + S_m @ spl))
    one = np.eye(4*m)
    cd = {s: c[s].T for s in (1, -1)}
    if operators == "spin":
        ops, shift = spin_operators(S_z, S_p)
    elif operators == "spins":
        ops, shift = ops_all(I4)
    else:
        if operators == "tip":
            ops = {"up": 0.5*(cd[1] @ (U*one + S_z) + cd[-1] @ S_p),
                   "dn": 0.5*(cd[1] @ S_m + cd[-1] @ (U*one - S_z))}
        else:
            ops = {"up": cd[1], "dn": cd[-1]}
        shift = {"up": (1, 1), "dn": (1, -1)}
    labels = [(_NLOC[a], int(s2[k]) + _S2LOC[a])
              for k in range(m) for a in range(4)]
    return _shell_from_dense(H, labels, c, ops, shift, omega, info=info)


OPERATORS = ("tip", "ldos", "spin", "spins") # the operators of cluster_shell


def _spin_ops_all(operators, spins):
    """The check of operators and spins of cluster_shell (both modules),
    and a function of the identity of the added site that gives the
    operators of operators="spins": S^z and S^+ of every spin i, as
    "s<i>_Sz" and "s<i>_S+" (spin_operators)."""
    if operators not in OPERATORS:
        raise ValueError("operators must be \"tip\", \"ldos\", \"spin\" or "
                         "\"spins\", got %r" % (operators,))
    if operators == "spins" and not spins:
        raise ValueError("operators=\"spins\" needs spins, the pairs "
                         "(S^z, S^+) of the spins of the cluster")

    def build(I4):
        ops, shift = {}, {}
        for i, (z, p) in enumerate(spins):
            o, sh = spin_operators(np.kron(z, I4), np.kron(p, I4),
                                   name="s%d_" % i)
            ops.update(o)
            shift.update(sh)
        return ops, shift
    return build


def spin_operators(S_z, S_p, name=""):
    """The two operators of the spectrum of a spin and their shifts:
    name + "Sz", S^z (shift (0, 0)), and name + "S+", S^+ (shift (0, 2)),
    the matrices S_z and S_p as given. Both keep the fermion parity, so
    spectral_poles gives the spectrum of their commutator and its halves
    (spin_spectrum reads them)."""
    return ({name + "Sz": S_z, name + "S+": S_p},
            {name + "Sz": (0, 0), name + "S+": (0, 2)})


def tunneling_tips(u, b, Sz, Sp):
    """The tip vertices of a tip on an impurity spin S_tip (Sz, Sp its S^z
    and S^+ on the impurity) that tunnels into the first site of the
    channels a with the amplitudes u_a (potential) and b_a (exchange),

        X^dag_sigma = sum_a sum_s' f^dag_{a,0,s'} [u_a delta + b_a sigma.S_tip]_{s' sigma}/2,

    as the terms of channel_spin_shell: {"up": [(a, s', M)], "dn": [...]}.
    With one channel, u = U and b = 1 this is X^dag of cluster_shell."""
    u, b = np.atleast_1d(u).astype(float), np.atleast_1d(b).astype(float)
    if u.shape != b.shape or u.ndim != 1:
        raise ValueError("u and b need one value per channel, got %r and %r"
                         % (u, b))
    one = np.eye(Sz.shape[0])
    up, dn = [], []
    for a in range(len(u)):
        up += [(a, 1, 0.5*(u[a]*one + b[a]*Sz)), (a, -1, 0.5*(b[a]*Sp))]
        dn += [(a, 1, 0.5*(b[a]*Sp.T)), (a, -1, 0.5*(u[a]*one - b[a]*Sz))]
    return {"up": up, "dn": dn}


def _impurity_labels(labels, m):
    """(Q, 2Sz) of each basis state of an impurity, from (Q, 2Sz) pairs
    or from 2Sz alone (Q = 0)."""
    if len(labels) != m:
        raise ValueError("labels needs one entry per impurity state, %d, "
                         "got %d" % (m, len(labels)))
    out = []
    for x in labels:
        q, s2 = (0, x) if np.ndim(x) == 0 else x
        if q != int(q) or s2 != int(s2):
            raise ValueError("labels are integers (Q, 2Sz) or 2Sz, got %r"
                             % (x,))
        out.append((int(q), int(s2)))
    return out


def _matrix_shift(M, lab):
    """The (dQ, d2Sz) of an impurity matrix M on the labels lab, None for a
    zero M; raises if M has entries of several shifts."""
    rows, cols = np.nonzero(M)
    d = {(lab[i][0] - lab[j][0], lab[i][1] - lab[j][1])
         for i, j in zip(rows, cols)}
    if len(d) > 1:
        raise ValueError("an impurity matrix mixes the shifts %s of "
                         "(Q, 2Sz)" % sorted(d))
    return d.pop() if d else None


@capabilities.experimental("stm.nrg_cluster")
def channel_spin_shell(Hc, labels, spins, J, tips=None, eps0=0.0,
                       omega=1.0, info=None, _Splus=None):
    """The exact start shell of an impurity with K = 1 or 2 bath channels:
    the impurity, the first Wilson site a0 of each channel a, and

        H = Hc + sum_a [J_a S_a.s_{a,0} + eps0_a N_{a,0}],

    with the sites in the order impurity, 0_0, 1_0 (the Jordan-Wigner
    order). Hc is the impurity Hamiltonian (m x m, real) in a basis of
    definite labels (Q, 2Sz), or 2Sz alone for Q = 0 (the fermion parity
    (-1)^Q of the impurity enters the sign of f_{a,0}); spins is the list
    of the K vector operators S_a as pairs (S^z_a, S^+_a), m x m; J the
    K couplings; eps0 one onsite energy, or one per channel.

    tips: {name: [(a, s, M), ...]}, the operators sum f^dag_{a,0,s} M
    whose spectra are computed, M an impurity matrix that conserves Q
    (tunneling_tips gives the vertices of a tip on an impurity spin); by
    default the local density of states of each site a0, "f<a>_up". The
    terms of one operator must change (Q, 2Sz) by the same amount.

    With K = 2 the shell starts two channels (StartShell.F2) and the
    sites of the chains go to spectral_poles interleaved (channel_poles).
    With K = 1, a spin of S = 1/2 and the tips of tunneling_tips(U, 1)
    this is cluster_shell.

    _Splus (channel_thermo): the total S^+ of the impurity, m x m; the
    shell then holds the total S^+ of the impurity and the sites (Sp),
    which nrgsu2.multiplets reads. The rest of it is unchanged."""
    Hc = np.asarray(Hc, dtype=float)
    m = Hc.shape[0]
    if Hc.shape != (m, m):
        raise ValueError("Hc must be a square matrix, got shape %r"
                         % (Hc.shape,))
    lab = _impurity_labels(labels, m)
    K = len(spins)
    if K not in (1, 2):
        raise ValueError("spins holds one vector operator per channel, 1 or "
                         "2 of them, got %d" % K)
    Szs, Sps = [], []
    for x in spins:
        if len(x) != 2:
            raise ValueError("each entry of spins is the pair (Sz, Sp)")
        Szs.append(np.asarray(x[0], dtype=float))
        Sps.append(np.asarray(x[1], dtype=float))
        if Szs[-1].shape != (m, m) or Sps[-1].shape != (m, m):
            raise ValueError("the spin matrices must be %d x %d" % (m, m))
    J = np.broadcast_to(np.asarray(J, dtype=float), (K,))
    eps0 = np.broadcast_to(np.asarray(eps0, dtype=float), (K,))
    if tips is None:
        tips = {"f%d_up" % a: [(a, 1, np.eye(m))] for a in range(K)}
    shift = {}
    for name, terms in tips.items():
        if not terms:
            raise ValueError("the tip %r has no terms" % (name,))
        sh = set()
        for a, s_, M in terms:
            if a not in range(K) or s_ not in (1, -1):
                raise ValueError("a term of %r is (channel 0..%d, spin +1 or "
                                 "-1, M), got (%r, %r)" % (name, K - 1, a, s_))
            M = np.asarray(M, dtype=float)
            if M.shape != (m, m):
                raise ValueError("M of %r must be %d x %d" % (name, m, m))
            d = _matrix_shift(M, lab)
            if d is not None and d[0] != 0:
                raise ValueError("M of %r changes the impurity charge; only "
                                 "a charge-conserving M is taken" % (name,))
            if d is not None:
                sh.add((1, s_ + d[1]))
        if len(sh) != 1:
            raise ValueError("the terms of %r change (Q, 2Sz) by %s; one "
                             "operator needs one shift" % (name, sorted(sh)))
        shift[name] = sh.pop()
    cl = _local_site()
    P4 = np.diag([1.0, -1.0, -1.0, 1.0])
    I4 = np.eye(4)
    Pimp = np.diag([(-1.0)**q for q, _ in lab])
    nloc = 4**K
    c = []
    for a in range(K): # f_{a,0}: the parity of the impurity and of the
        # sites before it, then the site, then the identity on those after
        left = Pimp if a == 0 else np.kron(Pimp, P4)
        c.append({s: np.kron(left, cl[s] if a == K - 1
                             else np.kron(cl[s], I4)) for s in (1, -1)})
    one = np.eye(m*nloc)
    H = np.kron(Hc, np.eye(nloc))
    for a in range(K):
        S_z, S_p = np.kron(Szs[a], np.eye(nloc)), np.kron(Sps[a], np.eye(nloc))
        S_m = S_p.T
        n_a = c[a][1].T @ c[a][1] + c[a][-1].T @ c[a][-1]
        sz_a = 0.5*(c[a][1].T @ c[a][1] - c[a][-1].T @ c[a][-1])
        sp_a = c[a][1].T @ c[a][-1] # s^+ = f^dag_up f_dn
        H = H + eps0[a]*n_a
        H = H + J[a]*(S_z @ sz_a + 0.5*(S_p @ sp_a.T + S_m @ sp_a))
    ops = {}
    for name, terms in tips.items():
        O = 0.0*one
        for a, s_, M in terms:
            O = O + c[a][s_].T @ np.kron(np.asarray(M, dtype=float),
                                         np.eye(nloc))
        ops[name] = O
    locs = [(x,) for x in range(4)] if K == 1 else \
        [(x, y) for x in range(4) for y in range(4)]
    labels = [(q + sum(_NLOC[x] for x in loc), s2 + sum(_S2LOC[x] for x in loc))
              for q, s2 in lab for loc in locs]
    out = dict(info or {}, channels=K)
    c2 = c[1] if K == 2 else None
    if _Splus is None:
        return _shell_from_dense(H, labels, c[0], ops, shift, omega, info=out,
                                 c2=c2)
    from . import nrgsu2
    Splus = np.kron(np.asarray(_Splus, dtype=float), np.eye(nloc))
    for x in c: # s^+ = f^dag_up f_dn of each site
        Splus = Splus + x[1].T @ x[-1]
    return nrgsu2._dense_spin_shell(H, labels, c[0], ops, shift, Splus, omega,
                                    out, c2=c2)


def _shell_from_dense(H, labels, c, ops, shift, omega, info=None, anti=None,
                      block_tol=1e-12, c2=None, mod=None, dH=None, c3=None,
                      obs=None):
    """Block-diagonalize a dense shell Hamiltonian H by the labels of its
    basis and write f (c[s], the last site) and the operators in the
    eigenbasis. anti ({name: dense matrix}) is the anticommutator of each
    operator in the same basis; by default it is computed from the
    matrices, which is exact when the basis is the whole space of the
    shell. H may couple two labels by at most block_tol relative to its
    largest element, and that part is dropped (info["off_block"]). c2:
    f of the last site of a second channel (StartShell.F2), or None.
    mod (2 on Route B of docs/nrg_pairing_plan.md): the labels are
    (Q mod 2, 2Sz) and are added by _shifted with it, and the shell
    records it in info["charge_mod"], which iterate reads. mod may be the
    pair of _shifted, (that or None, 4) for an impurity with a transverse
    anisotropy, whose labels are (Q, 2Sz mod 4); the second one is
    info["spin_mod"].
    dH (None by default): dH/dx in the same basis, the seed of the
    slopes (StartShell.D), rotated block by block as H; its part between
    two labels is dropped as that of H (info["off_block_dH"]).
    c3: f of the last site of a third channel (StartShell.F3). obs (None
    by default): {name: dense Hermitian matrix} of static observables that
    keep the labels, rotated block by block (StartShell.obs); a part
    between two labels above block_tol raises."""
    idx = {}
    for k, lab in enumerate(labels):
        idx.setdefault(lab, []).append(k)
    idx = {lab: np.array(v) for lab, v in idx.items()}
    lab_of = np.empty(len(labels), dtype=object)
    for k, lab in enumerate(labels):
        lab_of[k] = lab
    same = np.array([[a == b for b in labels] for a in labels])
    off = float(np.max(np.abs(H[~same]), initial=0.0))
    if off > block_tol*max(1.0, np.max(np.abs(H))):
        raise RuntimeError("the start shell Hamiltonian is not block "
                           "diagonal in (Q, 2Sz): %.2e off the blocks" % off)
    info = {} if info is None else dict(info)
    info["off_block"] = off
    cmod, smod = mod if isinstance(mod, tuple) else (mod, None)
    if cmod is not None:
        info["charge_mod"] = cmod
    if smod is not None:
        info["spin_mod"] = smod
    E, V = {}, {}
    for lab, ix in idx.items():
        e, v = np.linalg.eigh(H[np.ix_(ix, ix)])
        E[lab], V[lab] = e, v

    def blocks(O, dlab):
        out = {}
        for li, ixi in idx.items():
            lo = _shifted(li, dlab, mod)
            if lo not in idx:
                continue
            M = O[np.ix_(idx[lo], ixi)]
            if np.any(M):
                out[(lo, li)] = V[lo].conj().T @ M @ V[li]
        return out

    def annihilator(cc):
        out = {}
        for s in (1, -1): # <lower|f_s|upper>, upper = lower + (1, s)
            out[s] = dict(blocks(cc[s], (-1, -s)).items())
        return out

    F = annihilator(c)
    F2 = None if c2 is None else annihilator(c2)
    F3 = None if c3 is None else annihilator(c3)
    obsb = None
    if obs is not None:
        obsb = {}
        for name, O in obs.items():
            off_o = float(np.max(np.abs(O[~same]), initial=0.0))
            if off_o > block_tol*max(1.0, np.max(np.abs(O))):
                raise RuntimeError("the observable %r changes the labels "
                                   "(Q, 2Sz): %.2e off the blocks"
                                   % (name, off_o))
            obsb[name] = {lab: V[lab].conj().T @ O[np.ix_(ix, ix)] @ V[lab]
                          for lab, ix in idx.items()}
    Db = None
    if dH is not None:
        info["off_block_dH"] = float(np.max(np.abs(dH[~same]), initial=0.0))
        Db = {lab: V[lab].conj().T @ dH[np.ix_(ix, ix)] @ V[lab]
              for lab, ix in idx.items()}
    opsb = {name: blocks(O, shift[name]) for name, O in ops.items()}
    antib = {}
    for name, O in ops.items():
        A = (O @ O.conj().T + O.conj().T @ O if anti is None
             else anti[name])
        antib[name] = {lab: V[lab].conj().T @ A[np.ix_(ix, ix)] @ V[lab]
                       for lab, ix in idx.items()}
    return StartShell(E, F, opsb, dict(shift), anti=antib, omega=omega,
                      info=info, F2=F2, D=Db, F3=F3, obs=obsb)


class _Shell(object):
    """One shell of the forward pass: e (energies relative to the shell
    ground state, all states), e0 (absolute ground energy), nk (kept
    states per label), U and comps (the eigenvectors in the product basis
    of the kept states of the previous shell and one site, None for the
    start shell), ops (every operator between all states), omega."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def _truncate(e, keep, omega):
    """Kept states per label: the lowest keep, the cut moved up past near
    degenerate partners (nrgthermo's rule)."""
    allE = np.concatenate([v for v in e.values()])
    if keep is None or len(allE) <= keep:
        return {lab: len(v) for lab, v in e.items()}
    ecut = np.sort(allE)[keep - 1]
    ecut = ecut + 1e-8*max(ecut, omega)
    return {lab: int(np.sum(v <= ecut)) for lab, v in e.items()}


def _carry(blocks, nk, comps, U, shift, dev=None, Ud=None, kept_next=None,
           mod=None):
    """An operator on the first sites, O x 1 in the product basis of the
    next shell, between all its eigenstates. blocks are the matrices of
    the previous shell (all states), of which the kept ones are used.

    The product-basis matrix is zero outside a few blocks, so
    U[lo]^T M U[li] is formed from the row slices of U that meet a block,
    stacked into one product, never from the dense M. With dev (a
    nrgdevice.TorchDevice) and Ud (the eigenvectors on it), a product of
    at least nrgdevice.FLOP_MIN multiply-adds runs on the device.

    kept_next (the kept states per label of the next shell, on the host
    only) leaves the discarded-discarded block of every product zero and
    never forms it (_without_discarded_pairs): iterate passes it at
    T = 0 on the lean storage, where _Lean.trim reads the other three
    blocks only, and carries the last shell again without it.

    mod: the labels are added by _shifted with it (Route B)."""
    out = {}
    pos = {lab: {(l, a): (o, k) for l, a, o, k in cl}
           for lab, (cl, d) in comps.items()}
    for li, (cl, d) in comps.items():
        lo = _shifted(li, shift, mod)
        if lo not in comps:
            continue
        pieces = []
        for l, a, o, k in cl:
            lp = _shifted(l, shift, mod)
            if (lp, a) not in pos[lo] or (lp, l) not in blocks:
                continue
            o2, k2 = pos[lo][(lp, a)]
            pieces.append(((lp, l), o2, k2, o, k))
        if not pieces:
            continue
        rows = sum(p[2] for p in pieces)
        if dev is not None and (rows*U[lo].shape[1]*U[li].shape[1]
                                >= nrgdevice.FLOP_MIN):
            out[(lo, li)] = dev.stacked(
                [Ud[lo][o2:o2+k2] for key, o2, k2, o, k in pieces],
                [dev.put(blocks[key][:k2, :k]) @ Ud[li][o:o+k]
                 for key, o2, k2, o, k in pieces])
            continue
        left = [U[lo][o2:o2+k2] for key, o2, k2, o, k in pieces]
        right = [blocks[key][:k2, :k] @ U[li][o:o+k]
                 for key, o2, k2, o, k in pieces]
        if kept_next is not None: # T = 0, a shell that will be trimmed
            out[(lo, li)] = _without_discarded_pairs(
                np.concatenate(left, axis=0), np.concatenate(right, axis=0),
                kept_next.get(lo, 0), kept_next.get(li, 0))
            continue
        out[(lo, li)] = (np.concatenate(left, axis=0).conj().T
                         @ np.concatenate(right, axis=0))
    return out


def _without_discarded_pairs(L, R, ko, ki):
    """L^dag R without its discarded-discarded block: the rows of the ko
    kept states of the out label (kept-kept and kept-discarded) and the
    discarded-kept block of the ki kept states of the in label, each
    written by one product into the full array, whose block [ko:, ki:]
    stays zero. The entries it forms are those of L^dag R to rounding
    (the products have other shapes). L^dag is L^T for a real L."""
    M = np.zeros((L.shape[1], R.shape[1]), dtype=np.result_type(L, R))
    np.matmul(L[:, :ko].conj().T, R, out=M[:ko])
    np.matmul(L[:, ko:].conj().T, R[:, :ki], out=M[ko:, :ki])
    return M


def _site_f(comps, U, nk, dev=None, Ud=None, mod=None):
    """<lower|f_{N s}|upper> of the site just added, between kept states,
    with the Jordan-Wigner sign (-1)^Q of the old state. The matrix in the
    product basis is a sum of signed identity blocks, so it is applied as
    row slices of the two eigenvector sets, stacked into one product, on
    the device for a product of at least nrgdevice.FLOP_MIN multiply-adds
    when dev and Ud (the eigenvectors on it) are given. mod: the labels
    are added by _shifted with it (Route B), and the sign is still read
    from the first entry modulo 2."""
    F = {1: {}, -1: {}}
    for s in (1, -1):
        for lab, k in nk.items():
            lab2 = _shifted(lab, (-1, -s), mod)
            if k == 0 or nk.get(lab2, 0) == 0:
                continue
            cl, d = comps[lab]
            cl2, d2 = comps[lab2]
            k2 = nk[lab2]
            pos2 = {(l, a): (o, kk) for l, a, o, kk in cl2}
            pieces = []
            for (a1, a2), cv in _CLOC[s].items():
                for l, a, o, kk in cl:
                    if a == a2 and (l, a1) in pos2:
                        o1 = pos2[(l, a1)][0]
                        sign = -1.0 if l[0] % 2 else 1.0
                        pieces.append((cv*sign, o1, o, kk))
            rows = sum(p[3] for p in pieces)
            if (dev is not None and pieces
                    and rows*k2*k >= nrgdevice.FLOP_MIN):
                F[s][(lab2, lab)] = dev.stacked(
                    [c*Ud[lab2][o1:o1+kk, :k2] for c, o1, o, kk in pieces],
                    [Ud[lab][o:o+kk, :k] for c, o1, o, kk in pieces])
                continue
            left = [c*U[lab2][o1:o1+kk, :k2] for c, o1, o, kk in pieces]
            right = [U[lab][o:o+kk, :k] for c, o1, o, kk in pieces]
            if left:
                F[s][(lab2, lab)] = (np.concatenate(left, axis=0).conj().T
                                     @ np.concatenate(right, axis=0))
            else:
                F[s][(lab2, lab)] = np.zeros((k2, k), dtype=U[lab].dtype)
    return F


SLOPE_DEG_TOL = 1e-8 # slope_ambiguity: levels within this times max(omega, |e|)


def _start_slopes(start, seed):
    """dH/dx on the start shell in its eigenbasis, {lab: matrix}: the
    onsite energies of the last site of each bath channel times their
    derivatives seed[a], sum_a seed[a] N_a with N_a = sum_s F_s^T F_s
    from the annihilators of that site (zero for a start shell that
    holds no Wilson site, seed None), added to the D of the shell
    (StartShell.D, the block of a hand-over shell), when it has one."""
    D = {lab: np.zeros((len(e), len(e))) for lab, e in start.E.items()}
    D0 = getattr(start, "D", None)
    if D0 is not None:
        for lab, M in D0.items():
            D[lab] = np.array(M, dtype=float)
    if seed is None:
        return D
    baths = _baths(start)
    seed = np.atleast_1d(np.asarray(seed, dtype=float))
    if len(seed) != len(baths):
        raise ValueError("seed needs one derivative per bath channel of the "
                         "start shell, %d, got %d" % (len(baths), len(seed)))
    for c, F in zip(seed, baths):
        if c == 0.0:
            continue
        for s in (1, -1):
            for (lo, up), M in F[s].items():
                D[up] = D[up] + c*(M.T @ M)
    return D


def _ambiguity(e, V, X, omega):
    """The largest off-diagonal element of V^T D V (X = D V) between
    levels of e (ascending) within SLOPE_DEG_TOL of each other, over
    omega: the part of a slope that depends on the basis of a degenerate
    level."""
    if len(e) < 2:
        return 0.0
    close = np.diff(e) <= SLOPE_DEG_TOL*np.maximum(omega, np.abs(e[1:]))
    if not np.any(close):
        return 0.0
    worst = 0.0
    # the runs of close neighbours: a level is [start, stop)
    edge = np.diff(np.concatenate([[0], close.astype(int), [0]]))
    for a, b in zip(np.where(edge == 1)[0], np.where(edge == -1)[0] + 1):
        M = V[:, a:b].T @ X[:, a:b]
        worst = max(worst, float(np.max(np.abs(M - np.diag(np.diag(M))))))
    return worst/omega


def _center_slopes(d, DK, e):
    """Subtract the slope of the ground state of the shell from every
    slope and from the kept block of dH/dx (the energies are relative to
    that state too); only differences of slopes of one shell enter a
    pole."""
    g = min(e, key=lambda lab: e[lab][0] if len(e[lab]) else np.inf)
    dg = float(d[g][0])
    for lab in d:
        d[lab] = d[lab] - dg
    for lab, M in DK.items():
        DK[lab] = M - dg*np.eye(len(M))


def _flip_pairs(labels, mod=None):
    """The pairs (Q, 2Sz), (Q, -2Sz) of labels, each one once. With 2Sz
    modulo 4 (mod, _shifted) they are (Q, 1) and (Q, 3), and the partner of a
    state of even 2Sz lies in its own block."""
    smod = mod[1] if isinstance(mod, tuple) else None
    for q, s2 in list(labels):
        p = (q, -s2 if smod is None else -s2 % smod)
        if s2 > 0 and (smod is None or s2 < p[1]) and p in labels:
            yield (q, s2), p


def _flip_slopes(d, DK, mod=None):
    """B = 0: the slopes of (Q, 2Sz) and (Q, -2Sz) set to their mean, on
    the diagonal of the kept block of dH/dx too (_flip_average)."""
    for (q, s2), p in _flip_pairs(d, mod):
        if len(d[p]) == len(d[(q, s2)]):
            avg = 0.5*(d[(q, s2)] + d[p])
            d[(q, s2)], d[p] = avg, avg.copy()
            for lab in ((q, s2), p):
                if lab in DK:
                    k = len(DK[lab])
                    DK[lab] = DK[lab].copy()
                    np.fill_diagonal(DK[lab], avg[:k])


def _pair_times(cl, V, delta, a2):
    """The pairing delta (c^dag_up c^dag_dn + h.c.) of the site just added
    times the matrix V of a block with the components cl: delta times the
    identity between the components (l, 0) and (l, a2) of every old state,
    a2 the doubly occupied site (3 here, 2 on multiplets)."""
    out = np.zeros_like(V)
    where = {(l, a): o for l, a, o, k in cl}
    for l, a, o, k in cl:
        if a == 0 and (l, a2) in where:
            o2 = where[(l, a2)]
            out[o2:o2+k] = delta*V[o:o+k]
            out[o:o+k] = delta*V[o2:o2+k]
    return out


def _shell_slopes(comps, U, raw, kE, kF, DK, ek, tk, dek, dtk, nk_new, e,
                  omega, flip, delta=None, mod=None):
    """The slopes of the shell just built, for adaptive broadening. In the
    product basis dH/dx = BD + dek N + dtk Hop: BD the kept block DK of
    the previous shell on the diagonal components, N the charge of the new
    site and Hop the hopping to it, while H = diag(h0) + tk Hop. With
    c = dtk/tk, dH/dx = BD + diag(dek N - c h0) + c H, and H U = U diag(raw)
    on the eigenvectors U (raw their eigenvalues), so only BD U is a
    product of the size of the block. Returns d = {lab: diag(U^T dH/dx U)}
    for all states, the kept block U_K^T dH/dx U_K for the next shell,
    both centered on the ground state, and the slope ambiguity of the
    shell (_ambiguity). A pairing delta of the site does not depend on x, so
    it only leaves the hopping, tk Hop = H - diag(h0) - pairing."""
    d, DKn, amb = {}, {}, 0.0
    for lab, (cl, dim) in comps.items():
        V, ev, k = U[lab], raw[lab], nk_new[lab]
        Z = np.empty((dim, V.shape[1])) # BD V
        for l, a, o, kk in cl:
            np.matmul(DK[l], V[o:o+kk], out=Z[o:o+kk])
        nl = np.concatenate([np.full(kk, float(_NLOC[a])) for l, a, o, kk in cl])
        if tk != 0.0:
            c = dtk/tk
            h0 = np.concatenate([kE[l] + ek*_NLOC[a] for l, a, o, kk in cl])
            w = dek*nl - c*h0
            Z += V*(w[:, None] + c*ev[None, :]) # Z = dH/dx V
            if delta: Z -= c*_pair_times(cl, V, delta, 3)
        else: # a decoupled site: Hop is not in H, so it is built
            old = {"E": {l: np.zeros(len(M)) for l, M in DK.items()},
                   "F": kF}
            Hop = _block_hamiltonian(old, cl, dim, 0.0, "hop", 1.0,
                                     mod=mod)
            Z += (dek*nl)[:, None]*V + dtk*(Hop @ V)
        d[lab] = np.einsum("ij,ij->j", V, Z)
        M = V[:, :k].T @ Z[:, :k]
        DKn[lab] = 0.5*(M + M.T)
        amb = max(amb, _ambiguity(e[lab], V, Z, omega))
    if flip:
        _flip_slopes(d, DKn, mod)
    _center_slopes(d, DKn, e)
    return d, DKn, amb


def _flip_average(eig, mod=None):
    """B = 0: one spectrum for (Q, 2Sz) and (Q, -2Sz), their mean."""
    for lab, p in _flip_pairs(eig, mod):
        e, U = eig[lab]
        if len(eig[p][0]) == len(e):
            avg = 0.5*(e + eig[p][0])
            eig[lab] = (avg, U)
            eig[p] = (avg.copy(), eig[p][1])


def _levels(sh, nlev):
    e = np.sort(np.concatenate([v for v in sh.e.values()]))
    return e[:nlev]/sh.omega


def _check_keep(keep, name="keep"):
    if keep is not None and (isinstance(keep, bool) or not
                             isinstance(keep, (int, np.integer)) or keep < 1):
        raise ValueError("%s must be None (keep all) or a positive integer,"
                         " got %r" % (name, keep))


KEEP0_SAME = "keep" # keep0 default: the start shell is cut by keep too


def _start_keep(keep, keep0):
    """The number of states kept on the start shell: keep for
    keep0 = KEEP0_SAME, otherwise keep0 (None keeps all)."""
    if isinstance(keep0, str):
        if keep0 != KEEP0_SAME:
            raise ValueError("keep0 must be %r (cut the start shell by keep), "
                             "None (keep all of it) or a positive integer, "
                             "got %r" % (KEEP0_SAME, keep0))
        return keep
    _check_keep(keep0, "keep0")
    return keep0


STEPS = ("pair", "interleaved") # the NRG step of two channels (iterate)


def _eigh(H):
    """np.linalg.eigh, and the MRRR driver of LAPACK when its divide and
    conquer driver fails. The OpenBLAS of one workstation (NumPy 2.4.6)
    failed on a 79 x 79 block of a free chain in the interleaved step,
    a finite real symmetric matrix that the same call diagonalizes on
    another machine; dsyevr diagonalized it there. A block that the
    first call diagonalizes is unchanged."""
    try:
        return np.linalg.eigh(H)
    except np.linalg.LinAlgError:
        import scipy.linalg
        return scipy.linalg.eigh(H, driver="evr")


def _default_step(K):
    """The step of iterate for K channels when none is given (step=None):
    "pair" for one or two, "interleaved" for three, the only step that
    three channels take."""
    return "pair" if K <= 2 else "interleaved"


def _channel_plan(start, n, stop_tol=None, device=None, step="pair",
                  channels=None):
    """For each of the n added sites, its channel and whether the shell it
    makes is cut (truncated by keep and read by the stop rules). One
    channel: channel 0 and a cut at every site, whatever step is. Two
    channels (start.F2), step="pair": the sites alternate between the two
    chains, channel 0 first, and only the shell after a site of channel 1,
    which closes a pair, is cut. step="interleaved": the channel of each
    site is channels (by default the alternation), and every shell is cut.
    Three channels (start.F3) take step="interleaved" only (None picks
    it), with channels 0, 1 or 2 (by default 0, 1, 2, 0, 1, 2, ...).
    Refuses, before any work, an odd number of sites for "pair", a
    channel sequence that is not the alternation for "pair", "pair" with
    three channels, the stop rule of the fixed point (its period is a
    pair of pairs, or four sites interleaved, not measured) and a device
    (the device route carries one annihilator only)."""
    K = len(_baths(start))
    if step is None:
        step = _default_step(K)
    if step not in STEPS:
        raise ValueError("step must be one of %s, got %r"
                         % (", ".join('"%s"' % s for s in STEPS), step))
    if K == 1:
        if channels is not None and (len(channels) != n
                                     or any(c != 0 for c in channels)):
            raise ValueError("a start shell of one channel takes channels "
                             "of channel 0 only, one per site")
        return [0]*n, [True]*n
    if K > 2 and step != "interleaved":
        raise ValueError("a start shell of %d channels takes "
                         "step=\"interleaved\" (a step of one site of each "
                         "chain would diagonalize blocks of %d times keep), "
                         "got step=%r" % (K, 4**K, step))
    if step == "interleaved":
        chan = ([j % K for j in range(n)] if channels is None
                else [int(c) for c in channels])
        if len(chan) != n or any(c not in range(K) for c in chan):
            raise ValueError("channels needs the channel, %s, of each "
                             "of the %d sites"
                             % (" or ".join(str(c) for c in range(K)), n))
        if stop_tol is not None:
            raise ValueError("stop_tol is not available with %d channels; "
                             "stop the chain by its length or by stop_omega"
                             % K)
        if device is not None:
            raise ValueError("device=%r is not available with %d channels: "
                             "the forward pass of several channels runs on "
                             "the host (device=None)" % (device, K))
        return chan, [True]*n
    if channels is not None and [int(c) for c in channels] != [
            j % 2 for j in range(n)]:
        raise ValueError("step=\"pair\" takes the sites of the two chains "
                         "alternating, A0, B0, A1, ...; an other order needs "
                         "step=\"interleaved\"")
    if n % 2:
        raise ValueError("a start shell of two channels takes the sites of "
                         "the two chains in pairs, interleaved (eps and t "
                         "of even length), got %d sites" % n)
    if stop_tol is not None:
        raise ValueError("stop_tol is not available with two channels; "
                         "stop the chain by its length or by stop_omega")
    if device is not None:
        raise ValueError("device=%r is not available with two channels: "
                         "the forward pass of two channels runs on the host "
                         "(device=None)" % (device,))
    return [j % 2 for j in range(n)], [j % 2 == 1 for j in range(n)]


def _pairing_mod(start, eps, delta, device):
    """The modulus of the labels for iterate: 2 with a pairing (delta given),
    None without, or the pair of it with info["spin_mod"] of the start shell
    (_shifted). Refuses a delta of the wrong length, the
    device with it, a start shell whose labels are not
    (Q mod 2, 2Sz) with it, and such a shell without it."""
    marked = start.info.get("charge_mod") is not None
    smod = start.info.get("spin_mod")
    if delta is None:
        if marked:
            raise ValueError("the start shell has the labels (Q mod 2, 2Sz) "
                             "of a pairing (Route B), so iterate needs delta=,"
                             " one pairing per added site (zeros for none)")
        return None if smod is None else (None, smod)
    if np.shape(delta) != np.shape(eps):
        raise ValueError("delta needs one pairing per added site, %d, got "
                         "shape %r" % (len(eps), np.shape(delta)))
    if device is not None:
        raise ValueError("a pairing (delta) runs on the host only, got "
                         "device=%r" % (device,))
    bad = sorted({lab[0] for lab in start.E if lab[0] not in (0, 1)})
    if bad or not marked:
        raise ValueError("a pairing (delta) needs a start shell with the "
                         "labels (Q mod 2, 2Sz) (_shell_from_dense with "
                         "mod=2, fermion_impurity_shell with parity=True)%s"
                         % ("; this one has Q = %s" % bad if bad else ""))
    return 2 if smod is None else (2, smod)


def _check_complex_route(start, pairs, adaptive, device):
    """Refuses what the complex pass (a pairing with a phase, iterate)
    does not serve, before any work: an operator that keeps the fermion
    parity (its two halves are formed with real weights), the cross
    spectra, the slopes of adaptive broadening and a device."""
    even = [name for name in start.ops if _even(start.shift[name])]
    what = []
    if even:
        what.append("operators that keep the fermion parity (%s)"
                    % ", ".join(str(x) for x in even))
    if pairs:
        what.append("cross spectra (pairs=)")
    if adaptive:
        what.append("adaptive=True")
    if device is not None:
        what.append("device=%r" % (device,))
    if what:
        raise ValueError("a complex pass (a pairing with a phase, or a "
                         "start shell with complex blocks) serves the "
                         "spectra of operators that change the fermion "
                         "parity on the host with the fixed kernel; it "
                         "does not take %s" % "; ".join(what))


def _complex_start(start):
    """Whether a start shell holds a complex block (f of a bath channel or
    an operator), as a cluster with a complex H gives it."""
    blocks = [M for F in _baths(start) for s in F.values()
              for M in s.values()]
    blocks += [M for b in start.ops.values() for M in b.values()]
    return any(np.iscomplexobj(M) for M in blocks)


def _pairing_values(delta):
    """delta of iterate as an array, and whether the pass is complex: a
    pairing with a phase (an imaginary part that is not zero). A complex
    array whose imaginary parts are all zero is taken as its real part,
    so phases 0 and pi run the real pass, bit for bit."""
    if delta is None:
        return None, False
    d = np.asarray(delta)
    if not np.iscomplexobj(d):
        return d, False
    if not np.any(d.imag != 0.0):
        return np.ascontiguousarray(d.real), False
    return d.astype(complex), True


def iterate(start, eps, t, keep=400, flip=False, stop_tol=None, stop_nlev=16,
            stop_extra=4, stop_omega=None, keep0=KEEP0_SAME, _lean=None,
            device=None, step="pair", channels=None, dz=None, seed=None,
            delta=None):
    """The forward pass: from the StartShell start, add one site per
    (eps[k], t[k]), t[k] the hopping from the last site of the previous
    shell to the new one. Returns the list of _Shell, start first.

    keep states are kept on every shell after the start shell, and keep0
    on the start shell: by default (KEEP0_SAME) keep as well, None keeps
    all of it, an integer that many. A state of the start shell that is
    not kept stays in the complete basis with its bare energy and is never
    coupled to the chain, so the start shell of a large impurity (a
    cluster with thousands of states) is better kept whole, keep0=None,
    at the cost of a shell 1 with 4 times its states.

    The stop rule (both off by default, so that every site is added):
    with stop_tol, the lowest stop_nlev levels of shell N in units of its
    scale omega_N are compared with those of shell N-2; once two
    consecutive shells agree with their partners to stop_tol (the fixed
    point, which has period two in N), stop_extra more shells are added
    and the pass stops. With stop_omega, it stops at the first shell with
    omega_N <= stop_omega and every later hopping at or below stop_omega
    (_later_hoppings): the hopping of a weakly coupled bath is small, but
    the chain after it is not. The last shell records why it stopped in
    stop ("fixed point", "omega", or "chain" when eps ran out).

    _lean (a _Lean, spectral_poles' default) trims every shell but the
    last once it is built, to what the backward pass and the Lehmann sum
    read (_Lean.trim); without it every shell keeps all its eigenvectors
    and operator blocks.

    device runs the eigh of the blocks and the products of _carry and
    _site_f on a device (nrgdevice: None the host, "torch" a CUDA card,
    "torch:cpu" the same route on the CPU, for tests).

    Two channels (start.F2, the orbital of a second bath). The sites of
    the two Wilson chains come interleaved, (eps, t) = (A0, B0, A1, B1,
    ...), with t[2k] the hopping from the last site of chain A (start.F
    for k = 0) and t[2k+1] that from the last site of chain B (start.F2
    for k = 0). The Jordan-Wigner order is the order of addition, so a
    site of A hops to the last site of A across the site of B added
    between them. The annihilators of the last site of both chains are
    carried: the one of the chain of the new site is that site's own
    (_site_f, with the sign (-1)^Q of the old state, which holds the
    parity of the B site in between), and the other one is carried as
    O x 1 with no sign, like any operator of the old shell. A pair of
    sites is one NRG step of local dimension 16: the shell after A is
    kept whole and the cut by keep comes after B, so the shell after the
    pair is the exact one of both sites added at once. The stop by
    stop_omega is read after a pair only; stop_tol and device are
    refused (_channel_plan). This is step="pair", the default.

    step="interleaved" is the interleaved NRG (Mitchell et al.,
    arXiv:1308.1903; Stadler et al., arXiv:1602.02182): the shell after
    every site is cut by keep, one site of 4 states per step, and
    channels gives the chain of each site, 0 or 1, in any order (by
    default the alternation). The same two rules of the annihilators
    hold for any order. The chains must then have their scales offset,
    so that the hoppings fall from site to site (merge_chains); with two
    equal chains a cut after the first site of a pair has no separation
    of scales.

    Three channels (start.F3, the orbital of a third bath) take
    step="interleaved" only, with channels 0, 1 or 2 for each site. The
    rules are those of two channels: the new site's annihilator becomes
    that of its chain, and the annihilators of the last sites of both
    other chains are carried as O x 1. A chain whose last site has been
    added is no longer carried, since no later site hops to it: once a
    short chain has ended, the pass is the one of the other chains, with
    the states of the ended chain inside the kept states (impurity_poles,
    "A chain length per bath").

    Slopes (adaptive broadening, docs/adaptive_broadening_plan.md). With
    dz = (deps, dt), the derivatives of eps and t with respect to
    x = z ln(Lambda), dH/dx is carried like H: on every shell its block
    in the product basis is the kept block of the previous shell on the
    diagonal components plus the site terms with (deps, dt)
    (_shell_slopes), and each shell gets d = {lab: <a|dH/dx|a>} of all
    its states and slope_ambiguity, both relative to its ground state.
    seed is the derivative of the onsite energy of the last site of each
    bath channel of the start shell (_start_slopes; None when the start
    shell holds no Wilson site). On the host only.

    A pairing (Route B of docs/nrg_pairing_plan.md). delta, one value per
    added site, adds delta[k] (c^dag_up c^dag_dn + h.c.) on the site of
    eps[k] (_block_hamiltonian). The pairing changes the charge by two, so
    with delta the labels are (Q mod 2, 2Sz), added modulo 2 in the first
    entry (_shifted), and the Jordan-Wigner sign of f_{N+1} is still
    (-1)^Q of the old state, read from that entry. The start shell must
    carry such labels (_shell_from_dense with mod=2, or
    fermion_impurity_shell with parity=True, which record
    info["charge_mod"]), and such a shell needs delta (zeros for no
    pairing). With delta None the pass is the one of the labels (Q, 2Sz),
    bit for bit. The device is refused with delta.

    A pairing with a phase. delta may be complex, delta[k] =
    |Delta_k| exp(i phi_k), the term delta[k] c^dag_up c^dag_dn +
    conj(delta[k]) c_dn c_up, so that sites of different chains can carry
    different phases (a Josephson junction, nrgpairing.junction_poles).
    The pass is then complex: the blocks are complex Hermitian, and every
    eigenvector, f and operator block after the first such site is
    complex; every shell is marked (shell.complex), which the density
    matrices and the Lehmann weights read (_weight). A complex delta whose
    imaginary parts are all zero (phases 0 and pi) runs the real pass, bit
    for bit, and so does a start shell of real blocks with a real delta."""
    if len(eps) != len(t):
        raise ValueError("iterate needs one hopping per added site")
    mod = _pairing_mod(start, eps, delta, device)
    delta, cplx = _pairing_values(delta)
    cplx = cplx or _complex_start(start)
    if cplx and device is not None:
        raise ValueError("a complex pass runs on the host only, got "
                         "device=%r" % (device,))
    # the modulus goes to the label arithmetic only when there is one, so
    # that the calls without it are those of the labels (Q, 2Sz) as they were
    pm = {} if mod is None else {"mod": mod}
    if dz is not None:
        deps, dts = (np.asarray(x, dtype=float) for x in dz)
        if deps.shape != np.shape(eps) or dts.shape != np.shape(t):
            raise ValueError("dz=(deps, dt) needs one derivative per added "
                             "site and per hopping, %d each" % len(eps))
        if device is not None:
            raise ValueError("the slopes (dz) are carried on the host only, "
                             "got device=%r" % (device,))
    _check_keep(keep)
    k0 = _start_keep(keep, keep0)
    chan, cut = _channel_plan(start, len(eps), stop_tol, device, step,
                              channels)
    later = _later_hoppings(t)
    dev = nrgdevice.get_device(device)
    e0 = min(v[0] for v in start.E.values() if len(v))
    erel = {lab: np.asarray(v) - e0 for lab, v in start.E.items()}
    sh = _Shell(e=erel, e0=e0, de=0.0, nk=_truncate(erel, k0, start.omega),
                U=None, comps=None, ops=start.ops, omega=start.omega)
    if cplx:
        sh.complex = True # read by the density matrices (_shells_dtype)
    if dz is not None:
        D0 = _start_slopes(start, seed)
        sl = {lab: np.diag(M).copy() for lab, M in D0.items()}
        DK = {lab: np.array(M[:sh.nk[lab], :sh.nk[lab]])
              for lab, M in D0.items()}
        amb = max(_ambiguity(erel[lab], np.eye(len(M)), M, start.omega)
                  for lab, M in D0.items())
        if flip:
            _flip_slopes(sl, DK, mod)
        _center_slopes(sl, DK, erel)
        sh.d, sh.slope_ambiguity = sl, amb
    if _lean is not None and len(eps):
        sh = _lean.trim(sh, 0) # the slopes go with it (_Lean.trim)
    shells = [sh]
    F = start.F
    Fc = _baths(start)
    if len(Fc) == 1:
        Fc = None
    else: # several channels: the site after which each chain has ended
        ends = {c: j for j, c in enumerate(chan)}
    conv, countdown, why = [], None, "chain"
    # at T = 0 the lean storage reads no discarded-discarded block of an
    # operator off a shell but the last (_Lean.trim), so _carry leaves it
    # out (kept_next); a shell that turns out to be the last is carried
    # again in full, since the stop rule decides after its carry
    t0 = _lean is not None and _lean.T == 0.0 and dev is None
    for j, (ek, tk) in enumerate(zip(eps, t)):
        if Fc is not None:
            F = Fc[chan[j]] # the last site of the chain of this site
        nk = sh.nk
        kE = {lab: sh.e[lab][:k] for lab, k in nk.items() if k > 0}
        kF = {s: {key: M[:nk[key[0]], :nk[key[1]]]
                  for key, M in F[s].items()
                  if key[0] in kE and key[1] in kE}
              for s in (1, -1)}
        comps = _components(kE, **pm)
        old = {"E": kE, "F": kF}
        eig, Ud = {}, None
        if dev is None:
            pk = pm if delta is None else dict(pm, delta=delta[j])
            if cplx:
                pk = dict(pk, dtype=complex)
            for new, (cl, d) in comps.items():
                H = _block_hamiltonian(old, cl, d, ek, "hop", tk, **pk)
                eig[new] = _eigh(H)
        else:
            Ud = {}
            for new, (cl, d) in comps.items():
                H = _block_hamiltonian(old, cl, d, ek, "hop", tk)
                e, V, Ud[new] = dev.eigh(H)
                eig[new] = (e, V)
        if dz is not None: # the eigenvalues before the flip average
            raw = {lab: e for lab, (e, _) in eig.items()}
        if flip:
            _flip_average(eig, mod)
        e0 = min(e[0] for e, _ in eig.values())
        erel = {lab: e - e0 for lab, (e, _) in eig.items()}
        omega = abs(tk) if tk != 0.0 else sh.omega # a decoupled site
        nk_new = _truncate(erel, keep if cut[j] else None, omega)
        U = {lab: V for lab, (_, V) in eig.items()}
        if dz is not None:
            sl, DK, amb = _shell_slopes(comps, U, raw, kE, kF, DK, ek, tk,
                                        deps[j], dts[j], nk_new, erel,
                                        omega, flip,
                                        None if delta is None else delta[j],
                                        mod=mod)
        ops, carried = {}, {}
        for name, blocks in sh.ops.items():
            kept = {key: M for key, M in blocks.items()
                    if nk.get(key[0], 0) > 0 and nk.get(key[1], 0) > 0}
            if t0:
                ops[name] = _carry(kept, nk, comps, U, start.shift[name],
                                   kept_next=nk_new, **pm)
                carried[name] = kept
                continue
            ops[name] = _carry(kept, nk, comps, U, start.shift[name],
                               dev=dev, Ud=Ud, **pm)
        if _lean is not None:
            sh.ops = None # its kept-kept blocks, read by _carry just above
        F = _site_f(comps, U, nk_new, dev=dev, Ud=Ud, **pm)
        if Fc is not None:
            # the other chains: their last sites, carried, as long as a
            # later site hops to them
            Uk = None
            for o in range(len(Fc)):
                if o == chan[j] or Fc[o] is None:
                    continue
                if ends.get(o, -1) < j:
                    Fc[o] = None # the chain has ended
                    continue
                if Uk is None:
                    Uk = {lab: V[:, :nk_new[lab]] for lab, V in U.items()}
                Fc[o] = {s: _carry({key: M for key, M in Fc[o][s].items()
                                    if nk.get(key[0], 0) > 0
                                    and nk.get(key[1], 0) > 0},
                                   nk, comps, Uk, (-1, -s), **pm)
                         for s in (1, -1)}
            Fc[chan[j]] = F if ends.get(chan[j], -1) > j else None
        sh = _Shell(e=erel, e0=sh.e0 + e0, de=e0, nk=nk_new, U=U, comps=comps,
                    ops=ops, omega=omega)
        if cplx:
            sh.complex = True
        if dz is not None:
            sh.d, sh.slope_ambiguity = sl, amb
        shells.append(sh)
        done = False
        if not cut[j]:
            pass # the first site of a pair: no stop inside a step
        elif (stop_omega is not None and omega <= stop_omega
                and later[j] <= stop_omega):
            why, done = "omega", True
        else:
            if stop_tol is not None and countdown is None and len(shells) >= 3:
                a = _levels(shells[-1], stop_nlev)
                b = _levels(shells[-3], stop_nlev)
                m = min(len(a), len(b))
                conv.append(m > 0 and float(np.max(np.abs(a[:m] - b[:m])))
                            < stop_tol)
                if len(conv) >= 2 and conv[-1] and conv[-2]:
                    countdown = int(stop_extra)
            if countdown is not None:
                if countdown <= 0:
                    why, done = "fixed point", True
                else:
                    countdown -= 1
        if carried and (done or j == len(eps) - 1):
            # the last shell is read whole (_lean_poles): the full carry
            sh.ops = {name: _carry(kept, nk, comps, U, start.shift[name],
                                   **pm)
                      for name, kept in carried.items()}
        if _lean is not None and not done and j < len(eps) - 1:
            sh = shells[-1] = _lean.trim(sh, len(shells) - 1, Ud=Ud)
        if done:
            break
    shells[-1].stop = why
    return shells


def _logsumexp(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def _environment(shells, T):
    """The log of the number of states of the sites after shell n, for
    every n, weighted by their Boltzmann factors: (N-n) ln 4, each later
    site 4 states at zero energy, unless every shell after the first
    carries env_lz, the log of the partition function at T of the site
    it added alone (spectral_poles(env_logz=), or env_eps, the special
    case 2 ln(1 + exp(-eps_k/T)) of an onsite energy); then the sum of
    env_lz over the later sites k. The energies are those of the shells:
    an empty site has energy 0 and a site holds its own terms, so a
    constant such as the -1 of N - 1 stays with the caller (nrgpairing)."""
    N = len(shells) - 1
    lz = [getattr(sh, "env_lz", None) for sh in shells[1:]]
    if N == 0 or any(x is None for x in lz):
        return [(N - n)*LOG4 for n in range(N + 1)]
    lz = np.asarray(lz, dtype=float)
    return list(np.concatenate([np.cumsum(lz[::-1])[::-1], [0.0]]))


def _discarded_weights(shells, T, deg_tol):
    """RD[n] = {lab: the diagonal of R^n on the discarded states of shell
    n} (all states of the last shell), and the log of the shift of shell
    n, logC[n] = (N-n) ln 4 - rel[n]/T - ln Z at T > 0 (None at T = 0),
    so that RD[n] = exp(logC[n] - E/T) on the discarded energies E.
    (N-n) ln 4 is the environment of shell n, _environment."""
    N = len(shells) - 1
    RD, logC = [], None
    if T > 0.0:
        env = _environment(shells, T)
        # the ground energy of shell n relative to that of the last shell,
        # a sum of the small increments of the later shells, so that it
        # keeps a relative precision at low T (the absolute energies would
        # carry 1e-16 of the energy of the first shell into exp(-E/T))
        de = np.array([getattr(sh, "de", 0.0) for sh in shells])
        rel = -np.concatenate([np.cumsum(de[::-1])[::-1][1:], [0.0]])
        logs = []
        for n, sh in enumerate(shells):
            d = {}
            for lab, e in sh.e.items():
                k = sh.nk[lab] if n < N else 0
                d[lab] = env[n] - (e[k:] + rel[n])/T
            RD.append(d)
            logs += [v for v in d.values() if len(v)]
        logZ = _logsumexp(np.concatenate(logs))
        RD = [{lab: np.exp(v - logZ) for lab, v in d.items()} for d in RD]
        logC = [env[n] - rel[n]/T - logZ for n in range(N + 1)]
    else:
        last = shells[N]
        tol = deg_tol*last.omega
        g = sum(int(np.sum(e <= tol)) for e in last.e.values())
        for n, sh in enumerate(shells):
            if n < N:
                RD.append({lab: np.zeros(len(e) - sh.nk[lab])
                           for lab, e in sh.e.items()})
            else:
                RD.append({lab: (e <= tol)/float(g) for lab, e in sh.e.items()})
    return RD, logC


def density_matrices(shells, T=0.0, deg_tol=DEG_TOL):
    """The reduced density matrix R^n of the full density matrix on every
    shell, {lab: matrix} over all states of the shell (kept first), and
    the weight of the discarded states of each shell, sum_s R^n_ss over
    D_n (its total over the shells is 1). shells as iterate gives them
    without _lean (every eigenvector stored)."""
    N = len(shells) - 1
    RD = _discarded_weights(shells, T, deg_tol)[0]
    dt = _shells_dtype(shells) # complex with a pairing with a phase
    R = [None]*(N + 1)
    R[N] = {lab: np.diag(v) for lab, v in RD[N].items()}
    for n in range(N - 1, -1, -1):
        sh, nxt = shells[n], shells[n + 1]
        RK = {lab: np.zeros((k, k), dtype=dt) for lab, k in sh.nk.items()}
        for lab, (cl, d) in nxt.comps.items():
            Y = nxt.U[lab] @ R[n + 1][lab] @ nxt.U[lab].conj().T
            for l, a, o, k in cl:
                RK[l] += Y[o:o+k, o:o+k]
        R[n] = {}
        for lab, e in sh.e.items():
            k = sh.nk[lab]
            M = np.zeros((len(e), len(e)), dtype=dt)
            M[:k, :k] = RK[lab]
            M[k:, k:] = np.diag(RD[n][lab])
            R[n][lab] = 0.5*(M + M.conj().T)
    wD = np.array([sum(float(np.sum(v)) for v in d.values()) for d in RD])
    return R, wD


def _even(shift):
    """Whether an operator of this shift keeps the fermion parity: its
    change of charge (shift[0], or shift itself for the dQ of an
    nrgsu2.SU2Start) is even, as for a spin or a density. Such an
    operator is bosonic: its spectrum is that of the commutator, and the
    two halves of its weights are kept apart (spectral_poles)."""
    dq = shift if np.ndim(shift) == 0 else shift[0]
    return int(dq) % 2 == 0


def _check_even_route(gap, bound, delta, info, shifts=()):
    """The refusals of spectral_poles for an operator that keeps the
    fermion parity (a spin or a charge). It takes a normal metal and a chain
    with a pairing on every site (delta, Route B of nrgpairing) as long as no
    operator changes the charge (shifts), which is known modulo two there. It
    does not take the gapped mesh and the bound states of nrgpairing (gap,
    bound) or a start shell in the rotated frame of Route A."""
    info = info or {}
    paired = delta is not None or info.get("charge_mod") is not None
    if ((gap is not None and float(gap) > 0.0) or bound is not None
            or "frame" in info or (paired and any(
                (x if np.ndim(x) == 0 else x[0]) != 0 for x in shifts))):
        raise ValueError("the spectrum of an operator that keeps the fermion "
                         "parity (a spin or a charge) is offered on a normal "
                         "metal, and for a spin with a pairing on every site "
                         "(delta=), not on the gapped mesh or the rotated "
                         "frame of nrgpairing (gap=, bound=)")


def _sums(ops, shift):
    """The sums of the Lehmann sum, (key, name, part) for every operator:
    an odd operator has one, (name, name, "anti"), the anticommutator; an
    even one three, the commutator (name, name, "comm") and its two
    halves ((name, "particle"), name, "particle") and ((name, "hole"),
    name, "hole")."""
    out = []
    for name in ops:
        if _even(shift[name]):
            out += [(name, name, "comm"),
                    ((name, "particle"), name, "particle"),
                    ((name, "hole"), name, "hole")]
        else:
            out.append((name, name, "anti"))
    return out


def _halves(name, P, H):
    """The three weights of an even operator from its particle half P and
    its hole half H (spectral_poles): {key: weight}, the commutator under
    name itself."""
    return {name: P - H, (name, "particle"): P, (name, "hole"): H}


BALANCE = 1.0 # kept-discarded pairs with |w| < BALANCE*T take the
# commutator weight of detailed balance (_near_pairs)


def _near_pairs(elo, eli, ko, ki, dd, T):
    """The pairs of a kept and a discarded state of a block pair with
    |w| < BALANCE*T at T > 0, w = E_out - E_in: (their indices in the flat
    order of the weights of a trimmed shell, tanh(w/2T)), for _balance;
    None when there are none. elo, eli: the energies of the out and the in
    states, of which ko and ki are kept; dd: whether the rows of the
    discarded out states hold the discarded in states too.

    The commutator weight P - H = (p_in - p_out)|M|^2 vanishes with w. The
    weight of a discarded state is exp(-E/T), that of a kept one comes from
    the later shells and holds their hoppings, so it is off by a relative
    delta that falls with omega_n/T (1e-2 on a level of a free chain). P - H
    of a kept-discarded pair then keeps delta P at w = 0, and W/w grows as
    delta T/w. A generic spectrum has no such pair at small w, since the kept
    state is below the cut and the discarded one above it; but the cut can go
    through a doublet split by a weak field, or through a multiplet of a
    symmetry that the labels do not hold (a free chain at half filling has
    many), which the truncation splits. (P + H) tanh(w/2T) is the same
    weight for two Boltzmann factors, and its error stays delta relative at
    any w. Above T the two are equally good and P - H stays, and the
    discarded-discarded pairs hold detailed balance to rounding."""
    if not T > 0.0:
        return None
    top = BALANCE*T
    w1 = elo[:ko, None] - eli[None, ki:]
    w2 = elo[ko:, None] - eli[None, :ki]
    i1 = np.flatnonzero(np.abs(w1) < top)
    row, col = np.nonzero(np.abs(w2) < top)
    if len(i1) + len(row) == 0:
        return None
    ncol = len(eli) if dd else ki
    return (np.concatenate([i1, w1.size + row*ncol + col]),
            np.tanh(np.concatenate([w1.ravel()[i1], w2[row, col]])/(2.0*T)))


def _balance(Ws, name, near):
    """Ws (_halves, flat arrays) with the commutator weight of the pairs
    near (_near_pairs) as (P + H) tanh(w/2T). The halves do not change."""
    if near is not None:
        i, th = near
        Ws[name][i] = (Ws[(name, "particle")][i] + Ws[(name, "hole")][i])*th
    return Ws


def _check_pairs(start, pairs):
    """The pairs of a cross spectrum (spectral_poles, pairs=): a tuple of
    (A, B), two different operators of start that keep the fermion parity
    and have the same shift, so that the blocks of A and B pair up."""
    if pairs is None:
        return ()
    out = []
    for p in pairs:
        if not isinstance(p, (tuple, list)) or len(p) != 2:
            raise ValueError("a pair of a cross spectrum is (A, B), two "
                             "operator names, got %r" % (p,))
        A, B = p
        for X in (A, B):
            if X not in start.ops:
                raise ValueError("the pair %r names %r, which is not an "
                                 "operator of the start shell" % (p, X))
            if not _even(start.shift[X]):
                raise ValueError("cross spectra are offered for operators "
                                 "that keep the fermion parity; %r does "
                                 "not" % (X,))
        if A == B:
            raise ValueError("the pair %r is one operator, whose spectrum is "
                             "by_operator" % (p,))
        if tuple(start.shift[A]) != tuple(start.shift[B]):
            raise ValueError("the operators of the pair %r change the labels "
                             "by %r and %r, not by the same shift"
                             % (p, start.shift[A], start.shift[B]))
        out.append((A, B))
    if len(set(out)) != len(out):
        raise ValueError("pairs holds a pair twice")
    return tuple(out)


def _cross_halves(pair, MA, MB, Rin, Rout):
    """The weights of the cross spectrum of the pair (A, B) on one block
    (spectral_poles, pairs=), from the blocks MA = <out|A|in> and
    MB = <out|B|in> and the density matrices of the in and the out states
    (matrices, or 1d arrays for a diagonal one), as _halves gives them:
    the particle half (MA*(MB Rin) + MB*(MA Rin))/2 and the hole half
    (MA*(Rout MB) + MB*(Rout MA))/2. The full density matrix gives the
    form MA*(MB R) of the spectrum of one operator; its average with
    (B, A) is the same where R is diagonal, and makes the cross spectrum
    symmetric in A and B also where it is not, as the exact one is for
    real operators and a real H."""
    if np.ndim(Rin) == 1:
        P = MA*(MB*Rin[None, :])
    else:
        P = 0.5*(MA*(MB @ Rin) + MB*(MA @ Rin))
    if np.ndim(Rout) == 1:
        H = MA*(Rout[:, None]*MB)
    else:
        H = 0.5*(MA*(Rout @ MB) + MB*(Rout @ MA))
    return _halves(pair, P, H)


def _cross_rules(start, R0, pairs):
    """The exact totals of the two halves of every pair, {(A, B):
    (Tr R0 A^dag B, Tr R0 B A^dag)}, from the blocks on the start shell
    and its density matrix R0 (symmetrized as _cross_halves)."""
    out = {}
    for A, B in pairs:
        p = h = 0.0
        for key, MA in start.ops[A].items():
            MB = start.ops[B].get(key)
            if MB is None:
                continue
            lo, li = key
            if li in R0:
                p += 0.5*float(np.sum(MA*(MB @ R0[li]) + MB*(MA @ R0[li])))
            if lo in R0:
                h += 0.5*float(np.sum(MA*(R0[lo] @ MB) + MB*(R0[lo] @ MA)))
        out[(A, B)] = (p, h)
    return out


def _cross_fields(xcols, start, R0, pairs):
    """The fields of the cross spectra of a result: cross ({(A, B):
    (omega, weight)}, the commutator), cross_parts ({(A, B): {"particle",
    "hole"}}), cross_totals ({(A, B): (particle, hole)}) and cross_rules
    (_cross_rules). They stay out of by_operator, total and the sum
    rule, which are those of the operators."""
    if not pairs:
        return {}
    cross, parts, tot = {}, {}, {}
    for key, col in xcols.items():
        om, wt = col.poles()
        if _is_half(key, xcols):
            pair, part = key
            parts.setdefault(pair, {})[part] = (om, wt)
            tot.setdefault(pair, [0.0, 0.0])[part == "hole"] += float(
                np.sum(wt))
        else:
            cross[key] = (om, wt)
    return dict(cross=cross, cross_parts=parts,
                cross_totals={k: tuple(v) for k, v in tot.items()},
                cross_rules=_cross_rules(start, R0, pairs))


def _half_rules(start, R0):
    """The exact totals of the two halves of every even operator,
    {name: (Tr R0 O^dag O, Tr R0 O O^dag)}, from its blocks {(out, in):
    <out|O|in>} on the start shell and the density matrix R0 there
    ({lab: matrix}, every state of the shell)."""
    out = {}
    for name, blocks in start.ops.items():
        if not _even(start.shift[name]):
            continue
        p = h = 0.0
        for (lo, li), M in blocks.items():
            if li in R0:
                p += float(np.sum(M*(M @ R0[li])))
            if lo in R0:
                h += float(np.sum(M*(R0[lo] @ M)))
        out[name] = (p, h)
    return out


def _means(start, R0):
    """<O> = Tr R0 O of every even operator from its diagonal blocks on
    the start shell, {name: mean}: zero for an operator that changes the
    labels (S^+). It is the mean of the operator whose poles are summed,
    also on a projected or cut shell, where [S^+, S^-] = 2 S^z does not
    hold for the stored blocks."""
    out = {}
    for name, blocks in start.ops.items():
        if not _even(start.shift[name]):
            continue
        out[name] = float(sum(np.sum(R0[li]*M.T) for (lo, li), M
                              in blocks.items() if lo == li and li in R0))
    return out


R_BINS = 32 # geometric bins of r between R_MIN and R_MAX (adaptive)
CELL_FLUSH = 1 << 20 # _Cells sums its pending cells past this many
CELL_ROWS = 1 << 17 # rows of the dense table of _Cells on a growing mesh
CELL_LOOP = True # the cells are summed by the compiled loop of
# ysrtk.cellkernel (_CellPoles); False is the NumPy route (_CellIndex),
# with the same bins and sums that differ by rounding


class _CellIndex(object):
    """The (frequency, r) cells of a set of poles (_Collector.cell_index):
    the distinct cell keys of the set, the cell of every pole as an index
    into them, and ln|w| and ln r of every pole. It depends on the mesh
    and the sensitivities only, so the operators of a block pair share
    it; len() is the number of poles."""

    def __init__(self, keys, inv, lw, lr):
        self.keys, self.inv, self.lw, self.lr = keys, inv, lw, lr

    def __len__(self):
        return len(self.inv)


class _CellPoles(object):
    """The poles of a block pair for the compiled loop (cell_sum of
    ysrtk.cellkernel), in the place of a _CellIndex: the energies w, the
    sensitivities r and the mesh (lw0, nper, w_min, nb, with nb = -1 for
    one that grows). key, lw and lr, the cell, ln|w| and ln r of each
    pole, are filled by the loop the first time the pole has a weight
    (key = -1 before), and serve the other operators of the pair."""

    def __init__(self, w, r, mesh):
        self.w = np.ascontiguousarray(w, dtype=float)
        self.r = np.ascontiguousarray(r, dtype=float)
        self.mesh = mesh
        n = len(self.w)
        self.key = np.full(n, -1, dtype=np.int64)
        self.lw, self.lr = np.empty(n), np.empty(n)

    def __len__(self):
        return len(self.w)


class _Cells(object):
    """Sparse sums over the (frequency, r) cells of adaptive broadening,
    by integer key: sum W, sum |W|, sum |W| ln|w| and sum |W| ln r, so a
    cell's pole sits at the |W|-weighted mean of ln|w| and its r is the
    |W|-weighted mean of ln r (all r = 1 gives r = 1 exactly). Cells come
    in pending groups and are summed past CELL_FLUSH of them. The compiled
    loop (add_poles) adds to a dense table instead, one row per key, which
    then takes the groups too, until flush reads its filled rows."""

    def __init__(self):
        self.keys = np.zeros(0, dtype=np.int64)
        self.vals = np.zeros((4, 0))
        self.pend, self.npend = [], 0
        self.tab = None

    def table(self, rows):
        """The dense table, grown to at least rows rows."""
        old = self.tab
        if old is None:
            self.tab = np.zeros((max(rows, 1), 4))
        elif len(old) < rows:
            self.tab = np.zeros((max(rows, 2*len(old)), 4))
            self.tab[:len(old)] = old
        return self.tab

    def add_poles(self, idx, W):
        """Add the poles of idx (_CellPoles) with the weights W."""
        from .ysrtk.cellkernel import cell_sum
        W = np.ascontiguousarray(W, dtype=float)
        nb = idx.mesh[3]
        tab = self.table(CELL_ROWS if nb < 0 else (1 + 2*nb)*R_BINS)
        lrmin, rs = np.log(R_MIN), R_BINS/np.log(R_MAX/R_MIN)
        i = 0
        while True: # it stops at a pole above the table, which then grows
            i = cell_sum(idx.w, idx.r, W, idx.key, idx.lw, idx.lr, i,
                         *idx.mesh, R_MIN, R_MAX, lrmin, rs, R_BINS, tab)
            if i == len(W):
                return
            tab = self.table(int(idx.key[i]) + 1)

    def add(self, keys, vals):
        if self.tab is not None:
            if len(keys):
                tab = self.table(int(np.max(keys)) + 1)
                if np.all(keys[1:] > keys[:-1]):
                    tab[keys] += vals.T
                else: # cells clipped to the top bin (absorb)
                    np.add.at(tab, keys, vals.T)
            return
        self.pend.append((keys, vals))
        self.npend += len(keys)
        if self.npend > CELL_FLUSH:
            self.flush()

    def flush(self):
        if self.tab is not None:
            k = np.flatnonzero(self.tab[:, 1]) # |W| > 0
            v, self.tab = self.tab[k].T.copy(), None
            if not self.pend and not len(self.keys):
                self.keys, self.vals = k, v
                return
            self.pend.append((k, v))
        if not self.pend:
            return
        keys = np.concatenate([self.keys] + [k for k, v in self.pend])
        vals = np.concatenate([self.vals] + [v for k, v in self.pend], axis=1)
        u, inv = np.unique(keys, return_inverse=True)
        inv = inv.ravel()
        self.vals = np.vstack([np.bincount(inv, weights=v, minlength=len(u))
                               for v in vals])
        self.keys, self.pend, self.npend = u, [], 0


class _Collector(object):
    """Poles of all shells: raw (bins_per_decade None) or summed into
    logarithmic bins of |w| between w_min and w_max, the poles below
    w_min into one bin at w = 0. With gap > 0 (binned only) the mesh is
    that of a gapped bath (_gap_index): gap_bins linear bins inside
    |w| < gap, and outside it the logarithmic bins in
    xi = sqrt(w^2 - gap^2). peaks holds the poles that spectral_poles
    keeps apart (bound=). With cells (binned, adaptive broadening) every
    frequency bin is split into R_BINS geometric bins of the sensitivity
    r, kept sparse (_Cells), and poles() gives one pole per filled cell,
    with its r in sens()."""

    def __init__(self, bins_per_decade, w_min, w_max, gap=0.0, gap_bins=0,
                 cells=False):
        """w_max None: the bins grow as poles come (the forward pass of
        spectral_poles, before the largest energy is known); absorb then
        adds them to a collector with the same w_min and bins_per_decade."""
        self.raw = bins_per_decade is None
        self.w, self.W, self.r = [], [], []
        self.cells = _Cells() if (cells and not self.raw) else None
        self._done = None # the poles of the cells, once read
        self.peaks = []
        self.gap = 0.0 if self.raw else float(gap)
        self.off = int(gap_bins) if self.gap > 0.0 else 0 # the linear bins
        self.lin = np.zeros(self.off)
        if not self.raw:
            self.lw0 = np.log10(w_min)
            self.nper = float(bins_per_decade)
            self.nb = (None if w_max is None else
                       int(np.ceil((np.log10(w_max) - self.lw0)*self.nper)) + 1)
            self.pos = np.zeros(self.nb or 0)
            self.neg = np.zeros(self.nb or 0)
            self.zero = 0.0
            self.w_min = w_min

    def add(self, w, W, r=None):
        """r: the sensitivity of each pole, kept next to it on raw poles
        (sens) and binned with it in the cells."""
        sel = W != 0.0
        w, W = w[sel], W[sel]
        if self.cells is not None:
            r = np.ones(len(w)) if r is None else r[sel]
            self.add_indexed(self.cell_set(w, r), W)
            return
        if self.raw:
            self.w.append(w)
            self.W.append(W)
            if r is not None:
                self.r.append(r[sel])
            return
        if self.gap > 0.0:
            self.add_indexed(self.index(w), W)
            return
        a = np.abs(w)
        z = a < self.w_min
        self.zero += float(np.sum(W[z]))
        w, W, a = w[~z], W[~z], a[~z]
        i = np.clip(((np.log10(a) - self.lw0)*self.nper).astype(int), 0,
                    None if self.nb is None else self.nb - 1)
        p = w > 0
        if self.nb is not None:
            self.pos += np.bincount(i[p], weights=W[p], minlength=self.nb)
            self.neg += np.bincount(i[~p], weights=W[~p], minlength=self.nb)
            return
        for side, sel in (("pos", p), ("neg", ~p)):
            b = np.bincount(i[sel], weights=W[sel])
            acc = getattr(self, side)
            if len(b) > len(acc):
                acc = np.concatenate([acc, np.zeros(len(b) - len(acc))])
            acc[:len(b)] += b
            setattr(self, side, acc)

    def index(self, w):
        """The bin of every pole energy w of a binned collector, for
        add_indexed: 0 the bin at w = 0, 1 + 2i the positive bin i and
        2 + 2i the negative bin i, those of add. It depends on the mesh
        only, so the operators of one shell, whose poles of a block pair
        sit at the same energies, share it. With a gap, _gap_index."""
        if self.gap > 0.0:
            return _gap_index(w, self.gap, self.off, self.lw0, self.nper,
                              self.nb, self.w_min)
        a = np.abs(w)
        z = a < self.w_min
        i = ((np.log10(np.where(z, self.w_min, a)) - self.lw0)
             *self.nper).astype(int)
        np.clip(i, 0, None if self.nb is None else self.nb - 1, out=i)
        return np.where(z, 0, 1 + 2*i + (w < 0))

    def cell_set(self, w, r):
        """The cells of the poles w with sensitivities r for add_indexed,
        which the operators of a block pair share: a _CellPoles for the
        compiled loop, or the _CellIndex of cell_index (CELL_LOOP)."""
        if CELL_LOOP and self.gap == 0.0:
            return _CellPoles(w, r, (float(self.lw0), self.nper,
                                     float(self.w_min),
                                     -1 if self.nb is None else self.nb))
        return self.cell_index(w, r)

    def cell_index(self, w, r):
        """The _CellIndex of the poles w with sensitivities r: the
        frequency bin of index times R_BINS plus the bin of r, clipped to
        [R_MIN, R_MAX]."""
        f = self.index(w).astype(np.int64)
        rr = np.clip(r, R_MIN, R_MAX)
        lr = np.log(rr)
        j = ((lr - np.log(R_MIN))*(R_BINS/np.log(R_MAX/R_MIN))).astype(
            np.int64)
        np.clip(j, 0, R_BINS - 1, out=j)
        key = f*R_BINS + j
        if len(key): # the distinct keys on the range of the set, no sort
            k0 = int(np.min(key))
            local = key - k0
            filled = np.bincount(local) > 0
            keys = k0 + np.flatnonzero(filled)
            inv = (np.cumsum(filled) - 1)[local]
        else:
            keys, inv = np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
        with np.errstate(divide="ignore"):
            lw = np.where(f == 0, 0.0, np.log(np.abs(w)))
        return _CellIndex(keys, inv.ravel(), lw, lr)

    def add_indexed(self, idx, W):
        """add of the poles of weights W at the bins idx (index), with one
        bincount: the same bins to the order of the sums. With cells, idx
        is that of cell_set, and the sums go to the cells of the set."""
        if self.cells is not None and isinstance(idx, _CellPoles):
            self.cells.add_poles(idx, W)
            self._done = None
            return
        if self.cells is not None:
            aW = np.abs(W)
            n = len(idx.keys)
            self.cells.add(idx.keys, np.vstack([
                np.bincount(idx.inv, weights=x, minlength=n)
                for x in (W, aW, aW*idx.lw, aW*idx.lr)]))
            self._done = None
            return
        b = np.bincount(idx, weights=W, minlength=self.off + (
            1 if self.nb is None else 1 + 2*self.nb))
        if self.off:
            self.lin += b[:self.off]
            b = b[self.off:]
        self.zero += float(b[0])
        if self.nb is not None:
            self.pos += b[1::2]
            self.neg += b[2::2]
            return
        for side, part in (("pos", b[1::2]), ("neg", b[2::2])):
            acc = getattr(self, side)
            if len(part) > len(acc):
                acc = np.concatenate([acc, np.zeros(len(part) - len(acc))])
            acc[:len(part)] += part
            setattr(self, side, acc)

    def absorb(self, other, scale):
        """Add scale times the bins of other (a growing collector on the
        same mesh); bins past the top go to the top one, as add clips."""
        if self.cells is not None:
            other.cells.flush()
            keys = other.cells.keys
            if self.nb is not None and len(keys):
                f, j = keys//R_BINS, keys % R_BINS
                i = np.minimum((f - 1)//2, self.nb - 1)
                f = np.where(f == 0, 0, 1 + 2*i + (f - 1) % 2)
                keys = f*R_BINS + j
            self.cells.add(keys, scale*other.cells.vals)
            self._done = None
            return
        for side in ("pos", "neg"):
            mine, b = getattr(self, side), scale*getattr(other, side)
            m = min(len(b), self.nb)
            mine[:m] += b[:m]
            if len(b) > self.nb:
                mine[-1] += np.sum(b[self.nb:])
        self.zero += scale*other.zero
        if self.off:
            self.lin += scale*other.lin

    def sens(self):
        """The sensitivities of the poles, aligned with poles(): those of
        the raw poles, or the r of each cell; None when there are none."""
        if self.cells is not None:
            return self._cell_poles()[2]
        if not self.raw or len(self.r) != len(self.w):
            return None
        return np.concatenate(self.r) if self.r else np.zeros(0)

    def _cell_poles(self):
        """(omega, weight, sens) of the filled cells, ascending in omega:
        a cell of W != 0 at sign(w) exp(<ln|w|>) and r = exp(<ln r>),
        both means weighted by |W|; the cells of the bin at w = 0 at 0,
        with r = 1."""
        if self._done is None:
            c = self.cells
            c.flush()
            W, aW, slw, slr = c.vals
            f = c.keys//R_BINS
            sel = (W != 0.0) & (aW > 0.0)
            W, aW, slw, slr, f = W[sel], aW[sel], slw[sel], slr[sel], f[sel]
            sign = np.where((f - 1) % 2 == 0, 1.0, -1.0)
            om = np.where(f == 0, 0.0, sign*np.exp(slw/aW))
            r = np.where(f == 0, 1.0, np.exp(slr/aW))
            o = np.argsort(om, kind="stable")
            self._done = (om[o], W[o], r[o])
        return self._done

    def poles(self):
        if self.cells is not None:
            return self._cell_poles()[:2]
        if self.raw:
            if not self.w:
                return np.zeros(0), np.zeros(0)
            return np.concatenate(self.w), np.concatenate(self.W)
        c = 10.0**(self.lw0 + (np.arange(self.nb) + 0.5)/self.nper)
        if self.gap > 0.0: # the centers of _gap_index, ascending
            g = self.gap
            wc = np.sqrt(c*c + g*g)
            lin = -g + (np.arange(self.off) + 0.5)*(2.0*g/self.off)
            om = np.concatenate([-wc[::-1], lin, wc])
            wt = np.concatenate([self.neg[::-1], self.lin, self.pos])
            sel = wt != 0.0
            return om[sel], wt[sel]
        om = np.concatenate([-c[::-1], [0.0], c])
        wt = np.concatenate([self.neg[::-1], [self.zero], self.pos])
        sel = wt != 0.0
        return om[sel], wt[sel]


GAP_EDGE = 1e-10 # a pole within GAP_EDGE*gap of the gap edge is at the edge


def _gap_index(w, gap, nlin, lw0, nper, nb, w_min):
    """The flat bin of every pole energy w on the mesh of a gapped bath:
    0 to nlin-1 the nlin linear bins of |w| < gap, nlin the bin at w = 0
    of the mesh without a gap (left empty), nlin + 1 + 2i the bin i of
    xi = sqrt(w^2 - gap^2) at w >= gap and nlin + 2 + 2i at w <= -gap,
    the logarithmic bins of _Collector in xi, with xi below w_min in the
    lowest bin of its side. The mesh is mirror symmetric in w, so a pole
    and its mirror -w land on mirrored bins (inside up to the bin edges).
    xi is formed as sqrt((|w| - gap)(|w| + gap)), which keeps its digits
    at the gap edge, and a pole within GAP_EDGE of the edge is at the
    edge, xi = 0: a level of the chain at zero energy (an odd chain) gives
    a quasiparticle at exactly the gap, which rounding puts on either
    side of it."""
    w = np.asarray(w, dtype=float)
    a = np.abs(w)
    inside = a < gap*(1.0 - GAP_EDGE)
    xi = np.sqrt(np.maximum((a - gap)*(a + gap), 0.0))
    i = ((np.log10(np.maximum(xi, w_min)) - lw0)*nper).astype(int)
    np.clip(i, 0, None if nb is None else nb - 1, out=i)
    out = nlin + 1 + 2*i + (w < 0)
    j = ((w[inside] + gap)*(nlin/(2.0*gap))).astype(int)
    out[inside] = np.clip(j, 0, nlin - 1)
    return out


class _DeviceCollector(object):
    """A binned _Collector whose bins are on a device (nrgdevice): add
    takes device arrays, absorb another _DeviceCollector, and poles
    returns host arrays, those of _Collector. The bins are summed in
    another order than on the host (index_add), so they agree to the
    rounding of the sums."""

    def __init__(self, dev, bins_per_decade, w_min, w_max):
        th = dev.torch
        self.dev, self.raw = dev, False
        self.lw0 = np.log10(w_min)
        self.nper = float(bins_per_decade)
        self.nb = (None if w_max is None else
                   int(np.ceil((np.log10(w_max) - self.lw0)*self.nper)) + 1)
        self.pos = th.zeros(self.nb or 0, dtype=th.float64, device=dev.dev)
        self.neg = th.zeros(self.nb or 0, dtype=th.float64, device=dev.dev)
        self.zero = th.zeros((), dtype=th.float64, device=dev.dev)
        self.w_min = w_min

    def add(self, w, W):
        th = self.dev.torch
        w, W = w.reshape(-1), W.reshape(-1)
        sel = W != 0.0
        w, W = w[sel], W[sel]
        a = th.abs(w)
        z = a < self.w_min
        self.zero = self.zero + th.sum(W[z])
        w, W, a = w[~z], W[~z], a[~z]
        i = ((th.log10(a) - self.lw0)*self.nper).to(th.int64).clamp(min=0)
        if self.nb is not None:
            i = i.clamp(max=self.nb - 1)
        p = w > 0
        for side, sel in (("pos", p), ("neg", ~p)):
            ii, WW = i[sel], W[sel]
            if ii.numel() == 0:
                continue
            acc = getattr(self, side)
            if self.nb is None:
                need = int(th.max(ii)) + 1
                if need > acc.numel():
                    acc = th.cat([acc, th.zeros(need - acc.numel(),
                                                dtype=acc.dtype,
                                                device=acc.device)])
            setattr(self, side, acc.index_add(0, ii, WW))

    def absorb(self, other, scale):
        for side in ("pos", "neg"):
            mine, b = getattr(self, side), scale*getattr(other, side)
            m = min(b.numel(), self.nb)
            mine[:m] += b[:m]
            if b.numel() > self.nb:
                mine[-1] += self.dev.torch.sum(b[self.nb:])
        self.zero = self.zero + scale*other.zero

    def poles(self):
        c = _Collector(self.nper, 10.0**self.lw0, None)
        c.nb = self.nb
        c.pos, c.neg = self.dev.get(self.pos), self.dev.get(self.neg)
        c.zero = float(self.zero)
        return c.poles()


def _collector(dev, bins_per_decade, w_min, w_max):
    """A _Collector, on the device when there is one and the poles are
    binned."""
    if dev is None or bins_per_decade is None:
        return _Collector(bins_per_decade, w_min, w_max)
    return _DeviceCollector(dev, bins_per_decade, w_min, w_max)


class _Ref(object):
    """An array of a shell spilled to disk: its offset, shape and dtype."""

    def __init__(self, off, shape, dtype=np.float64):
        self.off, self.shape, self.dtype = off, shape, np.dtype(dtype)


def _walk(obj, leaf):
    """obj with every array (or _Ref) replaced by leaf(it)."""
    if isinstance(obj, (np.ndarray, _Ref)):
        return leaf(obj)
    if isinstance(obj, dict):
        return {k: _walk(v, leaf) for k, v in obj.items()}
    if isinstance(obj, tuple):
        return tuple(_walk(v, leaf) for v in obj)
    return obj


class _Spilled(object):
    """Arrays of one shell in one file, read back through a memory map,
    so that only the shell in use is in memory. The file has no name
    (tempfile.TemporaryFile), so the system removes it when it is closed
    or the process ends, also when the process is killed. The arrays are
    float64, int64 (the keys of the cells of adaptive broadening) or
    complex128 (a pass with a complex pairing), written as 8-byte words
    (two per complex entry) and read back as views of the map."""

    def __init__(self, directory, obj):
        import tempfile
        arrays, size = [], [0]

        def ref(a):
            if a.dtype not in (np.float64, np.int64, np.complex128):
                raise TypeError("a spilled shell holds float64, int64 or "
                                "complex128 arrays, got %s" % a.dtype)
            arrays.append(a)
            words = a.size*(a.dtype.itemsize//8)
            size[0] += words
            return _Ref(size[0] - words, a.shape, a.dtype)
        self.template = _walk(obj, ref)
        self.size = max(1, size[0])
        self.file = tempfile.TemporaryFile(prefix="nrgspectral-",
                                           dir=directory)
        for a in arrays:
            np.ascontiguousarray(a).tofile(self.file)
        if not size[0]:
            np.zeros(1).tofile(self.file)
        self.file.flush()

    def load(self):
        flat = np.memmap(self.file, dtype=float, mode="r",
                         shape=(self.size,))

        def leaf(r):
            words = int(np.prod(r.shape, dtype=int))*(r.dtype.itemsize//8)
            a = flat[r.off:r.off + words]
            if r.dtype != np.float64:
                a = a.view(r.dtype)
            return a.reshape(r.shape)
        return _walk(self.template, leaf)

    def close(self):
        self.file.close()


def _nbytes(obj):
    if isinstance(obj, np.ndarray):
        return obj.nbytes
    if isinstance(obj, dict):
        return sum(_nbytes(v) for v in obj.values())
    if isinstance(obj, (tuple, list)):
        return sum(_nbytes(v) for v in obj)
    return 0


class _Lean(object):
    """The storage of spectral_poles (store="lean" or "disk"). A shell
    that is not the last keeps, once trimmed (trim):

    - UK: the kept columns of its eigenvectors, the only ones the
      backward pass needs at T = 0;
    - Z (T > 0): {l: sum over the components (l, a) of
      U_D[o:o+k] diag(x) U_D[o:o+k]^T}, the part of the backward step
      that its discarded states give, with x = exp(-(E - emin)/T), emin
      the lowest discarded energy; the step scales it by
      exp(logC - emin/T) (_discarded_weights);
    - ops: per operator block, the kept-discarded and discarded-kept
      blocks, the ones whose weights need R^n of the backward pass. The
      kept-kept block carries no pole off the last shell, and is kept
      only until the next shell has been built from it. The
      discarded-discarded block has the weight M^2 (x_a + x_b) times the
      same scale: zero at T = 0, so it is dropped (on the host iterate
      does not even form it, _carry's kept_next), and at T > 0 binned
      here, unscaled, per shell and operator (bins, when the mesh is
      known before the pass), or kept (raw poles, or a mesh that waits
      for the stop rule of the fixed point).

    With spill (a directory, or "" for the temporary directory of the
    system) the trimmed arrays go to one file per shell
    and are read back through a memory map.

    With the slopes of adaptive broadening (iterate's dz) the trimmed
    shell keeps d and slope_ambiguity, and with cells its discarded
    pairs at T > 0 are binned in (frequency, r) cells, summed at the end
    of trim. With spill, d and those cells go to the file of the shell
    too, and _lean_poles reads them back from there.

    With dev (nrgdevice) the products of Z run on the device from the
    eigenvectors there (trim's Ud), and the discarded pairs are binned
    there; what is stored stays on the host.

    The discarded pairs of an even operator (even, the names of those
    operators; _even) are binned in three sums, keyed (n, key) as the
    sums of _sums: the commutator M^2 (x_b - x_a), and its halves M^2 x_b
    and M^2 x_a, b the state it starts from. They never run on the
    device (spectral_poles takes the host for them)."""

    def __init__(self, T, mesh=None, spill=None, dev=None, cells=False,
                 floor_omega=0.0, even=(), pairs=()):
        """cells: the discarded pairs binned in (frequency, r) cells with
        the slopes of each shell (adaptive broadening), r = 1 on a shell
        below floor_omega (SLOPE_FLOOR). pairs: the pairs (A, B) of a
        cross spectrum (_check_pairs), whose discarded pairs are binned
        as those of an even operator, keyed (n, key) as the keys of
        _halves((A, B), ...)."""
        self.T, self.mesh, self.spill = float(T), mesh, spill
        self.dev = dev
        self.cells, self.floor_omega = cells, floor_omega
        self.even = frozenset(even)
        self.pairs = tuple(pairs)
        self.bins = {} # (n, name) -> _Collector of the discarded pairs
        self.bytes = 0 # what the trimmed shells hold
        self.files = [] # the _Spilled shells, closed by spectral_poles

    def trim(self, sh, n, Ud=None):
        T, nk, e = self.T, sh.nk, sh.e
        dev = self.dev
        x, emin = None, None
        if T > 0.0:
            ed = [v[nk[lab]:] for lab, v in e.items() if len(v) > nk[lab]]
            if ed:
                emin = min(float(np.min(v)) for v in ed)
                x = {lab: np.exp(-(v[nk[lab]:] - emin)/T)
                     for lab, v in e.items()}
        UK, Z = None, None
        if sh.U is not None:
            UK = {lab: np.array(U[:, :nk[lab]]) for lab, U in sh.U.items()}
            if x is not None and dev is not None and Ud is not None:
                Z = {}
                for lab, (cl, d) in sh.comps.items():
                    UD = Ud[lab][:, nk[lab]:]
                    if UD.shape[1] == 0:
                        continue
                    A = UD*dev.put(x[lab])[None, :]
                    for l, a, o, k in cl:
                        if k == 0:
                            continue
                        blk = A[o:o+k] @ UD[o:o+k].T # real (no device
                        # route with a phase)
                        Z[l] = Z[l] + blk if l in Z else blk
                Z = {l: dev.get(v) for l, v in Z.items()}
            elif x is not None:
                Z = {}
                for lab, (cl, d) in sh.comps.items():
                    UD = sh.U[lab][:, nk[lab]:]
                    if UD.shape[1] == 0:
                        continue
                    A = UD*x[lab][None, :]
                    for l, a, o, k in cl:
                        if k == 0:
                            continue
                        blk = A[o:o+k] @ UD[o:o+k].conj().T
                        Z[l] = Z[l] + blk if l in Z else blk
        kk, lean = {}, {}
        idx = {} # (lo, li) -> the bins of its discarded pairs (host)
        for name, blocks in sh.ops.items():
            kk[name], lean[name] = {}, {}
            for (lo, li), M in blocks.items():
                ko, ki = nk[lo], nk[li]
                if ko and ki:
                    kk[name][(lo, li)] = np.array(M[:ko, :ki])
                DD = None
                if x is not None and M.shape[0] > ko and M.shape[1] > ki:
                    D = M[ko:, ki:]
                    if self.mesh is None:
                        DD = np.array(D)
                    elif dev is not None:
                        Dd = dev.put(D)
                        W = Dd*(Dd*dev.put(x[li])[None, :]
                                + dev.put(x[lo])[:, None]*Dd)
                        w = (dev.put(e[lo][ko:])[:, None]
                             - dev.put(e[li][ki:])[None, :])
                        col = self.bins.get((n, name))
                        if col is None:
                            col = self.bins[(n, name)] = _DeviceCollector(
                                dev, self.mesh[0], self.mesh[1], None)
                        col.add(w, W)
                    else:
                        # the bins of w depend on (lo, li) only, so the
                        # operators share them, one bincount each
                        if name in self.even:
                            Ws = _halves(name, D*(D*x[li][None, :]),
                                         x[lo][:, None]*D*D)
                        else:
                            Ws = {name: _weight(D, D*x[li][None, :]
                                                + x[lo][:, None]*D)}
                        W = Ws[name]
                        for key in Ws:
                            if (n, key) not in self.bins:
                                self.bins[(n, key)] = _Collector(
                                    self.mesh[0], self.mesh[1], None,
                                    *self.mesh[2:], cells=self.cells)
                        col = self.bins[(n, name)]
                        if (lo, li) not in idx or len(idx[(lo, li)]) != W.size:
                            w = e[lo][ko:, None] - e[li][None, ki:]
                            if self.cells:
                                r = (np.ones(w.shape)
                                     if sh.omega < self.floor_omega else
                                     _pair_sens(sh.d[lo][ko:], sh.d[li][ki:],
                                                w))
                                idx[(lo, li)] = col.cell_set(w.ravel(),
                                                             r.ravel())
                            else:
                                idx[(lo, li)] = col.index(w.ravel())
                        for key, Wk in Ws.items():
                            self.bins[(n, key)].add_indexed(idx[(lo, li)],
                                                            Wk.ravel())
                lean[name][(lo, li)] = (np.array(M[:ko, ki:]),
                                        np.array(M[ko:, :ki]), DD)
        if x is not None and self.mesh is not None:
            # the discarded pairs of the cross spectra (no device, no
            # cells: spectral_poles refuses both with pairs)
            for pair in self.pairs:
                A, B = pair
                for (lo, li), MA in sh.ops[A].items():
                    MB = sh.ops[B].get((lo, li))
                    ko, ki = nk[lo], nk[li]
                    if (MB is None or MA.shape[0] <= ko
                            or MA.shape[1] <= ki):
                        continue
                    Ws = _cross_halves(pair, MA[ko:, ki:], MB[ko:, ki:],
                                       x[li], x[lo])
                    for key in Ws:
                        if (n, key) not in self.bins:
                            self.bins[(n, key)] = _Collector(
                                self.mesh[0], self.mesh[1], None,
                                *self.mesh[2:])
                    W = Ws[pair]
                    if (lo, li) not in idx or len(idx[(lo, li)]) != W.size:
                        w = e[lo][ko:, None] - e[li][None, ki:]
                        idx[(lo, li)] = self.bins[(n, pair)].index(w.ravel())
                    for key, Wk in Ws.items():
                        self.bins[(n, key)].add_indexed(idx[(lo, li)],
                                                        Wk.ravel())
        store = dict(UK=UK, Z=Z, ops=lean)
        self.bytes += _nbytes(store)
        d = getattr(sh, "d", None) # the slopes (adaptive broadening)
        cells = {}
        if self.cells:
            # the cells of this shell are complete: summed once here, so
            # that the pending groups of every shell do not wait for the
            # Lehmann sum (the same sums in the same order as there)
            for (m, name), col in self.bins.items():
                if m == n and col.cells is not None:
                    col.cells.flush()
                    cells[name] = (col.cells.keys, col.cells.vals)
        if self.spill is not None:
            # the slopes and the cells go to the file of the shell too
            if d is not None:
                store["d"] = d
            if cells:
                store["cells"] = cells
                for name in cells:
                    c = self.bins[(n, name)].cells
                    c.keys, c.vals = None, None # read back by _lean_poles
            store = _Spilled(self.spill or None, store)
            self.files.append(store)
        out = _Shell(e=e, e0=sh.e0, de=sh.de, nk=nk, comps=sh.comps,
                     omega=sh.omega, ops=kk, U=None, emin=emin, store=store)
        if getattr(sh, "complex", False):
            out.complex = True
        if d is not None:
            out.slope_ambiguity = sh.slope_ambiguity
            if self.spill is None:
                out.d = d
        return out


def _stored(sh):
    """The trimmed arrays of a shell (read back from disk if spilled)."""
    s = sh.store
    return s.load() if isinstance(s, _Spilled) else s


def _later_hoppings(t):
    """The largest |hopping| after each added site, 0 after the last one:
    what the stop by stop_omega reads next to omega_N (iterate)."""
    a = np.abs(np.asarray(t, dtype=float))
    if not len(a):
        return a
    return np.append(np.maximum.accumulate(a[::-1])[::-1][1:], 0.0)


def _last_omega(omega0, t, stop_omega, cut=None):
    """The scale of the last shell of iterate without stop_tol. cut: the
    shells that the stop reads (_channel_plan), every one by default."""
    om = omega0
    later = _later_hoppings(t)
    for j, tk in enumerate(t):
        om = abs(tk) if tk != 0.0 else om
        if (stop_omega is not None and om <= stop_omega
                and later[j] <= stop_omega and (cut is None or cut[j])):
            break
    return om


def _lean_density(shells, T, deg_tol, dev=None):
    """The backward pass on trimmed shells: RK[n] = {lab: R^n on the kept
    states} (n < N), RD as _discarded_weights, and R[N] = {lab: R^N}.
    Each shell's UK and Z are read once and dropped. With dev the RK are
    computed and kept on the device (_lean_density_device)."""
    N = len(shells) - 1
    RD, logC = _discarded_weights(shells, T, deg_tol)
    RN = {lab: np.diag(v) for lab, v in RD[N].items()}
    if dev is not None:
        RK = _lean_density_device(shells, T, RD, logC, dev)
        return RK, RD, RN, logC
    RK = [None]*(N + 1)
    dt = _shells_dtype(shells) # complex with a pairing with a phase
    for n in range(N - 1, -1, -1):
        sh, nxt = shells[n], shells[n + 1]
        acc = {lab: np.zeros((k, k), dtype=dt) for lab, k in sh.nk.items()}
        if n + 1 == N:
            for lab, (cl, d) in nxt.comps.items():
                Y = nxt.U[lab] @ RN[lab] @ nxt.U[lab].conj().T
                for l, a, o, k in cl:
                    acc[l] += Y[o:o+k, o:o+k]
        else:
            st = _stored(nxt)
            for lab, (cl, d) in nxt.comps.items():
                U = st["UK"][lab]
                if U.shape[1] == 0:
                    continue
                A = U @ RK[n + 1][lab]
                for l, a, o, k in cl:
                    if k:
                        acc[l] += A[o:o+k] @ U[o:o+k].conj().T
            if st["Z"]:
                c = np.exp(logC[n + 1] - nxt.emin/T)
                for l, Zl in st["Z"].items():
                    acc[l] += c*Zl
            del st
            if not isinstance(nxt.store, _Spilled):
                nxt.store["UK"] = nxt.store["Z"] = None
        RK[n] = {lab: 0.5*(M + M.conj().T) for lab, M in acc.items()}
    return RK, RD, RN, logC


def _lean_density_device(shells, T, RD, logC, dev):
    """RK of _lean_density on the device: the same steps, with the kept
    eigenvectors and Z of each shell sent once, and R^n kept there."""
    th = dev.torch
    N = len(shells) - 1
    RK = [None]*(N + 1)
    for n in range(N - 1, -1, -1):
        sh, nxt = shells[n], shells[n + 1]
        acc = {lab: th.zeros((k, k), dtype=th.float64, device=dev.dev)
               for lab, k in sh.nk.items()}
        if n + 1 == N:
            for lab, (cl, d) in nxt.comps.items():
                U = dev.put(nxt.U[lab])
                Y = (U*dev.put(RD[N][lab])[None, :]) @ U.T
                for l, a, o, k in cl:
                    acc[l] += Y[o:o+k, o:o+k]
        else:
            st = _stored(nxt)
            for lab, (cl, d) in nxt.comps.items():
                if st["UK"][lab].shape[1] == 0:
                    continue
                U = dev.put(st["UK"][lab])
                A = U @ RK[n + 1][lab]
                for l, a, o, k in cl:
                    if k:
                        acc[l] += A[o:o+k] @ U[o:o+k].T
            if st["Z"]:
                c = float(np.exp(logC[n + 1] - nxt.emin/T))
                for l, Zl in st["Z"].items():
                    acc[l] += c*dev.put(Zl)
            del st
            if not isinstance(nxt.store, _Spilled):
                nxt.store["UK"] = nxt.store["Z"] = None
        RK[n] = {lab: 0.5*(M + M.T) for lab, M in acc.items()}
    return RK


def _sens(d, n, lo, li, w, slopes, ro=slice(None), ri=slice(None)):
    """The sensitivity r = |d_a - d_b|/|w| of the poles w of the block
    pair (lo, li) of shell n, d the slopes of that shell (the rows ro and
    columns ri of them), or None without slopes. A pole at w = 0, or on a
    shell at or past slopes["floor_shell"], takes r = 1."""
    if slopes is None:
        return None
    w = np.asarray(w)
    floor = slopes.get("floor_shell")
    if floor is not None and n >= floor:
        return np.ones(w.shape)
    return _pair_sens(d[lo][ro], d[li][ri], w)


def _shell_slopes_of(sh, st):
    """The slopes of a trimmed shell: in its stored arrays when they were
    spilled to disk (_Lean.trim), else on the shell; None without."""
    if isinstance(st, dict) and "d" in st:
        return st["d"]
    return getattr(sh, "d", None)


def _pair_sens(dlo, dli, w):
    """r = |d_a - d_b|/|w| of the poles w between the states of the slopes
    dlo (rows) and dli (columns); 1 at w = 0."""
    dd = np.abs(dlo[:, None] - dli[None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(w != 0.0, dd/np.abs(w), 1.0)


def _lean_poles(shells, start, lean, T, deg_tol, bins_per_decade, w_min,
                w_max, dev=None, slopes=None, gap=0.0, gap_bins=0,
                bound=None, cells=False, pairs=(), xcols=None):
    """The Lehmann sum of spectral_poles on trimmed shells, shell by
    shell in the order of the full route. Returns (by_op, allc, R0, RD).
    With dev and binned poles the backward pass, the weights and the bins
    are on the device (_lean_poles_device). gap, gap_bins: the mesh of
    a gapped bath (_Collector); bound: the subgap peaks (_take_peaks);
    cells: binned in (frequency, r) cells with the sensitivities of the
    slopes (adaptive broadening). pairs, xcols: the pairs of the cross
    spectra (_check_pairs) and their collectors, keyed as _halves, which
    this fills (_cross_halves)."""
    if dev is not None and bins_per_decade is not None:
        return _lean_poles_device(shells, start, lean, T, deg_tol,
                                  bins_per_decade, w_min, w_max, dev)
    N = len(shells) - 1
    RK, RD, RN, logC = _lean_density(shells, T, deg_tol)
    binned = bins_per_decade is not None
    # shell by shell, operator by operator: the energies of a block pair
    # and their bins are the same for every operator, so binned they are
    # computed once per shell (idx); the poles of each operator are added
    # in the order of the full route
    sums = _sums(start.ops, start.shift)
    by_op = {key: _Collector(bins_per_decade, w_min, w_max, gap, gap_bins,
                             cells=cells)
             for key, name, part in sums}
    names = [name for key, name, part in sums if key == name]
    for n, sh in enumerate(shells):
        idx, near = {}, {}
        if n == N:
            counts = None if bound is None else bound(sh.e)
            dN = getattr(sh, "d", None)
            for name in names:
                for (lo, li), M in sh.ops[name].items():
                    if _even(start.shift[name]):
                        Ws = _halves(name, M*(M @ RN[li]), M*(RN[lo] @ M))
                    else:
                        Ws = {name: _weight(M, M @ RN[li] + RN[lo] @ M)}
                    for key, W in Ws.items():
                        col = by_op[key]
                        if counts is not None:
                            W = _take_peaks(col, sh.e, lo, li, W, counts)
                        if not binned:
                            w = sh.e[lo][:, None] - sh.e[li][None, :]
                            r = _sens(dN, n, lo, li, w, slopes)
                            col.add(w.ravel(), W.ravel(),
                                    None if r is None else r.ravel())
                            continue
                        if (lo, li) not in idx or len(idx[(lo, li)]) != W.size:
                            w = sh.e[lo][:, None] - sh.e[li][None, :]
                            if cells:
                                r = _sens(dN, n, lo, li, w, slopes)
                                idx[(lo, li)] = col.cell_set(w.ravel(),
                                                             r.ravel())
                            else:
                                idx[(lo, li)] = col.index(w.ravel())
                        col.add_indexed(idx[(lo, li)], W.ravel())
            for pair in pairs:
                A, B = pair
                for (lo, li), MA in sh.ops[A].items():
                    MB = sh.ops[B].get((lo, li))
                    if MB is None:
                        continue
                    Ws = _cross_halves(pair, MA, MB, RN[li], RN[lo])
                    if binned and len(idx.get((lo, li), ())) == MA.size:
                        w = None # its bins are those of the operators
                    else:
                        w = (sh.e[lo][:, None] - sh.e[li][None, :]).ravel()
                        if binned:
                            idx[(lo, li)] = xcols[pair].index(w)
                    for key, W in Ws.items():
                        if binned:
                            xcols[key].add_indexed(idx[(lo, li)], W.ravel())
                        else:
                            xcols[key].add(w, W.ravel())
            continue
        st = _stored(sh)
        dn = _shell_slopes_of(sh, st)
        for name in names:
            for (lo, li), (KD, DK, DD) in st["ops"][name].items():
                ko, ki = sh.nk[lo], sh.nk[li]
                elo, eli = sh.e[lo], sh.e[li]
                rlo, rli = RD[n][lo], RD[n][li]
                if _even(start.shift[name]):
                    # the particle half (rows: M R_in) and the hole half
                    # (R_out M) apart, in the order of the anticommutator
                    P2 = DK*(DK @ RK[n][li])
                    H2 = DK*(rlo[:, None]*DK)
                    if DD is not None:
                        P2 = np.hstack([P2, DD*(DD*rli[None, :])])
                        H2 = np.hstack([H2, DD*(rlo[:, None]*DD)])
                    Ws = _halves(name, np.concatenate([
                        (KD*(KD*rli[None, :])).ravel(), P2.ravel()]),
                                 np.concatenate([(KD*(RK[n][lo] @ KD)).ravel(),
                                                 H2.ravel()]))
                    if (lo, li) not in near:
                        near[(lo, li)] = _near_pairs(elo, eli, ko, ki,
                                                     DD is not None, T)
                    _balance(Ws, name, near[(lo, li)])
                else:
                    W1 = _weight(KD, KD*rli[None, :] + RK[n][lo] @ KD)
                    W2 = _weight(DK, DK @ RK[n][li] + rlo[:, None]*DK)
                    if DD is not None: # the rows of the full block, in order
                        W2 = np.hstack([W2, _weight(DD, DD*rli[None, :]
                                                    + rlo[:, None]*DD)])
                    Ws = {name: np.concatenate([W1.ravel(), W2.ravel()])}
                W = Ws[name]
                key = (lo, li, DD is not None)
                if binned and key in idx and len(idx[key]) == W.size:
                    for k, Wk in Ws.items():
                        by_op[k].add_indexed(idx[key], Wk)
                    continue
                w1 = elo[:ko, None] - eli[None, ki:]
                if DD is not None:
                    w2 = elo[ko:, None] - eli[None, :]
                else:
                    w2 = elo[ko:, None] - eli[None, :ki]
                w = np.concatenate([w1.ravel(), w2.ravel()])
                rr = None
                if slopes is not None and (cells or not binned):
                    r1 = _sens(dn, n, lo, li, w1, slopes, slice(None, ko),
                               slice(ki, None))
                    r2 = _sens(dn, n, lo, li, w2, slopes, slice(ko, None),
                               slice(None) if DD is not None
                               else slice(None, ki))
                    rr = np.concatenate([r1.ravel(), r2.ravel()])
                col = by_op[name]
                if binned:
                    idx[key] = (col.cell_set(w, rr) if cells
                                else col.index(w))
                    for k, Wk in Ws.items():
                        by_op[k].add_indexed(idx[key], Wk)
                else:
                    for k, Wk in Ws.items():
                        by_op[k].add(w, Wk, rr)
        for pair in pairs:
            A, B = pair
            for (lo, li), (KDA, DKA, DDA) in st["ops"][A].items():
                if (lo, li) not in st["ops"][B]:
                    continue
                KDB, DKB, DDB = st["ops"][B][(lo, li)]
                ko, ki = sh.nk[lo], sh.nk[li]
                elo, eli = sh.e[lo], sh.e[li]
                rlo, rli = RD[n][lo], RD[n][li]
                # kept rows, discarded columns: R_in diagonal (rli), R_out
                # the kept block; discarded rows: R_in the kept block for
                # the kept columns and rli for the discarded ones
                W1 = _cross_halves(pair, KDA, KDB, rli, RK[n][lo])
                W2 = _cross_halves(pair, DKA, DKB, RK[n][li], rlo)
                if DDA is not None:
                    W3 = _cross_halves(pair, DDA, DDB, rli, rlo)
                    W2 = {k: np.hstack([W2[k], W3[k]]) for k in W2}
                Ws = {k: np.concatenate([W1[k].ravel(), W2[k].ravel()])
                      for k in W1}
                if (lo, li) not in near:
                    near[(lo, li)] = _near_pairs(elo, eli, ko, ki,
                                                 DDA is not None, T)
                _balance(Ws, pair, near[(lo, li)])
                key = (lo, li, DDA is not None)
                if not (binned and len(idx.get(key, ())) == Ws[pair].size):
                    w1 = elo[:ko, None] - eli[None, ki:]
                    if DDA is not None:
                        w2 = elo[ko:, None] - eli[None, :]
                    else:
                        w2 = elo[ko:, None] - eli[None, :ki]
                    w = np.concatenate([w1.ravel(), w2.ravel()])
                    if binned:
                        idx[key] = xcols[pair].index(w)
                for k, Wk in Ws.items():
                    if binned:
                        xcols[k].add_indexed(idx[key], Wk)
                    else:
                        xcols[k].add(w, Wk)
        for key, col in (xcols or {}).items():
            dd = lean.bins.get((n, key))
            if dd is not None:
                col.absorb(dd, np.exp(logC[n] - sh.emin/T))
        spilled = st.get("cells", {}) if isinstance(st, dict) else {}
        for name, col in by_op.items():
            dd = lean.bins.get((n, name))
            if dd is not None:
                if name in spilled: # the cells of the disk store
                    dd.cells.keys, dd.cells.vals = spilled[name]
                col.absorb(dd, np.exp(logC[n] - sh.emin/T))
                if name in spilled:
                    dd.cells.keys = dd.cells.vals = None
        del st, dn, spilled
    # every operator's poles once more for the sum: the sum of the bins,
    # or the raw poles of the operators one after the other, the order of
    # the full route
    allc = _Collector(bins_per_decade, w_min, w_max, gap, gap_bins,
                      cells=cells)
    for name in names: # the halves of an even operator stay out of it
        col = by_op[name]
        if binned:
            allc.absorb(col, 1.0)
        else:
            allc.w += col.w
            allc.W += col.W
            allc.r += col.r
    if N == 0:
        R0 = RN
    else:
        R0 = {}
        for lab, e in shells[0].e.items():
            k = shells[0].nk[lab]
            M = np.zeros((len(e), len(e)), dtype=_shells_dtype(shells))
            M[:k, :k] = RK[0][lab]
            M[k:, k:] = np.diag(RD[0][lab])
            R0[lab] = M
    return by_op, allc, R0, RD


def _lean_poles_device(shells, start, lean, T, deg_tol, bins_per_decade,
                       w_min, w_max, dev):
    """_lean_poles on the device: the same weights, from blocks sent once
    per shell and operator, binned there."""
    N = len(shells) - 1
    RK, RD, RN, logC = _lean_density(shells, T, deg_tol, dev=dev)
    put = dev.put
    by_op = {}
    allc = _DeviceCollector(dev, bins_per_decade, w_min, w_max)
    for name in start.ops:
        col = _DeviceCollector(dev, bins_per_decade, w_min, w_max)
        for n, sh in enumerate(shells):
            e = {lab: put(v) for lab, v in sh.e.items()}
            r = {lab: put(v) for lab, v in RD[n].items()}
            if n == N:
                for (lo, li), M in sh.ops[name].items():
                    Md = put(M)
                    W = Md*(Md*r[li][None, :] + r[lo][:, None]*Md)
                    w = e[lo][:, None] - e[li][None, :]
                    col.add(w, W)
                    allc.add(w, W)
                continue
            st = _stored(sh)
            for (lo, li), (KD, DK, DD) in st["ops"][name].items():
                ko, ki = sh.nk[lo], sh.nk[li]
                elo, eli = e[lo], e[li]
                rlo, rli = r[lo], r[li]
                if KD.size:
                    KDd = put(KD)
                    W1 = KDd*(KDd*rli[None, :] + RK[n][lo] @ KDd)
                    w1 = elo[:ko, None] - eli[None, ki:]
                    col.add(w1, W1)
                    allc.add(w1, W1)
                if DK.size:
                    DKd = put(DK)
                    W2 = DKd*(DKd @ RK[n][li] + rlo[:, None]*DKd)
                    w2 = elo[ko:, None] - eli[None, :ki]
                    col.add(w2, W2)
                    allc.add(w2, W2)
                if DD is not None and DD.size:
                    DDd = put(DD)
                    W3 = DDd*(DDd*rli[None, :] + rlo[:, None]*DDd)
                    w3 = elo[ko:, None] - eli[None, ki:]
                    col.add(w3, W3)
                    allc.add(w3, W3)
            del st
            dd = lean.bins.get((n, name))
            if dd is not None:
                c = float(np.exp(logC[n] - sh.emin/T))
                col.absorb(dd, c)
                allc.absorb(dd, c)
        by_op[name] = col
    if N == 0:
        R0 = RN
    else:
        R0 = {}
        for lab, e in shells[0].e.items():
            k = shells[0].nk[lab]
            M = np.zeros((len(e), len(e)))
            M[:k, :k] = dev.get(RK[0][lab])
            M[k:, k:] = np.diag(RD[0][lab])
            R0[lab] = M
    return by_op, allc, R0, RD


class NRGSpectrum(object):
    """Result of spectral_poles: omega and weight (the poles, binned or
    raw), per operator in by_operator, sum_rule (sum over the operators of
    Tr[rho {O, O^dag}] on the start shell, None if the start shell has no
    exact anticommutator) and total (the sum of the weights), T, the
    shells' scales omega_n, ground energies E0 and kept counts nkept,
    trace (Tr rho), the weight of the discarded states per shell
    (discarded_weight) and the spectrum of the last shell (spectrum,
    relative to its ground energy, with its labels). levels is {lab:
    energies} of every shell, relative to its ground, and peaks the poles
    kept apart by bound= (empty lists without it); total counts them.
    cut_ratio is the certificate of the truncation (_cut_ratio): the lowest
    discarded energy of a shell over the largest hopping after it, the
    smallest over the shells (None without a cut). The routes that build a
    chain warn below CUT_RATIO_MIN."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def spectral_poles(start, eps, t, keep=400, T=0.0, flip=None,
                   bins_per_decade=200, w_min=None, deg_tol=DEG_TOL,
                   shells=None, stop_tol=None, stop_nlev=16, stop_extra=4,
                   stop_omega=None, keep0=KEEP0_SAME, store="lean",
                   spill_dir=None, device=None, step="pair", channels=None,
                   env_eps=None, adaptive=False, dz=None, seed=None,
                   gap=0.0, gap_bins=None, bound=None, env_logz=None,
                   delta=None, pairs=None):
    """Poles of A(w) of every operator of start (a StartShell) on the
    chain that continues it with the onsite energies eps and hoppings t
    (t[k] links the last site of the previous shell to the site of
    eps[k]), by the complete-basis NRG of the module docstring, keeping
    keep states per shell (None keeps all; keep0 on the start shell, as
    in iterate), at temperature T (0 is the
    ground manifold of the last shell). flip (default: when the start
    shell is symmetric under the flip of all spins, which holds at B = 0)
    sets the spectra of (Q, 2Sz) and (Q, -2Sz) to their mean on every
    shell. bins_per_decade=None returns every pole as it is (for short
    chains and tests); otherwise the poles are binned, those with |w|
    below w_min (default 1e-4 times the smaller of omega_N and T>0) into
    one bin at w = 0. shells, the output of iterate, skips the forward
    pass. stop_tol, stop_nlev, stop_extra and stop_omega are the stop rule
    of iterate (off by default: every site of eps is added). Returns an
    NRGSpectrum; its stop says why the forward pass ended. A start shell
    of two channels (start.F2) takes the sites of the two chains
    interleaved, (A0, B0, A1, B1, ...), cut after each pair (iterate);
    stop_tol and device are refused with it. step="interleaved" cuts
    after every site, with channels the chain of each site (iterate,
    merge_chains). A start shell of three channels (start.F3) takes
    step="interleaved" only (step=None picks it), with channels 0, 1 or
    2 for each site.

    store sets what the forward pass keeps for the backward pass (README
    section 6a of docs/new_methods/impurity_cluster_nrg): "lean" (the
    default) keeps of each shell but the last only what the backward
    pass and the Lehmann sum read (_Lean), "disk" the same in one file
    per shell under spill_dir (default the temporary directory of the
    system), removed at the end, and "full" every eigenvector and
    operator block, with R^n dense on every shell, which is the reference
    route and the one taken for shells given by the caller. The three
    give the same poles to roundoff. The files of "disk" have no name and
    go when the call ends; spill_dir has to be on a disk, since a file on
    a tmpfs (/tmp on many clusters) is memory. stored_bytes on the result
    is what
    the shells held at the end of the forward pass (and R for "full").

    device runs the forward pass on a device (iterate, nrgdevice): None
    the host, "torch" a CUDA card through PyTorch (the host, with a
    warning, when there is none), "torch:cpu" the same route on the CPU.
    The poles agree with the host to the rounding of the two eigensolvers;
    shells given by the caller are not recomputed.

    env_eps (None by default) is one energy per added site, aligned with
    eps: the onsite energies that do not scale with omega_n, which the
    full density matrix at T > 0 then counts in the environment of the
    earlier shells (_environment). None counts every later site as 4
    states at zero energy, the rule of a normal chain, whose eps_n are
    of the order of t_n and neglected with the hoppings. env_logz (None
    by default, not with env_eps) is the general form: a function of T
    that returns, for every added site, the log of the partition function
    of that site alone, its own terms with an empty site at zero energy;
    env_eps is the case env_logz(T) = 2 ln(1 + exp(-env_eps/T)).

    delta (None by default) is one pairing per added site, Route B of
    docs/nrg_pairing_plan.md (iterate): the start shell then has the
    labels (Q mod 2, 2Sz), and so does the result. A complex delta (a
    phase that differs from site to site, nrgpairing.junction_poles)
    runs the complex pass of iterate; it serves the spectra of operators
    that change the fermion parity, on the host, with the fixed kernel,
    and refuses operators that keep it, pairs and adaptive.

    adaptive=True also returns the sensitivity of every pole, sens, next
    to omega and weight (and sens_by_operator), for the adaptive
    broadening of docs/adaptive_broadening_plan.md:
    r = |d_a - d_b|/|w| for a pole w = E_a - E_b of one shell, with
    d_a = <a|dH/dx|a> carried through the shells (iterate), x =
    z ln(Lambda); r = 1 for a pole that follows the mesh and r -> 0 for
    one that physics pins. dz = (deps, dt) are the derivatives of eps
    and t with respect to x (wilsonchain.wilson_chain_dz), seed those of
    the onsite energy of the last site of each bath channel of the start
    shell (None: it holds no Wilson site). Without dz every pole takes
    r = 1, with a warning. A pole at w = 0 takes r = 1, and so does every
    pole of a shell below the rounding floor of the slopes,
    omega_n < SLOPE_FLOOR omega_0 (slopes["floor_shell"]). Binned, every
    frequency bin is split into R_BINS geometric bins of r clipped to
    [R_MIN, R_MAX], and each filled cell is one pole at the |W|-weighted
    mean of ln|w| of its poles, with r the |W|-weighted mean of ln r;
    summed over r the cells hold the weights of the bins of today. The
    forward pass runs on the host (device= is dropped with a warning),
    and neither a gapped bath nor its subgap peaks (gap, bound) take
    it. Without dz the poles are those of today, with sens 1. The
    result holds slopes, a dict with slope_ambiguity (the largest
    off-diagonal element of dH/dx inside a degenerate level of a shell,
    over omega_n: the part of a slope that depends on the basis) and
    floor_shell.

    gap, gap_bins and bound serve a gapped bath (nrgpairing). gap > 0
    (binned poles only) bins on the mesh of _gap_index: gap_bins linear
    bins inside |w| < gap, and outside it the logarithmic bins of
    bins_per_decade in xi = sqrt(w^2 - gap^2), between w_min and the top.
    bound, a function of the energies of the last shell ({lab: energies,
    ascending, relative to its ground}) that returns the number of bound
    states of each label, keeps the poles between two bound states of
    the last shell apart, unbinned, in the result's peaks ({name: [dict
    of omega, weight and the labels and indices of the two states]});
    total counts them. Neither runs on a device. None of them (the
    default) is the route of today bit for bit.

    pairs (None by default) asks for cross spectra: a list of (A, B), two
    operators of start that keep the fermion parity and have the same
    shift (S^z of two spins, or S^+ of two spins). The result then holds
    cross ({(A, B): (omega, weight)}, the commutator, with the weights
    (p_b - p_a) <a|A|b> <a|B|b>), cross_parts ({(A, B): {"particle",
    "hole"}}, the correlation functions with p_b and p_a), cross_totals
    and their exact values cross_rules (Tr R0 A^dag B, Tr R0 B A^dag);
    by_operator, total and the sum rule are those of the operators,
    unchanged. The weights of a cross spectrum have both signs. The full
    density matrix gives each half in the form MA*(MB R), averaged with
    (B, A) (_cross_halves), so the result is symmetric in A and B. Not
    with adaptive."""
    eps, t = np.asarray(eps, dtype=float), np.asarray(t, dtype=float)
    pairs = _check_pairs(start, pairs)
    if _pairing_values(delta)[1] or _complex_start(start):
        _check_complex_route(start, pairs, adaptive, device)
    if pairs and adaptive:
        raise ValueError("cross spectra (pairs=) are offered with the fixed "
                         "kernel, not with adaptive=True")
    even = [name for name in start.ops if _even(start.shift[name])]
    if even:
        _check_even_route(gap, bound, delta, getattr(start, "info", None),
                          [start.shift[name] for name in even])
        if device is not None:
            warnings.warn("spectral_poles: the spectra of operators that keep "
                          "the fermion parity (%s) are summed on the host, so "
                          "device=%r is not used" % (", ".join(even), device),
                          RuntimeWarning, stacklevel=2)
            device = None
    slopes = None
    if adaptive:
        if (gap and float(gap) > 0.0) or bound is not None:
            raise ValueError("adaptive=True does not take the mesh of a "
                             "gapped bath or its subgap peaks (gap=, "
                             "bound=) yet")
        if shells is not None:
            raise ValueError("adaptive=True carries the slopes in its own "
                             "forward pass, so it does not take shells=")
        if device is not None:
            warnings.warn("spectral_poles: the slopes of adaptive=True are "
                          "carried on the host, so device=%r is not used"
                          % (device,), RuntimeWarning, stacklevel=2)
            device = None
        if dz is None:
            warnings.warn("spectral_poles: adaptive=True without the "
                          "derivatives of the chain (dz, or wilson_dz with "
                          "wilson=); every pole takes r = 1, the fixed "
                          "kernel", RuntimeWarning, stacklevel=2)
            slopes = dict(slope_ambiguity=None, floor_shell=0)
        else:
            slopes = dict(floor_shell=None)
    elif dz is not None or seed is not None:
        raise ValueError("dz and seed are the derivatives of adaptive=True")
    if slopes is None or dz is None:
        dz = seed = None
    # the (frequency, r) cells, only with slopes, so that without them the
    # binned route is that of today bit for bit
    cells = dz is not None and bins_per_decade is not None
    gap = float(gap)
    if gap < 0.0:
        raise ValueError("gap must be >= 0, got %r" % (gap,))
    if gap > 0.0 and bins_per_decade is not None and (
            isinstance(gap_bins, bool)
            or not isinstance(gap_bins, (int, np.integer)) or gap_bins < 2):
        raise ValueError("a gap needs gap_bins, the number of linear bins "
                         "inside it (an integer >= 2), got %r" % (gap_bins,))
    if (gap > 0.0 or bound is not None) and device is not None:
        raise ValueError("the mesh of a gapped bath and its subgap peaks "
                         "(gap=, bound=) do not run on a device yet")
    extra = {} # the keywords of a gapped bath, only when used
    if gap > 0.0 and bins_per_decade is not None:
        extra.update(gap=gap, gap_bins=int(gap_bins))
    if bound is not None:
        extra["bound"] = bound
    if T < 0.0:
        raise ValueError("T must be >= 0, got %r" % (T,))
    if env_eps is not None:
        if env_logz is not None:
            raise ValueError("give env_eps or env_logz, not both")
        env_eps = np.asarray(env_eps, dtype=float)
        if env_eps.shape != eps.shape:
            raise ValueError("env_eps needs one energy per added site, %d, "
                             "got shape %r" % (len(eps), env_eps.shape))

        env_logz = _eps_logz(env_eps)
    if env_logz is not None and shells is not None:
        raise ValueError("env_eps and env_logz mark the shells of the "
                         "forward pass of this call, so they do not take "
                         "shells=")
    cut = _channel_plan(start, len(t), stop_tol, device, step,
                        channels)[1] # refusals first
    device = nrgdevice.get_device(device) # once, so that it warns once
    if store not in ("lean", "disk", "full"):
        raise ValueError("store must be \"lean\", \"disk\" or \"full\", got "
                         "%r" % (store,))
    if flip is None:
        flip = _flip_symmetric(start)
    if shells is not None:
        if store == "disk":
            warnings.warn("spectral_poles: shells given by the caller hold "
                          "every block, so store=\"disk\" is not used",
                          RuntimeWarning, stacklevel=2)
        store = "full"
    if store == "full":
        if shells is None:
            shells = iterate(start, eps, t, keep=keep, flip=flip,
                             stop_tol=stop_tol, stop_nlev=stop_nlev,
                             stop_extra=stop_extra, stop_omega=stop_omega,
                             keep0=keep0, device=device, step=step,
                             channels=channels, dz=dz, seed=seed,
                             delta=delta)
            _mark_environment(shells, env_logz, T)
        _slope_floor(shells, slopes, dz)
        kw = dict(extra) if slopes is None else dict(extra, slopes=slopes)
        if cells:
            kw["cells"] = True
        if pairs:
            kw["pairs"] = pairs
        r = _poles_full(start, shells, T, deg_tol, bins_per_decade, w_min,
                        keep, keep0, flip, **kw)
        r.cut_ratio = _cut_ratio(shells, t)
        return r
    spill = (spill_dir or "") if store == "disk" else None
    lean = None
    try:
        # the discarded pairs are binned in the forward pass at T > 0 when
        # the mesh is known before it, which the stop rule of the fixed
        # point is not
        mesh = None
        if T > 0.0 and bins_per_decade is not None and (
                w_min is not None or stop_tol is None):
            wm = w_min
            if wm is None:
                wm = 1e-4*min(_last_omega(start.omega, t, stop_omega, cut),
                              T)
            mesh = (bins_per_decade, wm)
            if "gap" in extra:
                mesh = mesh + (extra["gap"], extra["gap_bins"])
        lean = (_Lean(T, mesh=mesh, spill=spill, dev=device, even=even,
                      pairs=pairs)
                if not cells else
                _Lean(T, mesh=mesh, spill=spill, dev=device, cells=True,
                      floor_omega=SLOPE_FLOOR*start.omega, even=even))
        shells = iterate(start, eps, t, keep=keep, flip=flip,
                         stop_tol=stop_tol, stop_nlev=stop_nlev,
                         stop_extra=stop_extra, stop_omega=stop_omega,
                         keep0=keep0, _lean=lean, device=device, step=step,
                         channels=channels, dz=dz, seed=seed, delta=delta)
        _mark_environment(shells, env_logz, T)
        _slope_floor(shells, slopes, dz)
        last = shells[-1]
        stored = lean.bytes + _nbytes(last.U) + _nbytes(last.ops)
        spread = max(float(max(np.max(e) for e in sh.e.values()))
                     for sh in shells)
        if w_min is None:
            w_min = 1e-4*(min(last.omega, T) if T > 0 else last.omega)
        if mesh is not None and mesh[1] != w_min:
            raise RuntimeError("spectral_poles: the mesh of the forward pass "
                               "(w_min %r) is not that of the shells (%r)"
                               % (mesh[1], w_min))
        kw = dict(extra) if slopes is None else dict(extra, slopes=slopes)
        if cells:
            kw["cells"] = True
        xcols = {}
        if pairs:
            xcols = {key: _Collector(bins_per_decade, w_min,
                                     2.0*spread + w_min)
                     for pair in pairs for key in _halves(pair, 0, 0)}
            kw.update(pairs=pairs, xcols=xcols)
        cols, allc, R0, RD = _lean_poles(shells, start, lean, T, deg_tol,
                                         bins_per_decade, w_min,
                                         2.0*spread + w_min, dev=device,
                                         **kw)
    finally:
        for f in (lean.files if lean is not None else []):
            f.close()
    wD = np.array([sum(float(np.sum(v)) for v in d.values()) for d in RD])
    r = _result(start, shells, T, R0, wD, cols, allc, keep, keep0, flip,
                stored, store, slopes, xcols=xcols, pairs=pairs)
    r.cut_ratio = _cut_ratio(shells, t)
    return r


SLOPE_FLOOR = 0.0 # shells with omega_n below this times omega_0 take r = 1;
# no rounding floor was measured down to 1e-27 D, and d/e = -1 of a fixed
# point is off by 5e-3 to 2e-2 for an impurity without particle-hole
# symmetry as physics, so r = 1 there would be wrong by as much


def _slope_floor(shells, slopes, dz):
    """The first shell below the rounding floor of the slopes,
    omega_n < SLOPE_FLOOR omega_0, into slopes["floor_shell"] (None when
    every shell is above it), and the largest slope_ambiguity."""
    if slopes is None or dz is None:
        return
    om0 = shells[0].omega
    below = [n for n, sh in enumerate(shells)
             if sh.omega < SLOPE_FLOOR*om0]
    slopes["floor_shell"] = below[0] if below else None
    slopes["slope_ambiguity"] = max(float(sh.slope_ambiguity)
                                    for sh in shells)


def _eps_logz(env_eps):
    """env_logz of the onsite energies env_eps of the added sites,
    2 ln(1 + exp(-eps/T)) each (spectral_poles); None for None."""
    if env_eps is None:
        return None
    env_eps = np.asarray(env_eps, dtype=float)

    def logz(T):
        return 2.0*np.logaddexp(0.0, -env_eps/T)
    return logz


def _mark_environment(shells, env_logz, T):
    """Give every shell after the first env_lz, the log of the partition
    function at T of the site it added (_environment), from env_logz(T),
    one value per added site; nothing with env_logz None or at T = 0."""
    if env_logz is None or not T > 0.0:
        return
    lz = np.asarray(env_logz(T), dtype=float)
    if lz.ndim != 1 or len(lz) < len(shells) - 1:
        raise ValueError("env_logz(T) needs one value per added site, got "
                         "shape %r for %d shells after the first"
                         % (lz.shape, len(shells) - 1))
    for j, sh in enumerate(shells[1:]):
        sh.env_lz = float(lz[j])


def _take_peaks(col, e, lo, li, W, counts):
    """The pairs of two bound states of the last shell, the first
    counts[lab] states of each label (spectral_poles, bound=): their poles
    go to col.peaks with the labels and the indices of the two states,
    and W is returned without them, for the bins."""
    a, b = counts.get(lo, 0), counts.get(li, 0)
    if a == 0 or b == 0:
        return W
    P = W[:a, :b]
    i, j = np.nonzero(P)
    if len(i):
        col.peaks.append(dict(omega=e[lo][i] - e[li][j], weight=P[i, j],
                              out_label=lo, in_label=li, out_index=i,
                              in_index=j))
    W = np.array(W)
    W[:a, :b] = 0.0
    return W


def _balance_full(Ws, name, sh, lo, li, T):
    """_balance on the weights of a whole block pair (out, in) of a shell"""
    ko, ki = sh.nk[lo], sh.nk[li]
    near = _near_pairs(sh.e[lo], sh.e[li], ko, ki, True, T)
    if near is None:
        return
    W = {k: np.concatenate([x[:ko, ki:].ravel(), x[ko:].ravel()])
         for k, x in Ws.items()}
    _balance(W, name, near)
    a, b = Ws[name].shape
    n1 = ko*(b - ki)
    Ws[name][:ko, ki:] = W[name][:n1].reshape(ko, b - ki)
    Ws[name][ko:] = W[name][n1:].reshape(a - ko, b)


def _poles_full(start, shells, T, deg_tol, bins_per_decade, w_min, keep,
                keep0, flip, slopes=None, gap=0.0, gap_bins=0, bound=None,
                cells=False, pairs=()):
    """spectral_poles on shells that hold every eigenvector and block,
    with the cross spectra of pairs (_cross_halves)."""
    N = len(shells) - 1
    R, wD = density_matrices(shells, T=T, deg_tol=deg_tol)
    stored = sum(_nbytes(sh.U) + _nbytes(sh.ops) + _nbytes(R[n])
                 for n, sh in enumerate(shells))
    spread = max(float(max(np.max(e) for e in sh.e.values())) for sh in shells)
    if w_min is None:
        w_min = 1e-4*(min(shells[-1].omega, T) if T > 0 else shells[-1].omega)
    cols = {}
    allc = _Collector(bins_per_decade, w_min, 2.0*spread + w_min, gap,
                      gap_bins, cells=cells)
    counts = None if bound is None else bound(shells[N].e)
    for name in start.ops:
        even = _even(start.shift[name])
        keys = list(_halves(name, 0, 0)) if even else [name]
        cs = {key: _Collector(bins_per_decade, w_min, 2.0*spread + w_min,
                              gap, gap_bins, cells=cells) for key in keys}
        for n, sh in enumerate(shells):
            last = n == N
            for (lo, li), M in sh.ops[name].items():
                if even:
                    Ws = _halves(name, M*(M @ R[n][li]), M*(R[n][lo] @ M))
                    if not last:
                        _balance_full(Ws, name, sh, lo, li, T)
                else:
                    Ws = {name: _weight(M, M @ R[n][li] + R[n][lo] @ M)}
                w = sh.e[lo][:, None] - sh.e[li][None, :]
                r = _sens(getattr(sh, "d", None), n, lo, li, w, slopes)
                r = None if r is None else r.ravel()
                for key, W in Ws.items():
                    col = cs[key]
                    if not last:
                        W[:sh.nk[lo], :sh.nk[li]] = 0.0
                    elif counts is not None:
                        W = _take_peaks(col, sh.e, lo, li, W, counts)
                    col.add(w.ravel(), W.ravel(), r)
                    if key == name: # the halves stay out of the sum
                        allc.add(w.ravel(), W.ravel(), r)
        cols.update(cs)
    xcols = {}
    for pair in pairs:
        A, B = pair
        cs = {key: _Collector(bins_per_decade, w_min, 2.0*spread + w_min)
              for key in _halves(pair, 0, 0)}
        for n, sh in enumerate(shells):
            for (lo, li), MA in sh.ops[A].items():
                MB = sh.ops[B].get((lo, li))
                if MB is None:
                    continue
                Ws = _cross_halves(pair, MA, MB, R[n][li], R[n][lo])
                if n != N:
                    _balance_full(Ws, pair, sh, lo, li, T)
                w = sh.e[lo][:, None] - sh.e[li][None, :]
                for key, W in Ws.items():
                    if n != N:
                        W[:sh.nk[lo], :sh.nk[li]] = 0.0
                    cs[key].add(w.ravel(), W.ravel())
        xcols.update(cs)
    return _result(start, shells, T, R[0], wD, cols, allc, keep, keep0, flip,
                   stored, "full", slopes, xcols=xcols, pairs=pairs)


def _result(start, shells, T, R0, wD, cols, allc, keep, keep0, flip, stored,
            store, slopes=None, xcols=None, pairs=()):
    trace = sum(float(np.trace(M).real) for M in R0.values())
    by_op, total, extra = _operator_poles(cols)
    om, wt = allc.poles()
    sum_rule = None
    if start.anti is not None:
        sum_rule = 0.0
        for name, blocks in start.anti.items():
            for lab, M in blocks.items():
                # Tr(R0 A) = sum R0_ij conj(A_ij) for a Hermitian A
                sum_rule += float(np.sum(R0[lab]*M.conj()).real)
    if extra:
        extra["half_rules"] = _half_rules(start, R0)
        extra["means"] = _means(start, R0)
    extra.update(_cross_fields(xcols, start, R0, pairs))
    if getattr(start, "obs", None):
        extra["expectation"] = _expectation(start.obs, R0)
    last = shells[-1]
    labs = sorted(last.e)
    return NRGSpectrum(omega=om, weight=wt, by_operator=by_op,
                       store=store, stored_bytes=int(stored),
                       sum_rule=sum_rule, total=total, T=T, trace=trace,
                       omega_n=np.array([sh.omega for sh in shells]),
                       E0=np.array([sh.e0 for sh in shells]),
                       nkept=np.array([sum(sh.nk.values()) for sh in shells]),
                       emax_kept=np.array([_emax_kept(sh) for sh in shells]),
                       discarded_weight=wD,
                       spectrum=np.concatenate([last.e[l] for l in labs]),
                       labels=[l for l in labs for _ in last.e[l]],
                       keep=keep, keep0=keep0, flip=flip,
                       stop=getattr(shells[-1], "stop", "chain"),
                       nshells=len(shells),
                       peaks={name: list(getattr(col, "peaks", ()))
                              for name, col in cols.items()
                              if not _is_half(name, cols)},
                       levels=[sh.e for sh in shells],
                       **_sens_fields(cols, allc, slopes), **extra)


def _expectation(obs, R0):
    """Tr(R0 O) of every observable of the start shell (StartShell.obs),
    R0 the reduced density matrix of the full density matrix on the
    start shell, by label: sum R0_ij conj(O_ij) for a Hermitian O."""
    return {name: float(sum(np.sum(R0[lab]*M.conj()).real
                            for lab, M in blocks.items() if lab in R0))
            for name, blocks in obs.items()}


HALVES = ("particle", "hole")


def _is_half(key, cols):
    """Whether a key of the collectors is a half of an even operator,
    (name, "particle") or (name, "hole") next to the commutator name: an
    operator whose own name is a tuple, (0, "up"), stays an operator."""
    return (isinstance(key, tuple) and len(key) == 2 and key[1] in HALVES
            and key[0] in cols)


def _operator_poles(cols):
    """by_operator ({name: (omega, weight)}), total and, when there is an
    even operator (_even), the fields of its halves: parts ({name:
    {"particle": (omega, weight), "hole": (omega, weight)}}) and
    half_totals ({name: (particle, hole)}, the sums of their weights).
    The commutator of an even operator is its by_operator entry, and total
    counts its two halves, so that total is the sum over the operators of
    Tr[rho {O, O^dag}], the sum rule of the anticommutator, also for
    them."""
    even = {key[0] for key in cols if _is_half(key, cols)}
    by_op, total, parts, half = {}, 0.0, {}, {}
    for key, col in cols.items():
        om, wt = col.poles()
        if _is_half(key, cols):
            name, part = key
            parts.setdefault(name, {})[part] = (om, wt)
            s = float(np.sum(wt))
            total += s
            half.setdefault(name, [0.0, 0.0])[part == "hole"] += s
            continue
        by_op[key] = (om, wt)
        if key in even:
            continue
        total += float(np.sum(wt))
        total += sum(float(np.sum(p["weight"]))
                     for p in getattr(col, "peaks", ()))
    extra = {}
    if even:
        extra = dict(parts=parts,
                     half_totals={k: tuple(v) for k, v in half.items()})
    return by_op, total, extra


def _sens_fields(cols, allc, slopes):
    """sens, sens_by_operator and slopes of an adaptive result (r = 1
    where the collector holds no sensitivity); nothing otherwise. The
    halves of an even operator carry theirs in parts_sens ({name:
    {"particle": r, "hole": r}})."""
    if slopes is None:
        return {}

    def one(col):
        r = col.sens()
        return np.ones(len(col.poles()[0])) if r is None else r
    out = dict(sens=one(allc),
               sens_by_operator={name: one(c) for name, c in cols.items()
                                 if not _is_half(name, cols)},
               slopes=dict(slopes))
    parts = {}
    for key, c in cols.items():
        if _is_half(key, cols):
            parts.setdefault(key[0], {})[key[1]] = one(c)
    if parts:
        out["parts_sens"] = parts
    return out


def _emax_kept(sh):
    """The highest kept energy of a shell, relative to its ground."""
    return max([float(e[k - 1]) for lab, e in sh.e.items()
                for k in [sh.nk.get(lab, 0)] if k > 0], default=0.0)


CUT_RATIO_MIN = 3.0 # every cut of a shell discards only states above this
# times the largest hopping after it (_cut_ratio). It is the bound of
# nrgclustermps.ECUT_NEXT_MIN, where a tail was 11% off at 2.1 and 1.7% at 3.0.
# It is an alarm and not a certificate: free impurities of narrow lines were 0.2
# to 1.3 of the peak off at ratios from 3.3 to 4.4. keep_check=True compares, and
# impurity_didv compares one mesh by default with several baths.
_CUT_MESSAGE = ".*discards states from" # the message of _warn_cut


def _cut_ratio(shells, t):
    """The separation of scales of the cuts of a run: over the shells that
    discard states and have a site after them, the smallest lowest discarded
    energy (above the ground state of the shell) over the largest hopping
    of the sites added after the shell. t holds the hopping of every added
    site. The hoppings mix a discarded state back into the kept ones in
    powers of t/E, so the truncation is controlled when the ratio is large.
    The later hoppings are read and not the scale of the shell, since the
    first hoppings of a twisted mesh do not always fall and that of a
    weakly coupled bath is small. None when no cut has a hopping after it:
    nothing is discarded, or the rest of the chain is decoupled."""
    N = len(shells) - 1
    if N < 1:
        return None
    later = np.maximum.accumulate(np.abs(np.asarray(t[:N]))[::-1])[::-1]
    out = []
    for sh, tk in zip(shells[:N], later):
        low = [float(v[sh.nk.get(lab, 0)]) for lab, v in sh.e.items()
               if sh.nk.get(lab, 0) < len(v)]
        if low and tk > 0.0:
            out.append(min(low)/float(tk))
    return min(out) if out else None


def _worst_cut(ratios):
    """The smallest cut_ratio of several runs, None when none was cut."""
    out = [x for x in ratios if x is not None]
    return min(out) if out else None


def _cut_text(ratio):
    """What a cut_ratio below CUT_RATIO_MIN says, None above it."""
    if ratio is None or ratio >= CUT_RATIO_MIN:
        return None
    return ("a shell discards states from %.3g times the hoppings of the "
            "later sites on, below CUT_RATIO_MIN = %g, so the scales are not "
            "separated at that cut" % (ratio, CUT_RATIO_MIN))


def _warn_cut(ratio, keep, where, stacklevel=3):
    """The warning of a run, or of the worst of the twists of an average,
    whose cut is too hard (_cut_ratio)."""
    text = _cut_text(ratio)
    if text is not None:
        warnings.warn("%s: %s; raise keep (keep=%r)" % (where, text, keep),
                      RuntimeWarning, stacklevel=stacklevel)


N_SITES = 40 # the sites of a Wilson chain by default, more at a T that needs it
CHAIN_END_TOL = 1.0 # a curve at T > 0 whose chain ends above this times T
# warns. Measured against long chains at T = 1e-3 D on a free level, an
# Anderson level and a Kondo spin (Lambda 1.5 to 8, nz = 4), as shares of
# the peak: dI/dV is about 1% off at 1.2 and 0.1% at 0.6, and chi'' 7% at
# 1.2 and 1.3% at 0.6; above 5 both are off by 10% to several times


def _chain_length(stop_omega, Lambda, D):
    """Enough Wilson sites for the chain to reach stop_omega, with some to
    spare; the stop rule of iterate cuts it there."""
    if not Lambda > 1.0:
        raise ValueError("Lambda must be > 1, got %r" % (Lambda,))
    return int(np.ceil(2.0*np.log(D/stop_omega)/np.log(Lambda))) + 6


def _default_sites(n, T, Lambda, D, wilson=None, stop_omega=None):
    """The number of sites of a Wilson chain: n as given; for n None the
    length of a chain given by hand as wilson (the longest of several),
    else N_SITES, or more when the stop of the chain, stop_omega (T/100 at
    T > 0 by default), lies below their last hopping. A stop above it cuts
    the chain there, so the longer default changes nothing at higher T."""
    if n is not None:
        return n
    if wilson is not None:
        chains = [wilson] if np.ndim(wilson[0][0]) == 0 else wilson
        return max(len(eps) for eps, _ in chains)
    if stop_omega is None and T > 0.0:
        stop_omega = T/100.0
    if stop_omega is None or not 0.0 < stop_omega < D:
        return N_SITES
    return max(N_SITES, _chain_length(stop_omega, Lambda, D))


def _curve_sites(n, T, Lambda, kwargs, poles):
    """_default_sites of a curve that hands its other keywords to poles
    (chain_poles), whose default D it takes."""
    return _default_sites(n, T, Lambda,
                          kwargs.get("D", _keep_default(poles, "D")),
                          kwargs.get("wilson"), kwargs.get("stop_omega"))


def _chain_reaches(results, T, where, stacklevel=3, name="n"):
    """Whether the chain of every twist ends at or below CHAIN_END_TOL T
    (True at T = 0), and a warning otherwise, which names the keyword of
    the length (name): below its last hopping omega_N a finite chain has a
    few discrete levels and no continuum. results: the NRG runs, or runs
    whose tail is one (nrgmps, nrgclustermps)."""
    if T <= 0.0:
        return True
    omega_N = max(float(getattr(r, "tail", r).omega_n[-1]) for r in results)
    if omega_N <= CHAIN_END_TOL*T:
        return True
    warnings.warn("%s: the Wilson chain ends at omega_N = %.3g, %.3g times T, "
                  "so at low energy the curve is that of the few levels of a "
                  "finite chain and not of the metal; raise %s (None, the "
                  "default, takes enough sites) or Lambda, or lower "
                  "stop_omega if it is given" % (where, omega_N, omega_N/T,
                                                 name),
                  RuntimeWarning, stacklevel=stacklevel)
    return False


def _over_twists(poles, zs):
    """[poles(z) for z in zs] without the warning of the cut of each run,
    which the caller gives once for the worst of them (_warn_cut)."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=_CUT_MESSAGE)
        return [poles(z) for z in zs]


def _flip_symmetric(start, tol=1e-13):
    """Whether the spectra of (Q, 2Sz) and (Q, -2Sz) may be averaged: when
    the start shell records its field (info["B"], set by
    spin_cluster_shell and nrgmps.handover_shell), exactly when B == 0;
    otherwise when every block of the start shell has the spectrum of its
    partner to tol relative to its largest energy, and the flip is a
    symmetry of the shell with its bath orbitals (_flip_defect)."""
    if "B" in start.info:
        return start.info["B"] == 0.0
    scale = max(1.0, max(float(np.max(np.abs(e))) for e in start.E.values()))
    for (q, s2), e in start.E.items():
        p = start.E.get((q, -s2))
        if p is None or len(p) != len(e) or np.max(np.abs(p - e)) > tol*scale:
            return False
    return _flip_defect(start.E, _baths(start)) <= FLIP_BATH_TOL


def chain_poles(ns=1, n=20, site=None, Js=0.5, JK=0.2, Lambda=4.0, D=1.0,
                B=0.0, z=0.0, mesh="mean", wilson=None, U=0.0, keep=400,
                T=0.0, operators="tip", project=None, su2="auto", S=None,
                Dz=0.0, **kwargs):
    """Poles of the STM spectrum of ysr.spin_chain_on_metal(ns, n, site,
    Js, JK, Lambda, D, B, z, mesh, wilson) (ysr.kondo_chain(n, J=JK, B=B)
    for ns = 1) by spectral_poles, from the exact start shell of the spins
    and the first Wilson site. wilson=(eps, t) replaces the Wilson chain
    (n values and n-1). The scale of the start shell is sqrt(Lambda)|t_0|,
    as in nrgthermo, and that of shell k is |t_{k-1}|. Extra keywords go
    to spectral_poles; project, S and Dz go to spin_cluster_shell: S is
    the size of the spins (1/2 by default) and Dz their anisotropy
    Dz (S^z)^2, each one value or one per spin. Returns an NRGSpectrum,
    with eps and t.

    adaptive=True also returns the sensitivity of every pole, or of
    every (frequency, r) cell when binned (sens, spectral_poles), from the
    derivatives of the chain of wilsonchain.wilson_chain_dz at its twist
    (the start shell holds site 0, whose energy derivative is the seed),
    or wilson_dz=(deps, dt) in the shape of wilson; a chain given by hand
    without wilson_dz has no slopes, and every pole takes r = 1 with a
    warning. dz_checks holds the two checks of wilson_chain_dz (None for
    a chain given by hand).

    su2 picks the route as in impurity_poles. "auto" (the default) runs
    on spin multiplets (nrgsu2.spectral_poles, the same poles to
    roundoff and faster) at B = 0 without project and Dz; a keyword that this
    route does not serve (_SU2_SERVED) falls back to the abelian route
    with a warning. True takes the multiplets or raises, False is the
    abelian route. result.su2 says which ran."""
    if wilson is None:
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                          mesh=mesh)
    else:
        eps, t = (np.asarray(x, dtype=float) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
    omega = np.sqrt(Lambda)*abs(t[0]) if n > 1 and t[0] != 0 else D
    conv = None
    if su2 is not False and not (su2 == "auto" and B != 0.0):
        from . import nrgsu2
        if project is not None or _anisotropic(ns, S, Dz):
            if su2 is True:
                raise ValueError("su2=True does not take %s="
                                 % ("project" if project is not None
                                    else "Dz"))
        else:
            sh = nrgsu2.spin_cluster_shell(ns=ns, site=site, Js=Js, JK=JK,
                                           B=B, U=U, eps0=eps[0], omega=omega,
                                           operators=operators, S=S)
            conv, why = _su2_route(sh, su2, kwargs)
            if why is not None:
                _warn_su2(why, "chain_poles")
    if conv is None:
        start = spin_cluster_shell(ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
                                   eps0=eps[0], omega=omega,
                                   operators=operators, project=project,
                                   S=S, Dz=Dz)
    wilson_dz = kwargs.pop("wilson_dz", None)
    checks = None
    if kwargs.get("adaptive"):
        dch, checks = _chain_derivatives(1, n, Lambda, D, z, mesh, wilson,
                                         wilson_dz)
        if dch is not None:
            kwargs["dz"], kwargs["seed"] = _site_dz(dch, None, False)
    if conv is not None:
        r = nrgsu2.spectral_poles(conv, eps[1:], t, keep=keep, T=T,
                                  **_su2_keywords(kwargs))
    else:
        r = spectral_poles(start, eps[1:], t, keep=keep, T=T, **kwargs)
        r.su2 = False
    r.eps, r.t = eps, t
    r.dz_checks = checks
    _warn_cut(r.cut_ratio, keep, "chain_poles")
    return r


def _channel_chains(K, n, Lambda, D, z, mesh, wilson, dos=None):
    """The Wilson chain (eps, t) of each of the K channels: one chain for
    all (wilson_chain, or wilson=(eps, t)), or wilson as a list of K
    pairs, each n energies and n - 1 hoppings; or with dos, a list of K
    densities of states (None flat), one wilson_chain per channel."""
    if dos is not None:
        return [wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                         dos=d, z=z, mesh=mesh) for d in dos]
    if wilson is None:
        ch = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                      mesh=mesh)
        return [ch]*K
    if np.ndim(wilson[0][0]) == 0: # one pair (eps, t) for every channel
        wilson = [wilson]*K
    if len(wilson) != K:
        raise ValueError("wilson is one (eps, t) or one per channel, %d" % K)
    out = []
    for w in wilson:
        eps, t = (np.asarray(x, dtype=float) for x in w)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings per channel" % (n, n - 1))
        out.append((eps, t))
    return out


def _interleave(chains):
    """The sites after the start shell of K = 1 or 2 chains, as iterate
    takes them: (eps, t) of one chain, or (A1, B1, A2, ...) with the
    hoppings (tA0, tB0, tA1, ...) of two."""
    if len(chains) == 1:
        eps, t = chains[0]
        return eps[1:], t
    (ea, ta), (eb, tb) = chains
    return (np.ravel(np.column_stack([ea[1:], eb[1:]])),
            np.ravel(np.column_stack([ta, tb])))


def channel_twists(z, K):
    """The twist of each of K channels in the interleaved NRG,
    z_a = (z + a/(2K)) mod 1, a = 0..K-1. The cut points of channel a are
    D Lambda^-(m + z_a) (wilsonchain.star_levels), so its hoppings are
    those of channel 0 times about Lambda^(-a/(2K)), and the chains merged
    by scale fall by Lambda^(1/(2K)) per site (Mitchell, Galpin,
    Wilson-Fletcher, Logan and Bulla, arXiv:1308.1903, eq. 4 and the
    slide z_{M+1} - z_M = 1/(2 Nc)). A twist past 1 is taken mod 1: the
    same low-energy mesh with two more sites on top, so that chain leads
    the other one by two sites (merge_chains)."""
    return [float((z + a/(2.0*K)) % 1.0) for a in range(K)]


def merge_chains(chains, m=None):
    """The sites after the first one of each of two or three chains
    (eps, t), merged by scale as the interleaved NRG adds them: each
    chain keeps its own order, and the next site is the one whose hopping
    from the last site of its chain is the largest (the lowest channel on
    a tie). A chain that has no site left is skipped, so a short chain
    ends and the others go on. m is the number of merged sites (None: all
    of them), so the chains reach about the same last scale. Returns eps,
    t and the channel of each site, as iterate takes them after a start
    shell that holds the first site of each chain."""
    ch = [(np.asarray(e, dtype=float), np.asarray(t, dtype=float))
          for e, t in chains]
    ns = [len(e) - 1 for e, t in ch]
    if m is None:
        m = sum(ns)
    eps, hop, chan = [], [], []
    pos = [0]*len(ch) # the next site of chain a is pos[a] + 1
    while len(chan) < m:
        live = [a for a in range(len(ch)) if pos[a] < ns[a]]
        if not live:
            raise ValueError("the chains hold %d sites after their first "
                             "ones, %d asked" % (sum(ns), m))
        a = live[0]
        for b in live[1:]:
            if abs(ch[b][1][pos[b]]) > abs(ch[a][1][pos[a]]):
                a = b
        eps.append(ch[a][0][pos[a] + 1]), hop.append(ch[a][1][pos[a]])
        chan.append(a)
        pos[a] += 1
    return np.array(eps), np.array(hop), chan


def _used(chains, chan):
    """The part of each chain that the merged sites chan use, with its
    first site: (eps, t) of 1 + (sites of that channel) sites."""
    out = []
    for a, (eps, t) in enumerate(chains):
        k = 1 + sum(1 for c in chan if c == a)
        out.append((np.asarray(eps)[:k], np.asarray(t)[:k - 1]))
    return out


def _chain_lengths(n, K):
    """The number of sites of each of K chains: n for all, or n a
    sequence of K positive integers."""
    if np.ndim(n) == 0:
        ns = [n]*K
    else:
        ns = list(n)
        if len(ns) != K:
            raise ValueError("n is one number of sites, or one per bath "
                             "(%d), got %r" % (K, n))
    for x in ns:
        if isinstance(x, bool) or int(x) != x or x < 1:
            raise ValueError("a chain needs at least one site, got n=%r"
                             % (n,))
    return [int(x) for x in ns]


def _interleaved_chains(n, Lambda, D, z, mesh, wilson, dos=None, K=2):
    """The K chains of the interleaved NRG and their merged sites after
    the first ones: chains at the twists channel_twists(z, K), each of
    the density of states dos[a] when dos is given (None flat), merged by
    scale (merge_chains). n is the number of sites of every chain, or one
    per chain. A chain of the largest n is built with n + 3 sites and the
    merge takes sum(n_a - 1) sites, which for equal n is 2(n - 1) for two
    chains, the number of sites of the pair step of n sites per chain;
    the leading chain of a wrapped twist can then give n + 1 sites. A
    shorter chain of n_a sites is the n_a first sites of the long chain
    at its twist, so it ends there, and every shell before its last site
    is that of the same run with the chain at full length. Or wilson, one
    (eps, t) for every chain or one per chain, every site merged. Returns
    the used chains, eps, t and the channel of each merged site."""
    if wilson is None:
        ns = _chain_lengths(n, K)
        top = max(ns)
        dos = (None,)*K if dos is None else dos
        chains = []
        for za, d, na in zip(channel_twists(z, K), dos, ns):
            eps, t = wilsonchain.wilson_chain(top + 3, Lambda=Lambda,
                                              band=(-D, D), dos=d, z=za,
                                              mesh=mesh)
            if na < top: # a short chain: the prefix of the long one
                eps, t = eps[:na], t[:na - 1]
            chains.append((eps, t))
        eps, t, chan = merge_chains(chains, sum(na - 1 for na in ns))
    else:
        if np.ndim(wilson[0][0]) == 0:
            wilson = [wilson]*K
        if len(wilson) != K:
            raise ValueError("wilson is one (eps, t) or one per channel, %d"
                             % K)
        chains = [tuple(np.asarray(x, dtype=float) for x in w)
                  for w in wilson]
        for eps_, t_ in chains:
            if len(t_) != len(eps_) - 1 or len(eps_) < 1:
                raise ValueError("wilson=(eps, t) needs one hopping less "
                                 "than energies, per channel")
        eps, t, chan = merge_chains(chains)
    return _used(chains, chan), eps, t, chan


def _chain_derivatives(K, n, Lambda, D, z, mesh, wilson, wilson_dz,
                       dos=None, twisted=False):
    """The derivatives (deps, dt) with respect to x = z ln(Lambda) of each
    of the K chains of _channel_chains (twisted False, one twist z) or of
    _interleaved_chains (twisted, the twists channel_twists(z, K), the
    long chains of max(n) + 3 sites and a short one their prefix), by
    wilsonchain.wilson_chain_dz, and its checks (info) per chain. With
    wilson given they are wilson_dz, in the shape of wilson, and with no
    wilson_dz (None, None): no slopes."""
    if wilson is not None:
        if wilson_dz is None:
            return None, None
        if np.ndim(wilson[0][0]) == 0:
            wilson = [wilson]*K
        if np.ndim(wilson_dz[0][0]) == 0:
            wilson_dz = [wilson_dz]*K
        out = [tuple(np.asarray(x, dtype=float) for x in w)
               for w in wilson_dz]
        if len(out) != len(wilson) or any(
                np.shape(a) != np.shape(b) for w, wd in zip(wilson, out)
                for a, b in zip(w, wd)):
            raise ValueError("wilson_dz needs the shape of wilson, one "
                             "derivative per energy and per hopping")
        return out, None
    ns = _chain_lengths(n, K)
    top = max(ns)
    dos = (None,)*K if dos is None else dos
    zs = channel_twists(z, K) if twisted else [z]*K
    out, checks = [], []
    for za, d, na in zip(zs, dos, ns):
        m = top + 3 if twisted else na
        de, dt, chk = wilsonchain.wilson_chain_dz(
            m, Lambda=Lambda, band=(-D, D), dos=d, z=za, mesh=mesh,
            info=True)
        if twisted and na < top:
            de, dt = de[:na], dt[:na - 1]
        out.append((de, dt))
        checks.append(chk)
    return out, checks


def _merge_dz(dchains, chan):
    """The derivatives of the sites merged by merge_chains, by its channel
    of each site chan: the next site of that chain and the hopping to it
    from its last one."""
    pos = [0]*len(dchains)
    de, dt = [], []
    for a in chan:
        de.append(dchains[a][0][pos[a] + 1])
        dt.append(dchains[a][1][pos[a]])
        pos[a] += 1
    return np.array(de), np.array(dt)


def _site_dz(dchains, chan, first):
    """dz of spectral_poles for the chains dchains in the order of the
    sites: the first site of each chain added first (first, a fermion
    start shell, whose hoppings to them do not depend on z), or held by
    the start shell (then its seed), then the rest alternated
    (_interleave, chan None) or merged (chan). Returns (dz, seed)."""
    de, dt = _interleave(dchains) if chan is None else _merge_dz(dchains,
                                                                 chan)
    d0 = [float(x[0][0]) for x in dchains]
    if first:
        return (np.concatenate([d0, de]),
                np.concatenate([np.zeros(len(d0)), dt])), None
    return (de, dt), d0


def _spin_channel_sites(K, n, Lambda, D, z, mesh, wilson, step):
    """The chains of channel_poles and channel_thermo and the sites after
    the start shell: (chains, eps, t, channels), channels None for one
    channel and for the pair step (the alternation)."""
    if step not in STEPS:
        raise ValueError("step must be one of %s, got %r"
                         % (", ".join('"%s"' % s for s in STEPS), step))
    if K == 2 and step == "interleaved":
        return _interleaved_chains(n, Lambda, D, z, mesh, wilson)
    chains = _channel_chains(K, n, Lambda, D, z, mesh, wilson)
    eps, t = _interleave(chains)
    return chains, eps, t, None


def _start_scale(chains, Lambda, D):
    """The scale of a start shell that holds the first site of every chain,
    sqrt(Lambda)|t_0| of the first chain with a second site: on short chains
    the interleaved step can give all its sites to the other one. D when no
    chain has one, or when that site is decoupled."""
    t0 = next((t[0] for _, t in chains if len(t)), 0.0)
    return np.sqrt(Lambda)*abs(t0) if t0 != 0 else D


@capabilities.experimental("stm.nrg_cluster")
def channel_poles(Hc, labels, spins, J, tips=None, n=20, Lambda=4.0, D=1.0,
                  z=0.0, mesh="mean", wilson=None, keep=400, T=0.0,
                  step="pair", **kwargs):
    """Poles of the operators of channel_spin_shell (the impurity Hc with
    the K vector operators spins, each Kondo coupled by J_a to its own
    Wilson chain) by spectral_poles. Each channel has the Wilson chain of
    n sites (n, Lambda, D, z, mesh as in chain_poles, the same for all),
    or wilson=(eps, t), or a list of K such pairs. With two channels the
    chains go to spectral_poles interleaved, one site of each per NRG
    step (step="pair", 16 states per step). step="interleaved" is the
    interleaved NRG: the chain of channel a has the twist
    channel_twists(z, 2)[a], the sites after the first ones are merged by
    scale (merge_chains, 2(n - 1) of them, or all those of wilson) and the
    cut comes after every site. The scale of the start shell is
    sqrt(Lambda)|t_0| of channel 0, or of channel 1 when channel 0 has one
    site only. Extra keywords go to spectral_poles.
    Returns an NRGSpectrum, with chains, the list of (eps, t) used, and
    site_channels, the chain of each added site (None for the
    alternation).

    adaptive=True also returns the sensitivity of every pole, or of
    every (frequency, r) cell when binned (sens, spectral_poles), from the
    derivatives of each chain by wilsonchain.wilson_chain_dz at its
    twist, the onsite energies of the first sites, which the start shell
    holds, as its seed; or wilson_dz, in the shape of wilson. A chain
    given by hand without wilson_dz has no slopes, and every pole takes
    r = 1 with a warning. dz_checks holds the two checks of
    wilson_chain_dz per chain (None for chains given by hand)."""
    wilson_dz = kwargs.pop("wilson_dz", None)
    chains, eps, t, chan = _spin_channel_sites(len(spins), n, Lambda, D, z,
                                               mesh, wilson, step)
    omega = _start_scale(chains, Lambda, D)
    start = channel_spin_shell(Hc, labels, spins, J, tips=tips,
                               eps0=[e[0] for e, _ in chains], omega=omega)
    checks = None
    if kwargs.get("adaptive"):
        dch, checks = _chain_derivatives(
            len(spins), n, Lambda, D, z, mesh, wilson, wilson_dz,
            twisted=len(spins) == 2 and step == "interleaved")
        if dch is not None:
            kwargs["dz"], kwargs["seed"] = _site_dz(dch, chan, False)
    r = spectral_poles(start, eps, t, keep=keep, T=T, step=step,
                       channels=chan, **kwargs)
    r.chains, r.site_channels, r.step = chains, chan, step
    r.dz_checks = checks
    _warn_cut(r.cut_ratio, keep, "channel_poles", stacklevel=4)
    return r


def _impurity_raising(spins):
    """The total S^+ of an impurity made of the spins that couple to the
    channels: the sum of the distinct S^+ of spins (two channels may
    couple to one spin)."""
    parts = []
    for _, p in spins:
        p = np.asarray(p, dtype=float)
        if not any(np.array_equal(p, q) for q in parts):
            parts.append(p)
    return sum(parts)


def _impurity_symmetric(Hc, spins, Splus):
    """Whether Hc commutes with the total S^+ of the impurity, Splus, and
    every pair (S^z, S^+) of spins is a vector under it ([S^+, S_a^z] =
    -S_a^+, [S^+, S_a^+] = 0 and [S^+, S_a^-] = 2 S_a^z; the last one
    fails for an exchange with S^+ scaled against S^z), to the rounding of
    the products. The tolerance of nrgsu2.multiplets, relative to the
    spread of the shell, does not decide this: a field far below it still
    polarizes a free moment on a long chain."""
    def commutator_is(A, B, C):
        scale = np.max(np.abs(A))*np.max(np.abs(B))
        return np.max(np.abs(A @ B - B @ A - C)) <= (
            8.0*len(A)*np.finfo(float).eps*scale)
    if not commutator_is(Splus, np.asarray(Hc, dtype=float), 0.0):
        return False
    for z, p in spins:
        z, p = np.asarray(z, dtype=float), np.asarray(p, dtype=float)
        if not (commutator_is(Splus, z, -p) and commutator_is(Splus, p, 0.0)
                and commutator_is(Splus, p.T, 2.0*z)):
            return False
    return True


@capabilities.experimental("stm.nrg_cluster")
def channel_thermo(Hc, labels, spins, J, n=40, Lambda=4.0, D=1.0, z=0.0,
                   mesh="mean", wilson=None, keep=800, beta_bar=None,
                   flip=False, step="pair", su2="auto"):
    """Thermodynamics of the impurity of channel_spin_shell on K = 1 or 2
    Wilson chains, as nrgthermo.kondo_nrg does it for one spin: at each
    NRG step N (one site of every chain) the temperature
    T_N = omega_N/beta_bar, the entropy, T chi and the specific heat of the
    whole shell from all its states, grand canonical at mu = 0, and the
    impurity parts S_imp = S - S_free and T chi_imp = T chi - T chi_free,
    the free part being that of the K chains alone
    (nrgthermo._free_chain_levels). The spins of the impurity count in
    T chi through the 2Sz of the labels. Returns a dict of arrays N, T,
    omega, S_imp, Tchi_imp, C_imp, and levels, the energies of the last step
    over its omega, by label.

    beta_bar=None is 0.75 for one channel, as in kondo_nrg, and 1.5 for
    two, whose shells are cut harder at the same keep: at 0.75 the entropy
    of two free channels was 0.16 off with the defaults, and 7e-3 at 1.5.

    step="interleaved" (two channels) is the interleaved NRG of
    channel_poles: a row for every shell, the start shell and one per
    added site, at T_N = omega_N/beta_bar with omega_N the hopping of the
    site just added, and the free part that of the two chains as long as
    the shell holds them; channel is the chain of the site just added
    (-1 for the start shell). The rows then have a period of four sites,
    two of each chain, which shell_average(T, O, 4) averages.

    su2="auto" (the default) runs the pass on spin multiplets (nrgsu2, the
    same levels and the same kept states, about 4 times faster) when the
    impurity has the spin symmetry with the sum of the distinct spins as
    its total spin, and the pass over the blocks (Q, 2Sz) otherwise: a
    field or an anisotropy in Hc, or an impurity with a spin that couples
    to no channel. flip acts on the second one only, since a multiplet has
    one energy. True takes the multiplets or raises, False the blocks
    (Q, 2Sz). su2 of the result says which ran.

    cut_entropy is the certificate of keep of every row, that of
    nrgthermo.kondo_nrg: it warns above nrgthermo.CUT_ENTROPY_TOL. cut_heat
    is the same for C_imp, which warns above nrgthermo.CUT_HEAT_TOL."""
    from .nrgthermo import _warn_cut_entropy, _warn_cut_heat
    K = len(spins)
    if beta_bar is None:
        beta_bar = 0.75 if K == 1 else 1.5
    if beta_bar <= 0.0:
        raise ValueError("beta_bar must be positive")
    chains, eps, t, chan = _spin_channel_sites(K, n, Lambda, D, z, mesh,
                                               wilson, step)
    omega = _start_scale(chains, Lambda, D)
    Splus = None if su2 is False else _impurity_raising(spins)
    start = channel_spin_shell(Hc, labels, spins, J, tips={},
                               eps0=[e[0] for e, _ in chains], omega=omega,
                               _Splus=Splus)
    conv = _su2_route(start, su2, {})[0]
    if conv is not None and not _impurity_symmetric(Hc, spins, Splus):
        if su2 is True:
            raise ValueError("su2=True needs an impurity with the spin "
                             "symmetry: Hc or the spins break it")
        conv = None
    out = _shell_thermo(start if conv is None else conv, chains, eps, t, chan,
                        keep, beta_bar, flip=flip, step=step,
                        su2=conv is not None)
    _warn_cut_entropy(out["T"], out["cut_entropy"], keep, "channel_thermo",
                      stacklevel=4)
    _warn_cut_heat(out["T"], out["cut_heat"], keep, "channel_thermo",
                   stacklevel=4)
    return out


def _shell_thermo(start, chains, eps, t, chan, keep, beta_bar, flip=False,
                  step="pair", su2=False, delta=None, gaps=None):
    """The rows of channel_thermo for a start shell, every shell of
    _ShellReader read at its own temperature omega_N/beta_bar."""
    return _ShellReader(start, chains, eps, t, chan, keep, flip=flip,
                        step=step, su2=su2, delta=delta,
                        gaps=gaps).rows(beta_bar)


class _ShellReader(object):
    """The thermodynamics of the impurity on the shells of one forward pass,
    from a start shell (nrgspectral.StartShell, or with su2 the SU2Start of
    its multiplets) that holds the first site of each chain. read(j, beta)
    gives (S_imp, Tchi_imp, C_imp) of the row j of the plan at any inverse
    temperature, from all the states of that shell minus the free chains of
    the same length. C_imp is the specific heat, the variance of the energy
    over T^2, minus that of the free chains. delta is the pairing of every
    site after the first ones (iterate) and gaps that of each chain, whose
    free part has the levels sqrt(xi^2 + gap^2)."""

    def __init__(self, start, chains, eps, t, chan, keep, flip=False,
                 step="pair", su2=False, delta=None, gaps=None):
        from .nrgthermo import _free_chain_levels, _ShellCuts
        K, n = len(chains), len(chains[0][0])
        if not su2:
            shells = iterate(start, eps, t, keep=keep, flip=flip,
                             _lean=_Lean(0.0), step=step, channels=chan,
                             delta=delta)
            nkept = [sum(sh.nk.values()) for sh in shells]
        else:
            from . import nrgsu2
            shells = nrgsu2.iterate(start, eps, t, keep=keep, step=step,
                                    channels=chan, _lean=nrgsu2._Lean(0.0),
                                    delta=delta)
            nkept = [sum(k*(lab[1] + 1) for lab, k in sh.nk.items())
                     for sh in shells]
        # (shell, length of each chain in it, chain of the site just added)
        if chan is None: # one channel or the pair step: one row per step
            self.plan = [(K*N, [N]*K, -1) for N in range(n)]
        else: # every shell, with the length of each chain in it
            self.plan, cnt = [(0, [0, 0], -1)], [0, 0]
            for j, c in enumerate(chan):
                cnt[c] += 1
                self.plan.append((j + 1, list(cnt), c))
        self.shells, self.su2, self.chains = shells, su2, chains
        self.step, self.nkept = step, nkept
        self.stride = K if chan is None else 1
        self.omega = np.array([shells[N].omega for N, _, _ in self.plan])
        gaps, self.free = [0.0]*K if gaps is None else gaps, []
        for c, ((e, tt), g) in enumerate(zip(chains, gaps)):
            # the largest scale at which a length of the chain is read
            size = np.array([lengths[c] for _, lengths, _ in self.plan])
            scale = [np.max(self.omega[size >= m], initial=0.0)
                     for m in range(len(e))]
            self.free.append([np.sqrt(x*x + g*g) for x in
                              _free_chain_levels(e, tt, scale)])
        self.cuts = _ShellCuts()
        for sh, k in zip(shells[:-1], nkept):
            self.cuts.add([(lab[1] + 1 if su2 else 1, e)
                           for lab, e in sh.e.items()], k)
        self._levels = {}

    def by_label(self, N):
        """The energies of every state of shell N by its label (Q, 2Sz)"""
        if not self.su2:
            return self.shells[N].e
        if N not in self._levels:
            from . import nrgsu2
            self._levels[N] = nrgsu2.member_levels(self.shells[N].e)
        return self._levels[N]

    def read(self, j, beta):
        """(S_imp, Tchi_imp, C_imp) of row j at the inverse temperature
        beta"""
        from .nrgthermo import _free_heat, _free_thermo
        N, lengths, _ = self.plan[j]
        Z = m1 = m2 = eav = e2 = 0.0
        for lab, e in self.by_label(N).items():
            w = np.exp(-beta*e)
            sz = 0.5*lab[1]
            Z += np.sum(w)
            m1 += sz*np.sum(w)
            m2 += sz*sz*np.sum(w)
            eav += np.sum(w*e)
            e2 += np.sum(w*e*e)
        m1, m2, eav, e2 = m1/Z, m2/Z, eav/Z, e2/Z
        th = [_free_thermo(lev[L], beta) for lev, L in zip(self.free, lengths)]
        return (beta*eav + np.log(Z) - sum(x[1] for x in th),
                m2 - m1*m1 - sum(x[0] for x in th),
                beta*beta*(e2 - eav*eav) - sum(
                    _free_heat(lev[L], beta)
                    for lev, L in zip(self.free, lengths)))

    def rows(self, beta_bar):
        """Every row at T_N = omega_N/beta_bar, as channel_thermo returns
        them"""
        out = {k: [] for k in ("N", "T", "omega", "S_imp", "Tchi_imp",
                               "C_imp", "channel", "cut_entropy", "cut_heat")}
        for j, (N, _, c) in enumerate(self.plan):
            omega = self.omega[j]
            beta = beta_bar/omega
            S, chi, C = self.read(j, beta)
            for k, v in (("N", N), ("T", omega/beta_bar), ("omega", omega),
                         ("S_imp", S), ("Tchi_imp", chi), ("C_imp", C),
                         ("channel", c),
                         ("cut_entropy", self.cuts.entropy(beta, N)),
                         ("cut_heat", self.cuts.heat(beta, N))):
                out[k].append(v)
        out = {k: np.array(v) for k, v in out.items()}
        last = len(self.shells) - 1
        out["levels"] = {lab: e/self.shells[last].omega
                         for lab, e in self.by_label(last).items()}
        out["nkept"] = np.array(self.nkept[::self.stride])
        out["chains"], out["step"], out["su2"] = (self.chains, self.step,
                                                  self.su2)
        return out

    def scales(self):
        """The largest omega from every row on: a shell before a larger
        hopping is not a system below that hopping"""
        return np.maximum.accumulate(self.omega[::-1])[::-1]

    def _join(self, T, beta_bar, period):
        """The rows that carry the temperature T: for every family of rows
        j, j + period, ... a list of (row, ln of its temperature, weights of
        its value and of its two derivatives in ln T). The rows are at
        T_j = scales_j/beta_bar, and the weights are those of the polynomial
        of degree five through two neighbours. Above the first row of a
        family, or below its last, that row is read at T."""
        def weights(u, h): # at one end, u = 0
            return (1.0 - u)**3*np.array([1.0 + 3.0*u + 6.0*u*u,
                                          h*u*(1.0 + 3.0*u), h*h*u*u/2.0])
        x, lnT, out = np.log(T), np.log(self.scales()/beta_bar), []
        for k in range(period):
            rows = np.arange(k, len(lnT), period)
            above = np.flatnonzero(lnT[rows] >= x)
            m = int(above[-1]) if len(above) else 0
            a = rows[m]
            if not len(above) or m + 1 == len(rows):
                out.append([(a, x, np.array([1.0, 0.0, 0.0]))])
                continue
            b = rows[m + 1]
            h = lnT[a] - lnT[b]
            u = (x - lnT[b])/h
            out.append([(a, lnT[a], weights(1.0 - u, -h)),
                        (b, lnT[b], weights(u, h))])
        return out

    def cut(self, Ts, beta_bar, period):
        """The largest cut_entropy and cut_heat of the rows that carry the
        temperatures Ts (one beta_bar, or one for each)"""
        def lost(j, x):
            if (j, x) not in seen:
                N, beta = self.plan[j][0], np.exp(-x)
                seen[j, x] = np.array([self.cuts.entropy(beta, N),
                                       self.cuts.heat(beta, N)])
            return seen[j, x]
        seen = {}
        return np.array([np.max([sum(w[0]*lost(j, x) for j, x, w in family)
                                 for family in self._join(T, b, period)],
                                axis=0)
                         for T, b in np.broadcast(Ts, beta_bar)])

    def curve(self, Ts, beta_bar, period, bare=None):
        """(S_imp, Tchi_imp, C_imp) at the temperatures Ts, averaged over the
        period of the shells. bare(T) gives the three values of the isolated
        impurity (none by default), and beta_bar is one number or one for
        each temperature.

        The rows j, j + period, ... are one family (the even or the odd
        shells of one chain). A shell is read at its own temperature
        T_j = scales_j/beta_bar only, with two derivatives in ln T, and
        between two shells of a family the values minus bare(T) follow the
        polynomial of degree five in ln T through both. bare(T) itself enters
        at T, so the levels of the impurity have their own Boltzmann factors
        and only what the metal adds is interpolated. Lines between the rows
        put the neighbouring temperatures into a thermally activated curve
        (docs/audit_2026_12_27_hole_hunt.md, finding 7). Above the first
        shell of a family that shell is read at T, and nowhere else is a
        shell read above its own temperature, since the states cut before
        it are missing there: that left 0.03 in S_imp on a plateau with two
        channels and 2000 states."""
        step, nodes = 0.01, {}

        def alone(x):
            return np.zeros(3) if bare is None else np.array(bare(np.exp(x)))

        def node(j, x0):
            """The row j at the temperature exp(x0): its value minus bare,
            with two derivatives in ln T"""
            if (j, x0) not in nodes:
                m, v, p = [np.array(self.read(j, np.exp(-x))) - alone(x)
                           for x in x0 + step*np.arange(-1, 2)]
                nodes[j, x0] = np.array([v, (p - m)/(2*step),
                                         (p - 2*v + m)/step**2])
            return nodes[j, x0]
        return np.array([alone(np.log(T)) + sum(
            w @ node(j, x) for family in self._join(T, b, period)
            for j, x, w in family)/period
            for T, b in np.broadcast(Ts, beta_bar)])


def shell_average(T, O, period):
    """The average of a quantity O over the period of the shells, at the
    temperatures T of the shells: at shell N, the mean over the period
    families of shells (N + k, k = 0..period-1), each interpolated
    linearly in T to T_N between its members N + k - period and N + k.
    period 2 is the even-odd average of nrgthermo.even_odd_average; the
    interleaved NRG of two channels has period 4 (two sites of each
    chain). Returns T and the average on the shells N = period-1 ..
    len-period."""
    T, O = np.asarray(T, dtype=float), np.asarray(O, dtype=float)
    p = int(period)
    if p < 1 or len(T) < 2*p - 1:
        raise ValueError("shell_average needs period >= 1 and at least "
                         "2 period - 1 shells")
    Ns = np.arange(p - 1, len(T) - p + 1)
    acc = O[Ns].copy()
    for k in range(1, p):
        a, b = Ns + k - p, Ns + k # T[a] > T_N > T[b]
        acc += O[a] + (O[b] - O[a])*(T[Ns] - T[a])/(T[b] - T[a])
    return T[Ns], acc/p


CRITICAL_GAP = 0.1 # the two end spectra of the bracket differ by more


@capabilities.experimental("stm.nrg_cluster")
def channel_critical_coupling(Hc, labels, spins, J, n=40, Lambda=8.0,
                              D=1.0, z=0.0, mesh="mean", wilson=None,
                              keep=300, step="interleaved", detune=0.05,
                              rounds=30, rtol=1e-9, nlev=16, beta_bar=1.5,
                              su2="auto"):
    """The coupling J2c of channel 1 at which the impurity of
    channel_spin_shell, on the chains of channel_thermo(..., step=step),
    sits between screening by channel 0 and screening by channel 1: the
    two-channel Kondo point of a spin 1/2 when J[0] = J[1] in the
    continuum.

    The interleaved NRG gives the two channels different meshes
    (channel_twists), so their discrete densities of states differ and
    equal bare couplings are not the critical point. The asymmetry is
    relevant there: the flow leaves the two-channel fixed point at a
    scale T_FL and ends at the Fermi liquid of the stronger channel. As
    both papers of the method do (Mitchell et al., arXiv:1308.1903,
    supplement III; Stadler et al., arXiv:1602.02182, section IV E),
    the coupling J1 of channel 1 is tuned instead, here by bisection
    between J[1] (1 - detune) and J[1] (1 + detune), with J0 = J[0]
    fixed. Each trial runs the forward pass and compares its lowest nlev
    levels of the last shell (in units of its scale) with those of the
    two ends of the bracket, the two Fermi liquids: a trial on the side
    of the lower end is below J2c. The end spectra must differ by more
    than CRITICAL_GAP, and each end must be nearer the Fermi liquid of
    its own channel (the levels at J = (J0, 0) for the lower end, at
    (0, J[1]) for the upper one) than that of the other, or the bracket
    holds no critical point and this raises: on a short chain an end
    still in its crossover passed the first check alone, and the
    bisection returned a coupling outside the bracket's critical point
    (1.013 J2c at n = 16, hole hunt of 2026-12-18). The bisection stops
    after rounds trials or when the bracket is below rtol |J[1]|.

    What it fixes is a coupling whose last shell is half way between
    the two Fermi liquids, so T_FL is about the scale of the last shell
    or below it: take n so that the chain ends well below the energies
    that are read (a curve at w has a correction of about
    sqrt(T_FL/w)). J2c depends on the mesh (z, Lambda, the step) and on
    keep, so it is tuned for each twist and each keep. su2 is that of
    channel_thermo. Returns J2c and info: the bracket, the trials with
    their side and the distance of the two end spectra."""
    J = np.asarray(J, dtype=float)
    if len(spins) != 2 or J.shape != (2,):
        raise ValueError("channel_critical_coupling needs two channels and "
                         "J as a pair (J0, J1)")
    if not 0.0 < detune < 1.0:
        raise ValueError("detune must be in (0, 1), got %r" % (detune,))
    kw = dict(n=n, Lambda=Lambda, D=D, z=z, mesh=mesh, wilson=wilson,
              keep=keep, step=step, beta_bar=beta_bar, su2=su2)

    def _levels_at(JJ):
        with warnings.catch_warnings(): # the levels of the last shell are
            # read, not the entropy that this warning is for
            warnings.filterwarnings("ignore", message="channel_thermo: the "
                                                      "states cut")
            th = channel_thermo(Hc, labels, spins, list(JJ), **kw)
        return np.sort(np.concatenate(list(th["levels"].values())))[:nlev]

    def levels(j1):
        return _levels_at([J[0], j1])

    lo, hi = J[1]*(1.0 - detune), J[1]*(1.0 + detune)
    Llo, Lhi = levels(lo), levels(hi)
    m = min(len(Llo), len(Lhi))
    Llo, Lhi = Llo[:m], Lhi[:m]
    gap = float(np.max(np.abs(Lhi - Llo)))
    if not gap > CRITICAL_GAP:
        raise ValueError("the two ends of the bracket J1 = %g .. %g end at "
                         "the same fixed point (levels %.3g apart); there is "
                         "no critical coupling between them (raise detune, "
                         "or n so that the chain reaches the Fermi liquids)"
                         % (lo, hi, gap))
    # each end at the Fermi liquid of its own channel
    fl = [_levels_at([J[0], 0.0])[:m], _levels_at([0.0, J[1]])[:m]]
    ends = [[float(np.max(np.abs(L - f[:len(L)]))) for f in fl]
            for L in (Llo, Lhi)]
    if not (ends[0][0] < ends[0][1] and ends[1][1] < ends[1][0]):
        raise ValueError("an end of the bracket J1 = %g .. %g is not at the "
                         "Fermi liquid of its channel (distances of the lower "
                         "end to the two Fermi liquids %.3g, %.3g, of the "
                         "upper end %.3g, %.3g); the bracket holds no "
                         "critical coupling at this n (raise n, or move the "
                         "bracket)" % (lo, hi, ends[0][0], ends[0][1],
                                       ends[1][0], ends[1][1]))
    trials = []
    for _ in range(int(rounds)):
        mid = 0.5*(lo + hi)
        L = levels(mid)[:m]
        below = np.sum((L - Llo)**2) < np.sum((L - Lhi)**2)
        trials.append((mid, "below" if below else "above"))
        if below:
            lo = mid
        else:
            hi = mid
        if hi - lo < rtol*abs(J[1]):
            break
    return 0.5*(lo + hi), dict(bracket=(lo, hi), trials=trials, gap=gap,
                               ends=ends)


TINY = 1e-150 # w = 0 is the mean of the limits from both sides (TINY^2 > 0)


R_MIN = 1.0/64.0 # the sensitivity r of adaptive broadening is clipped to
R_MAX = 2.0 # [R_MIN, R_MAX] (docs/adaptive_broadening_plan.md, the width rule)
B_MIN = 0.015 # the smallest relative width of a pole that does not follow
# the mesh, where omega0 does not set a larger one


def adaptive_widths(b, sens, omega, omega0, b_min=B_MIN):
    """The width of each pole of adaptive broadening,
    b_k = max(b clip(r_k), min(b, max(b_min, omega0/|w_k|))), r_k = sens
    clipped to [R_MIN, R_MAX]: a pole that follows the mesh (r = 1) keeps
    b, one that moves less is narrower, but not below b_min and not below
    the absolute width omega0. So r = 1 everywhere gives b exactly."""
    omega = np.abs(np.asarray(omega, dtype=float))
    r = np.clip(np.asarray(sens, dtype=float), R_MIN, R_MAX)
    with np.errstate(divide="ignore"):
        floor = np.where(omega > 0.0, omega0/np.where(omega > 0.0, omega, 1.0),
                         np.inf)
    return np.maximum(b*r, np.minimum(b, np.maximum(b_min, floor)))


def _default_omega0(omega):
    """The omega0 of ysrtk.zaverage.broaden_poles at gap 0 when none is
    given: the smallest nonzero |w| of the poles (1e-12 without any)."""
    a = np.abs(np.asarray(omega, dtype=float))
    a = a[a > 0.0]
    return float(np.min(a)) if len(a) else 1e-12


def broaden(es, omega, weight, b=0.6, omega0=None, sens=None, b_min=B_MIN):
    """ysrtk.zaverage.broaden_poles at gap 0, except at es == 0, where
    broaden_poles gives 0 and this gives the mean of the limits from
    w > 0 and w < 0. weight may be a matrix, one column of weights per
    curve (curves). sens, the sensitivity r of every pole, gives each
    pole its own width (adaptive_widths, with b_min); None is the fixed
    kernel of width b."""
    from .ysrtk.zaverage import broaden_poles
    es = np.asarray(es, dtype=float)
    if sens is not None:
        if omega0 is None:
            omega0 = _default_omega0(omega)
        b = adaptive_widths(b, sens, omega, omega0, b_min)
    A = broaden_poles(es, omega, weight, b=b, omega0=omega0)[0]
    z = es == 0.0
    if np.any(z):
        side = broaden_poles(np.array([TINY, -TINY]), omega, weight, b=b,
                             omega0=omega0)[0]
        A[z] = 0.5*(side[0] + side[1])
    return A


# the window and the grid of the thermal convolution, in units of T
THERMAL_WINDOW = 40.0 # -f' is below 4e-18 of its peak beyond 40 T
THERMAL_POINTS = 64 # points per T
THERMAL_FAR = 60.0 # |V| beyond this, in units of T: dI/dV = A_b(V), for a
# width b of 0.6 or more; a smaller one moves it out (_thermal_cut)
THERMAL_CHUNK = 1024 # grid points per call of broaden (memory: x npoles)
THERMAL_LINE = 1.25 # a width below this many steps of the grid is not
# resolved by it, and the pole is a line for the tip (_line_poles)
THERMAL_SPAN = 0.1 # unless a share of the pole is wider than this, in units
# of T: -f' changes over such a share, which the grid resolves
NARROW_FLOOR = 36.0 # a pole read without the tip is high at its own peak by
# about (pi^2/3)(T/width)^2, 2.5e-3 at a width of NARROW_FLOOR T: the width
# of the fixed kernel at the cut (_thermal_cut), and the one below which a
# pole narrowed by adaptive broadening is convolved with the tip at every
# bias near it (_narrow_poles)


def _thermal_cut(b):
    """The |V|, in units of T, from which a curve of width b is read
    without the tip: THERMAL_FAR, and further out for b below
    NARROW_FLOOR/THERMAL_FAR = 0.6, where the width b|V| of the kernel has
    to reach NARROW_FLOOR*T first (240 T at b = 0.15). At THERMAL_FAR*T a
    kernel of b = 0.15 is 9 T wide and its peak was 4% high."""
    return max(THERMAL_FAR, NARROW_FLOOR/float(b))


def thermal_didv(es, omega, weight, T, b=0.6, omega0=None, sens=None,
                 b_min=B_MIN):
    """dI/dV(V) = int dw A_b(w) [-f'(w - V)] at the biases es: the poles
    broadened by broaden (b, omega0, default T/4) and convolved with the
    derivative of the Fermi function of a normal tip at the temperature
    T, which is what STM measures at T > 0. Within |w| < T the NRG at
    T > 0 has the right weight but not its shape (the module docstring),
    and the convolution averages over that window. For |V| above
    _thermal_cut(b)*T, where the fixed kernel changes on the scale b|V| of
    NARROW_FLOOR*T or more, the convolution is left out: a pole is then
    high at its own peak by about (pi^2/3)(T/(b V))^2, at most 2.5e-3.
    A_b is computed once, on a grid of THERMAL_POINTS points per T shared
    by every bias (offset by half a step, so w = 0 is never a point), and
    the convolution of each bias is a sum over that grid. weight may be a
    matrix, one column of weights per curve on the same poles (curves);
    the result then has one column per curve. sens and b_min: the widths
    of adaptive broadening (broaden). A pole narrower than b, of width
    b_k|w_k| below _thermal_cut(b)*b*T, changes A_b faster
    than the cut assumes (_narrow_poles), so above the cut every
    bias within THERMAL_WINDOW*T of its support (KERNEL_CUT of its
    widths) gets these narrow poles convolved too, on the union of the
    windows of those biases, and the other poles read as they are, each
    high at its own peak by at most about (pi^2/3)(T/width)^2, 2.5e-3 of
    that peak; below the cut every pole is convolved, as with the
    fixed kernel. A pole too narrow for the grid (_line_poles, only with
    omega0 far below T or a very small b) enters as a line at its energy,
    W_k [-f'(w_k - V)]."""
    es = np.asarray(es, dtype=float)
    if T <= 0.0:
        raise ValueError("thermal_didv needs T > 0")
    if omega0 is None:
        omega0 = T/4.0
    line = _line_poles(omega, b, omega0, sens, b_min, T)
    if np.any(line):
        om, wt = np.asarray(omega, dtype=float), np.asarray(weight)
        out = _line_didv(es, om[line], wt[line], T)
        if not np.all(line):
            out = out + thermal_didv(
                es, om[~line], wt[~line], T, b=b, omega0=omega0,
                sens=None if sens is None else np.asarray(sens)[~line],
                b_min=b_min)
        return out
    kw = dict(b=b, omega0=omega0, sens=sens, b_min=b_min)
    out = np.zeros((len(es),) + np.shape(weight)[1:])
    away = np.abs(es) >= _thermal_cut(b)*T
    if np.any(away):
        out[away] = broaden(es[away], omega, weight, **kw)
    near = np.where(~away)[0]
    if len(near):
        out[near] = _tip_convolution(es[near], omega, weight, T, kw)
    if sens is None:
        return out
    narrow = _narrow_poles(omega, b, omega0, sens, b_min, T)
    if not np.any(narrow):
        return out
    om, wt = np.asarray(omega)[narrow], np.asarray(weight)[narrow]
    kn = dict(kw, sens=np.asarray(sens)[narrow])
    far = np.where(away & _near_narrow_poles(es, om, b, omega0, kn["sens"],
                                             b_min, T))[0]
    if len(far): # the narrow poles convolved instead of read as they are
        out[far] = out[far] + (
            _tip_convolution(es[far], om, wt, T, kn)
            - broaden(es[far], om, wt, **kn))
    return out


def _line_poles(omega, b, omega0, sens, b_min, T):
    """The poles that enter thermal_didv as lines: more than 5% of their
    weight has a width below THERMAL_LINE*dx, which the grid of the
    thermal convolution, dx = T/THERMAL_POINTS, does not resolve, and less
    than 5% a width of THERMAL_SPAN*T or more, over which -f' changes. A
    pole below omega0 is a mixture, a share h (zaverage.crossover) of a
    log-Gaussian of width about b_k|w_k| (its steep side is narrower,
    exp(-b_k)) and 1 - h of a Gaussian of width omega0, reflected at
    w = 0. The closed form is off by the distance of the pole to the mean
    of its kernel, at most 0.56 omega0 for the reflected Gaussian: about
    0.2 omega0/T of the peak of that pole, 0.4% at the limit of the grid,
    where the sum over the grid missed the pole or counted it several
    times. With omega0 = T/4 the Gaussian share is wide, so a pole is a
    line only from about omega0 on and with b_k below about 0.09: there
    is none at the usual b, with the widths of adaptive broadening too.
    The bound on the wide share is what keeps them out: at b_k = 1 the
    poles at 0.044 to 0.053 T have a steep side below the grid and more
    than 90% of their weight in the Gaussian of width T/4."""
    from .ysrtk.zaverage import crossover
    a = np.abs(np.asarray(omega, dtype=float))
    bk = (np.full(len(a), float(b)) if sens is None
          else adaptive_widths(b, sens, omega, omega0, b_min))
    h = crossover(a, bk, omega0)
    small, span = THERMAL_LINE*T/THERMAL_POINTS, THERMAL_SPAN*T
    lg = bk*a*np.exp(-bk) # the width of the steep side of the log-Gaussian
    narrow = h*(lg < small) + (1.0 - h)*(omega0 < small)
    wide = h*(lg >= span) + (1.0 - h)*(omega0 >= span)
    return (narrow > 0.05) & (wide < 0.05)


def _line_didv(es, omega, weight, T):
    """sum_k W_k [-f'(w_k - V)] at the biases es, one column per curve for
    a matrix of weights."""
    out = np.zeros((len(es),) + np.shape(weight)[1:])
    for i in range(0, len(omega), THERMAL_CHUNK):
        x = (np.asarray(es)[:, None] - omega[None, i:i + THERMAL_CHUNK])/T
        k = 1.0/(4.0*T*np.cosh(np.clip(0.5*x, -300.0, 300.0))**2)
        out += k @ weight[i:i + THERMAL_CHUNK]
    return out


def _tip_convolution(V, omega, weight, T, kw):
    """int dw A_b(w) [-f'(w - V)] at the biases V, by a sum over a grid of
    THERMAL_POINTS points per T, the union of the windows of V, which may
    lie far apart, with A_b = broaden(grid, omega, weight, **kw) computed
    once for every bias (thermal_didv).

    In a large sum the poles are split by width. The midpoint sum of a
    smooth function converges exponentially in its step, so a pole many
    steps wide gives the same integral, to rounding, on a grid that is
    2^j times coarser (_grid_levels), at 2^-j of the cost: at b = 0.15 a
    pole at 50 T is 480 steps wide on the grid of the narrow ones."""
    dx = T/THERMAL_POINTS
    g = (_window_lattice(V, THERMAL_WINDOW*T, dx) + 0.5)*dx
    if len(g)*len(omega) < THERMAL_SPLIT:
        return _grid_convolution(V, g, dx, omega, weight, T, kw)
    omega, weight = np.asarray(omega, dtype=float), np.asarray(weight)
    level = _grid_levels(omega, dx, T, kw)
    out = np.zeros((len(V),) + weight.shape[1:])
    for j in np.unique(level):
        sel = level == j
        kj = kw if kw["sens"] is None else dict(
            kw, sens=np.asarray(kw["sens"])[sel])
        if j > 0:
            dj = dx*2**int(j)
            g = (_window_lattice(V, THERMAL_WINDOW*T, dj) + 0.5)*dj
        else:
            dj = dx
        out += _grid_convolution(V, g, dj, omega[sel], weight[sel], T, kj)
    return out


def _grid_convolution(V, g, dx, omega, weight, T, kw):
    """The sum of _tip_convolution over the points g, ascending, of a
    lattice of step dx."""
    chunk = THERMAL_CHUNK
    if np.ndim(weight) == 2 and len(omega):
        # the kernel of a call has chunk x len(omega) entries: no more than
        # that of the curve with the most poles, alone
        most = int(np.max(np.count_nonzero(np.asarray(weight), axis=0),
                          initial=1))
        chunk = max(1, (THERMAL_CHUNK*max(most, 1))//len(omega))
    A = np.concatenate([broaden(g[j:j + chunk], omega, weight, **kw)
                        for j in range(0, len(g), chunk)])
    At = A.T.copy() if A.ndim == 2 else None # a contiguous row per curve
    out = np.zeros((len(V),) + A.shape[1:])
    lo = np.searchsorted(g, V - THERMAL_WINDOW*T, side="right")
    hi = np.searchsorted(g, V + THERMAL_WINDOW*T, side="left")
    for i, v in enumerate(V):
        m = slice(lo[i], hi[i])
        k = 1.0/(4.0*T*np.cosh((g[m] - v)/(2.0*T))**2)
        if At is None:
            out[i] = np.sum(A[m]*k)*dx
        else:
            out[i] = np.sum(At[:, m]*k, axis=1)*dx
    return out


THERMAL_SPLIT = 1 << 16 # points times poles from which _tip_convolution
# splits the poles by width; below it one grid is cheaper than several
GRID_DECAY = 38.0 # what a coarser grid leaves out is below exp(-GRID_DECAY)
GRID_LEVELS = 4 # the coarsest grid is 2^4 times the finest, T/4
_GRID_TABLE = [] # (ln b, ln R) of _grid_levels, filled once


def _grid_levels(omega, dx, T, kw):
    """The level j of each pole in _tip_convolution: its kernel times -f'
    is summed on the lattice of step 2^j dx, with an error at rounding.

    The error of the midpoint sum is the Fourier transform of the summand
    at the frequencies Q = 2 pi n/step. The summand is a product, so its
    transform is the convolution of the two: one of them is read above
    q0, or the other one above Q - q0, for any q0. That of -f', pi T
    q/sinh(pi T q), is below exp(-GRID_DECAY) from q0 = (GRID_DECAY +
    ln(2 GRID_DECAY))/(pi T) on. For the log-Gaussian of a pole at x' the
    contour x -> x exp(-i theta) gives the bound exp(-(W^2 + 2W -
    theta^2)/b^2) at the frequency q, with W exp(W) = R b^2 sin(theta)/2
    and R = q x' exp(b^2/4). The smallest R
    where the best theta gives GRID_DECAY is tabulated in b. For a small b
    it is 2 sqrt(GRID_DECAY)/b, the transform of a Gaussian of width b x',
    and for a large b more, since the kernel is steeper below its peak. A
    pole below omega0 holds a Gaussian reflected at w = 0, which has a
    jump there: it stays on the finest grid (level 0)."""
    if not _GRID_TABLE:
        lb = np.linspace(np.log(1e-4), np.log(5.0), 400)
        b2 = np.exp(2.0*lb)[:, None]
        th = np.pi/2.0*np.logspace(-5.0, 0.0, 400)[None, :]
        W = np.sqrt(1.0 + GRID_DECAY*b2 + th*th) - 1.0
        R = np.min(np.log(2.0*W/(b2*np.sin(th))) + W, axis=1)
        _GRID_TABLE.append((lb, R))
    lb, R = _GRID_TABLE[0]
    a, omega0 = np.abs(omega), kw["omega0"]
    if kw["sens"] is None:
        bk = np.full(len(a), float(kw["b"]))
    else:
        bk = adaptive_widths(kw["b"], kw["sens"], omega, omega0, kw["b_min"])
    x = np.log(bk)
    level = np.zeros(len(a), dtype=int)
    ok = (a >= omega0) & (a > 0.0) & (x > lb[0]) & (x < lb[-1])
    q = np.exp(np.interp(x[ok], lb, R) - 0.25*bk[ok]**2)/a[ok]
    q0 = (GRID_DECAY + np.log(2.0*GRID_DECAY))/(np.pi*T)
    step = 2.0*np.pi/((q + q0)*dx) # the largest step, in units of dx
    level[ok] = np.clip(np.floor(np.log2(step)), 0, GRID_LEVELS)
    return level


def _narrow_poles(omega, b, omega0, sens, b_min, T):
    """The poles narrower than the fixed kernel would make them (b_k < b)
    whose width b_k|w_k| is below _thermal_cut(b)*b*T, the width of the
    fixed kernel at its cut, NARROW_FLOOR*T or more, so that one read
    without the tip (thermal_didv) is off at its own peak by at most about
    (pi^2/3)(T/width)^2, 2.5e-3 of that peak at any b. A pole with
    b_k >= b that is as narrow sits below the cut, where every pole is
    convolved. With r = 1 everywhere there is none."""
    omega = np.asarray(omega, dtype=float)
    bk = adaptive_widths(b, sens, omega, omega0, b_min)
    a = np.abs(omega)
    return (a > 0.0) & (bk < b) & (
        bk*a < _thermal_cut(b)*b*T)


def _near_narrow_poles(es, omega, b, omega0, sens, b_min, T):
    """The biases within THERMAL_WINDOW*T of the support of a pole of
    _narrow_poles (thermal_didv): the log-Gaussian of KERNEL_CUT of its
    widths, on the side of its sign. A pole with b_k >= b is as wide as
    the fixed cut assumes, so with r = 1 everywhere no bias is marked."""
    from .ysrtk.zaverage import KERNEL_CUT
    omega = np.asarray(omega, dtype=float)
    bk = adaptive_widths(b, sens, omega, omega0, b_min)
    a = np.abs(omega)
    narrow = _narrow_poles(omega, b, omega0, sens, b_min, T)
    mark = np.zeros(len(es), bool)
    if not np.any(narrow):
        return mark
    a, bk, sg = a[narrow], bk[narrow], np.sign(omega[narrow])
    lo = a*np.exp(bk*(bk/4.0 - KERNEL_CUT)) - THERMAL_WINDOW*T
    hi = a*np.exp(bk*(bk/4.0 + KERNEL_CUT)) + THERMAL_WINDOW*T
    lo, hi = np.where(sg > 0, lo, -hi), np.where(sg > 0, hi, -lo)
    o = np.argsort(es, kind="stable")
    e = es[o]
    d = np.zeros(len(e) + 1, dtype=np.int64)
    np.add.at(d, np.searchsorted(e, lo, side="left"), 1)
    np.add.at(d, np.searchsorted(e, hi, side="right"), -1)
    mark[o] = np.cumsum(d)[:-1] > 0
    return mark


def _window_lattice(V, window, dx):
    """The points k of the lattice (k + 1/2) dx within window of one of the
    biases V, each once, ascending."""
    lo = np.floor((np.sort(V) - window)/dx).astype(np.int64)
    hi = np.ceil((np.sort(V) + window)/dx).astype(np.int64)
    out, start, stop = [], lo[0], hi[0]
    for a, b in zip(lo[1:], hi[1:]):
        if a > stop + 1:
            out.append(np.arange(start, stop + 1))
            start = a
        stop = max(stop, b)
    out.append(np.arange(start, stop + 1))
    return np.concatenate(out).astype(float)


# the certificates of adaptive broadening (docs/adaptive_broadening_plan.md)
NARROW_SHARE = 1e-3 # a pole carries a share of the curve from this share of
# the |W| of the poles inside the range of es
NARROW_PINNED = 0.5 # narrowest reads the poles narrowed below this times b
# only: a pole of about the fixed width that es does not resolve is the
# fixed kernel's too, and warned on every coarse grid (phase 5); a pole
# narrowed to between b/2 and b is not seen by the check
TIP_FWHM = 4.0*np.arccosh(np.sqrt(2.0)) # 3.53, the full width at half
# maximum of -f' in units of T: at T > 0 no structure of dI/dV is narrower
NEGATIVE_TOL = 1e-3 # the curve below -NEGATIVE_TOL of its peak warns
AMBIGUITY_TOL = 0.05 # slope_ambiguity, in units of omega_n, above this warns
DZ_TOL = 1e-3 # the step check of wilson_chain_dz above this warns


def _es_spacing(es, w):
    """The spacing of the grid es around the energies w."""
    e = np.unique(np.asarray(es, dtype=float))
    if len(e) < 2:
        return np.full(len(w), np.inf)
    mid, d = 0.5*(e[1:] + e[:-1]), np.diff(e)
    return np.interp(w, mid, d)


def _adaptive_checks(es, poles, out, T, b, omega0, floor, b_min, tip_fermi,
                     factor, results, where, reached=True):
    """The certificates of an adaptive twist average, in a dict, warned:

    - comb: {name: half the largest difference of the averages over the
      even and over the odd twists, each broadened at 2b and 2 b_min, over
      the peak}, the comb of half the twists at the same alpha, an upper
      estimate of what the full average keeps (above COMB_TOL it warns).
      The comb of the fixed kernel at b fires on every pinned line, which
      adaptive broadening keeps narrow on purpose. Its limit: a narrow
      line at a small b keeps a bias of the width rule (r = 1 - W of a
      line of weight W in the mesh) that the comb does not see, so the
      remedy it names is more twists at the same b, or a larger b. At
      T > 0 the halves are taken without the Fermi function of the tip,
      with the omega0 of the curve: the convolution with -f' only
      averages, so this comb bounds that of dI/dV, and costs no second
      convolution. An odd nz has no halves: the comb is None and it
      warns once, naming an even nz.
    - narrowest: the pole of smallest width b_k|w| over the spacing of es
      there, among the poles narrowed below NARROW_PINNED b that carry
      NARROW_SHARE of the |W| inside the range of es (at T > 0 the width
      is at least TIP_FWHM T, the width of -f', with tip_fermi, and T, the
      omega0 of the curve, without): its b_k, w, width, the
      spacing, whether b_min sets its width, and b_min_share, the share of
      that |W| whose width b_min sets; None when no narrowed pole carries
      weight. Below the spacing it warns. A pole of about the fixed width
      b|w| below the spacing is the fixed kernel's too, so it is not
      counted, and neither is a pole narrowed only to between b/2 and b,
      which this check does not see; an es of one point has no spacing
      to read.
    - negative: {name: the most negative value of the curve over its
      peak}, since poles of both signs at one energy no longer share a
      width (above NEGATIVE_TOL it warns).
    - slope_ambiguity: the largest over the twists (above AMBIGUITY_TOL
      it warns), and dz_checks: the largest h and last_bond of
      wilsonchain.wilson_chain_dz over the twists and chains (h above
      DZ_TOL warns; None for chains given by hand).

    poles: one {name: (omega, weight, sens, omega_N)} per twist; out:
    {name: the average curve}; factor: what multiplies the curves, one
    number or {name: number}. reached False (_chain_reaches):
    the comb is that of a chain that is too short, which has warned, and it
    is not warned again."""
    cert = dict(comb={}, negative={}, narrowest=None)
    sel = np.abs(es) > floor if T == 0.0 else np.ones(len(es), bool)
    for name, avg in out.items():
        # the halves without the tip: -f' only averages, so the comb of
        # the curves it convolves bounds the comb of dI/dV
        fac = factor[name] if isinstance(factor, dict) else factor
        cur = np.array([fac*curve(
            es, om, wt, T=T, omega_N=wN, b=2.0*b,
            omega0=_curve_omega0(om, T, wN, omega0, tip_fermi),
            tip_fermi=False, floor=floor, sens=sn, b_min=2.0*b_min)
            for p in poles for om, wt, sn, wN in [p[name]]])
        top = np.max(np.abs(avg[sel])) if np.any(sel) else 0.0
        if len(cur) < 2 or len(cur) % 2 or top == 0.0:
            cert["comb"][name] = None
        else:
            half = np.abs(cur[0::2, sel].mean(axis=0)
                          - cur[1::2, sel].mean(axis=0))
            cert["comb"][name] = float(0.5*np.max(half)/top)
        peak = np.max(np.abs(avg)) if len(avg) else 0.0
        cert["negative"][name] = (float(max(0.0, -np.min(avg))/peak)
                                  if peak > 0.0 else None)
    a = np.abs(es[es != 0.0])
    lo, hi = (np.min(a), np.max(a)) if len(a) else (0.0, np.inf)
    best, aW_all, aW_bmin = None, 0.0, 0.0
    for p in poles:
        for name, (om, wt, sn, wN) in p.items():
            inside = (np.abs(om) >= lo) & (np.abs(om) <= hi) & (om != 0.0)
            if not np.any(inside):
                continue
            om, wt, sn = om[inside], wt[inside], sn[inside]
            w0 = _curve_omega0(om, T, wN, omega0, tip_fermi)
            bk = adaptive_widths(b, sn, om, w0, b_min)
            aW = np.abs(wt)
            pinned = np.isclose(bk, b_min, rtol=1e-12) & (
                b*np.clip(sn, R_MIN, R_MAX) < b_min)
            aW_all += float(np.sum(aW))
            aW_bmin += float(np.sum(aW[pinned]))
            share = (aW >= NARROW_SHARE*np.sum(aW)) & (bk < NARROW_PINNED*b)
            if not np.any(share):
                continue
            width = bk*np.abs(om)
            if T > 0.0:
                width = np.maximum(width, TIP_FWHM*T if tip_fermi else T)
            spacing = _es_spacing(es, om)
            ratio = np.where(np.isfinite(spacing), width/spacing, np.inf)
            k = np.argmin(np.where(share, ratio, np.inf))
            if not np.isfinite(ratio[k]):
                continue # one point of es has no spacing to resolve
            if best is None or ratio[k] < best["ratio"]:
                best = dict(ratio=float(ratio[k]), b=float(bk[k]),
                            omega=float(om[k]), width=float(width[k]),
                            spacing=float(width[k]/ratio[k]),
                            b_min=bool(pinned[k]), operator=name)
    if best is not None:
        best["b_min_share"] = aW_bmin/aW_all if aW_all > 0.0 else 0.0
    cert["narrowest"] = best
    if len(poles) > 1 and len(poles) % 2:
        warnings.warn("%s: the comb of the twist average needs an even nz, "
                      "so it is not checked at nz = %d; take nz = %d"
                      % (where, len(poles), len(poles) + 1), RuntimeWarning,
                      stacklevel=3)
    amb = [r.slopes.get("slope_ambiguity") for r in results
           if getattr(r, "slopes", None)]
    amb = [x for x in amb if x is not None]
    cert["slope_ambiguity"] = max(amb) if amb else None
    chk = [c for r in results for c in (getattr(r, "dz_checks", None) or [])
           if c is not None]
    cert["dz_checks"] = (dict(h=max(c["h"] for c in chk),
                              last_bond=max(c["last_bond"] for c in chk))
                         if chk else None)
    bad = {k: c for k, c in cert["comb"].items()
           if c is not None and not c <= COMB_TOL}
    if bad and reached:
        warnings.warn("%s: the comb of the twist average (halves at 2b) is up "
                      "to %.3g of the maximum (%s); raise nz at the same b, "
                      "or raise b" % (where, max(bad.values()),
                                      ", ".join(str(k) for k in
                                                sorted(bad))),
                      RuntimeWarning, stacklevel=3)
    if best is not None and best["ratio"] < 1.0:
        warnings.warn("%s: a pole that carries weight has the width %.3g at "
                      "w = %.3g, below the spacing %.3g of es there%s; refine "
                      "es there" % (where, best["width"], best["omega"],
                                    best["spacing"],
                                    " (its width is b_min)" if best["b_min"]
                                    else ""), RuntimeWarning, stacklevel=3)
    neg = {k: c for k, c in cert["negative"].items()
           if c is not None and not c <= NEGATIVE_TOL}
    if neg:
        warnings.warn("%s: the curve goes down to -%.3g of its peak (%s)"
                      % (where, max(neg.values()), ", ".join(sorted(neg))),
                      RuntimeWarning, stacklevel=3)
    if cert["slope_ambiguity"] is not None and not (
            cert["slope_ambiguity"] <= AMBIGUITY_TOL):
        warnings.warn("%s: the slopes of degenerate levels depend on their "
                      "basis by up to %.3g omega_n (slope_ambiguity)"
                      % (where, cert["slope_ambiguity"]), RuntimeWarning,
                      stacklevel=3)
    if cert["dz_checks"] is not None and not cert["dz_checks"]["h"] <= DZ_TOL:
        warnings.warn("%s: the derivative of the Wilson chain changes by "
                      "%.3g with its step (wilson_chain_dz)"
                      % (where, cert["dz_checks"]["h"]), RuntimeWarning,
                      stacklevel=3)
    return cert


def adaptive_route(adaptive, nz, kwargs, where="adaptive_route"):
    """Whether a curve of nz twists takes adaptive broadening. True and
    False are taken as they are. "auto", the default of impurity_didv,
    stm_spectrum and ysr.get_stm_spectrum(submode="NRG"), takes it for
    nz >= 2 wherever the route carries the slopes of the poles, and the
    fixed kernel for one twist, whose single mesh has no twist average
    to narrow. It also takes the fixed kernel where adaptive broadening is
    not defined, with no warning: a gapped bath and its subgap peaks
    (gap, bound) and the pairing of Route B (delta). Where the route
    cannot carry the slopes (device, shells, a chain given by hand as
    wilson without wilson_dz) it takes the fixed kernel and warns once,
    naming adaptive (docs/adaptive_broadening_plan.md, "Phase 5,
    measured")."""
    if adaptive is True or adaptive is False:
        return adaptive
    if adaptive != "auto":
        raise ValueError("adaptive must be True, False or \"auto\", got %r"
                         % (adaptive,))
    if nz < 2:
        return False
    gap = kwargs.get("gap")
    if gap is not None and float(gap) > 0.0:
        return False
    if any(kwargs.get(k) is not None for k in ("bound", "delta")):
        return False
    if kwargs.get("device") is not None:
        why = "device=%r" % (kwargs["device"],)
    elif kwargs.get("shells") is not None:
        why = "shells="
    elif kwargs.get("wilson") is not None and kwargs.get("wilson_dz") is None:
        why = "wilson= without wilson_dz"
    else:
        return True
    warnings.warn("%s: adaptive=\"auto\" takes the fixed kernel of width b, "
                  "since the route of %s does not carry the slopes of the "
                  "poles (adaptive=False takes it without this warning)"
                  % (where, why), RuntimeWarning, stacklevel=3)
    return False


def _alpha(b, nz, Lambda):
    """alpha = b nz/ln(Lambda): the width of a pole that follows the mesh
    in units of the spacing of the twists."""
    if not Lambda > 1.0: # read before any chain is built
        raise ValueError("Lambda must be larger than 1, got %r" % (Lambda,))
    return float(b*nz/np.log(float(Lambda)))


def _keep_arg(f, kwargs):
    """keep of a call of f with kwargs (its default when not given)."""
    import inspect
    return kwargs.get("keep", inspect.signature(f).parameters["keep"].default)


def _refuse_derivatives(kwargs, where):
    """A TypeError for dz and seed given to a function that returns a
    curve: it builds the derivatives of its chains for every twist itself
    (adaptive=True)."""
    given = sorted(k for k in ("dz", "seed") if k in kwargs)
    if given:
        raise TypeError("%s builds the derivatives of its chains for every "
                        "twist (adaptive=True), so it does not take %s"
                        % (where, ", ".join("%s=" % k for k in given)))


def stm_spectrum(es, ns=1, n=None, nz=8, b=0.6, omega0=None,
                 continuum_norm=True, Lambda=4.0, mesh="mean", T=0.0,
                 tip_fermi=True, adaptive="auto", b_min=B_MIN,
                 keep_check=False, **kwargs):
    """A(w) at the energies es, z-averaged over nz meshes (z = k/nz): the
    poles of chain_poles for each mesh, broadened by broaden (the kernel
    of ysrtk.zaverage.broaden_poles) with width b and crossover omega0
    (default: the scale omega_N of the last shell at T = 0), and
    averaged; at T = 0, |w| below FLOOR times the largest omega_N is read
    there (curve). At T > 0 with tip_fermi (the default) the result is dI/dV,
    the poles convolved with -f' of a normal tip at T (thermal_didv,
    omega0 default T/4); with tip_fermi=False it is A(w) itself, broadened
    with omega0 default T, whose shape within |w| < omega0 is that of the
    kernel and not of the spectrum. At T > 0 the chain stops at the first
    shell below T/100 unless stop_omega is given; n=None (the default) is
    40 sites, or more when it needs them to get there, and a chain that
    ends above CHAIN_END_TOL T warns (info["reached"]). With continuum_norm
    the result is multiplied by ysr.lambda_factor(Lambda) on mesh="mean"
    (1 on "zp"), so that it stands for the continuum, as in
    zaverage_stm_spectrum. Extra keywords go to chain_poles, su2 among
    them ("auto" by default, on spin multiplets at B = 0). Returns
    (es, A, info) with info["A_z"], info["results"] (the NRGSpectrum of
    each mesh), info["z"], info["dos_factor"] and info["alpha"],
    b nz/ln(Lambda).

    adaptive broadening (docs/adaptive_broadening_plan.md) gives every
    pole its own width: b stays the width of a pole that follows the
    mesh, and a pole that moves less with the twist is narrower, down to
    b_min or omega0/|w| (adaptive_widths). adaptive="auto", the default,
    takes it for nz >= 2 wherever the route carries the slopes
    (adaptive_route, which warns where it cannot), True asks for it and
    False is the fixed kernel of width b; info["adaptive"] says which
    ran. The poles come with their sensitivity
    from chain_poles(adaptive=True), and info holds the certificates of
    _adaptive_checks (comb, narrowest, negative, slope_ambiguity,
    dz_checks). The default nz = 8 keeps the comb of the narrow lines
    below COMB_TOL at the default keep (phase 5). keep_check=True
    runs everything again at keep/2 and gives info["keep_change"], the
    largest change of the curve over its peak, reported and not warned
    (as in nrgpairing.pairing_spectrum)."""
    certify = kwargs.pop("_certify", True) # off in the run of keep_check
    _refuse_derivatives(kwargs, "stm_spectrum")
    if kwargs.get("operators") in ("spin", "spins"):
        raise ValueError("stm_spectrum reads tunneling vertices; the spectra "
                         "of the spins are spin_spectrum and "
                         "spin_correlations")
    from .ysrtk.zaverage import twists
    from .ysr import lambda_factor
    adaptive = adaptive_route(adaptive, nz, kwargs, "stm_spectrum")
    es = np.asarray(es, dtype=float)
    norm = lambda_factor(Lambda) if (continuum_norm and mesh == "mean") else 1.0
    if T > 0.0:
        kwargs.setdefault("stop_omega", T/100.0)
    A = np.zeros(len(es))
    info = dict(z=twists(nz), A_z=[], dos_factor=norm,
                alpha=_alpha(b, nz, Lambda), adaptive=adaptive)
    extra = dict(adaptive=True) if adaptive else {}
    n = _curve_sites(n, T, Lambda, kwargs, chain_poles)
    info["results"] = _over_twists(
        lambda z: chain_poles(ns=ns, n=n, z=z, Lambda=Lambda, mesh=mesh, T=T,
                              **extra, **kwargs), info["z"])
    info["cut_ratio"] = _worst_cut(r.cut_ratio for r in info["results"])
    _warn_cut(info["cut_ratio"], info["results"][0].keep, "stm_spectrum")
    info["reached"] = _chain_reaches(info["results"], T, "stm_spectrum")
    floor = FLOOR*max(r.omega_n[-1] for r in info["results"])
    for r in info["results"]:
        Az = curve(es, r.omega, r.weight, T=T, omega_N=r.omega_n[-1], b=b,
                   omega0=omega0, tip_fermi=tip_fermi, floor=floor,
                   sens=getattr(r, "sens", None) if adaptive else None,
                   b_min=b_min)*norm
        A = A + Az
        info["A_z"].append(Az)
    A = A/nz
    if adaptive and certify:
        poles = [dict(A=(r.omega, r.weight, r.sens, r.omega_n[-1]))
                 for r in info["results"]]
        info.update(_adaptive_checks(es, poles, dict(A=A), T, b, omega0,
                                     floor, b_min, tip_fermi, norm,
                                     info["results"], "stm_spectrum",
                                     reached=info["reached"]))
        info["comb"], info["negative"] = info["comb"]["A"], info["negative"]["A"]
    if keep_check:
        keep = _keep_arg(chain_poles, kwargs)
        info["keep_change"] = None
        if keep is not None:
            kw = dict(kwargs, keep=max(1, keep//2))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                A2 = stm_spectrum(es, ns=ns, n=n, nz=nz, b=b, omega0=omega0,
                                  continuum_norm=continuum_norm,
                                  Lambda=Lambda, mesh=mesh, T=T,
                                  tip_fermi=tip_fermi, adaptive=adaptive,
                                  b_min=b_min, _certify=False, **kw)[1]
            peak = float(np.max(np.abs(A), initial=0.0))
            if peak > 0.0:
                info["keep_change"] = float(np.max(np.abs(A - A2)))/peak
    return es, A, info


FLOOR = 30.0 # at T = 0, |w| below FLOOR*omega_N is read at FLOOR*omega_N


def curve(es, omega, weight, T=0.0, omega_N=None, b=0.6, omega0=None,
          tip_fermi=True, floor=None, sens=None, b_min=B_MIN):
    """The broadened spectrum of the poles. At T = 0: broaden with omega0
    (default omega_N, the scale of the last shell), and every |w| below
    floor (default FLOOR*omega_N) read at sign(w)*floor (w = 0 as the
    mean of both sides), since below the last shell the curve is that of
    the kernel, while past the fixed point (the stop rule of iterate) the
    spectrum no longer changes. A twist average has to pass one floor
    for all its meshes, or each mesh is read at the same place of its own
    comb. At T > 0: thermal_didv with omega0 (default T/4) when
    tip_fermi, else broaden with omega0 (default T). weight may be a
    matrix, one column of weights per curve (curves). sens and b_min:
    the widths of adaptive broadening (broaden)."""
    es = np.asarray(es, dtype=float)
    ad = dict(sens=sens, b_min=b_min)
    if T > 0.0 and tip_fermi:
        return thermal_didv(es, omega, weight, T, b=b, omega0=omega0, **ad)
    if omega0 is None:
        omega0 = omega_N if T == 0.0 else T
    if T > 0.0 or omega_N is None:
        return broaden(es, omega, weight, b=b, omega0=omega0, **ad)
    lo = FLOOR*omega_N if floor is None else float(floor)
    low = np.abs(es) < lo
    ev = np.where(low, np.sign(es)*lo, es)
    A = broaden(ev, omega, weight, b=b, omega0=omega0, **ad)
    z = es == 0.0
    if np.any(z):
        side = broaden(np.array([lo, -lo]), omega, weight, b=b, omega0=omega0,
                       **ad)
        A[z] = 0.5*(side[0] + side[1])
    return A


def _curve_omega0(omega, T, omega_N, omega0, tip_fermi):
    """The omega0 that curve(omega=omega) broadens with: the one given,
    else T/4 (thermal_didv), T, omega_N, and with none of them that of
    ysrtk.zaverage.broaden_poles at gap 0, the smallest |w| of the poles
    of this curve (1e-12 without any)."""
    if omega0 is not None:
        return omega0
    if T > 0.0:
        return T/4.0 if tip_fermi else T
    if omega_N is not None:
        return omega_N
    xi = np.sqrt(np.maximum(omega**2 - 0.0*0.0, 0.0))
    pos = xi[xi > 0.0]
    return np.min(pos) if len(pos) else 1e-12


def curves(es, poles, T=0.0, omega_N=None, b=0.6, omega0=None,
           tip_fermi=True, floor=None, b_min=B_MIN):
    """curve of several sets of poles on one grid es with the same
    arguments: poles is {name: (omega, weight)}, or (omega, weight,
    sens) for adaptive broadening, and the result {name: A},
    A = curve(es, omega, weight, ...) to the rounding of the sums. The
    sets that broaden with the same omega0 (all of them at T > 0 or with
    omega_N; at T = 0 with neither each has its own, see curve) share
    one kernel, on the union of their poles with a column of weights per
    set, which is the gain when the sets share their poles (the tips of
    one NRG tail sit on the same bins); with sens the union is of the
    pairs (omega, sens), since one energy with two sensitivities has two
    widths. A set alone in its omega0, or with an energy or a weight that
    is not finite (so that a NaN stays on its own curve), is curve
    itself."""
    es = np.asarray(es, dtype=float)
    data, groups = {}, {}
    for name, pole in poles.items():
        om = np.asarray(pole[0], dtype=float).ravel()
        wt = np.asarray(pole[1], dtype=float).ravel()
        sn = (None if len(pole) < 3 or pole[2] is None else
              np.asarray(pole[2], dtype=float).ravel())
        if om.shape != wt.shape or (sn is not None and sn.shape != om.shape):
            raise ValueError("curves: the poles of %r have %d energies, %d "
                             "weights and %s sensitivities"
                             % (name, len(om), len(wt),
                                "no" if sn is None else len(sn)))
        data[name] = (om, wt, sn)
        if np.all(np.isfinite(om)) and np.all(np.isfinite(wt)):
            key = (float(_curve_omega0(om, T, omega_N, omega0, tip_fermi)),
                   sn is not None)
        else:
            key = ("alone", name)
        groups.setdefault(key, []).append(name)
    kw = dict(T=T, omega_N=omega_N, b=b, tip_fermi=tip_fermi, floor=floor,
              b_min=b_min)
    out = {}
    for key, names in groups.items():
        if len(names) == 1:
            om, wt, sn = data[names[0]]
            out[names[0]] = curve(es, om, wt, omega0=omega0, sens=sn, **kw)
            continue
        w0, adaptive = key
        if adaptive: # the union of the pairs (omega, sens)
            pairs = np.concatenate([np.stack([data[k][0], data[k][2]], 1)
                                    for k in names])
            u, inv = np.unique(pairs, axis=0, return_inverse=True)
            om_u, sn_u = u[:, 0], u[:, 1]
        else:
            om_u, inv = np.unique(np.concatenate([data[k][0] for k in names]),
                                  return_inverse=True)
            sn_u = None
        inv = inv.ravel()
        W = np.zeros((len(om_u), len(names)))
        off = 0
        for j, k in enumerate(names):
            wt = data[k][1]
            np.add.at(W, (inv[off:off + len(wt)], j), wt)
            off += len(wt)
        A = curve(es, om_u, W, omega0=w0, sens=sn_u, **kw)
        for j, k in enumerate(names):
            out[k] = np.array(A[:, j])
    return {name: out[name] for name in poles}


# ---------------------------------------------------------------------------
# The spectral function of a spin (docs/development.md, 4.8j)
# ---------------------------------------------------------------------------

SPIN_KINDS = ("chi", "S") # the two spectra of spin_spectrum
SPIN = ("Sz", "S+") # the components of a spin, S^z and S^+ (shift (0, 2))
ETA = ("etaz", "eta+") # of a charge pseudospin: eta^z = (n - 1)/2 and the
# pair operator eta^+ = c^dag_up c^dag_dn (shift (2, 0))
TAU = ("tauz", "tau+") # of an orbital pseudospin of orbitals a and b:
# tau^z = (n_a - n_b)/2 and tau^+ = sum_s c^dag_as c_bs (shift (0, 0))
PSEUDOSPIN_SHIFTS = {"Sz": (0, 0), "S+": (0, 2), "etaz": (0, 0),
                     "eta+": (2, 0), "tauz": (0, 0), "tau+": (0, 0)}


def spin_curve(es, omega, weight, T=0.0, omega_N=None, b=0.6, omega0=None,
               floor=None, sens=None, b_min=B_MIN, commutator=False,
               curie=0.0):
    """The broadened spectrum of the poles of a spin, the commutator or
    one of its halves (spectral_poles).

    At T > 0 (_thermal_spin_curve): the log-Gaussian part of the kernel of
    a tip (broaden, omega0 default T) on every pole, and below omega0 a
    Gaussian of width omega0 that is not reflected at w = 0, so the curve
    is continuous there also for a set of poles that is not odd (pm and
    mp in a field). For a half (commutator=False) the Gaussian carries W,
    so the weight of every pole is kept. For the commutator it carries
    W/w, the share of the pole in the static susceptibility, and the
    curve is w times it: odd for an odd set, zero at w = 0, and its
    integral of A(w)/w is sum W/w exactly, pole by pole. The reflected
    Gaussian of a tip on W put a step at w = 0 and that integral diverged
    (1.25 and 2.33 times sum W/w at T_K and 10 T_K on a Kondo spin); an
    unreflected one on W lost 9% and 37% of it. curie is the weight C of
    the degenerate pairs (_curie), the limit w -> 0 of those poles, which
    enters as A(w) = w (C/T) G(w), so the integral of A/w is the
    isothermal susceptibility of _static. The poles below zero_cut are
    left out of the commutator (_spin_poles), since curie holds them. The
    price is a spectral weight of the commutator above sum W (0.6% at T_K
    and 7.6% at 10 T_K, without C), and within about 2 omega0 the shape is
    that of the kernel: for T far above T_K the true quasi-elastic peak of
    chi''/w is far narrower than omega0 = T, and the curve near T is the
    Gaussian of its weight. A smaller omega0 keeps that bump at lower w.
    Near w = 0 the commutator is formed as a difference of terms of order
    sum W G and is of order w, so A/w loses digits there, about
    1e-15 omega0/|w| relative (5e-11 at 1e-5 T, 5e-4 at 1e-12 T).

    At T = 0: broaden with omega0 (default omega_N), and below the floor
    (default FLOOR*omega_N, one for all the twists of an average, as in
    curve) A/w is held at its value at the floor,
    A(w) = A(sign(w) floor) |w|/floor, and A(0) = 0. This is the form of
    chi''(w) of a screened spin, a Fermi liquid, where chi'' is odd and
    linear in w; below the last shell the curve is that of the kernel,
    and the read of curve, which holds A itself, would put a plateau
    there. A spin that stays free at T = 0 is not linear there, and its
    curve is read above the floor."""
    es = np.asarray(es, dtype=float)
    omega = np.asarray(omega, dtype=float)
    weight = np.asarray(weight, dtype=float)
    ad = dict(sens=sens, b_min=b_min)
    if T > 0.0:
        return _thermal_spin_curve(es, omega, weight, T, b, omega0, sens,
                                   b_min, commutator, curie)
    if omega_N is None:
        return curve(es, omega, weight, T=T, omega_N=omega_N, b=b,
                     omega0=omega0, tip_fermi=False, **ad)
    if omega0 is None:
        omega0 = omega_N
    lo = FLOOR*omega_N if floor is None else float(floor)
    low = np.abs(es) < lo
    A = broaden(np.where(low, np.sign(es)*lo, es), omega, weight, b=b,
                omega0=omega0, **ad)
    A[low] = A[low]*np.abs(es[low])/lo
    return A


GAUSS_ENTRIES = 1 << 22 # entries of the Gaussian of _thermal_spin_curve per
# chunk of energies


def _thermal_spin_curve(es, omega, weight, T, b, omega0, sens, b_min,
                        commutator, curie):
    """spin_curve at T > 0 (its docstring): broaden on W, minus its
    reflected Gaussian part on W, plus the unreflected Gaussian part on W
    (a half) or w times that on W/w (the commutator, with
    w (curie/T) G(w)), summed in chunks of energies of at most
    GAUSS_ENTRIES entries. The crossover h of a pole is that of the
    kernel (ysrtk.zaverage.crossover), with the widths of adaptive
    broadening when sens is given."""
    from .ysrtk.zaverage import crossover
    if omega0 is None:
        omega0 = T
    es = np.where(np.abs(es) < TINY, 0.0, es) # es^2 underflows below it
    if commutator: # the commutator has no weight at w = 0
        keep = omega != 0.0
        omega, weight = omega[keep], weight[keep]
        sens = None if sens is None else np.asarray(sens, dtype=float)[keep]
    bw = b if sens is None else adaptive_widths(b, sens, omega, omega0, b_min)
    A = broaden(es, omega, weight, b=b, omega0=omega0, sens=sens,
                b_min=b_min)
    g = (1.0 - crossover(np.abs(omega), bw, omega0))*(omega != 0.0)
    on = g > 0.0
    wg, Vg, sg = omega[on], (g*weight)[on], np.sign(omega[on])
    pg = np.abs(wg)
    norm = 1.0/(omega0*np.sqrt(np.pi))
    if len(wg):
        step = max(1, GAUSS_ENTRIES//len(wg))
        for k0 in range(0, len(es), step):
            x = es[k0:k0 + step][:, None]
            near = norm*np.exp(-((x - wg)/omega0)**2) # G(w - w_k)
            image = norm*np.exp(-((np.abs(x) + pg)/omega0)**2)
            same = np.sign(x) == sg # the poles on the side of w
            refl = ((near + image)*same) @ Vg # the part broaden added
            plain = near @ (Vg/wg) if commutator else near @ Vg
            if commutator:
                plain = x[:, 0]*plain
            A[k0:k0 + step] = A[k0:k0 + step] - refl + plain
    if commutator:
        A = A + es*(curie/T)*norm*np.exp(-(es/omega0)**2)
        A[es == 0.0] = 0.0
    elif np.any(es == 0.0): # the mean of the limits from both sides
        side = _thermal_spin_curve(np.array([TINY, -TINY]), omega, weight, T,
                                   b, omega0, sens, b_min, False, 0.0)
        A[es == 0.0] = 0.5*(side[0] + side[1])
    return A


def _spin_poles(r, prefix, kind, adaptive, sfx=SPIN):
    """The poles of the components zz, pm and mp of the spin prefix of a
    result of spectral_poles, whose operators prefix + "Sz" and prefix +
    "S+" are S^z and S^+ (prefix + sfx[0] and prefix + sfx[1] for another
    pseudospin, ETA for a charge): {component: (omega, weight, sens)}.
    kind="chi"
    is the commutator, chi''(w)/pi: zz that of S^z, pm that of S^+ and
    mp(w) = -pm(-w), without its poles below zero_cut (the degenerate
    pairs, which static and spin_curve take as their weight curie);
    kind="S" the correlation, the particle halves (zz of S^z, pm of S^+)
    and mp(w) = the hole half of S^+ at -w, all its poles."""
    out = {}
    cut = zero_cut(r)
    for comp, name in (("zz", prefix + sfx[0]), ("pm", prefix + sfx[1])):
        if kind == "chi":
            om, wt = r.by_operator[name]
            sn = r.sens_by_operator[name] if adaptive else None
            om, wt = np.asarray(om, dtype=float), np.asarray(wt, dtype=float)
            far = np.abs(om) >= cut
            om, wt = om[far], wt[far]
            sn = None if sn is None else np.asarray(sn)[far]
        else:
            om, wt = r.parts[name]["particle"]
            sn = r.parts_sens[name]["particle"] if adaptive else None
        out[comp] = (om, wt, sn)
    om, wt, sn = out["pm"]
    if kind == "chi":
        out["mp"] = (-om, -wt, sn)
    else:
        om, wt = r.parts[prefix + sfx[1]]["hole"]
        sn = r.parts_sens[prefix + sfx[1]]["hole"] if adaptive else None
        out["mp"] = (-om, wt, sn)
    return out


def spin_names(ops, sfx=SPIN):
    """The spins of a shell: the prefixes of the pairs of operators
    prefix + "Sz" and prefix + "S+" (spin_operators), in order; with sfx
    (ETA) those of another pseudospin, prefix + sfx[0] and
    prefix + sfx[1]."""
    k = len(sfx[0])
    return [name[:-k] for name in ops
            if name.endswith(sfx[0]) and name[:-k] + sfx[1] in ops]


def _spin_average(es, results, prefixes, kind, T, b, omega0, floor,
                  adaptive, b_min, sfx=SPIN):
    """The twist average of the spin curves of the results of every twist:
    ({prefix: {component: curve}}, {prefix: {component: [curve per
    twist]}}), the components zz, pm, mp and total = zz + (pm + mp)/2, the
    combination S^xx + S^yy + S^zz of Many_Body_Chain.
    get_spin_spectral_function. sfx names the pseudospin (_spin_poles)."""
    out, Az = {}, {}
    chi = kind == "chi"
    for p in prefixes:
        Az[p] = {c: [] for c in ("zz", "pm", "mp", "total")}
        for r in results:
            cw = _curie(r, p, sfx) if (chi and T > 0.0) else {}
            cur = {}
            for comp, (om, wt, sn) in _spin_poles(r, p, kind, adaptive,
                                                  sfx).items():
                cur[comp] = spin_curve(es, om, wt, T=T,
                                       omega_N=r.omega_n[-1], b=b,
                                       omega0=omega0, floor=floor, sens=sn,
                                       b_min=b_min, commutator=chi,
                                       curie=cw.get(comp, 0.0))
            cur["total"] = cur["zz"] + 0.5*(cur["pm"] + cur["mp"])
            for c, A in cur.items():
                Az[p][c].append(A)
        out[p] = {c: np.mean(v, axis=0) for c, v in Az[p].items()}
    return out, Az


ZERO_CUT = 1e-4 # pairs closer than ZERO_CUT*min(omega_N, T) (omega_N at
# T = 0) are degenerate: the w_min of the binned poles (spectral_poles),
# below which they share the bin at w = 0


def zero_cut(r):
    """The energy below which two states of a result of spectral_poles
    count as degenerate: ZERO_CUT*min(omega_N, T), or ZERO_CUT*omega_N at
    T = 0, the w_min of its binned poles. At T = 0 with a deg_tol above
    ZERO_CUT, the pairs inside the ground manifold split by more than
    ZERO_CUT*omega_N stay out of degenerate_weight, so curie and elastic
    miss them (static does not, their commutator weight is zero); a cut
    at deg_tol*omega_N would drop from static the pairs of a member of
    the manifold and a state just above it, which have weight, and this
    cut only narrows that band to ZERO_CUT*omega_N. A w_min given to
    spectral_poles above the default puts the pairs below it into the bin
    at w = 0, where they count as degenerate (an error of w/(2T) of a
    pair at T > 0). On raw poles at T > 0 the
    commutator weight (p_b - p_a)|M|^2 of a pair split by rounding is
    rounding itself, and W/w is noise (82.7 for an exact 0 on a free spin
    at T = 1e-3); the weight of such pairs is degenerate_weight/T."""
    wN = float(r.omega_n[-1])
    return ZERO_CUT*(min(wN, r.T) if r.T > 0.0 else wN)


def static_susceptibility(r, name):
    """The Kubo part of the static susceptibility of the operator name of
    a result of spectral_poles, sum_k W_k/w_k over the poles of its
    commutator with |w_k| at or above zero_cut (Kramers-Kronig at w = 0).
    The isothermal susceptibility -d<O>/dB adds the degenerate pairs,
    (degenerate_weight - |<O>|^2)/T at T > 0 (_static); at T = 0 the two
    are the same for a singlet ground state. On binned poles the energy of
    a bin is its centre, which moves the sum by the rounding of a bin
    (about 0.6% of a pole at 200 bins per decade)."""
    w, W = r.by_operator[name]
    w, W = np.asarray(w, dtype=float), np.asarray(W, dtype=float)
    far = np.abs(w) >= zero_cut(r)
    return float(np.sum(W[far]/w[far]))


def degenerate_weight(r, name, part="particle"):
    """The weight of a half of the even operator name of a result of
    spectral_poles on its poles below zero_cut: sum p_b |<a|O|b>|^2 over
    the degenerate pairs (the particle half; the hole half with
    part="hole"), the elastic weight of the correlation function at
    w = 0."""
    w, W = r.parts[name][part]
    w, W = np.asarray(w, dtype=float), np.asarray(W, dtype=float)
    return float(np.sum(W[np.abs(w) < zero_cut(r)]))


def _moment(r, prefix, sfx=SPIN):
    """<S^z> of the spin prefix, Tr R0 S^z from the diagonal blocks of the
    S^z stored on the start shell (_means): the mean of the operator
    whose poles are summed. Read from the halves of S^+, as
    (<S^+ S^-> - <S^- S^+>)/2, it is wrong on a projected or cut shell in
    a field, where the stored blocks break [S^+, S^-] = 2 S^z (c^2 <tau^z>
    for c <tau^z> on a doublet projected out of three spins)."""
    return float(r.means[prefix + sfx[0]])


def _curie(r, prefix, sfx=SPIN):
    """{component: the weight of the degenerate pairs in the static
    susceptibility}, the term (degenerate_weight - |<O>|^2) of chi =
    Kubo + term/T: zz of S^z, with <S^z>^2, pm and mp of S^+, whose
    <S^+> is zero (of sfx[0] and sfx[1] for another pseudospin, with the
    square of the mean of its raising operator, nonzero for tau^+, which
    keeps the labels)."""
    mean2 = getattr(r, "mean_product", None) # <A><B> of a pair (_PairView)
    if mean2 is None:
        mz = _moment(r, prefix, sfx)
        mp = float(r.means.get(prefix + sfx[1], 0.0))
        mean2 = (mz*mz, mp*mp)
    # the raising operator of a spin or a charge changes the labels, so its
    # mean is zero; tau^+ keeps them, and its mean is <c^dag_a c_b>
    zz = degenerate_weight(r, prefix + sfx[0]) - mean2[0]
    pm = degenerate_weight(r, prefix + sfx[1]) - mean2[1]
    return dict(zz=zz, pm=pm, mp=pm)


CURIE_TOL = 1e-3 # at T = 0 a weight of the degenerate pairs above this,
# relative to the particle half of the operator (<S^- S^+>, <(S^z)^2>), is
# a moment that is not screened, and _static warns. Below it, it is the
# share of the impurity in the ground doublet of a finite chain of odd
# total spin, which falls with the length of the chain (4e-5 of <(S^z)^2>
# on two spins and 9 Wilson sites)


def _static(results, prefix, T, sfx=SPIN, warn=True, stacklevel=4):
    """({component: static susceptibility}, {component: curie}), averaged
    over the twists: zz of S^z, pm and mp of S^+ (the two are equal) and
    total = zz + (pm + mp)/2. At T > 0 it is the isothermal
    susceptibility, Kubo + curie/T. At T = 0 it is the Kubo part, which is
    the susceptibility of a screened spin; where the degenerate pairs of
    the ground manifold carry more than CURIE_TOL of the particle half,
    the moment is free, the isothermal susceptibility diverges as
    curie/T, and a warning says so."""
    out, cur, free = {}, {}, 0.0
    for comp, name in (("zz", prefix + sfx[0]), ("pm", prefix + sfx[1])):
        vals, cs = [], []
        for r in results:
            k = static_susceptibility(r, name)
            c = _curie(r, prefix, sfx)[comp]
            top = max(float(np.sum(r.parts[name]["particle"][1])), 1e-300)
            vals.append(k + c/T if T > 0.0 else k)
            cs.append(c)
            free = max(free, c/top)
        out[comp], cur[comp] = float(np.mean(vals)), float(np.mean(cs))
    if warn and T == 0.0 and free > CURIE_TOL:
        warnings.warn("the %s%s keeps a free moment at T = 0: its "
                      "degenerate pairs carry %.3g of its weight, so its "
                      "susceptibility diverges as C/T (info[\"curie\"] has "
                      "C), and info[\"static\"] is the Kubo part only"
                      % ({SPIN: "spin", ETA: "charge pseudospin",
                          TAU: "orbital pseudospin"}[tuple(sfx)],
                         " %r" % prefix.rstrip("_") if prefix else "", free),
                      RuntimeWarning, stacklevel=stacklevel)
    out["mp"], cur["mp"] = out["pm"], cur["pm"]
    out["total"] = out["zz"] + out["pm"]
    cur["total"] = cur["zz"] + cur["pm"]
    return out, cur


def _elastic(results, prefix, sfx=SPIN):
    """{component: the weight at w = 0 of the correlation function}, the
    degenerate pairs of the particle halves (zz, pm) and of the hole half
    of S^+ (mp), averaged over the twists: at T = 0 the curve of kind="S"
    holds none of it, at T > 0 it is a Gaussian of width omega0 at w = 0."""
    zz = np.mean([degenerate_weight(r, prefix + sfx[0]) for r in results])
    pm = np.mean([degenerate_weight(r, prefix + sfx[1]) for r in results])
    mp = np.mean([degenerate_weight(r, prefix + sfx[1], "hole")
                  for r in results])
    return dict(zz=float(zz), pm=float(pm), mp=float(mp),
                total=float(zz + 0.5*(pm + mp)))


def _check_kind(kind):
    if not isinstance(kind, str) or kind not in SPIN_KINDS:
        raise ValueError("kind must be \"chi\" or \"S\", got %r" % (kind,))


def _spin_half_check(results):
    """The largest difference between the total of a half of an even
    operator and its exact value Tr R0 O^dag O (or Tr R0 O O^dag), over
    the halves and the twists, relative to the largest such value: the
    sum rule of each half, which the complete basis holds to roundoff."""
    worst = 0.0
    for r in results:
        rules = getattr(r, "half_rules", {})
        top = max([abs(x) for v in rules.values() for x in v] + [1e-300])
        for name, (p, h) in getattr(r, "half_totals", {}).items():
            rp, rh = rules[name]
            worst = max(worst, abs(p - rp)/top, abs(h - rh)/top)
    return worst


def spin_pairs(prefixes, sfx=SPIN):
    """The pairs of operators of the cross spectra of every two spins of
    prefixes (spectral_poles, pairs=): (pi + "Sz", pj + "Sz") and
    (pi + "S+", pj + "S+") for i < j."""
    out = []
    for i, pi in enumerate(prefixes):
        for pj in prefixes[i + 1:]:
            out += [(pi + sfx[0], pj + sfx[0]), (pi + sfx[1], pj + sfx[1])]
    return out


class _PairView(object):
    """The cross spectra of the spins pi and pj of a result of
    spectral_poles (pairs=spin_pairs) seen as the spectra of one spin with
    the empty prefix, so that _spin_poles, _curie, _static and _elastic
    read them: sfx[0] is the pair of the S^z, sfx[1] the pair of the S^+,
    and mean_product is the pair (<S^z_i><S^z_j>, <S^+_i><S^+_j>), which
    _curie subtracts from zz and pm (the second is zero for a spin)."""

    def __init__(self, r, pi, pj, sfx=SPIN):
        z = (pi + sfx[0], pj + sfx[0])
        p = (pi + sfx[1], pj + sfx[1])
        self.by_operator = {sfx[0]: r.cross[z], sfx[1]: r.cross[p]}
        self.parts = {sfx[0]: r.cross_parts[z], sfx[1]: r.cross_parts[p]}
        self.half_totals = {sfx[0]: r.cross_totals[z],
                            sfx[1]: r.cross_totals[p]}
        self.half_rules = {sfx[0]: r.cross_rules[z],
                           sfx[1]: r.cross_rules[p]}
        self.mean_product = (
            r.means[pi + sfx[0]]*r.means[pj + sfx[0]],
            r.means.get(pi + sfx[1], 0.0)*r.means.get(pj + sfx[1], 0.0))
        self.omega_n, self.T = r.omega_n, r.T


def _cross_half_check(results):
    """_spin_half_check of the cross spectra: the largest difference
    between the total of a half of a pair and its exact value, relative
    to the largest value of the halves of the operators."""
    worst = 0.0
    for r in results:
        rules = getattr(r, "half_rules", {})
        top = max([abs(x) for v in rules.values() for x in v] + [1e-300])
        for pair, (p, h) in getattr(r, "cross_totals", {}).items():
            rp, rh = r.cross_rules[pair]
            worst = max(worst, abs(p - rp)/top, abs(h - rh)/top)
    return worst


def _pair_spectra(es, res, prefixes, labels, kind, T, b, omega0, floor,
                  b_min, sfx=SPIN):
    """The curves, static, curie and elastic of every pair (i, j), i < j,
    of the spins prefixes of the results res (spectral_poles with
    pairs=spin_pairs(prefixes)), keyed (labels[i], labels[j]), and their
    curves per twist."""
    curves, Az, stat, cur, el = {}, {}, {}, {}, {}
    for i, pi in enumerate(prefixes):
        for j in range(i + 1, len(prefixes)):
            pj, key = prefixes[j], (labels[i], labels[j])
            views = [_PairView(r, pi, pj, sfx) for r in res]
            out, A = _spin_average(es, views, [""], kind, T, b, omega0, floor,
                                   False, b_min, sfx)
            curves[key], Az[key] = out[""], A[""]
            stat[key], cur[key] = _static(views, "", T, sfx, warn=False)
            el[key] = _elastic(views, "", sfx)
    return curves, Az, stat, cur, el


def _refuse_tip_scattering(kwargs, where):
    """The potential scattering U belongs to the operators of the tip"""
    if kwargs.pop("U", 0.0) != 0.0:
        raise TypeError("%s: U is the potential scattering of the tip of "
                        "stm_spectrum, and the operators of the spins do not "
                        "contain it" % where)


@capabilities.experimental("stm.nrg_spin")
def spin_correlations(es, ns=2, n=None, nz=8, b=0.3, omega0=None, Lambda=4.0,
                      mesh="mean", T=0.0, kind="chi", su2="auto", Delta=0.0,
                      delta_sub=None, **kwargs):
    """The spectra of every spin of a cluster on a metal, and the cross
    spectra of every two of them, the model of spin_spectrum (ns spins
    with the exchange Js, the spin site Kondo coupled to the Wilson
    chain), from the exact start shell of all the spins, at the energies
    es, averaged over nz twists.

    The cross spectrum of two spins i and j is, for kind="chi", the
    commutator chi''_ij(w)/pi = sum_ab (p_b - p_a) <a|S_i|b>^* <a|S_j|b>
    delta(w - E_a + E_b), and for kind="S" the correlation function with
    p_b alone, with the components zz, pm, mp and total of spin_spectrum.
    It is symmetric in i and j (a real H), and its weights have both
    signs. Summed with phases it gives the dynamical structure factor of
    the cluster (structure_factor). chi''_ii is the spectrum of spin i of
    this model, with the metal on the spin site; for i = site it is that
    of spin_spectrum.

    Returns (es, curves, info): curves {(i, j): {"zz", "pm", "mp",
    "total"}} for every i <= j, and info with results (the NRGSpectrum of
    each twist), z, A_z, comb (as in spin_spectrum, {(i, j): comb of the
    total}, warned above COMB_TOL), static ({(i, j): {component:
    chi_ij}}, the Kubo sum and, at T > 0, (weight of the degenerate
    pairs - <S^z_i><S^z_j>)/T), curie, elastic, half_rules (the sum rules
    of the halves of the spins and of the pairs, _spin_half_check and
    _cross_half_check, the larger) and su2. Extra keywords go to
    chain_poles (site, Js, JK, B, S, Dz, keep, ...); adaptive is not
    offered. A nonzero Delta makes the metal a superconductor, at T = 0, as
    in spin_spectrum.
    n and the stop of the chain at T > 0 are those of spin_spectrum, and
    info["reached"] too. The cost grows with ns as 2^ns per shell and as
    ns^2 in the operators carried; the exact head holds up to about 6
    spins."""
    _check_kind(kind)
    _refuse_derivatives(kwargs, "spin_correlations")
    for key in ("operators", "adaptive", "pairs"):
        if key in kwargs:
            raise TypeError("spin_correlations does not take %s=" % key)
    _refuse_tip_scattering(kwargs, "spin_correlations")
    if Delta != 0.0:
        from .nrgpairing import gapped_spin_spectrum
        return gapped_spin_spectrum(es, Delta, ns=ns, n=n, nz=nz, b=b,
                                    omega0=omega0, Lambda=Lambda, mesh=mesh,
                                    T=T, kind=kind, su2=su2, every=True,
                                    delta_sub=delta_sub, **kwargs)
    if delta_sub is not None:
        raise ValueError("delta_sub is the width of the lines below the gap, "
                         "so it needs Delta")
    from .ysrtk.zaverage import twists
    es = np.asarray(es, dtype=float)
    if T > 0.0:
        kwargs.setdefault("stop_omega", T/100.0)
    prefixes = ["s%d_" % i for i in range(int(ns))]
    zs = twists(nz)
    n = _curve_sites(n, T, Lambda, kwargs, chain_poles)
    res = _over_twists(
        lambda z: chain_poles(ns=ns, n=n, z=z, Lambda=Lambda, mesh=mesh, T=T,
                              operators="spins", su2=su2,
                              pairs=spin_pairs(prefixes), **kwargs), zs)
    cut_ratio = _worst_cut(r.cut_ratio for r in res)
    _warn_cut(cut_ratio, res[0].keep, "spin_correlations", stacklevel=4)
    reached = _chain_reaches(res, T, "spin_correlations", stacklevel=4)
    floor = FLOOR*max(r.omega_n[-1] for r in res)
    out, Az = _spin_average(es, res, prefixes, kind, T, b, omega0, floor,
                            False, B_MIN)
    labels = list(range(int(ns)))
    curves = {(i, i): out[p] for i, p in enumerate(prefixes)}
    A_z = {(i, i): Az[p] for i, p in enumerate(prefixes)}
    stat = {(i, i): _static(res, p, T) for i, p in enumerate(prefixes)}
    static = {k: v[0] for k, v in stat.items()}
    curie = {k: v[1] for k, v in stat.items()}
    elastic = {(i, i): _elastic(res, p) for i, p in enumerate(prefixes)}
    c2, A2, s2, cu2, e2 = _pair_spectra(es, res, prefixes, labels, kind, T,
                                        b, omega0, floor, B_MIN)
    curves.update(c2)
    A_z.update(A2)
    static.update({k: v for k, v in s2.items()})
    curie.update(cu2)
    elastic.update(e2)
    comb = _fixed_comb(es, {k: v["total"] for k, v in A_z.items()},
                       {k: v["total"] for k, v in curves.items()}, T, floor,
                       nz, b, "spin_correlations", reached=reached)
    return es, curves, dict(results=res, z=zs, A_z=A_z, comb=comb,
                            static=static, curie=curie, elastic=elastic,
                            cut_ratio=cut_ratio, reached=reached,
                            half_rules=max(_spin_half_check(res),
                                           _cross_half_check(res)),
                            su2=all(r.su2 for r in res), kind=kind,
                            alpha=_alpha(b, nz, Lambda))


def structure_factor(curves, qs, positions=None):
    """The dynamical structure factor of a cluster of spins from the
    curves of spin_correlations (or impurity_spin_spectrum with
    cross=True), {(i, j): {component: curve}} for i <= j:
    S(q, w) = (1/N) sum_ij exp(iq(x_i - x_j)) S_ij(w), with
    S_ji = S_ij, so S(q, w) = (1/N) sum_ij cos(q(x_i - x_j)) S_ij(w). qs
    are the wave vectors, positions {label: x}: the default is the label
    itself, for the integer labels of spin_correlations; the named spins
    of impurity_spin_spectrum need positions, and only the spins that it
    names are summed and counted in N, so a composite spin of the shell
    (the spin of two orbitals) stays out. Returns {component: array
    (len(qs), len(es))}, the components of the curves."""
    labels = sorted({k for pair in curves for k in pair}, key=str)
    if positions is None:
        bad = [k for k in labels
               if isinstance(k, (bool, np.bool_))
               or not isinstance(k, (int, float, np.integer, np.floating))]
        if bad:
            raise ValueError("structure_factor: the spins %r have no "
                             "position; pass positions={label: x}" % (bad,))
        positions = {k: k for k in labels}
    labels = [k for k in labels if k in positions]
    if not labels:
        raise ValueError("structure_factor: positions names none of the "
                         "spins of the curves")
    x = {k: float(positions[k]) for k in labels}
    curves = {p: c for p, c in curves.items() if p[0] in x and p[1] in x}
    qs = np.atleast_1d(np.asarray(qs, dtype=float))
    comps = list(next(iter(curves.values())))
    out = {c: 0.0 for c in comps}
    for (i, j), cur in curves.items():
        m = 1.0 if i == j else 2.0 # (i, j) and (j, i)
        ph = m*np.cos(qs*(x[i] - x[j]))[:, None]
        for c in comps:
            out[c] = out[c] + ph*np.asarray(cur[c])[None, :]
    return {c: v/len(labels) for c, v in out.items()}


@capabilities.experimental("stm.nrg_spin")
def spin_spectrum(es, ns=1, n=None, nz=8, b=0.3, omega0=None, Lambda=4.0,
                  mesh="mean", T=0.0, kind="chi", su2="auto",
                  adaptive=False, b_min=B_MIN, Delta=0.0, delta_sub=None,
                  **kwargs):
    """The spectral function of the spin under the tip (site, the one on
    the metal) of ysr.spin_chain_on_metal(ns, n, site, Js, JK, ...), the
    model of chain_poles, at the energies es, z-averaged over nz meshes,
    from the exact start shell of the spins and the first Wilson site.

    kind="chi" (the default) is the spectrum of the commutator,
    chi''(w)/pi = sum_ab (p_b - p_a) |<a|S|b>|^2 delta(w - E_a + E_b),
    odd for S^z, with chi''(w) the imaginary part of the dynamical
    susceptibility <<S^dag; S>>; its sum of A(w)/w over the poles is the
    static susceptibility. kind="S" is the correlation function, the
    house convention of the dynamical correlators,
    S(w) = sum_ab p_b |<a|S|b>|^2 delta(w - E_a + E_b), the dynamical
    structure factor; at T = 0 it is chi''/pi at w > 0 and 0 at w < 0,
    except for its elastic weight at w = 0. Both come from the same poles
    and are formed from the two halves of the full density matrix, not
    from the fluctuation-dissipation theorem, which the full density
    matrix holds only pole by pole on the discarded pairs.

    Returns (es, curves, info): curves {"zz", "pm", "mp", "total"}, the
    spectra of (S^z, S^z), (S^-, S^+), (S^+, S^-) and zz + (pm + mp)/2,
    the pairs of Many_Body_Chain.get_spin_spectral_function. At T = 0 the
    curves are read below FLOOR*omega_N as spin_curve does; at T > 0
    the chain stops at the first shell below T/100 unless stop_omega is
    given. n=None (the default) is 40 sites, or more when the chain needs
    them to get there; a chain that ends above CHAIN_END_TOL T warns
    (info["reached"]). Extra keywords go to chain_poles (site, Js, JK, B, S,
    Dz, keep, ...), S and Dz a spin above 1/2 and its anisotropy. A
    nonzero Delta makes the metal a superconductor with that gap, at T = 0
    (nrgpairing.gapped_spin_spectrum, which describes delta_sub and what
    info holds there). su2 is the route of chain_poles, "auto" on spin
    multiplets at B = 0. b is 0.3 by default, half that of stm_spectrum: the
    log-Gaussian kernel puts a curve that goes as w^p too high by
    exp(p(p+1)b^2/4), so chi'' of a screened spin, linear at low energy,
    by exp(b^2/2), 4.6% at b = 0.3 and 20% at 0.6, and nz = 8 keeps the
    comb at 3e-3 there. adaptive=True gives every pole the width of adaptive
    broadening (False by default). info holds results (the NRGSpectrum
    of each twist), z, A_z ({component: curve per twist}), comb (as in
    impurity_didv, warned above COMB_TOL), static ({component: the
    static susceptibility from the poles, averaged over the twists, chi_loc
    of the spin for zz}: the Kubo sum of static_susceptibility plus, at
    T > 0, the degenerate pairs, curie/T, so the isothermal
    susceptibility -d<S^z>/dB; at T = 0 the Kubo part, with a warning for
    a free moment), curie ({component: that weight C}, chi = Kubo + C/T;
    for a moment that stays free, as an underscreened spin 1, C on an even
    chain is that of the triplet of the moment and the zero mode of the
    rest of the chain, 2/3 of the doublet value of an odd chain),
    elastic
    ({component: the weight at w = 0 of the correlation function}, which
    the T = 0 curve of kind="S" does not hold), half_rules
    (_spin_half_check) and su2 (the route taken). At T > 0 the curves of
    kind="chi" broaden chi''/w below omega0 (spin_curve), so the integral
    of A(w)/w over a curve is the static susceptibility."""
    _check_kind(kind)
    _refuse_derivatives(kwargs, "spin_spectrum")
    if "operators" in kwargs:
        raise TypeError("spin_spectrum takes the operators of the spin, so "
                        "it does not take operators=")
    _refuse_tip_scattering(kwargs, "spin_spectrum")
    if Delta != 0.0:
        from .nrgpairing import gapped_spin_spectrum
        if adaptive:
            raise ValueError("adaptive=True is not built on a gapped bath")
        return gapped_spin_spectrum(es, Delta, ns=ns, n=n, nz=nz, b=b,
                                    omega0=omega0, Lambda=Lambda, mesh=mesh,
                                    T=T, kind=kind, su2=su2,
                                    delta_sub=delta_sub, **kwargs)
    if delta_sub is not None:
        raise ValueError("delta_sub is the width of the lines below the gap, "
                         "so it needs Delta")
    from .ysrtk.zaverage import twists
    es = np.asarray(es, dtype=float)
    if T > 0.0:
        kwargs.setdefault("stop_omega", T/100.0)
    zs = twists(nz)
    n = _curve_sites(n, T, Lambda, kwargs, chain_poles)
    extra = dict(adaptive=True) if adaptive else {}
    res = _over_twists(
        lambda z: chain_poles(ns=ns, n=n, z=z, Lambda=Lambda, mesh=mesh, T=T,
                              operators="spin", su2=su2, **extra, **kwargs),
        zs)
    cut_ratio = _worst_cut(r.cut_ratio for r in res)
    _warn_cut(cut_ratio, res[0].keep, "spin_spectrum", stacklevel=4)
    reached = _chain_reaches(res, T, "spin_spectrum", stacklevel=4)
    floor = FLOOR*max(r.omega_n[-1] for r in res)
    out, Az = _spin_average(es, res, [""], kind, T, b, omega0, floor,
                            adaptive, b_min)
    comb = _fixed_comb(es, Az[""], out[""], T, floor, nz, b, "spin_spectrum",
                       reached=reached)
    static, curie = _static(res, "", T)
    return es, out[""], dict(results=res, z=zs, A_z=Az[""], comb=comb,
                             static=static, curie=curie,
                             elastic=_elastic(res, ""), cut_ratio=cut_ratio,
                             reached=reached,
                             half_rules=_spin_half_check(res),
                             su2=all(r.su2 for r in res), kind=kind,
                             alpha=_alpha(b, nz, Lambda), adaptive=adaptive)


@capabilities.experimental("stm.nrg_spin")
def impurity_spin_spectrum(es, start, Gamma, T, nz=16, b=0.15, omega0=None,
                           kind="chi", su2="auto", adaptive=False,
                           b_min=B_MIN, cross=False, **kwargs):
    """The spectral function of every spin of a shell of spins of a
    fermionic cluster (fermion_impurity_shell with spins=) on a flat band,
    at the energies es (Fermi level of the metal at 0), from the poles of
    impurity_poles averaged over nz twists, as impurity_didv does for the
    tips. kind is that of spin_spectrum: "chi", chi''(w)/pi, the
    commutator (default), or "S", the correlation function. Extra
    keywords go to impurity_poles (n, Lambda, D, mesh, keep, keep0, ...);
    su2 is its route, decided once for all twists. adaptive=True gives
    every pole the width of adaptive broadening (False by default).

    Returns (es, {spin: {"zz", "pm", "mp", "total"}}, info), the curves of
    spin_spectrum for each spin, with info: results, z, A_z ({spin:
    {component: curve per twist}}), comb ({spin: the comb of its total},
    warned above COMB_TOL), static, curie and elastic ({spin: {component:
    ...}}, as in spin_spectrum), share and start_cut (as in
    impurity_didv), reached (whether the chain reaches T, as there),
    half_rules (_spin_half_check), su2 and kind.

    cross=True (False by default) also gives the cross spectra of every
    two spins a and b of the shell, as spin_correlations does for a spin
    cluster: info["cross"] holds curves ({(a, b): {component: curve}},
    with the spectra of the spins themselves as (a, a)), A_z, static,
    curie and elastic, keyed the same way, and comb, the comb of the
    pairs; structure_factor reads info["cross"]["curves"] with the
    positions of the spins, positions={name: x}. half_rules then covers
    the pairs too. Not with adaptive."""
    _check_kind(kind)
    return _impurity_pseudospin_spectrum(
        es, start, Gamma, T, nz, b, omega0, kind, su2, adaptive, b_min,
        kwargs, SPIN, "impurity_spin_spectrum", cross=cross)


@capabilities.experimental("stm.nrg_charge")
def impurity_charge_spectrum(es, start, Gamma, T, nz=16, b=0.15, omega0=None,
                             kind="chi", su2="auto", adaptive=False,
                             b_min=B_MIN, **kwargs):
    """The spectral function of every charge pseudospin of a shell of a
    fermionic cluster (fermion_impurity_shell with charges=) on a flat
    band, at the energies es, as impurity_spin_spectrum gives those of
    its spins. The pseudospin of a set of orbitals is eta^z =
    sum_i (n_i - 1)/2 and eta^+ = sum_i c^dag_{i up} c^dag_{i dn}, the
    pair operator, both spin scalars that keep the fermion parity, so
    their spectra are those of the commutator (kind="chi", chi''(w)/pi)
    or the correlation functions (kind="S"), as for a spin.

    Returns (es, {name: {"zz", "pm", "mp", "total"}}, info), with the
    components of a spin: zz the spectrum of (eta^z, eta^z), a quarter of
    that of the charge n, pm that of (eta^-, eta^+), a pair added by
    eta^+ at w > 0 and removed by eta^- at w < 0, mp that of
    (eta^+, eta^-), and
    total = zz + (pm + mp)/2. info is that of impurity_spin_spectrum;
    info["static"]["zz"] is the charge susceptibility d<n>/dmu over 4,
    and info["static"]["pm"] the pair susceptibility. On a band symmetric
    about the Fermi level the particle-hole map of the down spin,
    c_dn -> c_dn^dag with the sign (-1)^n on the Wilson sites, takes
    eta^z to S^z and eta^+ to S^+ (up to a sign), and the Anderson level
    eps_d n + U n_up n_dn to the symmetric level at -U, (U/2) n -
    U n_up n_dn, in a local field (2 eps_d + U) S^z on the level. So the pseudospin of
    a level at U < 0 has the spin spectra of a level at -U > 0, and its
    distance from the symmetric point is a field on that spin. The route
    on spin multiplets serves eta^z and eta^+ as spin scalars, operators
    of rank 0 (nrgsu2.multiplets)."""
    _check_kind(kind)
    return _impurity_pseudospin_spectrum(
        es, start, Gamma, T, nz, b, omega0, kind, su2, adaptive, b_min,
        kwargs, ETA, "impurity_charge_spectrum")


_KIND_OF = {SPIN: "spins", ETA: "charges", TAU: "orbitals"} # the keyword
# of fermion_impurity_shell that gives each pseudospin
_WHERE_TO = ("a shell of tips goes to impurity_didv, of spins to "
             "impurity_spin_spectrum, of charges to "
             "impurity_charge_spectrum, of orbitals to "
             "impurity_orbital_spectrum")


@capabilities.experimental("stm.nrg_orbital")
def impurity_orbital_spectrum(es, start, Gamma, T, nz=16, b=0.15,
                              omega0=None, kind="chi", su2="auto",
                              adaptive=False, b_min=B_MIN, **kwargs):
    """The spectral function of every orbital pseudospin of a shell of a
    fermionic cluster (fermion_impurity_shell with orbitals=) on a flat
    band, at the energies es, as impurity_spin_spectrum gives those of
    its spins. The pseudospin of two orbitals a and b is
    tau^z = (n_a - n_b)/2 and tau^+ = sum_s c^dag_{a s} c_{b s}, which
    moves an electron from b to a with its spin; both keep the charge and
    the total spin, so their spectra are those of the commutator
    (kind="chi") or the correlation functions (kind="S"), as for a spin.

    Returns (es, {name: {"zz", "pm", "mp", "total"}}, info), with the
    components of a spin (zz of tau^z, pm of tau^+, mp of tau^-) and the
    info of impurity_spin_spectrum; info["static"][name]["zz"] is the
    orbital susceptibility, the response of tau^z to a splitting
    -delta tau^z of the two orbitals. With two degenerate orbitals, each on
    its own bath of the same coupling, and an interaction of the total
    charge only, the cluster and its metal have the SU(4) symmetry, and
    tau has the spectra of the total spin of the two orbitals, pole for
    pole, on the pair step (the default for two baths, which treats the
    two chains alike; step="interleaved" gives the second chain another
    mesh and breaks the symmetry). tau^+ keeps the labels, so its mean <c^dag_a c_b> need not be
    zero, and the Curie weight of pm subtracts its square. The route on
    spin multiplets serves tau as a spin scalar (rank 0)."""
    _check_kind(kind)
    return _impurity_pseudospin_spectrum(
        es, start, Gamma, T, nz, b, omega0, kind, su2, adaptive, b_min,
        kwargs, TAU, "impurity_orbital_spectrum")


def _impurity_pseudospin_spectrum(es, start, Gamma, T, nz, b, omega0, kind,
                                  su2, adaptive, b_min, kwargs, sfx, where,
                                  cross=False):
    """The body of impurity_spin_spectrum (sfx = SPIN),
    impurity_charge_spectrum (sfx = ETA) and impurity_orbital_spectrum
    (sfx = TAU): the curves of every pseudospin of the shell with those
    components, and with cross (spins only) the cross spectra of every
    two of them."""
    certify = kwargs.pop("_certify", True)
    _refuse_derivatives(kwargs, where)
    from .ysrtk.zaverage import twists
    es = np.asarray(es, dtype=float)
    if T < 0.0:
        raise ValueError("T must be >= 0, got %r" % (T,))
    spins = spin_names(start.ops, sfx)
    if not spins or any(not _even(start.shift[name]) for name in start.ops):
        raise ValueError("%s needs a shell of %s (fermion_impurity_shell "
                         "with %s=); %s" % (where, _KIND_OF[sfx],
                                            _KIND_OF[sfx], _WHERE_TO))
    zs = twists(nz)
    if "pairs" in kwargs:
        raise TypeError("%s: %s" % (where, "the cross spectra are cross=True, "
                                    "not pairs=" if sfx == SPIN else
                                    "cross spectra are offered for spins "
                                    "only (impurity_spin_spectrum with "
                                    "cross=True)"))
    if cross and adaptive:
        raise ValueError("%s: cross=True is offered with the fixed kernel, "
                         "not with adaptive=True" % where)
    pkw = dict(kwargs, adaptive=True) if adaptive else kwargs
    if cross:
        pkw = dict(pkw, pairs=spin_pairs(spins, sfx))
    conv, why = _su2_route(start, su2, pkw)
    if why is not None:
        _warn_su2(why, where, stacklevel=5) # one frame below the call
    route = False if conv is None else conv
    with warnings.catch_warnings(): # the cut of shell 0 warns once, below
        warnings.filterwarnings("ignore", message="the start shell is cut")
        res = _over_twists(lambda z: impurity_poles(
            start, Gamma, z=z, T=T, su2=route, **pkw), zs)
    cut_ratio = _worst_cut(r.cut_ratio for r in res)
    cut = res[0].start_cut
    _warn_start_cut(cut, res[0].keep, res[0].keep0, START_CUT_TOL)
    _warn_cut(cut_ratio, res[0].keep, where, stacklevel=5)
    reached = _chain_reaches(res, T, where, stacklevel=5)
    floor = FLOOR*max(r.omega_n[-1] for r in res)
    out, Az = _spin_average(es, res, spins, kind, T, b, omega0, floor,
                            adaptive, b_min, sfx)
    comb = None
    if certify:
        comb = _fixed_comb(es, {p.rstrip("_"): Az[p]["total"] for p in spins},
                           {p.rstrip("_"): out[p]["total"] for p in spins},
                           T, floor, nz, b, where, reached=reached)
    shares = [r.share for r in res if r.share is not None]
    share = float(min(shares)) if shares else None
    if share is not None and share < SHARE_TOL:
        warnings.warn("%s: the window of the start shell holds %.3g of the "
                      "sum rule of the %s; check the curve against a larger "
                      "window (more stored states, dn)"
                      % (where, share, _KIND_OF[sfx]),
                      RuntimeWarning, stacklevel=4)
    stat = {p.rstrip("_"): _static(res, p, T, sfx, stacklevel=5)
            for p in spins}
    info = dict(
        results=res, z=zs, A_z={p.rstrip("_"): Az[p] for p in spins},
        comb=comb, static={k: v[0] for k, v in stat.items()},
        curie={k: v[1] for k, v in stat.items()},
        elastic={p.rstrip("_"): _elastic(res, p, sfx) for p in spins},
        share=share, start_cut=cut, half_rules=_spin_half_check(res),
        su2=conv is not None, kind=kind, adaptive=adaptive,
        reached=reached)
    if cross:
        labels = [p.rstrip("_") for p in spins]
        c2, A2, s2, cu2, e2 = _pair_spectra(es, res, spins, labels, kind, T,
                                            b, omega0, floor, b_min, sfx)
        diag = {(a, a): p for a, p in zip(labels, spins)}
        info["cross"] = dict( # tuple keys: no dict(..., **c2)
            curves={**{k: out[p] for k, p in diag.items()}, **c2},
            A_z={**{k: Az[p] for k, p in diag.items()}, **A2},
            static={**{k: info["static"][k[0]] for k in diag}, **s2},
            curie={**{k: info["curie"][k[0]] for k in diag}, **cu2},
            elastic={**{k: info["elastic"][k[0]] for k in diag}, **e2})
        info["half_rules"] = max(info["half_rules"], _cross_half_check(res))
        if certify:
            info["cross"]["comb"] = _fixed_comb(
                es, {k: v["total"] for k, v in A2.items()},
                {k: v["total"] for k, v in c2.items()}, T, floor, nz, b,
                where, reached=reached)
    return es, {p.rstrip("_"): out[p] for p in spins}, info


# ---------------------------------------------------------------------------
# A fermionic many-body cluster as the impurity
# (docs/new_methods/impurity_cluster_nrg/README.md)
# ---------------------------------------------------------------------------

SNAP = 1e-9 # the window cut moves up past levels within SNAP of it
FLIP_SPECTRUM_TOL = 1e-8 # fermion_impurity_shell averages the spectra of
# 2Sz and -2Sz only when they agree to this, relative to the spread of the
# energies: a cluster with a field (H(B) = H(0) + B Sz) has the
# eigenvectors of B = 0, and the average gave the B = 0 shell exactly


FLIP_BATH_TOL = 1e-8 # and only when the moments of the bath orbitals agree
# with those of the flipped ones to this (_flip_defect): with a staggered
# field the spectra of 2Sz and -2Sz are equal, by a spin flip that also
# exchanges two orbitals, while the bath orbital is not symmetric
FLIP_MOMENTS = 12 # polynomials of the energy in those moments
FLIP_MIX = (1.0, 0.7548776662466927, 0.5698402909980532,
            0.4301597090019468) # the weights of the bath orbitals (and of a
# tip) in their combination, with no simple ratio


def _flip_defect(E, baths):
    """How far the spin flip is from a symmetry of the shell with its bath
    orbitals, 0 when it is one. E = {(Q, 2Sz): energies}, baths the
    annihilators {s: blocks} of the last site of each bath (_baths).

    The flip average is right when some P maps (Q, 2Sz) to (Q, -2Sz),
    keeps H and takes f_{a,s} to z f_{a,-s} with one phase z for all
    baths a: every later site then has the symmetry too. A phase per bath
    is not enough, since the baths can be recombined (sharedbath) or
    paired. Equal spectra of 2Sz and -2Sz alone do not give it. A P with
    a particle-hole transformation maps Q to -Q, so it does not count.

    What is compared, for f_a of each bath and for their combination
    X_s = sum_a c_a f_{a,s}, is sum_ij p_k(e_i) |M_ij|^2 p_l(e_j) of every
    block M of the operator with that of the flipped one, for
    FLIP_MOMENTS polynomials p_k of the energy. It does not depend on the
    phase z, nor on the basis inside a degenerate level, and it is smooth
    in the energies, so nearly degenerate levels need no grouping. For
    the combination the products X^dag_s X_s, X_s X_{-s} and
    X^dag_s X_{-s} are compared too, which hold the interference that
    |M|^2 of one operator does not see. The result is the largest
    difference over the largest weight of a block; inf when a label has
    no partner of its size. The cost is a few matrix products per
    label."""
    for (q, s2), e in E.items():
        if len(E.get((q, -s2), ())) != len(e):
            return np.inf
    lo = min(float(np.min(e)) for e in E.values() if len(e))
    hi = max(float(np.max(e)) for e in E.values() if len(e))
    G = {lab: np.polynomial.chebyshev.chebvander(
        2.0*(np.asarray(e) - lo)/(hi - lo) - 1.0 if hi > lo
        else np.zeros(len(e)), FLIP_MOMENTS - 1) for lab, e in E.items()}

    def table(blocks):
        return {(a, b): G[a].T @ (M*M.conj()).real @ G[b]
                for (a, b), M in blocks.items()}

    def defect(up, dn):
        """The tables of an operator against those of its flip."""
        up, dn = table(up), table(dn)
        dn = {((a[0], -a[1]), (b[0], -b[1])): x for (a, b), x in dn.items()}
        top = max([float(x[0, 0]) for d in (up, dn) for x in d.values()],
                  default=0.0)
        if top == 0.0:
            return 0.0
        zero = np.zeros((FLIP_MOMENTS, FLIP_MOMENTS))
        return max(float(np.max(np.abs(up.get(k, zero) - dn.get(k, zero))))
                   for k in set(up) | set(dn))/top

    def times(A, B):
        """A B; a label is reached from one label only."""
        rows = {a: (b, M) for (a, b), M in B.items()}
        return {(a, rows[c][0]): M @ rows[c][1]
                for (a, c), M in A.items() if c in rows}

    def dagger(A):
        return {(b, a): M.conj().T for (a, b), M in A.items()}

    worst, X = 0.0, {1: {}, -1: {}}
    for c, F in zip(FLIP_MIX, baths):
        worst = max(worst, defect(F[1], F[-1]))
        if worst > FLIP_BATH_TOL:
            return worst
        top = max([float(np.max(np.abs(M))) for s in (1, -1)
                   for M in F[s].values() if M.size], default=0.0)
        if top == 0.0:
            continue
        for s in (1, -1):
            for key, M in F[s].items():
                M = (c/top)*M
                X[s][key] = X[s][key] + M if key in X[s] else M
    if len(baths) > 1:
        worst = max(worst, defect(X[1], X[-1]))
    for f in (lambda s: times(dagger(X[s]), X[s]),
              lambda s: times(X[s], X[-s]),
              lambda s: times(dagger(X[s]), X[-s])):
        if worst > FLIP_BATH_TOL:
            break
        worst = max(worst, defect(f(1), f(-1)))
    return worst


def _flip_gap(E):
    """The largest difference between the spectra of (Ne, 2Sz) and
    (Ne, -2Sz), on their common length, over the spread of all energies."""
    allE = np.concatenate([np.asarray(e, dtype=float) for e in E.values()])
    spread = float(np.max(allE) - np.min(allE)) if allE.size else 0.0
    gap = 0.0
    for (ne, s2), e in E.items():
        p = E.get((ne, -s2))
        if s2 > 0 and p is not None:
            m = min(len(e), len(p))
            if m:
                gap = max(gap, float(np.max(np.abs(e[:m] - p[:m]))))
    return gap/spread if spread > 0.0 else 0.0


def _as_blocks(blocks):
    return {(tuple(int(x) for x in lo), tuple(int(x) for x in up)):
            np.asarray(M, dtype=float) for (lo, up), M in blocks.items()}


def _other_spin(blocks, Sp, s):
    """The blocks of the annihilator of the spin -s, from those of the spin s
    and the total S^+ (Sp of fermion_impurity_shell): c_dn = [c_up, S^+] and
    c_up = [c_dn, S^-], for any sum of orbitals and also in a field."""
    raising = {} # {in: (out, matrix)} of S^+ or S^-
    for (lo, up), M in Sp.items():
        lo, up = (tuple(int(x) for x in lab) for lab in (lo, up))
        M = np.asarray(M, dtype=float)
        raising[lo if s == 1 else up] = (up, M) if s == 1 else (lo, M.T)
    lowered = {up: (lo, M) for (lo, up), M in blocks.items()}
    out = {}
    def add(lo, up, M):
        out[(lo, up)] = out[(lo, up)] + M if (lo, up) in out else M
    for lab, (mid, M) in raising.items():
        if mid in lowered: # c S
            add(lowered[mid][0], lab, lowered[mid][1] @ M)
    for lab, (mid, M) in lowered.items():
        if mid in raising: # -S c
            add(raising[mid][0], lab, -raising[mid][1] @ M)
    return out


class ClusterEnergies(dict):
    """The energies of a cluster by (Ne, 2Sz), a dict, that also carry
    the total S^+ between its eigenstates: Sp {(lab, up): <up|S^+|lab>},
    up = (Ne, 2Sz + 2). dense_cluster_blocks returns them, and
    fermion_impurity_shell reads Sp off them when it is not given, so
    that the shell can take the route on spin multiplets (nrgsu2).
    frame (None, or a dict) records the rotated frame of a gapped bath
    (dense_cluster_blocks with sublattice), which fermion_impurity_shell
    puts in the info of the shell for nrgpairing. down ({name + "_up":
    (blocks, down)}) holds the spin-down partner of each tip operator,
    next to the blocks it belongs to (StartShell.down)."""

    def __init__(self, E, Sp=None, frame=None, down=None):
        dict.__init__(self, E)
        self.Sp = Sp
        self.frame = frame
        self.down = {} if down is None else down


def _rotation(cu, cd, s, tol):
    """The local unitary R of the rotated frame of a gapped bath
    (nrgpairing), on the Fock space of a cluster with annihilators cu, cd
    (dense) and one sign s_i = +1 or -1 per orbital: the product over the
    orbitals of exp(s_i pi/4 (K_i - K_i^dag)), K_i = d^dag_up d^dag_dn,
    which rotates |0> and |up dn> of each orbital into their sum and
    difference and leaves |up> and |dn>. With (K - K^dag)^2 = -P, P the
    projector on |0> and |up dn>, each factor is 1 - P + P cos(theta) +
    (K - K^dag) sin(theta) exactly. The factors are even, so they commute
    and the Jordan-Wigner strings do not change. R maps the operators of
    the frame, c_up = (d_up - s d^dag_dn)/sqrt2 and c_dn = (d_dn +
    s d^dag_up)/sqrt2, to the given matrices, R^T c R = d, which is
    checked to tol. Returns R (sparse)."""
    import scipy.sparse as sps
    cu = [sps.csr_matrix(c) for c in cu]
    cd = [sps.csr_matrix(c) for c in cd]
    dim = cu[0].shape[0]
    R = sps.identity(dim, format="csr")
    one = sps.identity(dim, format="csr")
    r2 = 1.0/np.sqrt(2.0)
    for i in range(len(cu)):
        K = (cu[i].T @ cd[i].T).tocsr() # d^dag_up d^dag_dn
        P = (K.T @ K + K @ K.T).tocsr()
        X = K - K.T
        R = (R @ (one - P + r2*P + (s[i]*r2)*X)).tocsr()
    for i in range(len(cu)):
        for a, b, sg in ((cu[i], cd[i], -1.0), (cd[i], cu[i], 1.0)):
            want = r2*(a + sg*s[i]*b.T)
            diff = (R.T @ want @ R - a).tocsr()
            err = float(np.max(np.abs(diff.data), initial=0.0))
            if err > tol:
                raise RuntimeError("the rotation of the frame of a gapped "
                                   "bath does not map the operators of "
                                   "orbital %d (%.3g)" % (i, err))
    return R


@capabilities.experimental("stm.nrg_cluster")
def dense_cluster_blocks(H, cup, cdn, v=None, tips=None, tol=1e-10, v2=None,
                         v3=None, sublattice=None, spins=None, charges=None,
                         orbitals=None):
    """The input of fermion_impurity_shell from a small cluster given in
    full: H its Hamiltonian in a Fock basis (dense or sparse, real), cup
    and cdn the annihilation operators c_{i up}, c_{i dn} of its orbitals
    in the same basis. The electron number and 2S^z must be diagonal in
    that basis. v (default the last orbital) is the orbital that
    hybridizes with the metal, d_s = sum_i v_i c_{i s}, a list of
    real weights with sum v_i^2 = 1, or an orbital index. tips is
    {name: orbital index} (default {"d": v}), the tip orbitals, whose
    spin-up spectra are computed. v2 (None for one bath) is the orbital
    of a second bath, in the same forms as v: F is then the pair (F of
    v, F of v2), and the default tips are {"d": v, "d2": v2}. v3 (with
    v2) is the orbital of a third bath: F is then the triple (F, F2, F3)
    and the default tips add {"d3": v3}.

    Returns (E, F, ops): E {(Ne, 2Sz): energies, ascending}, F {s:
    {(lower, upper): <lower|d_s|upper>}} and ops {name + "_up": (1,
    blocks)}, as fermion_impurity_shell takes them. E is a
    ClusterEnergies, which also carries E.Sp, the total S^+ sum_i
    c^dag_{i up} c_{i dn} between the eigenstates; fermion_impurity_shell
    takes it from there, for the route on spin multiplets of
    impurity_poles (su2).

    sublattice (None by default, which is the code of before bit for
    bit) writes the cluster in the rotated frame of a gapped bath, Route
    A of docs/nrg_pairing_plan.md (nrgpairing.cluster_pairing_poles): one
    sign s_i = +1 or -1 per orbital, and H is rotated by the local
    unitary of _rotation, which maps |0> and |up dn> of each orbital to
    their sum and difference. In that frame c_{i up} = (d_{i up} -
    s_i d^dag_{i dn})/sqrt2 and c_{i dn} = (d_{i dn} + s_i
    d^dag_{i up})/sqrt2, and the given matrices are those of c. A hopping
    between orbitals of opposite s, an exchange, a field along z and
    (U/2)(N_i - 1)^2 keep their form; an onsite energy relative to half
    filling, a hopping within one sublattice and a density-density term
    between two orbitals become terms that change the number of c
    electrons. So the rotated H must conserve it, or this raises and
    names Route B. v must lie on one sublattice (its sign goes to the
    chain, whose first site takes the other one), with one bath only.
    F is then the annihilator of v in the frame, and ops holds for each
    tip both spins, name + "_up" and name + "_dn", and when the tip spans
    both sublattices also name + "_up~" and name + "_dn~", the tip with
    the weights s_i w_i: the physical spectrum of the tip with spin up is
    half that of name + "_up" at w plus half that of name + "_dn~" at -w
    (name + "_dn" for a tip on one sublattice), and the same with up and
    dn swapped. E.frame records the signs, the sign of v and these pairs
    ({name: {"up": (op at w, op at -w), "dn": (...)}}).

    spins ({name: orbital index or list of indices}, None by default) asks
    for the spectra of spins instead of tips: the third value returned is
    then {name: {"Sz": blocks, "S+": blocks}}, S^z and S^+ of the sum of
    the spins of those orbitals, blocks {(in, out): <out|O|in>} between
    the eigenstates, the input of fermion_impurity_shell(spins=). Not with
    tips or sublattice.

    charges ({name: orbital index or list of indices}, None by default)
    asks for the spectra of the charge pseudospins of those orbitals:
    eta^z = sum_i (n_i - 1)/2 and the pair operator
    eta^+ = sum_i c^dag_{i up} c^dag_{i dn}, which keep the fermion parity
    and the total spin. The third value then holds {name: {"etaz": blocks,
    "eta+": blocks}}, blocks {(in, out): <out|O|in>}, the input of
    fermion_impurity_shell(charges=), next to the spins of spins= (a name
    may not be in both). Not with tips or sublattice.

    orbitals ({name: (a, b)}, two orbital indices, None by default) asks
    for the orbital pseudospins of those pairs of orbitals:
    tau^z = (n_a - n_b)/2 and tau^+ = sum_s c^dag_{a s} c_{b s}, which
    keep the charge and the total spin (shift (0, 0)). The third value
    then holds {name: {"tauz": blocks, "tau+": blocks}}, next to spins=
    and charges=, the input of fermion_impurity_shell."""
    def dense(M):
        M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
        if np.max(np.abs(np.imag(M)), initial=0.0) > tol:
            raise ValueError("dense_cluster_blocks needs real matrices (a "
                             "real gauge)")
        return np.real(M).astype(float)

    even_sets = [x for x in (spins, charges, orbitals) if x is not None]
    if even_sets and (tips is not None or sublattice is not None):
        raise ValueError("dense_cluster_blocks: spins=, charges= and "
                         "orbitals= give the spectra of pseudospins, not "
                         "with tips= or sublattice=")
    names = [str(k) for x in even_sets for k in x]
    if len(set(names)) != len(names):
        raise ValueError("dense_cluster_blocks: a name is in two of spins=, "
                         "charges= and orbitals=: %r" % (sorted(
                             k for k in set(names) if names.count(k) > 1),))
    H = dense(H)
    cu = [dense(c) for c in cup]
    cd = [dense(c) for c in cdn]
    no = len(cu)
    if len(cd) != no or no == 0:
        raise ValueError("cup and cdn need one matrix per orbital")
    nu = sum(c.T @ c for c in cu)
    nd = sum(c.T @ c for c in cd)
    for M in (nu, nd):
        if np.max(np.abs(M - np.diag(np.diag(M)))) > tol:
            raise ValueError("the electron number and S^z must be diagonal "
                             "in the basis of H")
    Ne = np.rint(np.diag(nu) + np.diag(nd)).astype(int)
    s2 = np.rint(np.diag(nu) - np.diag(nd)).astype(int)
    if sublattice is not None:
        if v2 is not None or v3 is not None:
            raise ValueError("sublattice= (the rotated frame of a gapped "
                             "bath) takes one bath, not v2 or v3")
        sg = np.asarray(sublattice, dtype=float)
        if sg.shape != (no,) or np.any(np.abs(sg) != 1.0):
            raise ValueError("sublattice needs one sign, +1 or -1, per "
                             "orbital, got %r" % (sublattice,))
        R = _rotation(cu, cd, sg, tol)
        HR = R.T @ H # R^T H, then (R^T (R^T H)^T)^T = R^T H R
        H = np.asarray((R.T @ np.ascontiguousarray(HR.T)).T)
        leak = float(np.max(np.abs(H[Ne[:, None] != Ne[None, :]]),
                            initial=0.0))
        if leak > tol*max(1.0, np.max(np.abs(H))):
            raise ValueError(
                "the cluster does not keep the charge of the rotated frame "
                "with sublattice=%r: in that frame H changes the electron "
                "number by %.3g. Route A of docs/nrg_pairing_plan.md needs a "
                "bipartite, particle-hole symmetric cluster (no onsite "
                "energy away from -U/2, no hopping within one sublattice, no "
                "density-density term between two orbitals); this cluster "
                "needs Route B, which keeps the fermion parity only and is "
                "not built yet" % (sg.astype(int).tolist(), leak))
    labs = sorted(set(zip(Ne.tolist(), s2.tolist())))
    idx = {lab: np.where((Ne == lab[0]) & (s2 == lab[1]))[0] for lab in labs}
    E, V = {}, {}
    for lab, ix in idx.items():
        sub = H[np.ix_(ix, ix)]
        off = np.abs(H[ix][:, np.setdiff1d(np.arange(len(Ne)), ix)])
        if off.size and np.max(off) > tol*max(1.0, np.max(np.abs(H))):
            raise ValueError("H does not conserve the electron number and "
                             "S^z")
        E[lab], V[lab] = np.linalg.eigh(sub)

    def weights(u):
        if np.ndim(u) == 0:
            if u != int(u) or not 0 <= u < no:
                raise ValueError("an orbital index must be one of 0..%d, "
                                 "got %r" % (no - 1, u))
            w = np.zeros(no)
            w[int(u)] = 1.0
            return w
        w = np.asarray(u, dtype=float)
        if w.shape != (no,):
            raise ValueError("a combination needs one weight per orbital")
        return w

    def blocks(w, s):
        A = sum(wi*(cu[i] if s == 1 else cd[i]) for i, wi in enumerate(w)
                if wi != 0.0)
        out = {}
        for up in labs:
            lo = (up[0] - 1, up[1] - s)
            if lo not in idx:
                continue
            M = V[lo].T @ A[np.ix_(idx[lo], idx[up])] @ V[up]
            if np.any(M):
                out[(lo, up)] = M
        return out

    if v3 is not None and v2 is None:
        raise ValueError("v3, the orbital of a third bath, needs v2")
    vd = weights(no - 1 if v is None else v)
    F = {s: blocks(vd, s) for s in (1, -1)}
    if v2 is not None:
        vd2 = weights(v2)
        F2 = {s: blocks(vd2, s) for s in (1, -1)}
    if v3 is not None:
        vd3 = weights(v3)
        F3 = {s: blocks(vd3, s) for s in (1, -1)}
    frame, down = None, {}
    if sublattice is not None:
        on = set(sg[vd != 0.0].tolist())
        if len(on) != 1:
            raise ValueError("the hybridizing orbital v must lie on one "
                             "sublattice, got the signs %r on it"
                             % (sorted(on),))
        ops, pairs = {}, {}
        named = {"d": vd} if tips is None else {
            str(k): weights(u) for k, u in tips.items()}
        for name, w in named.items():
            ws, norm = w*sg, float(w @ w)
            ops[name + "_up"] = (1, blocks(w, 1), norm)
            ops[name + "_dn"] = (-1, blocks(w, -1), norm)
            if np.array_equal(ws, w) or np.array_equal(ws, -w):
                pairs[name] = {"up": (name + "_up", name + "_dn"),
                               "dn": (name + "_dn", name + "_up")}
                continue
            ops[name + "_up~"] = (1, blocks(ws, 1), norm)
            ops[name + "_dn~"] = (-1, blocks(ws, -1), norm)
            pairs[name] = {"up": (name + "_up", name + "_dn~"),
                           "dn": (name + "_dn", name + "_up~")}
        frame = dict(sublattice=[int(x) for x in sg], v_sign=int(on.pop()),
                     tips=pairs)
    elif tips is None:
        ops = {"d_up": (1, F[1], float(vd @ vd))}
        if v2 is not None:
            ops["d2_up"] = (1, F2[1], float(vd2 @ vd2))
        if v3 is not None:
            ops["d3_up"] = (1, F3[1], float(vd3 @ vd3))
        down = {name: (ops[name][1], Fx[-1]) for name, Fx in zip(
            ops, (F,) if v2 is None else (F, F2) if v3 is None
            else (F, F2, F3))}
    else:
        ops = {}
        for name, u in tips.items():
            w = weights(u)
            ops[str(name) + "_up"] = (1, blocks(w, 1), float(w @ w))
            down[str(name) + "_up"] = (ops[str(name) + "_up"][1],
                                       blocks(w, -1))
    # the total S^+ between the eigenstates, block by block: the columns
    # of a block only, not the matrix of the whole Fock space
    Sp = {}
    for lab in labs:
        up = (lab[0], lab[1] + 2)
        if up not in idx:
            continue
        iu, il = idx[up], idx[lab]
        M = sum(cu[i][:, iu].T @ cd[i][:, il] for i in range(no))
        M = V[up].T @ M @ V[lab]
        if np.any(M):
            Sp[(lab, up)] = M
    Fs = F if v2 is None else (F, F2) if v3 is None else (F, F2, F3)

    def orbital_list(name, orb, what):
        orb = [orb] if np.ndim(orb) == 0 else list(orb)
        for i in orb:
            weights(i) # the check of an index
        orb = sorted(set(int(i) for i in orb))
        if not orb:
            raise ValueError("%s %r names no orbital" % (what, name))
        return orb

    def even_blocks(z, plus, shift, comps):
        """{comps[0]: blocks of z, comps[1]: blocks of plus} between the
        eigenstates, plus changing (Ne, 2Sz) by shift."""
        blocks = {comps[0]: {}, comps[1]: {}}
        for lab in labs:
            il = idx[lab]
            M = V[lab].T @ z[np.ix_(il, il)] @ V[lab]
            if np.any(M):
                blocks[comps[0]][(lab, lab)] = M
            up = (lab[0] + shift[0], lab[1] + shift[1])
            if up in idx:
                M = V[up].T @ plus[np.ix_(idx[up], il)] @ V[lab]
                if np.any(M):
                    blocks[comps[1]][(lab, up)] = M
        return blocks

    if even_sets:
        ops = {}
        for name, orb in (spins or {}).items():
            orb = orbital_list(name, orb, "spin")
            sz = 0.5*sum(cu[i].T @ cu[i] - cd[i].T @ cd[i] for i in orb)
            sp = sum(cu[i].T @ cd[i] for i in orb)
            ops[str(name)] = even_blocks(sz, sp, (0, 2), SPIN)
        for name, orb in (charges or {}).items():
            orb = orbital_list(name, orb, "charge")
            one = np.eye(len(Ne))
            ez = 0.5*sum(cu[i].T @ cu[i] + cd[i].T @ cd[i] - one for i in orb)
            ep = sum(cu[i].T @ cd[i].T for i in orb)
            ops[str(name)] = even_blocks(ez, ep, (2, 0), ETA)
        for name, ab in (orbitals or {}).items():
            if np.ndim(ab) != 1 or len(ab) != 2:
                raise ValueError("orbitals=%r: a pair (a, b) of orbitals, got "
                                 "%r" % (name, ab))
            for i in ab:
                weights(i) # the check of an index
            a, b = int(ab[0]), int(ab[1])
            if a == b:
                raise ValueError("orbitals=%r: two different orbitals, got "
                                 "%r" % (name, ab))
            tz = 0.5*(cu[a].T @ cu[a] + cd[a].T @ cd[a]
                      - cu[b].T @ cu[b] - cd[b].T @ cd[b])
            tp = cu[a].T @ cu[b] + cd[a].T @ cd[b]
            ops[str(name)] = even_blocks(tz, tp, (0, 0), TAU)
    return ClusterEnergies(E, Sp, frame=frame, down=down), Fs, ops


def _orbital_sum(orb, v, name="v"):
    """The F of d = sum v a from F by orbital (orb) and the weights v,
    and sum v^2."""
    missing = [k for k in v if k not in orb]
    if missing:
        raise ValueError("%s names orbitals that F does not hold: %r"
                         % (name, missing))
    w = {k: float(x) for k, x in v.items() if float(x) != 0.0}
    if not w:
        raise ValueError("the coupling vector %s is zero" % name)
    Fd = {}
    for s in (1, -1):
        acc = {}
        for k, x in w.items():
            for key, M in orb[k][s].items():
                acc[key] = acc[key] + x*M if key in acc else x*M
        Fd[s] = acc
    return Fd, sum(x*x for x in w.values())


def _combine_orbitals(F, v, tips, ops, v2=None, v3=None):
    """F by orbital and the coupling vector v to the F of d = sum v a and
    the tip operators (fermion_impurity_shell); with v2, also the F of
    the orbital of the second bath, returned as the pair (F, F2), and with
    v3 that of a third bath, the triple (F, F2, F3)."""
    orb = {k: {s: _as_blocks(F[k][s]) for s in (1, -1)} for k in F}
    Fd, norm = _orbital_sum(orb, v)
    if v2 is not None:
        Fd2, norm2 = _orbital_sum(orb, v2, "v2")
    if v3 is not None:
        Fd3, norm3 = _orbital_sum(orb, v3, "v3")
    ops = {} if ops is None else dict(ops)
    if tips is None:
        ops.setdefault("d_up", (1, Fd[1], norm))
        if v2 is not None:
            ops.setdefault("d2_up", (1, Fd2[1], norm2))
        if v3 is not None:
            ops.setdefault("d3_up", (1, Fd3[1], norm3))
    else:
        for k in tips:
            if k not in orb:
                raise ValueError("tip %r is not an orbital of F" % (k,))
            ops["%s_up" % (k,)] = (1, orb[k][1], 1.0)
    if v2 is None:
        return Fd, ops
    return ((Fd, Fd2) if v3 is None else (Fd, Fd2, Fd3)), ops


@capabilities.experimental("stm.nrg_cluster")
def fermion_impurity_shell(E, F, ops=None, mu=0.0, window=None, qref=0,
                           ceiling=None, floor=None, omega=1.0, snap=SNAP,
                           flip=True, info=None, v=None, tips=None, v2=None,
                           Sp=None, v3=None, parity=False, spins=None,
                           charges=None, orbitals=None):
    """The StartShell of a fermionic cluster alone, the impurity of the
    NRG; iterate then adds the Wilson site 0 with the hopping tD of
    d_s = the hybridizing orbital (impurity_poles).

    E: {(Ne, 2Sz): energies, ascending}, the eigenstates of the cluster
    by electron number and 2S^z. F: {s: {(lower, upper): M}}, s = +1 (up)
    and -1 (dn), M = <lower|d_s|upper> between the eigenstates, lower =
    (Ne-1, 2Sz-s), upper = (Ne, 2Sz), real. ops: {name: (s, blocks)} or
    (s, blocks, norm), blocks as F[s], the annihilation matrices of a tip
    orbital a, whose spectrum is that of a^dag_s; norm is {a, a^dag}
    (1 for an orbital, sum v^2 for a combination, None when it is not a
    multiple of the identity, which drops the sum rule). None: {"d_up":
    (1, F[1], 1.0)}.

    v, the coupling vector, for F given by orbital: F = {key: {s:
    blocks}}, one entry per orbital of the cluster, and v = {key:
    weight}; the orbital that hybridizes is then d = sum_key v[key] a_key
    (real weights in the real gauge of the cluster; tD multiplies d as it
    is, so sum v^2 = 1 keeps Gamma the half width of a free level). tips
    (with v) is a list of keys of F whose spectra are computed, as
    "<key>_up"; with tips None, ops gets "d_up".

    Two baths. F as a pair (F, F2) of blocks as above, the orbital of
    each bath (dense_cluster_blocks with v2), or F by orbital with v and
    v2 = {key: weight}, the coupling vector of the second bath, give a
    shell of two channels (StartShell.F2): d couples to one Wilson chain
    and d2 to another (impurity_poles with Gamma a pair). With ops None,
    or tips None, ops gets "d_up" and "d2_up".

    Three baths. F as a triple (F, F2, F3) (dense_cluster_blocks with v2
    and v3), or F by orbital with v, v2 and v3, give a shell of three
    channels (StartShell.F3): d3 couples to a third Wilson chain
    (impurity_poles with Gamma a triple). With ops None, or tips None,
    ops gets "d_up", "d2_up" and "d3_up".

    mu: the energies are K = E - mu Ne, the grand-canonical ones of a
    metal with its Fermi level at mu. window: keep the states with
    K <= K0 + window (K0 the lowest K), the cut moved up past levels
    within snap of it, so that a multiplet is kept whole; None keeps
    every state below the lowest ceiling and floor, and warns when there
    is one, since that cut is set by what was stored, not by the physics
    (a curve of a five-site cluster changed by half between two such cuts,
    both several times its charge gaps). ceiling: {(Ne, 2Sz):
    the first energy E that the sector does not hold, inf when complete}
    (default every sector complete). floor: {Ne: lowest energy E} of the
    electron numbers that E does not hold (Ne - dn - 1 and Ne + dn + 1 of
    a file that stores Ne - dn to Ne + dn); without it the electron
    numbers outside E cannot be checked. A window that reaches a ceiling
    or a floor would miss states: it is cut below them, with a
    RuntimeWarning that names what to store. A floor below the ground
    state of E raises. qref: even, the labels of the
    shell are (Ne - qref, 2Sz), so that (-1)^Q is the fermion parity.
    flip (default True) sets the energies of (Ne, 2Sz) and (Ne, -2Sz) to
    their mean and lets the iteration do the same on every shell. It needs
    the spin flip to be a symmetry of the cluster together with its bath
    orbitals. It is switched off with a warning when the spectra of 2Sz
    and -2Sz differ by more than FLIP_SPECTRUM_TOL, as in a magnetic
    field, and when they agree but the bath orbitals are not symmetric
    (_flip_defect), as in a staggered field. omega is the scale of the
    shell (impurity_poles sets D).

    The spectra are those of the operators in the cluster as it is given:
    a cluster built in a complex gauge has to be brought to a real one
    first, and v of a combination is then in that gauge.

    Sp: the total S^+ between the eigenstates of E, {(lab, up): <up|S^+|
    lab>} with up = (Ne, 2Sz + 2), as dense_cluster_blocks gives it on
    its E (ClusterEnergies.Sp, read from there when Sp is None). It is
    relabeled and cut as the shell, and it lets impurity_poles and
    impurity_didv take the route on spin multiplets (su2); a shell without
    it takes the abelian route.

    parity=True gives the shell of a bath with a pairing (Route B of
    docs/nrg_pairing_plan.md, iterate with delta): the blocks (Q, 2Sz) of
    one fermion parity are merged into (Q mod 2, 2Sz), the energies of a
    merged label sorted ascending and every block of F, ops and anti
    taken along. The cluster itself conserves Q, so a merged block is the
    direct sum of its parts. Sp is merged the same way, so the shell can
    take the route on multiplets (nrgsu2, labels (Q mod 2, 2S)), and
    info["charge_mod"] = 2.

    spins ({name: {"Sz": blocks, "S+": blocks}}, as dense_cluster_blocks
    gives them with spins=, blocks {(in, out): <out|O|in>} between the
    eigenstates of E) gives a shell of the spectra of spins instead of
    tips: its operators are name + "_Sz" and name + "_S+", which keep the
    fermion parity (spectral_poles takes their commutators, and
    impurity_spin_spectrum reads them), and their anticommutators, for the
    sum rule, are formed from the blocks before the window. Not with ops,
    tips, parity or a cluster in the rotated frame of nrgpairing.

    charges ({name: {"etaz": blocks, "eta+": blocks}}, as
    dense_cluster_blocks gives them with charges=) gives the spectra of
    charge pseudospins in the same way: the operators name + "_etaz",
    eta^z = (n - 1)/2, and name + "_eta+", the pair operator
    c^dag_up c^dag_dn, which raises Ne by 2 (impurity_charge_spectrum
    reads them). It goes with spins= (names apart) and has the same
    refusals. orbitals ({name: {"tauz": blocks, "tau+": blocks}}, from
    dense_cluster_blocks(orbitals=)) gives the orbital pseudospins the
    same way, name + "_tauz" and name + "_tau+"
    (impurity_orbital_spectrum). Each entry of spins=, charges= and
    orbitals= is read by its components, so the third value of
    dense_cluster_blocks with several of them goes whole to any one of
    these keywords.

    Returns a StartShell, with info: mu, window, K0, the cut, the ground
    label, nstates, nstates_all (before the window) and channels (1, 2
    or 3)."""
    if Sp is None:
        Sp = getattr(E, "Sp", None)
    frame = getattr(E, "frame", None) # dense_cluster_blocks(sublattice=)
    down = { # the spin-down partner of an operator, not of its name alone
        name: b[1] for name, b in getattr(E, "down", {}).items()
        if ops is not None and name in ops and ops[name][1] is b[0]}
    asked = flip
    even_ops = _pseudospin_entries(spins, charges, orbitals)
    if even_ops and (ops is not None or tips is not None
                     or parity or frame is not None):
        raise ValueError("fermion_impurity_shell: spins=, charges= and "
                         "orbitals= give a shell of the spectra of "
                         "pseudospins, not with ops=, tips=, parity=True or "
                         "a cluster in the rotated frame of nrgpairing")
    if qref != int(qref) or int(qref) % 2:
        raise ValueError("qref must be even, so that (-1)^Q is the fermion "
                         "parity, got %r" % (qref,))
    qref = int(qref)
    E = {(int(k[0]), int(k[1])): np.asarray(e, dtype=float).ravel()
         for k, e in E.items()}
    for lab, e in E.items():
        if np.any(np.diff(e) < 0.0):
            raise ValueError("the energies of %r are not ascending" % (lab,))
    E = {lab: e for lab, e in E.items() if len(e)}
    if not E:
        raise ValueError("fermion_impurity_shell needs at least one state")
    F2 = F3 = None
    if v3 is not None and v2 is None:
        raise ValueError("v3, the coupling vector of a third bath, needs v2")
    if v is None:
        if tips is not None:
            raise ValueError("tips needs F by orbital and a coupling vector v")
        if v2 is not None or v3 is not None:
            raise ValueError("v2 and v3 need F by orbital and a coupling "
                             "vector v; blocks of several baths come as the "
                             "pair (F, F2) or the triple (F, F2, F3)")
        if isinstance(F, (tuple, list)):
            if len(F) not in (2, 3):
                raise ValueError("F of several baths is the pair (F, F2) or "
                                 "the triple (F, F2, F3), got %d entries"
                                 % len(F))
            Fs = [{s: _as_blocks(f[s]) for s in (1, -1)} for f in F]
            F, F2 = Fs[0], Fs[1]
            F3 = Fs[2] if len(Fs) == 3 else None
        else:
            F = {s: _as_blocks(F[s]) for s in (1, -1)}
        if ops is None:
            ops = {"d_up": (1, F[1], 1.0)}
            if F2 is not None:
                ops["d2_up"] = (1, F2[1], 1.0)
            if F3 is not None:
                ops["d3_up"] = (1, F3[1], 1.0)
            down = {name: Fx[-1] for name, Fx in zip(ops, (F, F2, F3))}
    else:
        given, orb = set(() if ops is None else ops), F
        F, ops = _combine_orbitals(F, v, tips, ops, v2=v2, v3=v3)
        if tips is None:
            down.update({name: Fx[-1] for name, Fx in zip(
                ("d_up", "d2_up", "d3_up"), (F,) if v2 is None else F)
                if name not in given})
        else:
            down.update({"%s_up" % (k,): orb[k][-1] for k in tips})
        if v3 is not None:
            F, F2, F3 = F
        elif v2 is not None:
            F, F2 = F
    if ops is not None and Sp is not None and frame is None and not any(
            np.isfinite(c) for c in (ceiling or {}).values()):
        for name, spec in ops.items(): # a tip given by hand
            if name not in down and int(spec[0]) in (1, -1):
                down[name] = _other_spin(_as_blocks(spec[1]), Sp,
                                         int(spec[0]))
    ceiling = {} if ceiling is None else {
        (int(k[0]), int(k[1])): float(c) for k, c in ceiling.items()}
    floor = {} if floor is None else {int(k): float(x)
                                      for k, x in floor.items()}
    if flip:
        gap = _flip_gap(E)
        if gap > FLIP_SPECTRUM_TOL:
            warnings.warn("fermion_impurity_shell: the spectra of 2Sz and "
                          "-2Sz differ by %.3g of the spread of the energies "
                          "(a magnetic field?), which the flip average would "
                          "erase; it is switched off (flip=False)" % gap,
                          RuntimeWarning, stacklevel=2)
            flip = False
    raw = E
    if flip:
        E = {lab: e.copy() for lab, e in E.items()}
        for (ne, s2), e in list(E.items()):
            p = (ne, -s2)
            if s2 > 0 and p in E:
                m = min(len(e), len(E[p]))
                avg = 0.5*(e[:m] + E[p][:m])
                E[(ne, s2)][:m] = avg
                E[p][:m] = avg
    K = {lab: e - mu*lab[0] for lab, e in E.items()}
    K0 = min(float(k[0]) for k in K.values())
    ground = min(K, key=lambda lab: K[lab][0])
    roof = min([c - mu*lab[0] for lab, c in ceiling.items()
                if np.isfinite(c)], default=np.inf)
    for ne, x in floor.items():
        if ne in {lab[0] for lab in E}:
            raise ValueError("floor names Ne=%d, which E holds" % ne)
    low = min([x - mu*ne for ne, x in floor.items()], default=np.inf)
    if low <= K0:
        raise ValueError("the electron number %d, outside E, holds a state "
                         "below the ground state of E at this mu"
                         % min(floor, key=lambda ne: floor[ne] - mu*ne))
    top = min(roof, low)
    if roof <= low:
        why = ("a sector holds no states from %.6g above the ground "
               "state on: store more states" % (roof - K0))
    else:
        why = ("an electron number outside E has a state %.6g above "
               "the ground state: store more electron numbers (dn)"
               % (low - K0))
    if window is None:
        cut = top - 2*snap if np.isfinite(top) else np.inf
        if np.isfinite(top):
            # the cut is set by what was stored, not by the physics: a
            # curve can depend on it well below the cut
            warnings.warn("fermion_impurity_shell: the default window is "
                          "cut at %.6g above the ground state by the states "
                          "E holds (%s); check the curve against a cut set "
                          "by more stored states, or pass window="
                          % (cut - K0, why), RuntimeWarning, stacklevel=2)
    else:
        if window < 0.0:
            raise ValueError("window must be >= 0, got %r" % (window,))
        cut = K0 + float(window)
        allK = np.sort(np.concatenate(list(K.values())))
        above = allK[allK > cut]
        while len(above) and above[0] - cut <= snap:
            cut = above[0]
            above = above[1:]
        if cut + snap >= top:
            reach = cut - K0
            cut = top - 2*snap
            warnings.warn("fermion_impurity_shell: the window %.6g reaches "
                          "past the states E holds (%s); it is cut at %.6g"
                          % (reach, why, cut - K0), RuntimeWarning,
                          stacklevel=2)
    nk = {lab: int(np.sum(k <= cut + snap)) for lab, k in K.items()}
    nk = {lab: n for lab, n in nk.items() if n > 0}

    def lab_of(lab):
        return (lab[0] - qref, lab[1])

    def cutb(blocks, s):
        out = {}
        for (lo, up), M in blocks.items():
            if lo not in nk or up not in nk:
                continue
            if lo != (up[0] - 1, up[1] - s):
                raise ValueError("block %r does not lower (Ne, 2Sz) by "
                                 "(1, %d)" % ((lo, up), s))
            if M.shape[0] < nk[lo] or M.shape[1] < nk[up]:
                raise ValueError("block %r has shape %r, the sectors hold "
                                 "%d and %d states" % ((lo, up), M.shape,
                                                      len(E[lo]), len(E[up])))
            out[(lo, up)] = M[:nk[lo], :nk[up]]
        return out

    Es = {lab_of(lab): K[lab][:n] for lab, n in nk.items()}
    Fs = {s: {(lab_of(lo), lab_of(up)): M
              for (lo, up), M in cutb(F[s], s).items()} for s in (1, -1)}
    Fs2, Fs3 = ({s: {(lab_of(lo), lab_of(up)): M
                     for (lo, up), M in cutb(Fx[s], s).items()}
                 for s in (1, -1)} if Fx is not None else None
                for Fx in (F2, F3))
    if flip:
        gap = _flip_defect(Es, [Fx for Fx in (Fs, Fs2, Fs3)
                                if Fx is not None])
        if gap > FLIP_BATH_TOL:
            warnings.warn("fermion_impurity_shell: the spin flip is not a "
                          "symmetry of the cluster with its bath orbitals "
                          "(%s), so the spectra of 2Sz and -2Sz are not "
                          "averaged (flip=False)"
                          % ("the labels 2Sz and -2Sz do not hold the same "
                             "number of states" if np.isinf(gap) else
                             "their matrix elements differ by %.3g; a "
                             "staggered field?" % gap),
                          RuntimeWarning, stacklevel=2)
            flip = False
            Es = {lab_of(lab): (raw[lab] - mu*lab[0])[:n]
                  for lab, n in nk.items()}
    broken = not flip and (asked or _flip_gap(raw) > FLIP_SPECTRUM_TOL
                           or _flip_defect(Es, [
                               Fx for Fx in (Fs, Fs2, Fs3)
                               if Fx is not None]) > FLIP_BATH_TOL)
    if even_ops:
        ops = {} # the default tip of d is not built for a shell of spins
    opsb, shift, anti, norms = {}, {}, {}, {}
    for name, spec in ops.items():
        s, blocks = int(spec[0]), _as_blocks(spec[1])
        norm = spec[2] if len(spec) > 2 else 1.0
        if s not in (1, -1):
            raise ValueError("the spin of operator %r must be +1 or -1"
                             % (name,))
        opsb[name] = {(lab_of(up), lab_of(lo)): M.T
                      for (lo, up), M in cutb(blocks, s).items()}
        shift[name] = (1, s)
        norms[name] = norm
        anti[name] = None if norm is None else {
            lab: float(norm)*np.eye(len(e)) for lab, e in Es.items()}
    if any(a is None for a in anti.values()):
        anti = None
    partner = None
    if not broken and frame is None and not even_ops:
        # a flip that also exchanges two orbitals keeps the shell and its
        # baths and not a tip on one of them (a staggered field): the tip
        # joins the baths in the same check
        baths = [Fx for Fx in (Fs, Fs2, Fs3) if Fx is not None]
        for name in ops:
            if name not in down:
                continue
            s = shift[name][1]
            tip = {s: {(lo, up): M.T for (up, lo), M in opsb[name].items()},
                   -s: {(lab_of(lo), lab_of(up)): M for (lo, up), M
                        in cutb(_as_blocks(down[name]), -s).items()}}
            if _flip_defect(Es, [tip] + baths) > FLIP_BATH_TOL:
                broken = True
                break
    if broken and frame is None and not even_ops:
        partner = {name: ({(lab_of(up), lab_of(lo)): M.T for (lo, up), M
                           in cutb(_as_blocks(down[name]),
                                   -shift[name][1]).items()},
                          (1, -shift[name][1]),
                          None if anti is None else anti[name])
                   for name in ops if name in down}
    for name, (spec, comps) in even_ops.items():
        _spin_shell_ops(name, spec, E, nk, lab_of, opsb, shift, anti, comps)
    out = {} if info is None else dict(info)
    out.update(B=0.0 if flip else None, mu=float(mu), window=window,
               ceiling_gap=float(roof - K0), floor_gap=float(low - K0),
               K0=K0, cut=float(cut), ground=lab_of(ground), qref=qref,
               nstates=int(sum(nk.values())),
               nstates_all=int(sum(len(e) for e in E.values())),
               channels=1 if F2 is None else 2 if F3 is None else 3)
    if frame is not None: # the rotated frame of a gapped bath (nrgpairing)
        out["frame"] = frame
    Sps = None
    if Sp is not None: # relabeled and cut as the shell
        Sps = {}
        for (lo, up), M in Sp.items():
            lo, up = (int(lo[0]), int(lo[1])), (int(up[0]), int(up[1]))
            if up != (lo[0], lo[1] + 2):
                raise ValueError("Sp block %r does not raise 2Sz by 2"
                                 % ((lo, up),))
            lo, up = lab_of(lo), lab_of(up)
            if lo in Es and up in Es:
                M = np.asarray(M, dtype=float)
                Sps[(lo, up)] = np.array(M[:len(Es[up]), :len(Es[lo])])
    if parity: # Route B: the blocks of one parity merged
        if frame is not None:
            raise ValueError("a cluster in the rotated frame of Route A "
                             "keeps its charge; parity=True is Route B, on "
                             "the cluster as it is")
        Em, where = _parity_merge(Es)
        Fs, Fs2, Fs3 = ({s: _merge_blocks(Fx[s], where, Em) for s in (1, -1)}
                        if Fx is not None else None for Fx in (Fs, Fs2, Fs3))
        opsb = {name: _merge_blocks(b, where, Em) for name, b in opsb.items()}
        if anti is not None:
            anti = {name: {lab: float(norms[name])*np.eye(len(e))
                           for lab, e in Em.items()} for name in anti}
        if partner is not None:
            partner = {name: (_merge_blocks(b, where, Em), dq,
                              None if anti is None else anti[name])
                       for name, (b, dq, _) in partner.items()}
        if Sps is not None: # {(lo, up): <up|S^+|lo>}, merged as (up, lo)
            Sps = {(lo, up): M for (up, lo), M in _merge_blocks(
                {(up, lo): M for (lo, up), M in Sps.items()}, where,
                Em).items()}
        Es = Em
        out.update(ground=where[out["ground"]][0], charge_mod=2)
    shell = StartShell(Es, Fs, opsb, shift, anti=anti, omega=omega, info=out,
                       F2=Fs2, Sp=Sps, F3=Fs3)
    shell.down = partner
    return shell


def _pseudospin_entries(*given):
    """The pseudospins of fermion_impurity_shell(spins=, charges=,
    orbitals=), {name: (spec, comps)}: each entry is a spin, a charge or
    an orbital pseudospin by its components (SPIN, ETA or TAU, both of
    them), whichever keyword brings it, so the third value of
    dense_cluster_blocks goes in whole. A name given twice is refused,
    unless it is the same entry twice."""
    out = {}
    for d in given:
        for name, spec in (d or {}).items():
            key = str(name)
            if key in out:
                if out[key][0] is spec:
                    continue
                raise ValueError("fermion_impurity_shell: the pseudospin %r "
                                 "is given twice" % (name,))
            comps = [c for c in (SPIN, ETA, TAU) if set(spec) == set(c)]
            if not comps:
                raise ValueError("fermion_impurity_shell: the pseudospin %r "
                                 "needs the components of a spin %r, a "
                                 "charge %r or an orbital pseudospin %r, got "
                                 "%r" % (name, SPIN, ETA, TAU, sorted(spec)))
            out[key] = (spec, comps[0])
    return out


def _spin_shell_ops(name, spec, E, nk, lab_of, opsb, shift, anti,
                    comps=SPIN):
    """The operators name + "_" + comp of a shell of spins or charges
    (fermion_impurity_shell, spins=, charges= or orbitals=), comp in
    comps (SPIN, "Sz" and "S+", ETA, "etaz" and "eta+", or TAU, "tauz"
    and "tau+", with the shifts of PSEUDOSPIN_SHIFTS): spec {comp: blocks}, blocks {(in, out):
    <out|O|in>} on the labels (Ne, 2Sz) of E, cut to the nk states of each
    label and relabeled by lab_of, into opsb ({(out, in): matrix}), shift
    and anti ({lab: {O, O^dag}}, formed from the blocks before the
    cut)."""
    for comp in comps:
        dq, d2 = PSEUDOSPIN_SHIFTS[comp]
        full = "%s_%s" % (name, comp)
        blocks = _as_blocks(spec.get(comp, {}))
        A = {lab: np.zeros((len(e), len(e))) for lab, e in E.items()}
        cut = {}
        for (li, lo), M in blocks.items():
            if lo != (li[0] + dq, li[1] + d2):
                raise ValueError("block %r of %s does not change (Ne, 2Sz) by "
                                 "(%d, %d)" % ((li, lo), full, dq, d2))
            if li not in E or lo not in E or M.shape != (len(E[lo]),
                                                         len(E[li])):
                raise ValueError("block %r of %s has shape %r, not that of "
                                 "the states of E" % ((li, lo), full, M.shape))
            A[lo] += M @ M.T
            A[li] += M.T @ M
            if li in nk and lo in nk:
                cut[(lab_of(lo), lab_of(li))] = np.array(M[:nk[lo], :nk[li]])
        opsb[full] = cut
        shift[full] = (dq, d2)
        anti[full] = {lab_of(lab): np.array(A[lab][:n, :n])
                      for lab, n in nk.items()}


def _parity_merge(E):
    """The labels (Q, 2Sz) of a shell merged into (Q mod 2, 2Sz): the
    energies of every merged label, ascending (a stable sort of the
    labels in order), and for every old label its merged label and the
    positions of its states there."""
    groups = {}
    for lab in sorted(E):
        groups.setdefault((lab[0] % 2, lab[1]), []).append(lab)
    Em, where = {}, {}
    for new, labs in groups.items():
        e = np.concatenate([E[lab] for lab in labs])
        order = np.argsort(e, kind="stable")
        pos = np.empty(len(e), dtype=int)
        pos[order] = np.arange(len(e))
        Em[new] = e[order]
        o = 0
        for lab in labs:
            where[lab] = (new, pos[o:o + len(E[lab])])
            o += len(E[lab])
    return Em, where


def _merge_blocks(blocks, where, Em):
    """The blocks {(a, b): M} of a shell on the merged labels of
    _parity_merge: every old block at the positions of its states. Two old
    blocks of one merged pair sit on disjoint rows and columns."""
    out = {}
    for (a, b), M in blocks.items():
        (ma, pa), (mb, pb) = where[a], where[b]
        if (ma, mb) not in out:
            out[(ma, mb)] = np.zeros((len(Em[ma]), len(Em[mb])))
        out[(ma, mb)][np.ix_(pa, pb)] = M
    return out


START_CUT_TOL = 5e-3 # start_cut: warn above this share of the exchange weight (README 4)


def start_cut(start, keep, keep0=KEEP0_SAME, D=None, Gamma=0.0,
              deg_tol=DEG_TOL):
    """What the cut of the start shell by keep (or keep0, as in iterate)
    drops. A dropped state keeps its bare poles in the complete basis but
    never hybridizes, so the virtual charge processes through it, which
    set the exchange with the metal and so the low-energy scale, are lost.

    For every operator O (hyb, the hybridizing orbital d_s of both spins,
    hyb2 and hyb3 those of the second and third bath when start has them,
    and each operator of start.ops) the transitions out of the ground
    manifold g of the start shell (within deg_tol*omega), O|g> and
    O^dag|g>, are summed over the states x of the shell: weight is the
    share of sum |<x|O|g>|^2 that goes to dropped states, and exchange
    that of sum |<x|O|g>|^2 ln(1 + D/max(E_x - E_g, Gamma)), the
    second-order weight of a virtual state at E_x over a flat band of
    half width D (D defaults to start.omega).

    Returns a dict: keep0 (the number of states kept on the start shell,
    None for all), nstates, kept, dropped, e_kept (the highest kept
    energy above the ground state), e_dropped (the lowest dropped one,
    None when nothing is dropped), weight and exchange ({name: share})."""
    k0 = _start_keep(keep, keep0)
    D = start.omega if D is None else float(D)
    e0 = min(v[0] for v in start.E.values() if len(v))
    erel = {lab: np.asarray(v) - e0 for lab, v in start.E.items()}
    nk = _truncate(erel, k0, start.omega)
    nall = sum(len(e) for e in erel.values())
    kept = sum(nk.values())
    low = [float(e[nk[lab]]) for lab, e in erel.items() if nk[lab] < len(e)]
    tol = deg_tol*start.omega
    ground = {lab: np.where(e <= tol)[0] for lab, e in erel.items()}
    ground = {lab: g for lab, g in ground.items() if len(g)}
    floor = max(float(Gamma), 1e-12*D)

    def shares(groups):
        tot, drop = np.zeros(2), np.zeros(2)
        for blocks in groups:
            for (a, b), M in blocks.items():
                # O|g> (g in the column label) and O^dag|g> (in the row one)
                for lg, lx, Mg in ((b, a, M), (a, b, M.T)):
                    if lg not in ground or lx not in erel:
                        continue
                    w2 = np.sum(Mg[:, ground[lg]]**2, axis=1)
                    ex = np.log1p(D/np.maximum(erel[lx][:len(w2)], floor))
                    out = np.arange(len(w2)) >= nk[lx]
                    tot += [np.sum(w2), np.sum(w2*ex)]
                    drop += [np.sum(w2[out]), np.sum(w2[out]*ex[out])]
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(tot > 0.0, drop/tot, 0.0)
        return float(r[0]), float(r[1])

    weight, exchange = {}, {}
    groups = {}
    for k, Fk in enumerate(_baths(start)):
        groups["hyb" if k == 0 else "hyb%d" % (k + 1)] = [Fk[1], Fk[-1]]
    groups.update({name: [blocks] for name, blocks in start.ops.items()})
    for name, g in groups.items():
        weight[name], exchange[name] = shares(g)
    return dict(keep0=k0, nstates=nall, kept=kept, dropped=nall - kept,
                e_kept=_emax_kept(_Shell(e=erel, nk=nk)),
                e_dropped=min(low) if low else None, weight=weight,
                exchange=exchange)


def _warn_start_cut(cut, keep, keep0, tol):
    x = max(cut["exchange"][k] for k in ("hyb", "hyb2", "hyb3")
            if k in cut["exchange"])
    if cut["dropped"] and x > tol:
        warnings.warn("the start shell is cut by keep=%r (keep0=%r): %d of "
                      "its %d states, from %.4g above its ground state, "
                      "never hybridize, and they carry %.3g of the exchange "
                      "weight of the hybridizing orbital; keep the start "
                      "shell whole with keep0=None, or raise keep0"
                      % (keep, keep0, cut["dropped"], cut["nstates"],
                         cut["e_dropped"], x),
                      RuntimeWarning, stacklevel=3)


def bath_hopping(Gamma, D=0.5, Lambda=2.0, mesh="zp"):
    """The hopping tD from the hybridizing orbital to the Wilson site 0
    of a flat band on [-D, D] that gives the half width Gamma = pi rho
    tD^2, rho = 1/(2D): sqrt(2 D Gamma/pi), times sqrt(A_Lambda) on
    mesh="mean", where the chain has the low-energy density of states
    rho/A_Lambda."""
    from .ysr import lambda_factor
    if Gamma < 0.0:
        raise ValueError("Gamma must be >= 0, got %r" % (Gamma,))
    tD = np.sqrt(2.0*D*Gamma/np.pi)
    return tD*np.sqrt(lambda_factor(Lambda)) if mesh == "mean" else tD


# keywords of spectral_poles that the route on spin multiplets
# (nrgsu2.spectral_poles) serves at these values only, and the ones it
# does not read because they act only with one of those; env_eps, gap,
# gap_bins and bound (the gapped bath of nrgpairing) it serves at any
# value, so they are not here and go on to it; env_logz and delta (Route B
# of nrg_pairing_plan.md) it serves too, and adaptive broadening (adaptive,
# dz and seed, phase 3 of adaptive_broadening_plan.md)
_SU2_SERVED = {"device": (None,), "store": ("lean",), "shells": (None,),
               "flip": (None, True), "channels": (None,)}
_SU2_UNREAD = ("step", "spill_dir")


def _su2_route(start, su2, kwargs, convert=None):
    """The route of impurity_poles: (multiplets, reason). multiplets is
    the nrgsu2.SU2Start of start for the route on spin multiplets, or
    None for the abelian route; reason is None, or what keeps a shell
    with the spin symmetry from that route, for the warning of "auto".

    su2=False is the abelian route, with no check. su2="auto" takes the
    route on multiplets when the shell carries the total S^+ (start.Sp),
    passes every check of nrgsu2.multiplets (to its SU2_TOL; with two or
    three baths f^dag of the last site of each) and kwargs asks for nothing
    that route does not serve (_SU2_SERVED);
    a shell without Sp, or one that breaks the symmetry (a field), takes
    the abelian route, which is the right one for it. su2=True takes the
    route on multiplets and raises where "auto" would fall back. su2 may
    also be the SU2Start of start, converted once by the caller. convert
    (default nrgsu2.multiplets) converts the shell; nrgpairing passes the
    function behind the decorator, since its route has a row of its own
    in the capability table."""
    from . import nrgsu2
    if convert is None:
        convert = nrgsu2.multiplets
    if isinstance(su2, nrgsu2.SU2Start):
        su2, conv = True, su2
    else:
        conv = None
        if not (su2 is True or su2 is False
                or (isinstance(su2, str) and su2 == "auto")):
            raise ValueError("su2 must be \"auto\", True or False, got %r"
                             % (su2,))
        if su2 is False:
            return None, None
    unserved = [] # what the route on multiplets does not serve
    for key, ok in _SU2_SERVED.items():
        x = kwargs.get(key)
        if key in kwargs and not any(x is y if not isinstance(y, str) else
                                     isinstance(x, str) and x == y
                                     for y in ok):
            unserved.append("%s=%r" % (key, x) if key != "shells"
                            else "shells")
    if conv is None:
        if getattr(start, "Sp", None) is None:
            if su2 is True:
                raise ValueError("su2=True needs the total S^+ between the "
                                 "eigenstates of the shell (start.Sp): build "
                                 "it with dense_cluster_blocks, or pass Sp to "
                                 "fermion_impurity_shell")
            return None, None
        try:
            conv = convert(start) # with start.F2 of two baths
        except nrgsu2.SU2Error:
            if su2 is True:
                raise
            return None, None
    if unserved:
        why = ", ".join(unserved)
        if su2 is True:
            raise ValueError("su2=True: the route on spin multiplets does not "
                             "take %s" % why)
        return None, why
    return conv, None


def _warn_su2(why, caller, stacklevel=4):
    warnings.warn("%s: the cluster has the spin symmetry, but the route on "
                  "spin multiplets (nrgsu2, su2) does not take %s; the "
                  "abelian route runs, which su2=False takes without this "
                  "warning" % (caller, why), RuntimeWarning,
                  stacklevel=stacklevel)


def _su2_keywords(kwargs):
    """The keywords of spectral_poles that nrgsu2.spectral_poles reads:
    those of _SU2_SERVED (at the values it serves) and _SU2_UNREAD are
    dropped, and tol, which impurity_poles does not take, raises."""
    if "tol" in kwargs:
        raise TypeError("impurity_poles() got an unexpected keyword argument "
                        "'tol'")
    return {k: x for k, x in kwargs.items()
            if k not in _SU2_SERVED and k not in _SU2_UNREAD}


def _su2_impurity_poles(conv, Gamma, n, Lambda, D, z, mesh, keep, T, wilson,
                        step, kwargs, wilson_dz=None):
    """impurity_poles on the route on spin multiplets: nrgsu2.impurity_poles
    on conv (an SU2Start), the same chain, tD, start_cut and checks, with
    the fields of the abelian result that it lacks. wilson_dz goes with
    wilson (adaptive=True)."""
    from . import nrgsu2
    kw = _su2_keywords(kwargs)
    if wilson_dz is not None:
        kw["wilson_dz"] = wilson_dz
    r = nrgsu2.impurity_poles(conv, Gamma, n=n, Lambda=Lambda, D=D, z=z,
                              mesh=mesh, keep=keep, T=T, wilson=wilson, **kw)
    r.step, r.channels = step, 1
    return r


@capabilities.experimental("stm.nrg_cluster")
def impurity_poles(start, Gamma, n=None, Lambda=2.0, D=0.5, z=0.0, mesh="zp",
                   keep=2000, T=0.0, wilson=None, step=None, su2="auto",
                   **kwargs):
    """Poles of the spectra of the operators of start, a cluster shell of
    fermion_impurity_shell, with the hybridizing orbital coupled to a
    flat band of half width D, Fermi level at mu of the shell,

        tD sum_s (d^dag_s f_0s + h.c.) + Wilson chain,

    tD = bath_hopping(Gamma, D, Lambda, mesh): Gamma is the half width
    of a free level. The chain is wilsonchain.wilson_chain(n, Lambda,
    (-D, D), z, mesh), or wilson=(eps, t) with n and n-1 values. keep
    and T as in spectral_poles; at T > 0 the chain stops at the first
    shell below T/100 unless stop_omega is given. n=None (the default) is
    40 sites, or more when the chain needs them to reach that stop, and the
    length of wilson when it is given. The poles of a chain that ends above
    T are those of a finite chain, which the curves warn about
    (impurity_didv). Extra keywords go to
    spectral_poles, keep0 among them: the states kept on the start shell,
    the cluster itself, by default None, the whole cluster (the author's
    pick of 2026-12-11; keep0="keep" is the old cut by keep). A cluster
    state above a cut never hybridizes, which start_cut measures
    (start_cut below); when
    the cluster is cut and its dropped states carry more than
    START_CUT_TOL of the exchange weight of the hybridizing orbital, a
    RuntimeWarning names keep0.

    Two baths: a start of two channels (fermion_impurity_shell with v2,
    or F as a pair) takes Gamma as a pair (Gamma1, Gamma2), the half width
    of a free level on d and on d2, each coupled to its own Wilson chain,
    the same chain (n, Lambda, D, z, mesh, or wilson) for both. The
    chains go to spectral_poles interleaved, (A0, B0, A1, B1, ...) with
    the hoppings (tD1, tD2, t0, t0, t1, t1, ...), so each step adds one
    site of each chain before the cut by keep (iterate). tD is then the
    pair, and the arrays per shell below hold both shells of a step.
    stop_tol and device are refused with two channels, before any work.

    step="interleaved" (two baths) is the interleaved NRG: chain A has
    the twist z and chain B the twist channel_twists(z, 2)[1] =
    (z + 1/4) mod 1, A0 and B0 come first (hoppings tD1, tD2), and the
    2(n - 1) sites after them are merged by scale (merge_chains), with a
    cut after every site. wilson is then one (eps, t) for both chains or
    a pair, every site of it merged. chains holds the (eps, t) of the
    two chains as used, and site_channels the chain of each added site.
    step=None (the default) is "pair" for one or two baths and
    "interleaved" for three.

    Three baths: a start of three channels (fermion_impurity_shell with
    v2 and v3, or F as a triple) takes Gamma as a triple and runs the
    interleaved NRG of three chains only (step="pair" is refused): chain
    a has the twist channel_twists(z, 3)[a] = (z + a/6) mod 1, A0, B0
    and C0 come first (hoppings tD1, tD2, tD3), and the sites after
    them are merged by scale, so the merged chain falls by Lambda^(1/6)
    per site. wilson is one (eps, t) for every chain or a triple, dos a
    triple. A twist average needs nz a multiple of 6 for every chain to
    see the same set of meshes (impurity_didv).

    A chain length per bath (interleaved step, two or three baths): n
    may be one number of sites per chain, n=(n1, n2, n3). A chain of the
    largest n runs to the end, and a shorter chain of n_c sites is the
    first n_c sites of the same chain at full length, so the shells
    before its last site are those of the full run. Its sites have the
    largest hoppings, so they enter only in the first shells of the
    merged order, and after its last site the pass is that of the other
    chains (iterate no longer carries the ended chain), with the states
    of the short chain inside the kept states. What the end means: the
    orbital of that bath then couples to a finite chain, whose levels are
    discrete below about the last hopping, t_{n_c - 2} ~ D
    Lambda^(-(n_c - 1)/2). Its spectrum below that scale is a set of
    poles of the finite chain and not a continuum, and no low-energy
    physics of that bath (a Kondo screening, a Fermi liquid) forms
    there. The other orbitals then miss, below that scale, the width
    they get from that bath through the cluster. An odd n_c on a
    symmetric band also leaves a level of the chain near zero energy,
    a nearly free orbital at its end, which shows in every spectrum
    near w = 0, so take n_c even. The shortcut is controlled when the
    orbital of the short bath has no weight and no free moment below
    that scale, a gapped orbital that the other baths see only through
    virtual processes above it; it is a shortcut to measure against a
    longer n_c (README of docs/new_methods/impurity_cluster_nrg,
    section "Three baths"). The twists stay those
    of three chains, so after the end of the third chain the other two
    sit at z and z + 1/6, not at the z and z + 1/4 of a run with two
    baths; a run of two baths on the same chains takes them as wilson.

    su2 picks the route (README of docs/new_methods/su2_nrg): "auto" (the
    default) runs the NRG on spin multiplets (nrgsu2.impurity_poles, or
    nrgsu2.spectral_poles on the chains built here for two baths, both
    steps; the same poles to roundoff, faster since it diagonalizes one
    block per multiplet instead of 2S+1) when the shell carries the total
    S^+ (start.Sp, from dense_cluster_blocks), has the spin symmetry to
    nrgsu2.SU2_TOL (with two baths, f^dag of the last site of both) and
    no keyword asks for what that route does not take (device, store
    other than "lean", shells, flip=False); otherwise the abelian route
    of spectral_poles. A shell with the symmetry that falls back for a
    keyword warns once, naming it. True takes the route on multiplets and
    raises where "auto" falls back; False is the abelian route. keep
    counts states on both routes.

    dos=(dos1, dos2) (two baths, a keyword; a triple for three) gives
    each bath its own density of states on [-D, D] (a function of
    energy, normalized by wilson_chain; None is flat), so its own chain,
    built for every z (on mesh="zp" by the integral form of
    wilsonchain.star_levels); Gamma is then pi tD^2/(2D) of each bath,
    tD^2 the integral of its coupling over the band
    (sharedbath.shared_bath_poles). Not with wilson.

    Returns the NRGSpectrum with start_cut (the dict of start_cut), tD,
    eps, t (the n-1 hoppings of the chain), channels (1, 2 or 3), su2
    (the route taken), share (total over sum_rule, the share of the weight
    that the states of the shell hold) and, per shell n, emax_kept (the highest
    kept energy), ecut_next (that over the hopping of the next site:
    the separation of scales that the truncation needs, large is safe)
    and ecut_omega (that over omega_n). cut_ratio (NRGSpectrum) warns
    below CUT_RATIO_MIN.

    adaptive=True also returns the sensitivity of every pole, or of
    every (frequency, r) cell when binned (sens, spectral_poles), from the
    derivatives of each chain by wilsonchain.wilson_chain_dz at its twist
    (merged by the plan of merge_chains on the interleaved step; the
    hoppings tD do not depend on z), or wilson_dz, in the shape of wilson.
    A chain given by hand without wilson_dz has no slopes, and every pole
    takes r = 1 with a warning. dz_checks holds the two checks of
    wilson_chain_dz per chain (None for chains given by hand). The route
    on spin multiplets carries the slopes by multiplet (nrgsu2.iterate),
    with one, two and three baths, so su2="auto" takes it as without
    adaptive."""
    F2 = getattr(start, "F2", None)
    F3 = getattr(start, "F3", None)
    K = len(_baths(start))
    if step is None:
        step = _default_step(K)
    n = _default_sites(n, T, Lambda, D, wilson, kwargs.get("stop_omega"))
    wilson_dz = kwargs.pop("wilson_dz", None) # adaptive with wilson
    dos = kwargs.pop("dos", None) # several baths: a density of states each
    if dos is not None and (F2 is None or wilson is not None
                            or len(dos) != K):
        raise ValueError("dos=(dos1, dos2) is one density of states per "
                         "bath, for a start shell of two or three baths and "
                         "without wilson")
    if F2 is not None:
        if np.ndim(Gamma) != 1 or len(Gamma) != K:
            raise ValueError("a start shell of %d baths needs Gamma as %s, "
                             "got %r" % (K, "a pair (Gamma1, Gamma2)"
                                         if K == 2 else
                                         "a triple (Gamma1, Gamma2, Gamma3)",
                                         Gamma))
        ns = _chain_lengths(n, K)
        if len(set(ns)) > 1 and step != "interleaved":
            raise ValueError("a length per chain, n=%r, needs "
                             "step=\"interleaved\"" % (n,))
        if len(set(ns)) == 1:
            n = ns[0]
        _channel_plan(start, sum(ns), kwargs.get("stop_tol"),
                      kwargs.get("device"), step)
    elif step not in STEPS:
        raise ValueError("step must be one of %s, got %r"
                         % (", ".join('"%s"' % s for s in STEPS), step))
    elif np.ndim(Gamma) != 0:
        raise ValueError("Gamma is a pair only for a start shell of two "
                         "baths (fermion_impurity_shell with v2, or F as a "
                         "pair); this one has one bath, got Gamma=%r"
                         % (Gamma,))
    conv, why = _su2_route(start, su2, kwargs)
    if why is not None:
        _warn_su2(why, "impurity_poles")
    if conv is not None and F2 is None:
        return _su2_impurity_poles(conv, Gamma, n, Lambda, D, z, mesh, keep,
                                   T, wilson, step, kwargs, wilson_dz)
    inter = F2 is not None and step == "interleaved"
    pair = None # the chains of the pair step when they differ (dos)
    if inter:
        chains, meps, mt, chan = _interleaved_chains(n, Lambda, D, z, mesh,
                                                     wilson, dos, K=K)
        eps, t = chains[0]
    elif dos is not None:
        pair = _channel_chains(2, n, Lambda, D, z, mesh, None, dos)
        eps, t = pair[0]
    elif wilson is None:
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                          z=z, mesh=mesh)
    else:
        eps, t = (np.asarray(x, dtype=float) for x in wilson)
        if len(eps) != n or len(t) != n - 1:
            raise ValueError("wilson=(eps, t) needs %d energies and %d "
                             "hoppings" % (n, n - 1))
    checks = None
    if kwargs.get("adaptive"):
        # the slopes: the derivatives of the chains in the order of the
        # sites, the hoppings tD to the first sites do not depend on z
        dch, checks = _chain_derivatives(K, n, Lambda, D, z, mesh, wilson,
                                         wilson_dz, dos, twisted=inter)
        if dch is not None:
            kwargs["dz"], kwargs["seed"] = _site_dz(
                dch, chan if inter else None, True)
    if F2 is None:
        tD = bath_hopping(Gamma, D=D, Lambda=Lambda, mesh=mesh)
    else:
        Gamma = tuple(float(g) for g in Gamma)
        tD = tuple(bath_hopping(g, D=D, Lambda=Lambda, mesh=mesh)
                   for g in Gamma)
    if T > 0.0:
        kwargs.setdefault("stop_omega", T/100.0)
    st = StartShell(start.E, start.F, start.ops, start.shift,
                    anti=start.anti, omega=D, info=start.info, F2=F2,
                    Sp=getattr(start, "Sp", None), F3=F3)
    keep0 = kwargs.setdefault("keep0", None)
    cut = start_cut(st, keep, keep0, D=D,
                    Gamma=Gamma if F2 is None else sum(Gamma))
    _warn_start_cut(cut, keep, keep0, START_CUT_TOL)
    if conv is None:
        def poles(eps, hops, **extra):
            return spectral_poles(st, eps, hops, keep=keep, T=T, **extra,
                                  **kwargs)
    else: # two baths on spin multiplets, on the chains built here
        from . import nrgsu2
        kw, su2st = _su2_keywords(kwargs), conv.with_omega(D)

        def poles(eps, hops, **extra):
            return nrgsu2.spectral_poles(su2st, eps, hops, keep=keep, T=T,
                                         **extra, **kw)
    if F2 is None:
        hops = np.concatenate([[tD], t])
        r = poles(eps, hops)
    elif inter: # A0, B0 (and C0), then the sites merged by scale
        hops = np.concatenate([tD, mt])
        chan = list(range(K)) + list(chan)
        r = poles(np.concatenate([[c[0][0] for c in chains], meps]),
                  hops, step=step, channels=chan)
        r.chains, r.site_channels = chains, chan
    elif pair is None: # the two chains interleaved, A0, B0, A1, B1, ...
        hops = np.concatenate([tD, np.repeat(t, 2)])
        r = poles(np.repeat(eps, 2), hops)
    else: # the same with a chain per bath
        e2, t2 = _interleave(pair)
        hops = np.concatenate([tD, t2])
        r = poles(np.concatenate([[pair[0][0][0], pair[1][0][0]], e2]), hops)
        r.chains = pair
    r.step = step
    r.start_cut = cut
    r.dz_checks = checks
    r.tD, r.eps, r.t = tD, eps, t
    r.channels = K
    r.su2 = conv is not None
    r.Gamma, r.D, r.Lambda, r.z, r.mesh = Gamma, D, Lambda, z, mesh
    r.share = (r.total/r.sum_rule if r.sum_rule else None)
    emax = np.array(r.emax_kept)
    nxt = np.full(len(emax), np.nan) # the last shell has no next site
    m = min(len(hops), len(emax))
    nxt[:m] = np.abs(hops[:m])
    with np.errstate(divide="ignore", invalid="ignore"):
        r.ecut_next = emax/nxt
        r.ecut_omega = emax/r.omega_n
    _warn_cut(r.cut_ratio, keep, "impurity_poles", stacklevel=4)
    return r


COMB_TOL = 0.05 # impurity_didv warns above this estimate of the comb
SHARE_TOL = 0.99 # and below this share of the sum rule in the window


def _spin_factors(start, spin_factor):
    """{name: factor} of the operators of impurity_didv: spin_factor for
    all of them, and with None 2, the sum over spin, for an operator whose
    other spin the shell does not hold, 1 for the two of a pair
    name + "up" and name + "dn", which the caller adds."""
    if spin_factor is not None:
        return {name: float(spin_factor) for name in start.ops}
    out = {}
    for name in start.ops:
        text, s = str(name), start.shift[name][1]
        other = text[:-2] + ("dn" if s == 1 else "up")
        pair = (text.endswith("up" if s == 1 else "dn")
                and start.shift.get(other) == (1, -s))
        out[name] = 1.0 if pair else 2.0
    return out


def _with_down(start, factors):
    """The shell of impurity_didv, with the spin-down operators of
    start.down next to those of the spin up when the sum over spin
    (factor 2, _spin_factors) is asked of a cluster without the spin flip,
    and {name: name of its partner}."""
    summed = [name for name in start.ops if factors[name] == 2.0]
    if start.down is None or not summed:
        return start, {}
    alone = sorted(set(summed) - set(start.down))
    if alone:
        warnings.warn("impurity_didv: the cluster breaks the spin flip (a "
                      "magnetic field?), and the other spin of %s is not "
                      "known, so twice its spectrum is not the sum over spin; "
                      "give both spins in ops=, as x_up and x_dn, or take "
                      "the blocks from dense_cluster_blocks"
                      % ", ".join(alone), RuntimeWarning, stacklevel=3)
    partner, ops, shift = {}, dict(start.ops), dict(start.shift)
    anti = None if start.anti is None else dict(start.anti)
    for name in summed:
        if name not in start.down:
            continue
        blocks, dq, a = start.down[name]
        partner[name] = dn = "%s (other spin)" % (name,)
        ops[dn], shift[dn] = blocks, dq
        if anti is not None:
            anti[dn] = a
    return StartShell(start.E, start.F, ops, shift, anti=anti,
                      omega=start.omega, info=start.info, F2=start.F2,
                      Sp=start.Sp, F3=start.F3, D=start.D,
                      obs=start.obs), partner


def _both_spin_poles(r, name, partner, adaptive):
    """(omega, weight, sens) of one operator of a result; with a partner
    the poles of the two spins together, at half weight each, so that
    the factor 2 makes their sum. sens is None when not adaptive."""
    cols = [r.by_operator[k] + ((r.sens_by_operator[k],) if adaptive else ())
            for k in ((name,) if partner is None else (name, partner))]
    if partner is None:
        out = tuple(cols[0])
    else:
        om = np.concatenate([c[0] for c in cols])
        order = np.argsort(om, kind="stable")
        out = tuple(np.concatenate([c[i] for c in cols])[order]
                    *(0.5 if i == 1 else 1.0) for i in range(len(cols[0])))
    return out if adaptive else out + (None,)


@capabilities.experimental("stm.nrg_cluster")
def impurity_didv(es, start, Gamma, T, nz=16, b=0.15, omega0=None,
                  spin_factor=None, su2="auto", adaptive="auto", b_min=B_MIN,
                  keep_check="auto", **kwargs):
    """dI/dV of a tip on each orbital of start (fermion_impurity_shell)
    at the biases es (in the energy unit of the cluster, Fermi level of
    the metal at 0; Gamma a pair or a triple for a start of two or three
    baths, as in impurity_poles), from the poles of impurity_poles
    averaged over nz twists z = k/nz, each broadened by the log-Gaussian kernel of width
    b and, at T > 0, convolved with the Fermi function of the tip
    (curve, thermal_didv, omega0 default T/4; at T = 0 the floor of
    curve, one for all twists). spin_factor multiplies the spectrum of an
    operator. The default None gives the sum over spin once: 2 for an
    operator whose other spin the shell does not hold, and 1 for the two of
    a pair "x_up" and "x_dn" of ops, whose curves add up to dI/dV
    (info["spin_factor"], {name: factor}). When the cluster
    breaks the spin flip, as in a magnetic field, the sum of a factor 2 is
    taken over the two spectra, and the name of the spin-up operator holds
    it; the other spin of an operator given by hand (ops) comes from the
    total S^+ of the shell, and without one it warns. A number is the factor
    of every operator: 2 the sum over spin on each name, another one that
    spectrum alone. Extra keywords go to impurity_poles (n, Lambda, D, mesh,
    keep, ...). su2 is the route of impurity_poles, decided once for all
    twists (one conversion to multiplets, one warning of a fall-back); info["su2"] is the route
    taken. With several baths the chains have the twists
    channel_twists(z, K) on the interleaved step, so every chain sees the
    same set of meshes when nz is a multiple of 2K (4 for two baths, 6
    for three).

    The comb of the twist average is checked: info["comb"][name] is half
    the largest difference between the averages over the even and the
    odd twists (at T = 0 over the biases above the floor), over the
    largest value of the curve there, an upper estimate
    of the comb left in the average of all nz (measured about 3 times
    above it). Above COMB_TOL it warns, naming nz and b; nz*b of about 1
    or more keeps it below 2%.

    The end of the chain is checked at T > 0: below its last hopping
    omega_N the finite chain has a few discrete levels, and dI/dV(0) then
    grows as 1/T. The default n of impurity_poles reaches T/100. A chain
    given shorter, by n, wilson or stop_omega, that ends above
    CHAIN_END_TOL T warns, and info["reached"] is False.

    The window of start is checked too: info["share"] is the smallest
    share of the sum rule of the operators that the states of the shell
    hold, over the twists. Below SHARE_TOL it warns: the states above
    the window are missing from the virtual processes that set the
    low-energy scale as well, so the curve can depend on the cut well
    below it. It is a flag, not an error bar: the cut is converged by
    comparing curves at two cuts.

    The cut of the cluster by keep is checked: info["start_cut"] is the
    dict of start_cut (how many states of the cluster keep0, by default
    None, the whole cluster, drops, and the share of the transitions out
    of its ground
    manifold that end on them), and above START_CUT_TOL of the exchange
    weight it warns once, naming keep0.

    adaptive broadening (docs/adaptive_broadening_plan.md) gives every
    pole its own width: b stays the width of a pole that follows the
    mesh, and a pole that moves less with the twist is narrower, down to
    b_min or omega0/|w| (adaptive_widths). adaptive="auto", the default,
    takes it for nz >= 2 wherever the route carries the slopes
    (adaptive_route, which warns where it cannot), True asks for it and
    False is the fixed kernel of width b; info["adaptive"] says which
    ran. The default nz = 16 keeps the comb of
    the narrow lines below COMB_TOL at the default keep (phase 5).
    The poles come with their sensitivity from impurity_poles(adaptive=
    True), on the route on spin multiplets too (su2="auto" takes it as
    without adaptive). info["comb"] is then the comb of
    the halves at 2b, and info holds the other certificates of
    _adaptive_checks (narrowest, negative, slope_ambiguity, dz_checks).
    keep_check=True runs everything again at keep/2 and gives
    info["keep_change"] ({name: the largest change of the curve over its
    peak}), reported and not warned (as in
    nrgpairing.pairing_spectrum). "auto", the default, does it for the first
    twist with several baths, whose shells are cut harder, and warns above
    metalnrg.KEEP_TOL. False runs no check. info["alpha"] is
    b nz/ln(Lambda).

    Returns (es, {name: dI/dV}, info) with info["results"] (the
    NRGSpectrum of each twist), info["z"], info["A_z"] ({name: curve
    per twist}), info["comb"], info["share"], info["start_cut"],
    info["su2"] and info["alpha"]."""
    certify = kwargs.pop("_certify", True) # off in the run of keep_check
    _refuse_derivatives(kwargs, "impurity_didv")
    from .ysrtk.zaverage import twists
    es = np.asarray(es, dtype=float)
    if T < 0.0:
        raise ValueError("T must be >= 0, got %r" % (T,))
    if any(_even(start.shift[name]) for name in start.ops):
        raise ValueError("impurity_didv reads tunneling vertices; %s"
                         % _WHERE_TO)
    adaptive = adaptive_route(adaptive, nz, kwargs, "impurity_didv")
    zs = twists(nz)
    names, given = list(start.ops), start
    factors = _spin_factors(start, spin_factor)
    start, partner = _with_down(start, factors)
    pkw = dict(kwargs, adaptive=True) if adaptive else kwargs
    conv, why = _su2_route(start, su2, pkw)
    if why is not None:
        _warn_su2(why, "impurity_didv")
    route = False if conv is None else conv
    with warnings.catch_warnings(): # the cut of shell 0 warns once, below
        warnings.filterwarnings("ignore", message="the start shell is cut")
        res = _over_twists(lambda z: impurity_poles(
            start, Gamma, z=z, T=T, su2=route, **pkw), zs)
    cut_ratio = _worst_cut(r.cut_ratio for r in res)
    cut = res[0].start_cut
    _warn_start_cut(cut, res[0].keep, res[0].keep0, START_CUT_TOL)
    _warn_cut(cut_ratio, res[0].keep, "impurity_didv", stacklevel=4)
    reached = _chain_reaches(res, T, "impurity_didv", stacklevel=4)
    floor = FLOOR*max(r.omega_n[-1] for r in res)

    def of_mesh(r, name):
        om, wt, sn = _both_spin_poles(r, name, partner.get(name), adaptive)
        return factors[name]*curve(
            es, om, wt, T=T, omega_N=r.omega_n[-1], b=b, omega0=omega0,
            floor=floor, sens=sn, b_min=b_min)

    def change(a, c): # over the peak of a
        top = float(np.max(np.abs(a), initial=0.0))
        return float(np.max(np.abs(a - c)))/top if top > 0.0 else None

    Az = {name: [of_mesh(r, name) for r in res] for name in names}
    out = {name: np.mean(Az[name], axis=0) for name in names}
    Lambda = kwargs.get("Lambda", _keep_default(impurity_poles, "Lambda"))
    extra = dict(alpha=_alpha(b, nz, Lambda), adaptive=adaptive)
    keep = _keep_arg(impurity_poles, kwargs)
    if keep_check == "auto":
        if certify and keep is not None and len(_baths(start)) > 1:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = impurity_poles(start, Gamma, z=zs[0], T=T, su2=route,
                                   **dict(pkw, keep=max(1, keep//2)))
            extra["keep_change"] = {name: change(Az[name][0], of_mesh(r, name))
                                    for name in names}
            worst = max((x for x in extra["keep_change"].values()
                         if x is not None), default=0.0)
            from .ysrtk.metalnrg import KEEP_TOL
            if worst > KEEP_TOL:
                warnings.warn("impurity_didv: the curve of one mesh changes "
                              "by %.2g of its peak between keep=%d and %d; "
                              "raise keep" % (worst, keep//2, keep),
                              RuntimeWarning, stacklevel=3)
    elif keep_check:
        extra["keep_change"] = None
        if keep is not None:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                half = impurity_didv(es, given, Gamma, T, nz=nz, b=b,
                                     omega0=omega0, spin_factor=spin_factor,
                                     su2=su2, adaptive=adaptive, b_min=b_min,
                                     _certify=False,
                                     **dict(kwargs, keep=max(1, keep//2)))[1]
            extra["keep_change"] = {name: change(out[name], half[name])
                                    for name in out}
    if not certify:
        comb = None
    elif adaptive:
        poles = [{name: _both_spin_poles(r, name, partner.get(name), True)
                  + (r.omega_n[-1],) for name in names} for r in res]
        extra.update(_adaptive_checks(es, poles, out, T, b, omega0, floor,
                                      b_min, True, factors, res,
                                      "impurity_didv", reached=reached))
        comb = extra.pop("comb")
    else:
        comb = _fixed_comb(es, Az, out, T, floor, nz, b, reached=reached)
    shares = [r.share for r in res if r.share is not None]
    share = float(min(shares)) if shares else None
    if share is not None and share < SHARE_TOL:
        warnings.warn("impurity_didv: the window of the start shell holds "
                      "%.3g of the sum rule of the operators; the states "
                      "above it also set the low-energy scale, so check the "
                      "curve against a larger window (more stored states, "
                      "dn)" % share, RuntimeWarning, stacklevel=2)
    return es, out, dict(results=res, z=zs, A_z=Az, comb=comb, share=share,
                         start_cut=cut, su2=conv is not None,
                         cut_ratio=cut_ratio, spin_factor=factors,
                         reached=reached, **extra)


def _keep_default(f, name):
    """The default of the argument name of f."""
    import inspect
    return inspect.signature(f).parameters[name].default


def _fixed_comb(es, Az, out, T, floor, nz, b, where="impurity_didv",
                reached=True):
    """The comb check of impurity_didv with the fixed kernel (its
    docstring), warned above COMB_TOL; where names the caller. On a chain
    that is too short (reached False, _chain_reaches) the comb is that of
    its end, which has warned, and it is not warned again."""
    comb = {}
    # at T = 0 a bias below the floor is read at the floor, where the
    # twists differ by their last shells and the average does not
    sel = np.abs(es) > floor if T == 0.0 else np.ones(len(es), bool)
    for name, cur in Az.items():
        cur = np.array(cur)[:, sel]
        top = np.max(np.abs(out[name][sel])) if np.any(sel) else 0.0
        if len(cur) < 2 or len(cur) % 2 or top == 0.0:
            comb[name] = None
            continue
        half = np.abs(cur[0::2].mean(axis=0) - cur[1::2].mean(axis=0))
        comb[name] = float(0.5*np.max(half)/top)
    bad = {k: c for k, c in comb.items() if c is not None and c > COMB_TOL}
    if bad and reached:
        warnings.warn("%s: the comb of the twist average is up to "
                      "%.3g of the maximum (%s); raise nz or b (nz=%d, "
                      "b=%g)" % (where, max(bad.values()),
                                 ", ".join(str(k) for k in sorted(bad)),
                                 nz, b),
                      RuntimeWarning, stacklevel=3)
    return comb
