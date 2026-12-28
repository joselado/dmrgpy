"""Thermodynamics of the Kondo impurity on a Wilson chain by the numerical
renormalization group (NRG), and the Kondo temperature in Wilson's
definition.

The model is the spin-1/2 Kondo impurity of ysr.kondo_chain at Delta = 0,
on exactly the same Wilson chain (wilsonchain.wilson_chain, mesh "mean" or
"zp"),

    H = J S.s_0 + B S^z_imp + sum_n eps_n N_n
        + sum_n t_n (f^dag_{n s} f_{n+1 s} + h.c.),

with the impurity a bare doublet (two states, no charge; kondo_chain holds
it as a fermion site with a penalty, whose lowest states are these). J is
the coupling on the chain, as kondo_chain takes it: J*ysr.lambda_factor
for a continuum J on mesh="mean", the continuum J bare on mesh="zp".

Two susceptibilities, two Kondo temperatures. The local one,
chi_loc = -d<S^z_imp>/dB with B on the impurity only, is what the DMRG
route of ysr measures at T = 0 from 2(E0 - E(B))/B^2. Wilson's impurity
susceptibility chi_imp is the response of the total moment to a uniform
field, with the impurity minus without it,

    T chi_imp(T) = [<(S^z_tot)^2> - <S^z_tot>^2]_T - (same, free chain),

(Wilson, RMP 47, 773; Bulla, Costi and Pruschke, RMP 80, 395, section
III.A), which is what the Kondo temperature of NRG papers is defined from:
chi_imp(T -> 0) = w/(4 T_K), w = 0.4128, and then T_K chi_imp(T_K) = 0.0701
on the universal curve. The two agree in the scaling limit and differ at
O(rho J). chi_imp cannot be read from a T = 0 ground state: S^z_tot
commutes with H, so a uniform field moves every level linearly and the
ground-state energy of a finite chain has no curvature. It lives in the
spectrum of the shells at temperatures of order their level spacing,
which is what this module computes.

The iteration. Shell N is the impurity with sites 0..N. At B = 0 its
eigenstates are the spin multiplets (Q, 2S), Q the bath charge
(_multiplet_shells, the iteration of nrgsu2): every multiplet is in one
block once, and it enters Z with the weight 2S+1 and <(S^z_tot)^2> with
(2S+1)S(S+1)/3. In a field they are labelled by Q and 2 S^z_tot
(_abelian_shells). Both keep the same states and give the same energies,
and every block is diagonalized on its own. The rest of this section is
the pass in a field. Site N+1 is added in the product basis
|r_N> x |alpha>, alpha in {0, up, dn, up dn}, the hopping uses the matrix
of f_{N s} carried in the eigenbasis of shell N, with the Jordan-Wigner
sign (-1)^Q of the old state, and S^z_imp is carried the same way. After
diagonalization the lowest `keep` states are kept, the cut moved up past
any (near) degenerate partner so that no SU(2) multiplet is split. The
energies are kept relative to the ground state of each shell (the
running offset is the absolute ground energy). The thermodynamics of
shell N uses all its states at T_N = omega_N/beta_bar, with
omega_N = |t_{N-1}| the energy scale of the last bond (the RMP's
Lambda^-(N-1)/2 up to the constant of the chain) and beta_bar a keyword.
The free chain is exact free fermions of the same N+1 sites:
Var(S^z) = (1/2) sum_k f(e_k)(1-f(e_k)) and S = 2 sum_k s(f(e_k)) over the
single-particle levels e_k, since S^z = (N_up - N_dn)/2 and the two spins
are independent. The levels e_k are grown site by site in the eigenbasis
of the shorter chain, dropping those above 1e4 omega_N (frozen and empty
at every later shell), so that they keep a relative precision: a dense
diagonalization of the whole chain has an absolute error of about
1e-16 D, which is larger than the signal once omega_N is below about
1e-13 D. S_imp is the entropy with the impurity minus without it, ln 2
for a free moment and 0 once it is screened.

Long chains. With (Q, 2Sz) labels and no SU(2), nothing protects the
degeneracy of a free moment: roundoff of order 1e-16 D from the first
shells would split the Sz = +-1/2 partners and act as a field on the
impurity once T_N falls below it. The multiplets of B = 0 have one energy
by construction. On the labels (Q, 2Sz) at B = 0 the spectra of the blocks
(Q, 2Sz) and (Q, -2Sz) are set equal at every shell (their mean), which
is the spin-flip symmetry of H, and removes that splitting too.

Even and odd shells. Far below T_K the shell spectrum is the strong
coupling fixed point, a free chain one site shorter than the reference,
so T chi_imp of one shell carries an offset of order 1e-2 (6.8e-3 at
Lambda = 4, beta_bar = 0.75; 1.4e-3 at Lambda = 2, beta_bar = 1.5) whose sign
alternates with N, on top of the physical chi_imp(0) T. kondo_temperature
fits a + b T_N on the even and on the odd shells separately and takes the
mean slope; the alternating offset drops out (the two intercepts sum to
2e-7 at Lambda = 4), and so does an alternating term linear in T (the
even-odd average of the RMP is the same statement). The crossing 0.0701 is read on the even-odd averaged curve of
the RMP.

What was checked (tests/test_nrgthermo.py): with no truncation (3 bath
sites, 128 states) the ground energy equals the ED ground energy of
kondo_chain to 3e-15 and the full spectrum a dense ED of the same model to
4e-15, with a field and a twist and on both meshes; at J = 0,
T chi_imp = 1/4 and S_imp = ln 2 at every shell (1e-15 untruncated, 2e-7
and 1.5e-5 at keep=300). At Lambda = 4, rho J = 0.1, chi_loc(T -> 0) is
8605.4 against the DMRG 8604 of kondo_chain(27) on the mean mesh and
9946 against 9938 on zp. At Lambda = 4 keep = 400 is enough (keep 400,
800 and 1600 give T_K to 1e-5); beta_bar = 0.5, 0.75 and 1 give the same
T_K to 1.5e-3, and the slopes of the even and of the odd shells differ by
15% at beta_bar = 0.75, which is why their mean is taken. At Lambda = 2
beta_bar = 1.5 is needed: keep = 800 and 1600 give 1.13920e-5 and
1.13904e-5 there (keep 3200 equals keep 1600 to 1e-6), while keep = 800
at beta_bar = 0.75 is 5.6% off and warns. Long chains: at rho J = 0.1 the
T_K of n = 40, 50, 60 and 80 agree to 3e-6 (T_N down to 3e-24 D), and at
J = 0 T chi_imp stays 1/4 to 7e-8 and S_imp ln 2 to 4e-6 down to n = 60
(keep 400).

The crossing T chi_imp = 0.0701 is a finite-Lambda quantity here: it sits
at 1.111 T_K at Lambda = 4 (z-averaged or not), 1.073 T_K at Lambda = 3 and
1.034 T_K at Lambda = 2, linear in Lambda with the limit 1 at Lambda = 1.
The slope is the Lambda-independent T_K (the RMP's 4 T_K chi_imp(0) =
0.413) and the default. The crossing is definition="crossing", because it
is how NRG Ljubljana reads "Wilson's T_K" (Zitko and Pruschke,
arXiv:0810.4765: chi_imp(0) = 0.103/T_K, extracted with
T_K chi_imp(T_K) = 0.07), and so the convention of the NRG tables we
compare with, which are at Lambda = 2.
"""

import warnings

import numpy as np

from . import wilsonchain

W_WILSON = 0.4128 # Wilson's number, chi_imp(0) = w/(4 T_K)
CROSSING = 0.0701 # T_K chi_imp(T_K) on the universal curve

# local basis of a spinful site: |0>, |up>, |dn>, |up dn> = c^dag_up c^dag_dn |0>
_NLOC = (0, 1, 1, 2)
_S2LOC = (0, 1, -1, 0)
# <alpha'|c_s|alpha> as {(alpha', alpha): value}, s = +1 (up), -1 (dn)
_CLOC = {+1: {(0, 1): 1.0, (2, 3): 1.0},
         -1: {(0, 2): 1.0, (1, 3): -1.0}}


class NRGResult(object):
    """Shell by shell output of kondo_nrg. Arrays over the shells N:

    N, T (the temperature T_N), omega (the scale omega_N), E0 (absolute
    ground energy of the shell), Tchi_imp, S_imp, Tchi_tot, Tchi_free and,
    when B != 0, Sz_imp (<S^z_imp>_T) and chi_loc (-<S^z_imp>_T/B). nkept
    is the number of states kept after each shell, cut_entropy the
    certificate of keep (kondo_nrg). spectrum holds the
    absolute energies of every state of the last shell, labels their
    (Q, 2 S^z_tot)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def _impurity_shell(B, S2=1, Dz=0.0):
    """The bare impurity spin S = S2/2 as a shell, with the energies
    B m + Dz m^2: labels (Q=0, 2Sz=2m)."""
    ms = range(S2, -S2 - 1, -2)
    E = {(0, m): np.array([0.5*B*m + 0.25*Dz*m*m]) for m in ms}
    Sz = {(0, m): np.array([[0.5*m]]) for m in ms}
    # S^+ from 2Sz = m to m + 2, 1 for the doublet
    Sp = {((0, m + 2), (0, m)): np.array(
        [[np.sqrt(0.25*(S2*(S2 + 2) - m*(m + 2)))]]) for m in ms if m < S2}
    return {"E": E, "Sz": Sz, "F": None, "Sp": Sp}


def _shifted(lab, d, mod=None):
    """The label lab + d. With mod (2 on Route B of
    docs/nrg_pairing_plan.md, where a pairing changes the charge by two)
    the first entry is taken modulo mod, so that it is the fermion
    parity; with mod None it is the plain sum, the labels (Q, 2Sz). mod may be
    a pair, one modulus or None for each entry: (None, 4) for a term that
    changes 2Sz by four, a transverse anisotropy of a spin."""
    if mod is None:
        return (lab[0] + d[0], lab[1] + d[1])
    if isinstance(mod, tuple):
        return tuple(x + y if m is None else (x + y) % m
                     for x, y, m in zip(lab, d, mod))
    return ((lab[0] + d[0]) % mod, lab[1] + d[1])


def _components(E, mod=None):
    """For every label of the next shell, the list of (old label, alpha,
    offset, size) of its product basis, and its dimension. mod: the
    labels are added by _shifted with it (Route B)."""
    comps = {}
    for lab in sorted(E):
        for a in range(4):
            new = _shifted(lab, (_NLOC[a], _S2LOC[a]), mod)
            comps.setdefault(new, []).append([lab, a])
    out = {}
    for new, cl in comps.items():
        d = 0
        for c in cl:
            k = len(E[c[0]])
            c += [d, k]
            d += k
        out[new] = (cl, d)
    return out


def _block_hamiltonian(shell, cl, d, eps, coupling, t, mod=None, delta=None,
                       dtype=None):
    """Hamiltonian of one block of the next shell in its product basis.
    mod: the labels are added by _shifted with it (Route B). delta (with
    the hopping, on Route B) adds the pairing of the new site,
    delta c^dag_up c^dag_dn + conj(delta) c_dn c_up: delta times the
    identity from the component (r, 0) to (r, 3) of every old state r,
    and conj(delta) back, |3> = c^dag_up c^dag_dn |0> of the local basis,
    so <3|c^dag_up c^dag_dn|0> = +1. The pair is even in the operators of
    the new site, so it carries no Jordan-Wigner sign; both components are
    in one block once the charge is taken modulo 2. dtype=complex (a
    pairing with a phase, nrgspectral.iterate) makes H complex Hermitian,
    with the blocks of f of the old shell complex too; a real delta with
    the default dtype is the real H, bit for bit."""
    E = shell["E"]
    H = np.zeros((d, d), dtype=float if dtype is None else dtype)
    where = {}
    for lab, a, o, k in cl:
        H[o:o+k, o:o+k] += np.diag(E[lab] + eps*_NLOC[a])
        where[(lab, a)] = (o, k)
    if coupling == "kondo": # J S.s_0 with the impurity alone as old shell
        for lab, a, o, k in cl:
            if a in (1, 2): # S^z s^z_0
                H[o:o+k, o:o+k] += t*np.diag(np.diag(shell["Sz"][lab]))*0.5*_S2LOC[a]
        for (lp, lm), Sp in shell["Sp"].items(): # (S^+ s^-_0 + h.c.)/2
            if (lp, 2) in where and (lm, 1) in where:
                o1, k1 = where[(lp, 2)]
                o2, k2 = where[(lm, 1)]
                H[o1:o1+k1, o2:o2+k2] += 0.5*t*Sp
                H[o2:o2+k2, o1:o1+k1] += 0.5*t*Sp.T
        return H
    for s in (1, -1): # t (f^dag_{N s} f_{N+1 s} + h.c.)
        F = shell["F"][s]
        for (a1, a2), c in _CLOC[s].items():
            for lab2, a, o2, k2 in cl:
                if a != a2:
                    continue
                lab1 = _shifted(lab2, (1, s), mod)
                if (lab1, a1) not in where or (lab2, lab1) not in F:
                    continue
                o1, k1 = where[(lab1, a1)]
                sign = -1.0 if lab2[0] % 2 else 1.0
                # <r1|f^dag|r2>, the adjoint of the block of f (the
                # transpose of a real one, the same array as before)
                blk = t*c*sign*F[(lab2, lab1)].conj().T
                H[o1:o1+k1, o2:o2+k2] += blk
                H[o2:o2+k2, o1:o1+k1] += blk.conj().T
    if delta is not None and delta != 0.0:
        for lab, a, o, k in cl:
            if a == 0 and (lab, 3) in where:
                o3 = where[(lab, 3)][0]
                idx = np.arange(k)
                H[o3 + idx, o + idx] += delta # delta c^dag_up c^dag_dn
                H[o + idx, o3 + idx] += np.conj(delta)
    return H


def _step(shell, eps, t, coupling, keep, omega, need_sz, flip_symmetric):
    """Add one site: diagonalize every block, return the thermodynamic
    data of the new shell (all states) and the truncated shell."""
    comps = _components(shell["E"])
    eig = {}
    for new, (cl, d) in comps.items():
        H = _block_hamiltonian(shell, cl, d, eps, coupling, t)
        e, U = np.linalg.eigh(H)
        eig[new] = (e, U)
    if flip_symmetric: # B = 0: the blocks (Q, 2Sz) and (Q, -2Sz) have one spectrum
        for (q, s2), (e, U) in list(eig.items()):
            p = (q, -s2)
            if s2 > 0 and p in eig and len(eig[p][0]) == len(e):
                avg = 0.5*(e + eig[p][0])
                eig[(q, s2)] = (avg, U)
                eig[p] = (avg.copy(), eig[p][1])
    e0 = min(e[0] for e, U in eig.values())
    allE = np.concatenate([e for e, U in eig.values()]) - e0
    if keep is None or len(allE) <= keep:
        ecut = np.inf
    else:
        srt = np.sort(allE)
        ecut = srt[keep-1]
        ecut = ecut + 1e-8*max(ecut, omega) # never split a multiplet
    kept = {lab: int(np.sum(e - e0 <= ecut)) for lab, (e, U) in eig.items()}
    kept = {lab: k for lab, k in kept.items() if k > 0}
    # S^z_imp in the new eigenbasis: all diagonal elements, kept block
    szdiag, Sz = {}, {}
    if need_sz:
        for lab, (e, U) in eig.items():
            cl, d = comps[lab]
            X = np.empty((d, d)) # S^z_imp x 1 is block diagonal
            for l, a, o, k in cl:
                np.matmul(shell["Sz"][l], U[o:o+k], out=X[o:o+k])
            szdiag[lab] = np.einsum("ij,ij->j", U, X)
            if lab in kept:
                k = kept[lab]
                Sz[lab] = U[:, :k].T @ X[:, :k]
    # f_{N+1 s} between kept states of the new shell
    F = {1: {}, -1: {}}
    for s in (1, -1):
        for lab, k in kept.items():
            lab2 = (lab[0] - 1, lab[1] - s) # f lowers Q by 1, 2Sz by s
            if lab2 not in kept:
                continue
            cl, d = comps[lab]
            cl2, d2 = comps[lab2]
            pos2 = {(l, a): (o, kk) for l, a, o, kk in cl2}
            U, U2 = eig[lab][1][:, :k], eig[lab2][1][:, :kept[lab2]]
            X = np.zeros((d2, k)) # f x 1 is a sum of signed identities
            for (a1, a2), c in _CLOC[s].items():
                for l, a, o, kk in cl:
                    if a == a2 and (l, a1) in pos2:
                        o1 = pos2[(l, a1)][0]
                        sign = -1.0 if l[0] % 2 else 1.0
                        np.multiply(U[o:o+kk], c*sign, out=X[o1:o1+kk])
            F[s][(lab2, lab)] = U2.T @ X
    new = {"E": {lab: eig[lab][0][:k] - e0 for lab, k in kept.items()},
           "Sz": Sz, "F": F}
    full = {lab: (eig[lab][0] - e0, szdiag.get(lab)) for lab in eig}
    return new, full, e0


FREE_CUT = 1e4 # single-particle levels kept below FREE_CUT times the scale
# of the shells that still read them


def _later_scales(t):
    """The largest scale of the shells N, N+1, ... of a chain with the
    hoppings t, for N = 0..n-1: the hopping before the site N, where a zero
    one keeps the scale of the shell before (iterate). Infinite as long as
    every hopping is zero, since the scale is then that of the start."""
    om, last = [np.inf], np.inf
    for x in np.abs(np.asarray(t, dtype=float)):
        last = x if x > 0.0 else last
        om.append(last)
    return np.maximum.accumulate(np.array(om)[::-1])[::-1]


def _free_chain_levels(eps, t, scale=None):
    """Single-particle levels of the free chains 0..N, N = 0..n-1, with
    relative precision: the chain is grown site by site in the eigenbasis
    of the shorter one, as the NRG does, dropping the levels above
    FREE_CUT*scale[N], which are frozen and thermally empty at every later
    shell. A dense eigvalsh of the whole chain has an absolute error of
    order 1e-16 D, larger than the signal below omega_N of about 1e-13 D.
    scale[N] is the largest scale of the shells that read the levels N or
    later ones (_later_scales of t by default): the hopping before the site
    N alone is not enough on a chain given by hand, which can fall and rise
    again or hold a zero."""
    if scale is None:
        scale = _later_scales(t)
    e, u = np.array([eps[0]]), np.array([1.0]) # levels, amplitude on site N
    out = [e]
    for N in range(1, len(eps)):
        m = len(e)
        h = np.diag(np.append(e, eps[N]))
        h[:m, m] = t[N-1]*u
        h[m, :m] = t[N-1]*u
        w, V = np.linalg.eigh(h)
        out.append(w)
        sel = np.abs(w) <= FREE_CUT*scale[N]
        e, u = w[sel], V[m, sel]
    return out


def _free_thermo(levels, beta):
    """Var(S^z) and entropy of free spinful fermions with single-particle
    levels `levels` at inverse temperature beta, grand canonical at mu = 0."""
    x = beta*np.abs(levels)
    ex = np.exp(-x)
    f = ex/(1.0 + ex)
    var = 0.5*np.sum(f*(1.0 - f))
    S = 2.0*np.sum(np.log1p(ex) + x*f)
    return var, S


def _free_heat(levels, beta):
    """The specific heat of the free fermions of _free_thermo."""
    x = beta*np.abs(levels)
    f = np.exp(-x)/(1.0 + np.exp(-x))
    return 2.0*np.sum(x*x*f*(1.0 - f))


def _abelian_shells(eps, t, J, B, keep, omega0, S2=1, Dz=0.0):
    """The shells of kondo_nrg on the labels (Q, 2 S^z_tot), at any field,
    one at a time: (omega_N, E0, states, nkept, members). states lists the
    blocks as (g, m, m2, e, sz): the energies e above E0, the sums over the
    g members of a level of 1, S^z_tot and (S^z_tot)^2, and <S^z_imp> of
    every state (None at B = 0). members() gives the energies of all states
    above E0 and their labels."""
    need_sz = B != 0.0
    shell, offset = _impurity_shell(B, S2, Dz), 0.0
    for N in range(len(eps)):
        omega = omega0 if N == 0 else abs(t[N-1])
        shell, full, e0 = _step(shell, eps[N], J if N == 0 else t[N-1],
                                "kondo" if N == 0 else "hop", keep, omega,
                                need_sz, not need_sz)
        offset += e0

        def members(full=full):
            labs = sorted(full)
            return (np.concatenate([full[l][0] for l in labs]),
                    [l for l in labs for _ in full[l][0]])
        yield (omega, offset,
               [(1, 0.5*lab[1], 0.25*lab[1]**2, e, szd)
                for lab, (e, szd) in full.items()],
               sum(len(e) for e in shell["E"].values()), members)


def _multiplet_shells(eps, t, J, keep, omega0, S2=1):
    """The shells of _abelian_shells at B = 0 from the pass on the spin
    multiplets (Q, 2S) of nrgsu2, with no operator carried: the same
    energies and the same kept states (keep counted in states) from
    smaller blocks."""
    from . import nrgspectral, nrgsu2
    # behind the decorators: this module has no experimental row
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(1, 0.0, 0.0, S=0.5*S2)
    start = nrgsu2.multiplets.__wrapped__(nrgsu2.cluster_shell.__wrapped__(
        Hc, s2, Sz[0], Sp[0], Sp[0], JK=J, eps0=eps[0], omega=omega0))
    start.ops = {} # only the energies are read
    for sh in nrgsu2.iterate(start, eps[1:], t, keep=keep,
                             _lean=nrgsu2._Lean(0.0)):
        yield (sh.omega, sh.e0,
               [(s2 + 1, 0.0, (s2 + 1)*s2*(s2 + 2)/12.0, e, None)
                for (q, s2), e in sh.e.items()],
               sum(k*(lab[1] + 1) for lab, k in sh.nk.items()),
               lambda e=sh.e: nrgsu2.member_spectrum(e))


CUT_HEAT_TOL = 0.05 # the same for the specific heat: 0.40 where C_imp of a
# resonant level is 0.33 off (Lambda=2, keep=2000, beta_bar=0.75), and at most
# 0.025 where it is within 0.03 (Lambda 2 to 4, beta_bar=1.5)
CUT_ENTROPY_TOL = 3e-3 # the discarded states of a shell change its entropy at
# the temperature of a later one by at most this. The losses of the shells
# add, so S_imp can be 3 times this off (1e-2, over 218 free cases)


def _entropy(e, g, beta):
    """The entropy of levels e >= 0 of degeneracy g."""
    x = beta*e
    w = g*np.exp(-x)
    Z = np.sum(w)
    return float(np.sum(w*x)/Z + np.log(Z))


class _ShellCuts(object):
    """The certificate of keep of the thermodynamics. Shell N is read at
    T_N from the states built on the kept ones of the shells before it, so
    what it misses is the thermal population at T_N of the states that they
    discarded. entropy(beta) is its largest effect: the entropy of one of
    those shells at beta with all its states minus that with the kept ones.
    It follows both the hoppings and beta_bar, since T_N does. With before,
    only the first shells added count, those before the shell that is read."""

    def __init__(self):
        self.cuts, self.count = [], 0

    def add(self, blocks, nkept):
        """A shell: blocks [(degeneracy, energies above its ground
        state)] and the number of states kept, the lowest ones."""
        e = np.concatenate([v for g, v in blocks])
        g = np.concatenate([np.full(len(v), float(g)) for g, v in blocks])
        o = np.argsort(e, kind="stable")
        e, g = e[o], g[o]
        k = int(np.searchsorted(np.cumsum(g), nkept + 0.5))
        if k < len(e):
            self.cuts.append((self.count, e, g, k))
        self.count += 1

    def _read(self, beta, before):
        """The cuts that count at beta: (energies, degeneracies, kept)"""
        return [(e, g, k) for n, e, g, k in self.cuts
                if beta*e[k] < 40.0 and (before is None or n < before)]

    def entropy(self, beta, before=None):
        return max([abs(_entropy(e, g, beta) - _entropy(e[:k], g[:k], beta))
                    for e, g, k in self._read(beta, before)], default=0.0)

    def heat(self, beta, before=None):
        """The same for the specific heat, where a state counts with
        (beta E)^2, so it settles at a larger keep than the entropy"""
        def c(e, g):
            w = g*np.exp(-beta*(e - e[0]))
            w = w/np.sum(w)
            return beta*beta*(np.sum(w*e*e) - np.sum(w*e)**2)
        return max([abs(c(e, g) - c(e[:k], g[:k]))
                    for e, g, k in self._read(beta, before) if k],
                   default=0.0)


def _warn_cut_entropy(T, dS, keep, where, stacklevel=3):
    """The warning of cut_entropy above CUT_ENTROPY_TOL."""
    bad = ~(dS <= CUT_ENTROPY_TOL)
    if np.any(bad):
        warnings.warn("%s: the states cut by keep=%r hold up to %.2g of the "
                      "entropy of a shell (CUT_ENTROPY_TOL %g) at %d of the "
                      "%d temperatures, between T = %.3g and %.3g, so S_imp "
                      "and Tchi_imp are not converged there; raise keep, or "
                      "beta_bar"
                      % (where, keep, np.max(dS), CUT_ENTROPY_TOL,
                         np.sum(bad), len(T), np.min(T[bad]),
                         np.max(T[bad])), RuntimeWarning,
                      stacklevel=stacklevel)


def _warn_cut_heat(T, dC, keep, where, stacklevel=3):
    """The warning of cut_heat above CUT_HEAT_TOL."""
    bad = ~(dC <= CUT_HEAT_TOL)
    if np.any(bad):
        warnings.warn("%s: the states cut by keep=%r hold up to %.2g of the "
                      "specific heat of a shell (CUT_HEAT_TOL %g) between "
                      "T = %.3g and %.3g, so C_imp is not converged there; "
                      "raise beta_bar, or keep"
                      % (where, keep, np.max(dC), CUT_HEAT_TOL,
                         np.min(T[bad]), np.max(T[bad])), RuntimeWarning,
                      stacklevel=stacklevel)


def kondo_nrg(n, J=0.2, Lambda=4.0, D=1.0, z=0.0, mesh="mean", B=0.0,
              keep=800, beta_bar=0.75, S="1/2", Dz=0.0):
    """Iterative diagonalization of the Kondo impurity on the
    Wilson chain of n sites (the chain of ysr.kondo_chain with the same n,
    Lambda, D, z and mesh, at Delta = 0), keeping keep states per shell
    (None keeps all). J is the coupling on the chain and B the field on the
    impurity, B S^z_imp. The impurity is a spin 1/2, or a spin S with the
    anisotropy Dz (S^z)^2, both as in ysr.kondo_chain. Thermodynamics at T_N = omega_N/beta_bar, omega_N =
    |t_{N-1}| (omega_0 = sqrt(Lambda)|t_0|). At B = Dz = 0 the shells are
    diagonalized by spin multiplet, 3 to 4 times faster at keep 400 to 800
    than by S^z_tot, with the same numbers to rounding. Returns an
    NRGResult.

    beta_bar (default 0.75) sets the temperature of each shell; at
    Lambda = 4, 0.5, 0.75 and 1 give T_K within 1.4e-3 of each other. At Lambda = 2 take beta_bar = 1.5 with keep = 800: with
    0.75 the even-odd offset of T chi_imp makes kondo_temperature warn
    and T_K comes out 5.6% high.

    cut_entropy, one number per shell, is the entropy that the states cut
    before it would add at T_N (_ShellCuts). It warns above
    CUT_ENTROPY_TOL: on some twists the first hoppings do not fall, and a
    keep that is enough at z = 0 then loses states there."""
    if n < 1:
        raise ValueError("the Wilson chain needs at least one site")
    if beta_bar <= 0.0:
        raise ValueError("beta_bar must be positive")
    if keep is not None and (isinstance(keep, bool) or not
                             isinstance(keep, (int, np.integer)) or keep < 1):
        raise ValueError("keep must be None (keep all) or a positive integer, "
                         "got %r" % (keep,))
    from . import nrgspectral
    S2, = nrgspectral._spin_values(1, S)
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                      mesh=mesh)
    need_sz = B != 0.0
    free_levels = _free_chain_levels(eps, t)
    omega0 = np.sqrt(Lambda)*abs(t[0]) if n > 1 else D
    shells = (_abelian_shells(eps, t, J, B, keep, omega0, S2, Dz)
              if need_sz or Dz != 0.0
              else _multiplet_shells(eps, t, J, keep, omega0, S2))
    rows = {k: [] for k in ("N", "T", "omega", "E0", "Tchi_tot", "Tchi_free",
                            "S_tot", "S_free", "Sz_imp", "nkept",
                            "cut_entropy")}
    cuts = _ShellCuts()
    for N, (omega, offset, states, nkept, members) in enumerate(shells):
        beta = beta_bar/omega
        Z, m1, m2, eav, szi = 0.0, 0.0, 0.0, 0.0, 0.0
        for g, sz, sz2, e, szd in states:
            w = np.exp(-beta*e)
            Z += g*np.sum(w)
            m1 += sz*np.sum(w)
            m2 += sz2*np.sum(w)
            eav += g*np.sum(w*e)
            if need_sz:
                szi += np.sum(w*szd)
        m1, m2, eav, szi = m1/Z, m2/Z, eav/Z, szi/Z
        vfree, sfree = _free_thermo(free_levels[N], beta)
        rows["N"].append(N)
        rows["T"].append(omega/beta_bar)
        rows["omega"].append(omega)
        rows["E0"].append(offset)
        rows["Tchi_tot"].append(m2 - m1*m1)
        rows["Tchi_free"].append(vfree)
        rows["S_tot"].append(beta*eav + np.log(Z))
        rows["S_free"].append(sfree)
        rows["Sz_imp"].append(szi)
        rows["nkept"].append(nkept)
        rows["cut_entropy"].append(cuts.entropy(beta))
        cuts.add([(x[0], x[3]) for x in states], nkept)
    r = {k: np.array(v) for k, v in rows.items()}
    r["Tchi_imp"] = r["Tchi_tot"] - r["Tchi_free"]
    r["S_imp"] = r["S_tot"] - r["S_free"]
    r["chi_loc"] = -r["Sz_imp"]/B if need_sz else None
    if not need_sz:
        r["Sz_imp"] = None
    spectrum, r["labels"] = members()
    r["spectrum"] = spectrum + offset
    _warn_cut_entropy(r["T"], r["cut_entropy"], keep, "kondo_nrg")
    return NRGResult(J=J, Lambda=Lambda, D=D, z=z, mesh=mesh, B=B, keep=keep,
                     beta_bar=beta_bar, S=0.5*S2, Dz=Dz, **r)


def even_odd_average(T, O):
    """The even-odd average of the RMP (section III.A): at shell N, half
    of O_N plus O_{N-1} and O_{N+1} interpolated linearly in T to T_N.
    Returns T and the averaged O on the inner shells."""
    T, O = np.asarray(T), np.asarray(O)
    Ta = T[1:-1]
    Oi = O[:-2] + (O[2:] - O[:-2])*(Ta - T[:-2])/(T[2:] - T[:-2])
    return Ta, 0.5*(O[1:-1] + Oi)


def _crossing(T, y, level):
    """The temperature where y(T) first rises through level
    from below, scanning from low T, interpolated in ln T."""
    for i in range(len(T)-1, 0, -1): # T decreases with the index
        lo, hi = y[i], y[i-1]
        if lo < level <= hi:
            f = (level - lo)/(hi - lo)
            return float(np.exp(np.log(T[i]) + f*(np.log(T[i-1])
                                                  - np.log(T[i]))))
    return None


# the largest |<Sz>| at which definition="local" is silent: T_K is then
# about 1% high, measured at rho J = 0.1 and a second coupling
LOCAL_POLARIZATION_TOL = 0.05


def kondo_temperature(res, definition="wilson", window=None):
    """Kondo temperature of an NRGResult.

    definition="wilson" (the default): chi_imp(0) from the shells with T_N
    in window (default: below 0.03 times the 0.0701 crossing), as the mean
    of the slopes of T chi_imp = a + b T_N fitted on the even and on the
    odd shells, and T_K = w/(4 chi_imp(0)). This T_K does not depend on
    Lambda: at rho J = 0.1, z = 0, T_K/T_K(local) is 1.1176 at Lambda = 2
    (zp) and 1.1174 at Lambda = 4 (mean). The mean intercept (a_even + a_odd)/2 is zero in a converged
    run, since the even-odd offset alternates; a warning says when it is
    above 1% of T chi_imp at the top of the window, which is what a
    truncation with too small keep (or beta_bar) leaves.

    definition="crossing": T_K is the temperature where the even-odd
    averaged T chi_imp crosses 0.0701, the prescription of NRG Ljubljana,
    which writes 0.07 (the difference moves T_K by well under 1%). This
    one depends on Lambda: it is 1.034 T_K(wilson) at Lambda = 2 and 1.111
    at Lambda = 4, and it goes to T_K(wilson) as Lambda -> 1.

    "wilson" and "crossing" are meant for a run with B = 0, and warn
    otherwise (a field on the impurity of 0.09 T_K moves T_K by 0.16%).

    definition="local" (needs B != 0): chi_loc(0) as the mean of chi_loc
    over the window (default: below 0.01 T_K estimated from the last
    shell), T_K = w/(4 chi_loc(0)). B has to be small against T_K:
    the error is about 5 (B chi_loc)^2, and it warns when the polarization
    B chi_loc is above LOCAL_POLARIZATION_TOL.

    Returns a dict with T_K and chi0 (= w/(4 T_K) for "crossing"); for
    "wilson" and "crossing" also T_cross, slope_even, slope_odd,
    intercept_even, intercept_odd, chi0_averaged (the slope of the
    even-odd averaged curve), nshells and window; for "local" spread
    (max - min of chi_loc over the window, relative) and nshells.

    All three are defined for a spin 1/2, and a run with a larger S raises:
    one channel screens it to S - 1/2 only, so T chi_imp and chi_loc do not
    reach their screened values."""
    if getattr(res, "S", 0.5) != 0.5:
        raise ValueError("kondo_temperature is that of a spin 1/2; the run "
                         "has S = %g, which one channel of the metal does not "
                         "screen fully: read S_imp and Tchi_imp" % res.S)
    T = res.T
    if definition == "local":
        if res.chi_loc is None:
            raise ValueError("definition=\"local\" needs a run with B != 0")
        if window is None:
            tk0 = W_WILSON/(4.0*res.chi_loc[-1])
            window = (0.0, 0.01*tk0)
        sel = (T >= window[0]) & (T <= window[1])
        if np.sum(sel) < 2:
            raise ValueError("fewer than two shells in the window; take a "
                             "longer chain")
        c = res.chi_loc[sel]
        chi0 = float(np.mean(c))
        if abs(res.B)*chi0 > LOCAL_POLARIZATION_TOL:
            warnings.warn("kondo_temperature: the field B=%.3g polarizes the "
                          "impurity to <Sz>=%.3g, so chi_loc is not the "
                          "linear response and T_K comes out too large (it "
                          "goes to %.3g B, whatever J is); take B well below "
                          "T_K" % (res.B, abs(res.B)*chi0, W_WILSON/2.0),
                          RuntimeWarning, stacklevel=2)
        return {"T_K": W_WILSON/(4.0*chi0), "chi0": chi0,
                "spread": float((c.max() - c.min())/chi0),
                "nshells": int(np.sum(sel))}
    if definition not in ("wilson", "crossing"):
        raise ValueError("definition must be \"wilson\", \"crossing\" or "
                         "\"local\", got %r" % (definition,))
    if res.B != 0.0:
        warnings.warn("kondo_temperature: definition=%r on a run with a field "
                      "B = %g on the impurity; Wilson's T_K needs B = 0"
                      % (definition, res.B))
    Ta, ya = even_odd_average(T, res.Tchi_imp)
    tc = _crossing(Ta, ya, CROSSING)
    if window is None:
        if tc is None:
            raise ValueError("T chi_imp never crosses 0.0701: the chain does "
                             "not reach below T_K")
        window = (0.0, 0.03*tc)
    slopes, icpts = [], []
    nsh, tmax = 0, 0.0
    for p in (0, 1):
        sel = (T >= window[0]) & (T <= window[1]) & (res.N % 2 == p)
        if np.sum(sel) < 3:
            raise ValueError("fewer than three shells of one parity in the "
                             "window; take a longer chain")
        b, a = np.polyfit(T[sel], res.Tchi_imp[sel], 1)
        slopes.append(b)
        icpts.append(a)
        nsh += int(np.sum(sel))
        tmax = max(tmax, float(np.max(T[sel])))
    chi0 = 0.5*(slopes[0] + slopes[1])
    sel = (Ta >= window[0]) & (Ta <= window[1])
    chi_avg = np.polyfit(Ta[sel], ya[sel], 1)[0] # the averaged curve, a + b T
    a_mean = 0.5*(icpts[0] + icpts[1])
    if abs(a_mean) > 0.01*abs(chi0)*tmax:
        warnings.warn("kondo_temperature: the mean intercept of T chi_imp is "
                      "%.2e, %.1f%% of T chi_imp at the top of the window; "
                      "the run is truncated, raise keep (or beta_bar)"
                      % (a_mean, 100*abs(a_mean)/(abs(chi0)*tmax)))
    out = {"T_K": W_WILSON/(4.0*chi0), "chi0": float(chi0), "T_cross": tc,
           "slope_even": float(slopes[0]), "slope_odd": float(slopes[1]),
           "intercept_even": float(icpts[0]), "intercept_odd": float(icpts[1]),
           "chi0_averaged": float(chi_avg), "nshells": nsh,
           "window": tuple(window)}
    if definition == "crossing":
        if tc is None:
            raise ValueError("T chi_imp never crosses 0.0701: the chain does "
                             "not reach below T_K")
        out["T_K"], out["chi0"] = tc, W_WILSON/(4.0*tc)
    return out
