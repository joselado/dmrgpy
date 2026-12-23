import numpy as np
from numba import njit
from .stepfunctions import Theta, Theta0, FBuilder, F0, cached_fbuilder

# Second- and third-order dI/dV for the STM/Kondo perturbation theory of
# Ternes, New J. Phys. 17 063016 (2015), arXiv:1505.04430, assembled from
# a KondoSpectrum (full ED spectrum + eigenbasis spin matrix elements,
# see edkondo.py).
#
# Throughout, matrices Sx/Sy/Sz stored on a KondoSpectrum are indexed
# [f,i] = <f|S|i>, i.e. directly in the paper's M_if convention (row is
# the *second*, bra, subscript). eps[f,i] = e_f - e_i matches eps_if.
#
# Results are returned in units of 2*pi*e^2*T0^2/hbar (i.e. the physical
# prefactor is folded into T0, which is otherwise a free, experiment-
# dependent tunneling-strength scale -- see eq. "current"/"conductance").
#
# Both tunneling directions (t->s and s->t) are summed at EVERY order,
# since a measured dI/dV is for the net current I = I^{t->s} - I^{s->t}
# (eq. "current"). For unpolarized tip and sample the matrix elements are
# identical in both directions (the polarization-dependent prefactors
# (1+-eta)/2 both reduce to 1/2 at eta=0), and the s->t contribution
# works out to the same expression with x=-eV-eps_if in place of
# x=eV-eps_if -- i.e. only the sign of eV (not of eps_if) flips between
# the two directions, so each term below is assembled as
#
#     g(eV) +- g(-eV),
#
# with g the t->s expression. The relative sign is fixed by the paper's
# own worked (121)/(121u) example, eqs. "sym_z"/"asym_U": the purely
# Kondo-like (spin-exchange) processes "[contribute] positive for both
# tunneling directions" (-> PLUS, an even-in-eV term), while "the
# conductance for processes that include potential scattering changes its
# sign when inverting the tunneling direction" (-> MINUS, an odd-in-eV
# term, which is exactly the bias asymmetry of Fig. 3c/d).
#
# Normalization ("SA factor"): the paper's spin-averaged transition
# matrix element, eq. "SA-transitionmatrix", is 2x the plain sum over the
# four electron-spin channels of |<..|s.S|..>|^2 built from its own
# electron matrix elements eq. "arvgspinmatrix" (s = sigma/2, so
# <up|s_z|up>=1/2 etc.). Writing that as W = 2*Tr_electron[...] fixes the
# normalization of every order at once, and reproduces the paper's own
# absolute figures:
#   - 2 vertices, spin: 2*Tr[s_a s_b] = delta_ab -> exactly eq.
#     "SA-transitionmatrix" (checked below in _spin_matrix_elements_squared)
#   - 2 vertices, potential: 2*Tr[I I]*|U|^2 = 4|U|^2 -- NOT the bare
#     |U|^2 of eq. "Matrix1sq" (which is written for the unnormalized
#     M^(1)). Fig. 3d minus Fig. 3b, dashed second-order curves, is
#     exactly 0.25 = 4*(0.25)^2 for the paper's U=0.25.
#   - 3 vertices, spin: 2*Tr[s_l s_k s_j] = (i/2) eps_lkj, so the
#     Levi-Civita coefficient is Im[X]/2, not Im[X]/4 (the naive reading
#     of eq. "3rd-normal"'s printed Re[.]/(4i) prefactor). Checked
#     against Fig. 3b/3d directly: for the paper's S=1/2, B=0, T=1K,
#     Jrho_s=-0.05, omega0=20meV, that gives a zero-bias peak of 1.137
#     (Fig. 3b reads 1.13) and 1.387 with U=0.25 (Fig. 3d reads 1.39).
#   - 3 vertices, one potential: 2*Tr[I s_k s_j] = delta_kj, i.e. the
#     plain sum_k |<m|S_k|i>|^2 already used below.
# See examples/kondo/kondo_spectrum_VS_paper for these checks as runnable
# assertions.
#
# Direct vs exchange diagram, per term. Every third-order process comes
# in two interaction orders (the paper's "normal" and "reversed", the
# latter tagged R in its Fig. 6/7 -- arXiv v1 numbering, which is what
# this package's "Fig. 3"/"Fig. F" references below mean: its Fig. 3 is
# the arXiv PDF's Fig. 7 and its Fig. F is Fig. 5). Reversing the order
# does two things: it reverses the electron-spin trace, and it turns the
# intermediate electron from electron-like into hole-like, whose F enters
# with the opposite sign (the paper's eqs. 20/21 "with a change of sign").
# For the Kondo term the trace is the antisymmetric Levi-Civita one, so
# the two sign flips cancel and both orders enter with the SAME
# coefficient. For the potential-interference term the trace is the
# symmetric delta_kj, so only the hole-like sign flip survives and the two
# orders enter with OPPOSITE signs, F(eV-eps_im) - F(eV+eps_im). That
# difference is what the paper's Fig. 7c actually shows (121u and 121uR
# are mirror images with opposite sign, their sum is smooth through zero
# bias), and it has two consequences the summed form does not have: the
# elastic intermediate state m=i cancels identically (no sign(eV)*F(eV)
# spike at zero bias), and at B=0 the whole term vanishes -- which is why
# the paper's Fig. 7d (U=0.25) is exactly symmetric at 0 T with the same
# peak position as Fig. 7b. Until 2026-09-12 this term used the summed
# form; see third_order_potential_dIdV's docstring for what that changed.
#
# Where the exchange diagram's log sits. The direct diagram tunnels first:
# its intermediate state is the tunnelled electron in the sample plus the
# impurity in m, on shell at the sample Fermi edge when eV = e_m - e_i, so
# F(eV - eps_im). The exchange diagram scatters a sample electron first,
# into the outgoing state, leaving a hole; that intermediate state is on
# shell when the hole is at the Fermi edge, which fixes the OUTGOING
# electron's energy at e_i - e_m, and the outgoing electron has eV - eps_if
# at the tip's Fermi edge. So the exchange log is F(eV - (e_f - e_m)).
# This DEPARTS FROM THE PAPER: its eq. 25 (and its Fig. 6 caption,
# F(E_m - E_i + eV)) has F(eV - eps_mi) = F(eV + eps_im), which measures
# the log from the incoming energy eV, i.e. as if the impurity absorbed
# nothing. The two agree when f = i -- so the potential term, whose
# I_fi forces f = i, is the same either way -- and whenever every state
# the initial one connects to is degenerate with it (a free S=1/2 at
# B=0, a Kramers doublet). Any field, anisotropy or exchange splitting
# separates them. tests/test_kondo_spectrum_tmatrix.py builds the
# second-order T-matrix of the paper's own Hamiltonian as explicit fermion
# x impurity operators, with every intermediate Fock state's denominator
# read off H0, and this module agrees with it to 1e-15 on anisotropic
# S=1 and exchange-coupled impurities in tilted fields; the printed form
# missed it by 5-20% of the third-order term.
#
# NUMBERS CHANGED on 2026-09-26 for every third-order Kondo term with an
# inelastic transition out of an occupied state (any B != 0, any
# anisotropy, any coupled spin), on mode="ED" and mode="DMRG" alike. For
# the paper's own Fig. 7d at 10 T the step overshoots move from
# 1.226/1.183 to 1.248/1.203 and the +-4 mV tails from 1.143/1.130 to
# 1.149/1.137 (2pi*e^2T0^2/h units); the paper's figure, drawn from its
# eq. 25, reads 1.231/1.177 and 1.146/1.128. Zero-bias values, B=0,
# order=2 and the U term are untouched.


# Thermal occupations below this fraction of the largest one are treated
# as zero when choosing which initial states i to sum over. Every term in
# this module is linear in p_i, so a state dropped here contributes less
# than P_CUT times the largest single-state contribution -- far below the
# accuracy of anything else in the model (Theta/F tabulations are
# ~1e-6..1e-8). It is what makes the third-order terms O(n_occ*dim^2)
# instead of O(dim^3): at T=0 n_occ is the ground-state degeneracy, and at
# any T it is the number of states within ~28 kT of the ground state.
P_CUT = 1e-12


# Final states f whose step Theta(eV - (e_f - e_i)) is closed for every
# occupied i and every bias are left out of the second- and third-order sums
# (_final_states). At T=0 the step of such a state is exactly 0, so nothing
# changes; at T>0 the cut is THETA_CUT kT above the largest open energy, where
# Theta is below Theta(-40) = 1.6e-16, so every term that goes is below about
# 1e-16 of a term that stays. The intermediate state m is virtual and is never
# cut. On the 10-spin chain at T=0 this keeps 99 final states of 1024.
THETA_CUT = 40.


# Byte budgets of the sums. CHUNK_ENTRIES is the size of one block of the
# Theta and F arrays (entries, not bytes); COEFF_BYTES bounds one block of
# the Levi-Civita coefficients of the third-order Kondo term, counted at 16
# bytes per entry. Peak memory of the third-order term is a few times
# COEFF_BYTES and grows neither with the number of occupied states nor with
# the number of biases.
CHUNK_ENTRIES = 4e6
COEFF_BYTES = 200e6


def _theta_raw(ks, x):
    """Theta evaluated at a raw energy argument x (not yet divided by kT);
    ks.T==0 dispatches to the closed-form Heaviside limit Theta0(x)."""
    if ks.T == 0.: return Theta0(x)
    return Theta(x/(ks.kB*ks.T))


def _get_F(ks, omega0, Gamma0, Fb):
    """Return a callable F(x_array)->array: the closed-form F0 at ks.T==0,
    otherwise a (possibly caller-supplied, shared) FBuilder."""
    if ks.T == 0.:
        return lambda x: F0(x, omega0=omega0, Gamma0=Gamma0)
    if Fb is None:
        return cached_fbuilder(ks.T, omega0=omega0, Gamma0=Gamma0, kB=ks.kB)
    return Fb


# F is even, F(-x) = F(x), so a table of F at -eV can be read off one at eV
# with the other sign of the energy difference: the potential term's -eV
# direction is minus its eV sum, and the direct diagram's F(eV - (e_m - e_i))
# is the exchange table F(-eV - (e_i - e_m)). F0 (T=0) is even exactly, and
# the arguments are exact negatives, so nothing moves. At T>0 the table of an
# FBuilder is even to its odd_part, about 1e-14 of F (the roundoff of its
# nodes and of the convolution), and it is relied on only below EVEN_TOL; any
# other F keeps the exact form.
EVEN_TOL = 1e-13


def _F_is_even(ks, Fcall):
    """Whether Fcall may be read as even, see EVEN_TOL."""
    if ks.T == 0.: return True
    odd = getattr(Fcall, "odd_part", None)
    return odd is not None and odd <= EVEN_TOL


def _spin_matrix_elements_squared(ks, rows=None, cols=None):
    """|M_if|^2 = 1/2|<f|S-|i>|^2 + 1/2|<f|S+|i>|^2 + |<f|Sz|i>|^2,
    eq. "SA-transitionmatrix" (unpolarized tip and sample). rows and cols
    (index arrays of f and i) restrict it to a block; None is every state."""
    def block(S):
        S = np.asarray(S)
        if rows is not None: S = S[rows]
        if cols is not None: S = S[:, cols]
        return S
    Sx, Sy, Sz = block(ks.Sx), block(ks.Sy), block(ks.Sz)
    Splus = Sx + 1j*Sy
    Sminus = Sx - 1j*Sy
    return 0.5*np.abs(Sminus)**2 + 0.5*np.abs(Splus)**2 + np.abs(Sz)**2


def _require_full_matrices(ks, what):
    """Refuse a spectrum that holds only the column of the ground state
    (taskkondo.TaskKondoSpectrum at order=2, column_only): its
    tangent-tangent block is zero, and a third-order sum on it would
    return a plausible but wrong number."""
    if getattr(ks, "column_only", False):
        raise ValueError(
            "%s: this spectrum was built for order=2 and holds only the "
            "transitions out of the ground state (column_only); the "
            "third-order sums need the full matrices, built with order=3"
            % what)


def _final_states(ks, occ, eVs):
    """Indices of the final states f whose step is open for at least one
    occupied initial state i and one bias of either tunneling direction:
    min_i (e_f - e_i) <= max|eV| at T=0 (Theta0(0) = 1/2 keeps the equality),
    and <= max|eV| + THETA_CUT kT at T>0. The difference is the same float
    the sums form, so at T=0 every state left out has a step of exactly 0.
    Every occupied state is kept (e_i - e_i = 0)."""
    eVs = np.asarray(eVs, dtype=float)
    vmax = np.max(np.abs(eVs)) if eVs.size else 0.
    if ks.T != 0.: vmax = vmax + THETA_CUT*ks.kB*ks.T
    lowest = np.min(ks.e[None, :] - ks.e[occ, None], axis=0)
    return np.nonzero(lowest <= vmax)[0]


def distinct_energies(x):
    """(values, inverse) of the energies x like np.unique, with energies
    closer than 8 eps of the largest one taken as one: np.linspace(-a, a, n)
    is symmetric about zero to rounding only."""
    x = np.asarray(x, dtype=float)
    if not x.size: return x, np.zeros(0, dtype=int)
    order = np.argsort(x, kind="stable")
    s = x[order]
    finite = np.abs(s[np.isfinite(s)])
    tol = 8*np.finfo(float).eps*np.max(finite) if finite.size else 0.
    with np.errstate(invalid="ignore"): # inf - inf: two values, as for NaN
        new = np.concatenate([[True], ~(np.diff(s) <= tol)])
    inverse = np.empty(len(x), dtype=int)
    inverse[order] = np.cumsum(new) - 1
    return s[new], inverse


def folded_dIdV(ks, eVs, Jrho_s=0.0, U=0.0, T0=1.0, omega0=20e-3, Gamma0=5e-6,
                order=3, Fb=None, transpose_exchange=False):
    """second_order_dIdV, plus the two third-order terms at order=3, with
    every sum evaluated once per distinct |eV|. Both tunneling directions
    are summed, so the second-order and Kondo terms are even in eV and the
    potential term is odd."""
    eVs = np.asarray(eVs, dtype=float)
    v, inverse = distinct_energies(np.abs(eVs))
    dIdV = second_order_dIdV(ks, v, T0=T0, U=U)
    odd = 0.
    if order == 3:
        kw = dict(T0=T0, omega0=omega0, Gamma0=Gamma0, Fb=Fb)
        dIdV = dIdV + third_order_kondo_dIdV(
                ks, v, Jrho_s, transpose_exchange=transpose_exchange, **kw)
        if U != 0.0:
            odd = np.sign(eVs)*third_order_potential_dIdV(
                    ks, v, Jrho_s, U, **kw)[inverse]
    return dIdV[inverse] + odd


def second_order_dIdV(ks, eVs, T0=1.0, U=0.0, p_cut=P_CUT):
    """Second-order (Fermi golden rule) dI/dV, eq. "conductance", summed
    over both tunneling directions. U is the dimensionless potential-
    scattering ratio (eq. "Matrix1"); its interference with the spin-
    exchange term (eq. "Matrix1sq"'s third term, the origin of magneto-
    resistive tunneling) vanishes identically for unpolarized tip/sample
    (2*Tr[I s_a] = 0) and is not included here (a polarized-lead
    generalization would need the appendix's eq. "Matrix-appendix").

    The elastic potential-scattering channel enters as 4*|U|^2, not eq.
    "Matrix1sq"'s bare |U|^2 -- see the "SA factor" note in this module's
    docstring, and Fig. 3d minus Fig. 3b (0.25 for the paper's U=0.25).

    The sum runs over the thermally occupied initial states only, the same
    ones as the third-order terms (p_cut, see P_CUT; p_cut=0 keeps every
    state), and over the final states whose step is open (_final_states),
    so it costs O(n_eV n_f n_occ) and not O(n_eV dim^2). The Theta
    arrays are made for blocks of bias points of about CHUNK_ENTRIES
    entries."""
    eVs = np.asarray(eVs, dtype=float)
    occ = _occupied_states(ks, p_cut)
    fin = _final_states(ks, occ, eVs)
    M2 = _spin_matrix_elements_squared(ks, fin, occ) # [f,i], f over fin, i over occ
    eps = ks.e[fin][:, None] - ks.e[occ][None, :] # eps[f,i] = e_f - e_i
    weight = ks.p[occ][None, :]*M2 # weight[f,i] = p_i*|M_if|^2
    if _has_blocks(ks):
        # only the pairs the spin operators connect: every other weight is an
        # exact zero, and its Theta is the costly part of the sum
        nz = np.nonzero(weight)
        weight, eps = weight[nz][None, :], eps[nz][None, :]
    chunk = max(1, int(CHUNK_ENTRIES)//max(1, weight.size))
    spin_term = np.empty(len(eVs))
    for s0 in range(0, len(eVs), chunk):
        v = eVs[s0:s0+chunk]
        x_ts = v[:, None, None] - eps[None, :, :]
        x_st = -v[:, None, None] - eps[None, :, :]
        spin_term[s0:s0+len(v)] = (
            np.einsum('fi,efi->e', weight, _theta_raw(ks, x_ts))
            + np.einsum('fi,efi->e', weight, _theta_raw(ks, x_st)))
    # elastic potential scattering: eps_ii=0, Theta(eV)+Theta(-eV)=1
    # (Theta0(0)+Theta0(-0)=1 too, by the same convention)
    U_term = 4*(U**2)*np.ones_like(eVs)
    return 2*np.pi*T0**2*(spin_term + U_term)


_EPS3 = np.zeros((3, 3, 3))
for _i, _j, _k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    _EPS3[_i, _j, _k] = 1.
for _i, _j, _k in [(0, 2, 1), (2, 1, 0), (1, 0, 2)]:
    _EPS3[_i, _j, _k] = -1.


def _occupied_states(ks, p_cut=P_CUT):
    """Indices of the initial states whose Boltzmann weight is not
    negligible (p_i > p_cut*max(p)); p_cut=0 keeps every state."""
    return np.nonzero(ks.p > p_cut*np.max(ks.p))[0]


def _triple_product_coefficients(ks, occ=None, fin=None):
    """coeff[i,f,m] = sum_jkl eps_jkl <i|S_l|f><f|S_k|m><m|S_j|i>, the
    Levi-Civita triple product appearing in eq. "3rd-normal"/"3rd-reversed"
    (both give the identical coefficient; only the F(...) argument
    differs between the direct and exchange diagrams, see the module
    docstring for which).

    occ: indices of the initial states i to build it for (the first axis
    of the result then runs over occ, in that order); None means all of
    them, i.e. the full dim^3 tensor -- only worth paying for when every
    state is thermally occupied. fin: the same for the final states f (the
    second axis); None is every state. This complex einsum is the
    reference the tests read; the sums build Im of it with _levi_civita."""
    Xi = np.stack([ks.Sx, ks.Sy, ks.Sz], axis=-1) # Xi[a,b,alpha]=<a|S_alpha|b>
    if occ is None: occ = np.arange(ks.dim)
    if fin is None: fin = np.arange(ks.dim)
    return np.einsum('jkl,ifl,fmk,mij->ifm', _EPS3, Xi[np.ix_(occ, fin)],
                     Xi[fin, :, :], Xi[:, occ, :], optimize=True)


def _spin_triplet(ks):
    """The three spin matrices of ks as the Levi-Civita build takes them,
    and whether they are of the real form: Sx and Sz real and Sy purely
    imaginary, by exact zeros (edkondo.KondoSpectrum gives that for a real
    H). The real form returns (Sx, Im Sy, Sz) as real arrays; any other
    returns the three matrices as complex arrays."""
    Sx, Sy, Sz = (np.asarray(a) for a in (ks.Sx, ks.Sy, ks.Sz))
    def real(a): return not np.iscomplexobj(a) or not np.any(a.imag)
    if real(Sx) and real(Sz):
        if np.iscomplexobj(Sy) and not np.any(Sy.real):
            return (np.real(Sx), np.ascontiguousarray(Sy.imag), np.real(Sz)), True
        if not np.any(Sy):
            return (np.real(Sx), np.zeros(Sy.shape), np.real(Sz)), True
    return tuple(np.asarray(a, dtype=complex) for a in (Sx, Sy, Sz)), False


@njit(cache=True)
def _levi_civita_real(X, Y, Z, WX, WY, WZ, rows, cols, out):
    """out[ia,ib,m] = V.(U x W) with U = S[a,b], V = S[b,m] and W = S[m,a]
    = W*[ia,m], for a = rows[ia] and b = cols[ib], on real arrays."""
    for ia in range(rows.shape[0]):
        a = rows[ia]
        for ib in range(cols.shape[0]):
            b = cols[ib]
            ux, uy, uz = X[a, b], Y[a, b], Z[a, b]
            for m in range(X.shape[1]):
                wx, wy, wz = WX[ia, m], WY[ia, m], WZ[ia, m]
                out[ia, ib, m] = (X[b, m]*(uy*wz - uz*wy) + Y[b, m]*(uz*wx - ux*wz)
                                  + Z[b, m]*(ux*wy - uy*wx))


@njit(cache=True)
def _levi_civita_imag(X, Y, Z, WX, WY, WZ, rows, cols, out):
    """The imaginary part of the same triple product, on complex arrays."""
    for ia in range(rows.shape[0]):
        a = rows[ia]
        for ib in range(cols.shape[0]):
            b = cols[ib]
            ux, uy, uz = X[a, b], Y[a, b], Z[a, b]
            for m in range(X.shape[1]):
                wx, wy, wz = WX[ia, m], WY[ia, m], WZ[ia, m]
                out[ia, ib, m] = (X[b, m]*(uy*wz - uz*wy) + Y[b, m]*(uz*wx - ux*wz)
                                  + Z[b, m]*(ux*wy - uy*wx)).imag


# Below this many entries the Levi-Civita coefficients are built with NumPy
# and above it with the numba kernel. The first call of the kernel in a
# process costs about 0.4 s, also when it is loaded from its disk cache,
# which is what NumPy (25 ns per entry on the real form) takes for 1.6e7
# entries; below 4e6 NumPy also keeps its three work arrays under 200 MB.
# Both make the same operations in the same order, so on the real form the
# coefficients are the same to the last bit either way.
NUMBA_ENTRIES = 4e6


def _levi_civita(S, real, rows, cols, numba=None):
    """R[a,b,m] = Im sum_jkl eps_jkl <a|S_l|b><b|S_k|m><m|S_j|a> for a in
    rows, b in cols and every m, i.e. Im of the triple product V.(U x W) of
    the vectors U = <a|S|b>, V = <b|S|m> and W = <m|S|a> (S, real from
    _spin_triplet). It is Im _triple_product_coefficients. On the real form
    (Sy = iY) every term holds Sy exactly once, so the complex product is i
    times the same product of (Sx, Y, Sz), and R is that real product, in
    real arithmetic. numba (None: by the size, NUMBA_ENTRIES) takes one pass
    of a numba kernel (one core, no fastmath) with no work space beyond the
    result, 3.7 ns per entry on the real form, against 72 ns for the complex
    einsum it replaces; otherwise NumPy, in three work arrays."""
    rows = np.ascontiguousarray(rows, dtype=np.int64)
    cols = np.ascontiguousarray(cols, dtype=np.int64)
    S = [np.ascontiguousarray(s) for s in S]
    shape = (len(rows), len(cols), S[0].shape[1])
    if numba is None: numba = np.prod(shape) >= NUMBA_ENTRIES
    if numba:
        W = [np.ascontiguousarray(s[:, rows].T) for s in S] # W[ia,m] = <m|S|a>
        out = np.empty(shape)
        kernel = _levi_civita_real if real else _levi_civita_imag
        kernel(S[0], S[1], S[2], W[0], W[1], W[2], rows, cols, out)
        return out
    U = [s[np.ix_(rows, cols)][:, :, None] for s in S] # <a|S|b>
    W = [s[:, rows].T[:, None, :] for s in S] # <m|S|a>
    V = [s[cols][None, :, :] for s in S] # <b|S|m>
    acc, t1, t2 = (np.empty(shape, dtype=float if real else complex)
                   for _ in range(3))
    # V_k (U x W)_k, (U x W)_k = U_a W_b - U_b W_a for (k, a, b) cyclic
    for n, (k, a, b) in enumerate(((0, 1, 2), (1, 2, 0), (2, 0, 1))):
        t = acc if n == 0 else t1
        np.multiply(U[a], W[b], out=t)
        np.multiply(U[b], W[a], out=t2)
        np.subtract(t, t2, out=t)
        np.multiply(t, V[k], out=t)
        if n: acc += t1
    return acc if real else np.ascontiguousarray(acc.imag)


# The third-order Kondo sum on hubs (_hub_terms) reads the states f and m
# through their energy only, so the members of a level are summed in the
# coefficients. Two neighbours closer than LEVEL_TOL of the largest energy
# are one level, and the states are kept one by one when the levels are more
# than LEVEL_SHARE of them (a field along z: nothing to sum).
LEVEL_TOL = 1e-13
LEVEL_SHARE = 0.8


def _merged_levels(e, p, occ, fo):
    """The levels of the states of e for _hub_terms, or None when they are
    not worth it (LEVEL_SHARE), e is not ascending, or an occupied level
    holds two weights. fo lists the final partners, the occupied ones occ
    first. Returns (m0, f0, no, el): the first state of each level, the
    first entry of fo of each of its levels (occupied and other states
    apart), how many of those are occupied, and the energy of the level of
    each state. The hubs take el too: at T=0 two members of a level have to
    be at a difference of exactly 0, where the step is 1/2."""
    if len(e) < 2 or np.any(np.diff(e) < 0.): return None
    tol = LEVEL_TOL*max(np.max(np.abs(e)), 1e-300)
    new = np.concatenate([[True], np.diff(e) > tol])
    m0 = np.nonzero(new)[0]
    if len(m0) > LEVEL_SHARE*len(e): return None
    level = np.cumsum(new) - 1
    nocc = len(occ)
    start = np.ones(len(fo), dtype=bool)
    start[1:] = np.diff(level[fo]) != 0
    if nocc < len(fo): start[nocc] = True
    f0 = np.nonzero(start)[0]
    no = int(np.count_nonzero(start[:nocc]))
    if nocc:
        weight = p[fo[:nocc]]
        first = weight[f0[:no]][np.cumsum(start[:nocc]) - 1]
        if np.max(np.abs(weight - first)) > 1e-10*np.max(np.abs(weight)): return None
    return m0, f0, no, e[m0][level]


@njit(cache=True)
def _levi_civita_levels_kernel(X, Y, Z, WX, WY, WZ, rows, cols, c0, m0, out):
    """_levi_civita_real summed over the columns c0[g]..c0[g+1] and the
    states m0[l]..m0[l+1], on real or complex arrays (out of their type)."""
    dim = X.shape[1]
    acc = np.empty(dim, X.dtype)
    for ia in range(rows.shape[0]):
        a = rows[ia]
        wx, wy, wz = WX[ia], WY[ia], WZ[ia]
        for g in range(c0.shape[0] - 1):
            acc[:] = 0.
            for ib in range(c0[g], c0[g + 1]):
                b = cols[ib]
                ux, uy, uz = X[a, b], Y[a, b], Z[a, b]
                vx, vy, vz = X[b], Y[b], Z[b]
                for m in range(dim):
                    acc[m] += (vx[m]*(uy*wz[m] - uz*wy[m]) + vy[m]*(uz*wx[m] - ux*wz[m])
                               + vz[m]*(ux*wy[m] - uy*wx[m]))
            for l in range(m0.shape[0] - 1):
                t = acc[m0[l]]
                for m in range(m0[l] + 1, m0[l + 1]):
                    t += acc[m]
                out[ia, g, l] = t


def _levi_civita_levels(S, real, rows, cols, c0, m0, numba):
    """_levi_civita(S, real, rows, cols) summed over the levels of the last
    two indices: c0 the first entry of cols and m0 the first state of each
    level. The numba kernel sums while it builds, so the array over the
    single states is never formed."""
    if not numba:
        R = _levi_civita(S, real, rows, cols, numba=False)
        if not R.size: return np.zeros((len(rows), len(c0), len(m0)))
        return np.add.reduceat(np.add.reduceat(R, m0, axis=2), c0, axis=1)
    rows = np.ascontiguousarray(rows, dtype=np.int64)
    cols = np.ascontiguousarray(cols, dtype=np.int64)
    S = [np.ascontiguousarray(s) for s in S]
    W = [np.ascontiguousarray(s[:, rows].T) for s in S] # W[ia,m] = <m|S|a>
    out = np.empty((len(rows), len(c0), len(m0)), dtype=S[0].dtype)
    _levi_civita_levels_kernel(S[0], S[1], S[2], W[0], W[1], W[2], rows, cols,
                               np.append(c0, len(cols)).astype(np.int64),
                               np.append(m0, S[0].shape[1]).astype(np.int64), out)
    return out if real else np.ascontiguousarray(out.imag)


def third_order_kondo_dIdV(ks, eVs, Jrho_s, T0=1.0, omega0=20e-3, Gamma0=5e-6,
                            Fb=None, p_cut=P_CUT, transpose_exchange=False):
    """Third-order Kondo term, eqs. "3rd-normal" (direct diagram) +
    "3rd-reversed" (exchange diagram -- despite the name this is NOT the
    s->t tunneling direction: the paper's own "t -R-> s" notation on eq.
    "3rd-reversed" marks it as the reversed *interaction order* diagram,
    still for t->s tunneling; both equations are introduced as replacing
    M_1 with M_1+M_2 inside eq. "conductance", which is explicitly the
    t->s formula), summed over all i,f,m (m unrestricted -- a virtual
    intermediate state), and over both tunneling directions.

    Both directions matter and are summed here as g(eV)+g(-eV) (see this
    module's docstring): eq. "sym_z" states the Kondo-like processes
    contribute with the *same* sign in both directions, so the result is
    even in eV. That is what makes the zero-field feature the symmetric
    zero-bias resonance of Fig. 3a/b -- each individual process curve
    plotted there (112/112R, 121, 121R, 122, 122R) is itself symmetric
    about eV=0, which the t->s term alone (a one-sided Theta step) cannot
    be. The overall normalization carries the "SA factor" 2 of this
    module's docstring, i.e. the Levi-Civita coefficient is Im[X]/2.

    The direct diagram enters as F(eV - eps_im) and the exchange diagram
    as F(eV - (e_f - e_m)), NOT the paper's printed F(eV - eps_mi): see
    the module docstring for why, and for what that changed on
    2026-09-26.

    This is an O(n_occ * n_f * dim * len(eVs)) calculation, n_occ being the
    number of thermally occupied initial states (p_cut, see P_CUT: one
    state at T=0 for a non-degenerate ground state) and n_f the number of
    final states whose step is open (_final_states, THETA_CUT), inherent to
    the triple sum over eigenstates -- the m sum always runs over the full
    spectrum, since m is a virtual intermediate state. The exchange
    diagram's F depends on the (f, m) pair rather than on (i, m), so it
    costs n_f*dim F evaluations per bias point whatever n_occ is; they are
    made in chunks of bias points, which bounds the memory at a few
    million entries. It used to be O(dim^3) in both time and memory
    regardless of T (the full coefficient tensor was built for every i,
    3.4 GB and 13 s at dim=512 even at T=0, where all but one row of it is
    multiplied by p_i=0).

    The coefficient tensor is built once per call, in blocks of at most
    COEFF_BYTES with both tunneling directions and every bias on each, so
    the memory grows neither with n_occ nor with the number of biases. One
    block, the usual case, costs what a single pass costs; several are
    blocks over the index that both diagrams share (_kondo_hub_blocks).

    Fb: an existing FBuilder(ks.T, omega0=omega0, Gamma0=Gamma0, kB=ks.kB)
    to reuse instead of building a new one -- building it tabulates
    _band_integral over hundreds of adaptive-quadrature points, so
    callers that also need third_order_potential_dIdV with the same
    T/omega0/Gamma0 (e.g. Spin_Chain.get_kondo_spectrum) should build it
    once and pass it to both. Ignored at ks.T==0 (uses the closed-form F0
    instead).

    transpose_exchange (plan item 2, False by default): when F is even
    (EVEN_TOL) and the coefficients fit in one block, the exchange table of
    the -eV direction on final x final states is read off the one at +eV,
    F(-v - (e_f - e_m)) = F(v - (e_m - e_f)), and only its columns over the
    states that are not final are evaluated. This saves n_f/(2 dim) of the F
    evaluations, which pays where n_f is close to dim: the Krylov route
    (krylovkondo.krylov_kondo_dIdV) sets it, while on the full ED route,
    after the cut of _final_states, n_f is far below dim and it gave 0 to 4%.
    At T=0 the arguments are exact negatives and F0 is exactly even, so
    nothing moves; at T>0 the table moves by the odd part of the FBuilder.

    A spectrum whose levels carry the block of H they belong to
    (edkondo.KondoSpectrum on a Hamiltonian with Sz, Nf or parity blocks)
    takes _kondo_level_blocks, the same terms restricted to the states the
    spin operators connect; transpose_exchange does not apply there."""
    _require_full_matrices(ks, "third_order_kondo_dIdV")
    eVs = np.asarray(eVs, dtype=float)
    occ = _occupied_states(ks, p_cut) # initial states i that carry weight
    fin = _final_states(ks, occ, eVs) # final states f whose step is open
    p = ks.p[occ]
    # eps_if[i,f] = e_f - e_i over occ x fin, eps_im[i,m] = e_m - e_i over
    # occ x every state, e_fm[f,m] = e_f - e_m over fin x every state
    eps_if = ks.e[None, fin] - ks.e[occ, None]
    eps_im = ks.e[None, :] - ks.e[occ, None]
    e_fm = ks.e[fin, None] - ks.e[None, :]
    Fcall = _get_F(ks, omega0, Gamma0, Fb)
    S, real = _spin_triplet(ks) # real arithmetic for a real H
    if _has_blocks(ks):
        out = _kondo_level_blocks(ks, eVs, occ, fin, S, real, Fcall,
                                  _F_is_even(ks, Fcall))
        return 4*np.pi*T0**2*Jrho_s*out
    dim, nocc, nf = ks.dim, len(occ), len(fin)
    chunk = max(1, int(CHUNK_ENTRIES)//(nf*dim)) # biases per Fx array
    out = np.zeros(len(eVs))
    if nocc == 1 or 16*nocc*nf*dim <= COEFF_BYTES:
        # one block: the coefficients are built once and both diagrams are
        # contracted per block of bias points (this is what the code did
        # before the blocking, at the same cost); otherwise _kondo_hub_blocks
        pc = _levi_civita(S, real, occ, fin)
        pc *= (p/2.)[:, None, None] # SA factor: see above
        if transpose_exchange and _F_is_even(ks, Fcall):
            out = _kondo_one_block_transposed(ks, eVs, eps_if, eps_im, e_fm, fin,
                                              pc, Fcall)
            return 4*np.pi*T0**2*Jrho_s*out
        for d, sign in enumerate((1., -1.)):
            v = sign*eVs
            for s0 in range(0, len(v), chunk):
                vc = v[s0:s0+chunk]
                nv = len(vc)
                Th = _theta_raw(ks, vc[:, None, None] - eps_if[None, :, :])
                Fd = Fcall((vc[:, None, None] - eps_im[None, :, :]).ravel()
                           ).reshape(nv, nocc, dim)
                Fx = Fcall((vc[:, None, None] - e_fm[None, :, :]).ravel()
                           ).reshape(nv, nf, dim)
                out[s0:s0+nv] += (np.einsum('ifm,eif,eim->e', pc, Th, Fd, optimize=True)
                                  + np.einsum('ifm,eif,efm->e', pc, Th, Fx, optimize=True))
        return 4*np.pi*T0**2*Jrho_s*out
    out = _kondo_hub_blocks(ks, eVs, occ, fin, S, real, Fcall,
                            _F_is_even(ks, Fcall))
    return 4*np.pi*T0**2*Jrho_s*out # eq. "sym_z": same sign in both directions


def _kondo_one_block_transposed(ks, eVs, eps_if, eps_im, e_fm, fin, pc, Fcall):
    """The one-block sum of third_order_kondo_dIdV, both directions per
    block of biases, with the exchange table of -v on final x final states
    read off the one of +v (transpose_exchange, F even): Fx(-v)[f, m] =
    F(-v - (e_f - e_m)) = F(v - (e_m - e_f)) = Fx(v)[m, f] for m final. The
    two directions are added to out in the order of the plain loop."""
    dim, nf, nocc = ks.dim, len(fin), eps_if.shape[0]
    rest = np.setdiff1d(np.arange(dim), fin) # the states that are not final
    e_fr = e_fm[:, rest]
    chunk = max(1, int(CHUNK_ENTRIES)//(2*nf*dim)) # two Fx arrays per block
    out = np.zeros(len(eVs))
    for s0 in range(0, len(eVs), chunk):
        vc = eVs[s0:s0+chunk]
        nv = len(vc)
        Fxp = Fcall((vc[:, None, None] - e_fm[None, :, :]).ravel()).reshape(nv, nf, dim)
        Fxm = np.empty_like(Fxp)
        Fxm[:, :, fin] = Fxp[:, :, fin].transpose(0, 2, 1)
        if len(rest):
            Fxm[:, :, rest] = Fcall((-vc[:, None, None] - e_fr[None, :, :]).ravel()
                                    ).reshape(nv, nf, len(rest))
        for v, Fx in ((vc, Fxp), (-vc, Fxm)):
            Th = _theta_raw(ks, v[:, None, None] - eps_if[None, :, :])
            Fd = Fcall((v[:, None, None] - eps_im[None, :, :]).ravel()
                       ).reshape(nv, nocc, dim)
            out[s0:s0+nv] += (np.einsum('ifm,eif,eim->e', pc, Th, Fd, optimize=True)
                              + np.einsum('ifm,eif,efm->e', pc, Th, Fx, optimize=True))
    return out


# The hub sums take one member of each spin multiplet when H has the full
# spin symmetry (_multiplet_weights). The check forms two operators over the
# whole spectrum, so it is made from SU2_HUBS hubs on, and only when at most
# LEVEL_SHARE of the energies are distinct to SU2_GAP of the largest one: a
# field along z leaves no equal levels, and the check is skipped there.
SU2_HUBS = 64
SU2_GAP = 1e-10


def _multiplet_weights(ks):
    """2S+1 on the member of each spin multiplet at S^z_tot = 0 (integer S)
    or +1/2 (half-integer S) and 0 on every other state, or None when the
    hubs have to be taken one by one.

    For one hub h both diagrams are <h|O|h> with O invariant under rotations
    when H is, so every member of a multiplet gives the same number.
    Measured in the eigenbasis of ks, with the tolerances of
    leadinglog._multiplet_columns: S^z_tot diagonal, [H, S^+_tot] = 0 (a
    field or an anisotropy fails it), equal populations inside a multiplet,
    a tip spin that is a vector under S_tot (on one random state), a
    definite S of each member (two spins mixed in one level fail it), and
    multiplets that add up to the whole spectrum."""
    from .leadinglog import LABEL_TOL, SU2_TOL, SU2_TOL_KT
    reader = getattr(ks, "eigenbasis_operator", None)
    chain = getattr(ks, "chain", None)
    if reader is None or not all(hasattr(chain, a) for a in ("Sx", "Sy", "Sz")):
        return None
    e, p = np.asarray(ks.e, dtype=float), np.asarray(ks.p, dtype=float)
    s = np.sort(e)
    if (1 + np.count_nonzero(np.diff(s) > SU2_GAP*np.max(np.abs(s)))
            > LEVEL_SHARE*len(s)):
        return None
    Mz = np.asarray(reader(sum(chain.Sz)))
    M = np.real(np.diag(Mz))
    if np.max(np.abs(Mz - np.diag(M))) > LABEL_TOL: return None
    Sp = np.asarray(reader(sum(chain.Sx) + 1j*sum(chain.Sy)))
    tol = SU2_TOL*np.ptp(e)
    if ks.T > 0.: tol = min(tol, SU2_TOL_KT*ks.kB*ks.T)
    if np.max(np.abs((e[:, None] - e[None, :])*Sp)) > tol: return None
    if np.max(np.abs((p[:, None] - p[None, :])*Sp)) > LABEL_TOL*np.max(p): return None
    Sx, Sy, Sz = (np.asarray(a) for a in (ks.Sx, ks.Sy, ks.Sz))
    v = np.random.default_rng(1).standard_normal(len(e))
    v /= np.linalg.norm(v)
    x, y, z, t = Sx @ v, Sy @ v, Sz @ v, Sp @ v
    raised = x + 1j*y # S^+ of the tip on v
    # [S^+_tot, S^+] = 0, [S^+_tot, S^z] = -S^+ and [S^+_tot, S^-] = 2 S^z
    for a, b, c in ((Sp @ raised, Sx @ t + 1j*(Sy @ t), 0.),
                    (Sp @ z, Sz @ t, -raised),
                    (Sp @ (x - 1j*y), Sx @ t - 1j*(Sy @ t), 2.*z)):
        if np.linalg.norm(a - b - c) > LABEL_TOL: return None
    cols = np.nonzero((np.abs(M) < LABEL_TOL) | (np.abs(M - 0.5) < LABEL_TOL))[0]
    C = Sp[:, cols].conj().T @ Sp[:, cols] # S^-S^+ = S(S+1) - M(M+1)
    c = np.real(np.diag(C))
    if np.max(np.abs(C - np.diag(c)), initial=0.) > LABEL_TOL: return None
    size = np.sqrt(np.maximum(1. + 4.*(c + M[cols]*(M[cols] + 1.)), 0.)) # 2S+1
    if np.max(np.abs(size - np.round(size)), initial=0.) > LABEL_TOL: return None
    if int(np.sum(np.round(size))) != len(e): return None
    w = np.zeros(len(e))
    w[cols] = np.round(size)
    return w


def _hub_sum(R, Th, F):
    """sum_{h,f,m} R[h,f,m] Th[e,h,f] F[e,h,m] for every e: R (h,f,m), Th
    (e,h,f) and F (e,h,m). The index h is in all three, so np.einsum can
    only run it in its own loops (c_einsum, no BLAS); here the sum over m
    is a matrix product per h, Y[h] = F[:,h,:] R[h]^T, and the sum over h
    and f is the small (h,e,f) product with Th. The same sum to roundoff
    (about 1e-16 of each term), in another order."""
    Y = np.matmul(F.transpose(1, 0, 2), R.transpose(0, 2, 1)) # [h,e,f]
    return np.einsum('hef,ehf->e', Y, Th)


def _kondo_hub_blocks(ks, eVs, occ, fin, S, real, Fcall, even):
    """The third-order Kondo sum, both diagrams and both directions, when
    the coefficients of every occupied state do not fit in one block.

    R[i,f,m] = Im coeff[i,f,m] is symmetric under every permutation of its
    three indices: coeff is cyclic, and for Hermitian spin matrices swapping
    f and m conjugates it and flips its sign. The direct diagram couples
    (i,f) by Theta and (i,m) by F, so it is complete on a block of initial
    states i (the "hubs") with R[i, fin, :]; the exchange diagram couples
    (i,f) by Theta and (f,m) by F, so it is complete on a block of final
    states f with R[f, occ, :]. A block of occupied hubs serves both, since
    every occupied state is final, and the final states that are not
    occupied get blocks R[f, occ, :] of their own. Nothing is summed across
    blocks, so each block takes every bias in turn and each coefficient is
    built once per call, whatever the number of biases. The old code built
    the blocks again for every group of biases that one pair of exchange
    accumulators (EXCHANGE_BYTES, 600 MB) could hold.

    Per bias the F tables are F(+-v - (e_h - e_m)) of the hubs h. When F is
    even (EVEN_TOL) the direct diagram reads its F off them, F(v - (e_m -
    e_i)) = F(-v - (e_i - e_m)), so the F count per bias is 2 n_f dim, not
    2 (n_occ + n_f) dim. The exchange Theta of an occupied hub is 1 minus the
    direct Theta of the other direction, Theta(x) + Theta(-x) = 1: exact at
    T=0 (Theta0) and to roundoff at T>0."""
    nocc, nf = len(occ), len(fin)
    fo = np.concatenate([occ, np.setdiff1d(fin, occ)]) # final states, occupied first
    # one kind of build for every block, by the whole size (NUMBA_ENTRIES)
    numba = (nocc*nf + (nf - nocc)*nocc)*ks.dim >= NUMBA_ENTRIES
    return _hub_terms(ks, ks.e, ks.p, eVs, occ, fo, occ, fo[nocc:], S, real,
                      Fcall, even, numba)


def _hub_terms(ks, e, p, eVs, occ, fo, hub_occ, hub_fin, S, real, Fcall, even,
               numba, weight=None):
    """The body of _kondo_hub_blocks on the states of e (the index space of
    S, e and p, the whole spectrum or a part of it): occ the occupied
    partners, fo the final partners with the occupied ones first, hub_occ
    the occupied hubs (both diagrams) and hub_fin the final hubs that are
    not occupied (the exchange diagram). The hubs are cut into blocks of at
    most COEFF_BYTES of coefficients. ks gives T and kB only. weight (over
    the states of e, None for 1) multiplies the terms of each hub.

    F, Theta and p depend on the partners f and m through their energy, so
    at B=0 the coefficients are summed over the members of each level
    (_merged_levels) and the rest runs on one energy per level: the same
    terms in another order, with no use of a symmetry."""
    dim = len(e)
    nocc, nf = len(occ), len(fo)
    levels = _merged_levels(e, p, occ, fo)
    if levels is None:
        em, ef, po, no = e, e[fo], p[occ], nocc # one entry per state
    else:
        m0, f0, no, e = levels # e is now the energy of the level
        em, ef, po = e[m0], e[fo[f0]], p[fo[f0[:no]]]
    nm = len(em)
    nb = int(max(1, COEFF_BYTES//(16*max(nf, 1)*dim)))
    blocks = [(hub_occ[b:b+nb], True) for b in range(0, len(hub_occ), nb)]
    nb = int(max(1, COEFF_BYTES//(16*max(nocc, 1)*dim)))
    blocks += [(hub_fin[b:b+nb], False) for b in range(0, len(hub_fin), nb)]
    out = np.zeros(len(eVs))
    for H, occupied in blocks:
        if levels is None:
            R = _levi_civita(S, real, H, fo if occupied else occ, numba=numba)
        else:
            R = _levi_civita_levels(S, real, H, fo if occupied else occ,
                                    f0 if occupied else f0[:no], m0, numba)
        R *= 0.5 # SA factor (see the module docstring), exact
        if weight is not None: R *= weight[H][:, None, None]
        e_hm = e[H, None] - em[None, :] # e_h - e_m, the exchange log
        if occupied:
            x_hf = ef[None, :] - e[H, None] # e_f - e_h, the direct step
            e_mh = em[None, :] - e[H, None] # e_m - e_h, the direct log
        else:
            x_hi = e[H, None] - ef[None, :no] # e_h - e_i, the exchange step
        chunk = max(1, int(CHUNK_ENTRIES)//(2*len(H)*nm))
        for s0 in range(0, len(eVs), chunk):
            vc = eVs[s0:s0+chunk]
            nv = len(vc)
            F = {s: Fcall((s*vc[:, None, None] - e_hm[None, :, :]).ravel()
                          ).reshape(nv, len(H), nm) for s in (1., -1.)}
            if occupied:
                Thd = {s: _theta_raw(ks, s*vc[:, None, None] - x_hf[None, :, :])
                       for s in (1., -1.)}
            for s in (1., -1.):
                # exchange diagram, hub f = h: sum_im p_i Th(i,h) R[h,i,m] F(h,m)
                if occupied:
                    Thx, Rx = 1. - Thd[-s][:, :, :no], R[:, :no, :]
                else:
                    Thx = _theta_raw(ks, s*vc[:, None, None] - x_hi[None, :, :])
                    Rx = R
                Thx *= po[None, None, :]
                out[s0:s0+nv] += _hub_sum(Rx, Thx, F[s])
                if not occupied: continue
                # direct diagram, hub i = h: sum_fm p_h Th(h,f) R[h,f,m] F(h,m)
                if even: Fd = F[-s]
                else:
                    Fd = Fcall((s*vc[:, None, None] - e_mh[None, :, :]).ravel()
                               ).reshape(nv, len(H), nm)
                out[s0:s0+nv] += _hub_sum(R, Thd[s]*p[H][None, :, None], Fd)
    return out


def _has_blocks(ks):
    """Whether ks carries the block of every level (edkondo.KondoSpectrum
    on a Hamiltonian that splits into blocks); every other spectrum keeps
    the dense sums"""
    lb = getattr(ks, "level_block", None)
    return lb is not None and len(lb) == len(ks.e)


def _reach(S, hubs):
    """The states that some spin matrix connects to one of the hubs, by the
    exact zeros of their rows and columns"""
    r = np.zeros(S[0].shape[0], dtype=bool)
    for s in S:
        r |= np.any(s[hubs] != 0, axis=0)
        r |= np.any(s[:, hubs] != 0, axis=1)
    return r


def _kondo_level_blocks(ks, eVs, occ, fin, S, real, Fcall, even):
    """The third-order Kondo sum of _kondo_hub_blocks on a spectrum whose
    levels carry the block of H they belong to (ks.level_block).

    R[h,f,m] holds S_hf and S_mh, so it is nonzero only for f and m both in
    the reach of h, the states a spin matrix connects to h. The hubs (every
    final state) are grouped by their block, and each group runs the hub
    sums on its reach only: the coefficients, the F and Theta tables and
    the matrix products are over the reach and not over the whole spectrum,
    and the rest is exact zeros. The reach is read off the zeros of the
    spin matrices themselves, so the labels only choose the groups: any
    grouping gives the same terms. Each (i,f,m) is still counted once, at
    its occupied i for the direct diagram and at its final f for the
    exchange one, as in _kondo_hub_blocks; nothing depends on the basis
    inside a level.

    With the full spin symmetry one hub per multiplet stands for its 2S+1
    members (_multiplet_weights); the partners f and m still run over every
    state."""
    label = np.asarray(ks.level_block)
    isocc = np.zeros(ks.dim, dtype=bool)
    isocc[occ] = True
    isfin = np.zeros(ks.dim, dtype=bool)
    isfin[fin] = True
    out = np.zeros(len(eVs))
    weight = _multiplet_weights(ks) if len(fin) >= SU2_HUBS else None
    ishub = isfin if weight is None else isfin & (weight > 0.)
    for b in np.unique(label[ishub]):
        hubs = np.nonzero(ishub & (label == b))[0]
        reach = _reach(S, hubs)
        # every term holds one occupied state, a hub (direct diagram) or a
        # partner (exchange diagram); without either the group adds nothing
        if not np.any(reach) or not (np.any(isocc[hubs]) or np.any(reach & isocc)):
            continue
        keep = reach.copy()
        keep[hubs] = True # the hubs index the rows of the local matrices
        L = np.nonzero(keep)[0]
        pos = np.full(ks.dim, -1, dtype=np.int64)
        pos[L] = np.arange(len(L))
        o = pos[np.nonzero(reach & isocc)[0]] # occupied partners
        fo = np.concatenate([o, pos[np.nonzero(reach & isfin & ~isocc)[0]]])
        hub_occ = pos[hubs[isocc[hubs]]]
        hub_fin = pos[hubs[~isocc[hubs]]]
        SL = [np.ascontiguousarray(s[np.ix_(L, L)]) for s in S]
        numba = ((len(hub_occ)*len(fo) + len(hub_fin)*len(o))*len(L)
                 >= NUMBA_ENTRIES)
        out += _hub_terms(ks, ks.e[L], ks.p[L], eVs, o, fo, hub_occ, hub_fin,
                          SL, real, Fcall, even, numba,
                          None if weight is None else weight[L])
    return out


def third_order_potential_dIdV(ks, eVs, Jrho_s, U, T0=1.0, omega0=20e-3,
                                Gamma0=5e-6, Fb=None, p_cut=P_CUT):
    """Third-order potential-scattering interference term, eq. "U-M"
    (the origin of the bias asymmetry in Fig. 3c/d), summed over both
    tunneling directions.

    The paper only spells out this term's electron-spin-averaged
    (unpolarized-lead) form via a worked S=1/2 example, not a general-S
    formula. This implementation extrapolates to general S by replacing
    eq. "3rd-normal"'s antisymmetric Levi-Civita triple product (which
    comes from the electron-spin trace of three s=sigma/2 operators,
    2*Tr[s_l s_k s_j] ~ i*eps_lkj) with the symmetric contraction
    2*Tr[I s_k s_j] = delta_kj that the electron identity at the outer,
    U-carrying vertex gives instead -- i.e. sum_k <i|Sk|m><m|Sk|i> =
    sum_k |<i|Sk|m>|^2, manifestly real. eq. "U-M"'s I_fi=delta_fi forces
    the impurity to return to its initial state (elastic), collapsing the
    i,f,m sum to a two-state i,m loop.

    The direct and exchange diagrams enter with OPPOSITE signs,
    F(eV-eps_im) - F(eV+eps_im), not the summed combination the Kondo term
    has (with f = i the exchange log F(eV - (e_f - e_m)) is F(eV+eps_im),
    the paper's eq. 25 argument, so this term is unaffected by the
    2026-09-26 change to the Kondo term) -- see the module docstring for
    why (a symmetric electron trace
    leaves the hole-like sign flip of the reversed order uncompensated),
    and the paper's Fig. 3c (arXiv v1: Fig. 7c), where the 121u and 121uR
    curves are mirror images of opposite sign and their sum is smooth
    through zero bias. Two consequences: the m=i term cancels identically
    (no zero-bias spike), and the whole term vanishes at B=0, so the
    zero-field Kondo peak keeps its position and symmetry at U!=0 (the
    paper's Fig. 3d/7d at 0 T is exactly symmetric, peak 1.39 at eV=0).

    NUMBERS CHANGED on 2026-09-12: this term used F(eV-eps_im)+F(eV+eps_im)
    before, which (i) kept a spurious m=i contribution, a sign(eV)*F(eV)
    spike at zero bias that shifted and tilted the zero-field peak
    (measured on the paper's own Fig. 7d parameters: peak at -0.2 mV
    instead of 0, 1.47 instead of 1.39, tails 1.156/1.052 instead of
    1.145/1.135), and (ii) gave the exchange diagram the wrong sign, so
    the field-split step asymmetry at 10 T came out ~0.27 in the paper's
    units against ~0.06 in its Fig. 7d. Every U!=0, order=3 result from
    before this date is not comparable (U=0 and order=2 are untouched).

    The two tunneling directions also enter with OPPOSITE signs, as
    h(eV)-h(-eV) -- eq. "asym_U": "the conductance for processes that
    include potential scattering changes its sign when inverting the
    tunneling direction". The result is therefore odd in eV (in particular
    exactly 0 at eV=0), which is precisely the bias-asymmetric lineshape
    of Fig. 3c (its "sum" curve is antisymmetric about zero bias) and the
    source of the asymmetry in Fig. 3d.

    The F arrays are made for blocks of bias points of about CHUNK_ENTRIES
    entries, and when F is even (EVEN_TOL) the two arrays at eV serve the
    -eV direction too.

    Fb: see third_order_kondo_dIdV's docstring -- pass the same FBuilder
    to both to avoid rebuilding its expensive tabulation twice. Ignored at
    ks.T==0 (uses the closed-form F0 instead)."""
    _require_full_matrices(ks, "third_order_potential_dIdV")
    eVs = np.asarray(eVs, dtype=float)
    occ = _occupied_states(ks, p_cut) # initial states i that carry weight
    p = ks.p[occ]
    # loop[i,m] = sum_k |<i|Sk|m>|^2, first axis over occ
    if _has_blocks(ks):
        # the same sum one component at a time: the stacked (dim, dim, 3)
        # complex copies cost 2.4 GB at 4096 states, which only the block
        # route reaches
        loop = sum(np.real(np.asarray(s)[occ, :]*np.asarray(s)[:, occ].T)
                   for s in (ks.Sx, ks.Sy, ks.Sz))
    else:
        Xi = np.stack([ks.Sx, ks.Sy, ks.Sz], axis=-1) # Xi[a,b,alpha]=<a|S_alpha|b>
        loop = np.real(np.einsum('imk,mik->im', Xi[occ, :, :], Xi[:, occ, :]))
    eps_im = ks.e[None, :] - ks.e[occ, None] # eps_im[i,m] = e_m - e_i
    Fcall = _get_F(ks, omega0, Gamma0, Fb)
    even = _F_is_even(ks, Fcall) # see EVEN_TOL
    dim, nocc = ks.dim, len(occ)
    if _has_blocks(ks):
        # only the pairs (i,m) the spin operators connect, as one row: every
        # other loop is an exact zero, and its two F values the costly part
        nz = np.nonzero(loop)
        loop, eps_im = loop[nz][None, :], eps_im[nz][None, :]
        p, nocc, dim = np.ones(1), 1, len(nz[0])
        p_pairs = ks.p[occ][nz[0]]
        loop = loop*p_pairs[None, :]
    chunk = max(1, int(CHUNK_ENTRIES)//max(1, 2*nocc*dim)) # biases per pair of F arrays

    def weighted(v):
        Fim = Fcall((v[:, None, None] - eps_im[None, :, :]).ravel()).reshape(len(v), nocc, dim)
        Fmi = Fcall((v[:, None, None] + eps_im[None, :, :]).ravel()).reshape(len(v), nocc, dim)
        # direct MINUS exchange: the m=i (eps_im=0) terms cancel here
        return np.einsum('i,im,eim->e', p, loop, Fim - Fmi, optimize=True)

    total = np.empty(len(eVs))
    for s0 in range(0, len(eVs), chunk):
        v = eVs[s0:s0+chunk]
        if even:
            # F(-v - eps) = F(v + eps) and F(-v + eps) = F(v - eps), so the -v
            # direction is minus the same sum: two F arrays serve both
            w = weighted(v)
            total[s0:s0+len(v)] = w*_theta_raw(ks, v) + w*_theta_raw(ks, -v)
        else: # eq. "asym_U": the sign flips with the direction
            total[s0:s0+len(v)] = (weighted(v)*_theta_raw(ks, v)
                                   - weighted(-v)*_theta_raw(ks, -v))
    return 4*np.pi*T0**2*Jrho_s*U*total
