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
takes the same factor (env_eps of nrgsu2.spectral_poles), the same mesh
of a gapped bath and the same subgap peaks, so Route A runs on
multiplets when the shell has the spin symmetry (su2="auto"), with the
curves of the abelian route to rounding.

The decision. Route A serves a particle-hole symmetric band. The flat
band of wilsonchain.wilson_chain(band=(-D, D)) is one by construction,
and that is the record we take the route from, never a tolerance. Its
eps_n are rounding (about 1e-15 of t_n), and we drop them. The largest
|eps_n|/|t_n| dropped goes to the info, and a value above EPS_ROUNDING
raises: that band needs Route B (routeb_poles), which keeps the
fermion parity only.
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

Clusters and the public entry (phase 3). A fermion cluster takes one
sign s_i per orbital (nrgspectral.dense_cluster_blocks with sublattice=,
cluster_pairing_poles): the cluster is rotated by a local unitary, its
rotated H must conserve the c charge (a symmetric Anderson level, a
bipartite particle-hole symmetric cluster), and the chain takes the sign
opposite to the hybridizing orbital on its first site. The vertex of a
tip orbital sum_i w_i d^dag_{i s} is the half sum of the spectrum of
sum_i w_i c^dag_{i s} at w and that of sum_i s_i w_i c^dag_{i -s} at -w;
for d^dag + q f^dag_0 the second is the vertex at -q. On spin multiplets
(su2="auto", nrgsu2) the run takes env_eps, the mesh and the peaks as
the abelian one. ysr.get_stm_spectrum(submode="NRG") on a chain with a
gap is chain_stm_spectrum, which reads the model from what the builder
recorded (chain_model): Route A on a recorded band, Route B on a lead
given by hand. These were checked against dense ED of the
physical model (tests/test_nrg_pairing_cluster.py), against the abelian
labels (tests/test_nrg_pairing_su2.py), and against DMRG sector solves
on 20 sites (tests/test_nrg_pairing_stm.py).

The output with a gap (phase 2, sections 3 and 5 of the plan). Below
Delta the rotated chain is a band insulator, so a later site moves a
subgap level only at second order in t_n over the gap. The chain stops
at stop_gap*Delta (STOP_GAP = 1/50, the value of Zitko), and at T > 0 at
the smaller of that and T/100. A state of the last shell is bound when
it lies below the lowest state of the other parity (2Sz mod 2) plus
Delta, the threshold of a continuum state with one quasiparticle more
(bound_counts). So a bound level can sit above Delta, and every
transition between two bound states is inside the gap.

Three checks guard the subgap levels. The drift is the change of every
state at an end of a peak with more than PEAK_WEIGHT of the sum rule,
between the last shell and the one two before, matched by label, over
Lambda^2 - 1 and in units of Delta. Below the gap a level converges at
least geometrically, its error falling by Lambda^2 over two sites, so
the drift estimates the error of the last shell, and from above, since
the convergence is faster. It is warned above DRIFT_TOL. On 12 models
(one and two spins, ferromagnetic and antiferromagnetic, near the edge
and deep) at four twists and keep 300, against chains of 28 sites, no
chain was silent with a line off by more than 1e-4 Delta, at stops from
Delta/5 to Delta/50, and at the default stop the silent ones were within
3e-6 Delta. The drift also warns on chains whose lines are within 1e-4
Delta: 4, 12 and 20 of 48 at Delta/30, Delta/10 and Delta/5.
Second, when the lowest state of the other parity is not bound the chain
resolves no subgap state: a level bound by less than xi_min^2/(2 Delta),
the lowest quasiparticle of the chain, cannot be told from the
continuum. Then E_sub is None, with a warning, and the certificate keeps
the distance of that state to its threshold (edge) and that resolution.
Third, such a level can be bound on one chain parity and not on the
other, so the number of bound states of the last shell and of the one
before is compared, for the parity the peaks at T = 0 end on and, at
T > 0, for both once the other parity is populated above PEAK_WEIGHT.
Two spins at JK = 0.3 and Js = 0.5 have a level bound by 1.3e-5 Delta,
below the resolution 2e-4 Delta of the default stop, and all four twists
warn there. A shell below Lambda Delta that keeps less than 2 Delta may
cut a bound state, since every bound level lies below low[1 - p] + Delta
<= 2 Delta, and this is warned too. It does not see the plain truncation
of the shells above the gap: one spin at JK = 0.3 and keep 80 has E_sub
2.4e-4 Delta off, already on the shell at Delta/2, and the check is
silent there.

The spectrum comes in three parts. The subgap peaks are the poles
between two bound states of the last shell, read there with their
labels and never binned, since a bound state is never discarded. The
in-gap background is every other pole inside the gap, on GAP_BINS
linear bins; at T = 0 its weight, the sum of |W| over the bins, is a
certificate (1e-9 to 5e-6 of the sum rule at keep 300 on four models,
warned above INGAP_TOL), at T > 0 it is physics. The
continuum is binned on a logarithmic mesh of xi = sqrt(w^2 - Delta^2)
and broadened in xi with the log-Gaussian of ysrtk.zaverage (b = 0.4,
nz = 4 by default, the values of zaverage). There is no floor as in
nrgspectral.curve, since inside a gap the curve below omega_N is zero.
At T = 0 the curve is the continuum, with the peaks as a list or as
Lorentzians of half width delta_sub; at T > 0 it is dI/dV with the
Fermi function of a normal tip, the continuum convolved in xi, and the
peaks and the background in closed form. The mesh of xi needs 1000
bins per decade at b = 0.4: with 200 a pole moves by up to half a bin,
1.2%, and the curve by 1e-2.

The keep window. The continuum converges in keep more slowly than on a
metal, and not monotonically. At J = 0 against the BdG poles of the same
chains (14 sites, Delta = 0.01, nz = 4) the error is 1e-2 of the peak at
keep 300 (1.6e-3 at Delta = 0), 2.5e-3 at 600, 5.5e-4 at 800, 1000 and
2000, and 2.3e-3 to 3.3e-3 from 1200 to 1600, up to 7e-3 on one twist.
The reason is the gap. Below it the kept window of a shell does not fall
with omega_n but stays at a few Delta, so the weight of a quasiparticle
at several Delta is not counted on the shell of its scale, it is counted
all at once on the late shell where the window first falls below it.
There its partners, the same state with one more quasiparticle on the
new site, lie about Delta above it, and when they were above the window
of the shell before, its energy comes out too high by about
t_{n+1}^2/Delta. On the twist z = 1/2 the one pole between 4 and 15
Delta is at 7.876 Delta; keep 1000 counts it on shell 10 at 7.876, keep
1500 on shell 11 at 7.891, a shift of 0.2% in xi that moves the curve by
4e-3 of the peak through the kernel. Which shell counts it moves with
keep, hence the windows. A cut moved up to the next gap of 0.5 omega_n
in the spectrum of the shell, tried and not kept, cured z = 1/2 at keep
1500 but not z = 1/4 there or z = 1/2 at 1200, with up to 1.5 times the
states, and a gap of 0.1 omega_n changed nothing. So this is the
truncation of the route, with no cheap cure in the cut.
pairing_spectrum(keep_check=True) compares with the
curve at keep/2, which follows the error inside a window (3.8e-3 against
3.3e-3 at keep 1500) and reads the worse curve of keep 500 at keep 1000
(9e-3 against 5.5e-4). The 5.5e-4 left at keep 800, 1000 and 2000 does
not move with keep, and keep/2 does not see it (8e-6 at keep 2000). On the zp mesh the error against the BCS density is 2.3e-3
to 3.8e-3 from keep 800 to 2000 (7.4e-3 at 500). So keep is 1000 by
default.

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
under truncation the half sum is its curve to 3e-14 of the peak. With
the gap: at J = 0 the curve is the BdG density of the same chains (5.5e-4
to 3.3e-3 of the peak from keep 800 to 2000, nz = 4), and on the zp mesh
the BCS density from xi = 0.1 Delta to 0.1 D, point by point (2.3e-3 to
3.8e-3 from keep 800 to 2000, at a few Delta; 7e-4 at 0.1 Delta) and its window through the Fermi function
at T > 0 (2.5e-3 of the peak); a classical spin gives the BdG level of
the same chain (7e-7 Delta) and the Shiba energy over two twists (5.5e-4
Delta); the subgap energy is that of ysr.subgap_energies on the same
eight sites (1.7e-13); and the three parts add to the sum rule at T = 0
and T > 0 (1e-12). As a measurement (docs/nrg_pairing_delta_c.py), the
parity crossing gives Delta_c/T_K(W) = 3.940 over four twists on zp at
rho J = 0.1, against the 3.938 of DMRG.

Route B (phase 4 of the plan): the physical chain, with the labels
(Q mod 2, 2Sz), for what Route A cannot take, a band that is not
particle-hole symmetric (eps_n != 0, a dos that is not even), potential
scattering, an Anderson level at any eps_d (routeb_poles,
routeb_anderson_poles). The pairing changes Q by two, so only the parity
of Q is left; the engine adds the labels modulo 2 in the first entry and
puts Delta (pair + h.c.) of every added site into the step
(nrgspectral.iterate with delta), and the start shell holds it on site 0
(routeb_shell, anderson_shell). The vertex is the physical one, with no
half sum and no constant. A later site keeps its gap at every scale, so
the full density matrix at T > 0 counts it whole, eps_k N + Delta
(pair + h.c.) (site_log_partition), and two sites below the gap add their
local pair state, of even parity, so the partner of a level in the drift
has the same label. The route is chosen from the record of the chain
(pairing_route), and pairing_spectrum takes route="auto": the flat band
with no dos and no potential scattering goes to Route A, the rest to
Route B. At Delta = 0 Route B passes nothing of the gap, and its run on
the abelian labels (su2=False) is nrgspectral.chain_poles bit for bit
(on multiplets, the default at zero field, the same to rounding). There
every later site counts with
4 states at zero energy, the rule of the normal route, while any Delta
!= 0 counts eps_k as well, so on an asymmetric band at T > 0 the result
jumps at Delta = 0 (9.7e-5 of the resolvent at n = 14, keep 100,
T = 1e-2): this is the neglect of eps_k on the normal route, not an
error of Route B. What was checked
(tests/test_nrg_pairing_routeb.py): with no truncation on three sites of
an asymmetric band, one spin or two with U, a field, potential
scattering, and an Anderson level with the vertex d^dag + q f^dag_0, the
spectrum, the poles and the sum rule are those of the dense physical H to
1.1e-13 of the resolvent at T = 0 and T > 0; a decoupled tail with
eps_k != 0 at T > 0 is
exact to 6e-15 and 1.9e-3 off without eps_k in its partition function;
on the flat band the two routes give one curve, one subgap energy and
one drift and edge, to 2e-12 of the peak and 2e-15 Delta from keep 100
to 2000, one spin and two; at J = 0 on an
asymmetric band the curve is that of the BdG poles of the same chains,
2.5e-3 of the peak at keep 800 and 1000. The blocks are larger: on one
spin at Delta = 0.1 the sum of d^3 of the eigensolver is 7.7, 8.5 and
9.2 times that of the abelian Route A at keep 400, 1000 and 2000, and
the time 1.4, 3.2 and 4.7 times with a field (0.8, 6.0 and 35.9 s per
two twists at T = 0, one core). At B = 0 Route A runs on multiplets, and
Route B takes 2.0, 8.1 and 18.3 times its time.

Route B on multiplets (phase 5). With no field the pairing is a spin
scalar, so the labels (Q mod 2, 2S) hold multiplets and nrgsu2 runs Route
B as it runs the normal chain: the empty and the doubly occupied
singlet of a new site join one block, and the pairing is delta times the
identity between them, with no new coefficient (the SPSU2 symmetry of
NRG Ljubljana keeps the tables of the normal case without the charge
label). su2="auto", the default, takes it where the start shell carries
the total S^+ (routeb_shell, anderson_shell,
nrgspectral.fermion_impurity_shell with parity=True) and no field;
su2=False is the abelian route.

A Josephson junction (junction_poles, junction_spectrum,
josephson_current). A fermion cluster whose orbitals couple to two or
three leads, lead c with the pairing Delta_c f^dag_up f^dag_dn +
conj(Delta_c) f_dn f_up on all its sites, Delta_c = |Delta_c|
exp(i phi_c). Only the differences of the phases are physical. It is
Route B with a complex delta per site (nrgspectral.iterate, the complex
pass), on both routes. The start shell holds the cluster and the first
site of each lead (_junction_start), so the bond of lead c,
(i tD_c/2) sum_s (d^dag_cs f_c0s - h.c.), is a static observable of
shell 0, whose expectation value by the full density matrix is
dF/dphi_c, the Josephson current in units of 2e/hbar.

The charge rotation of a junction (josephson_current). With one sign
s = +1 or -1 per orbital and per site, opposite at the two ends of every
hopping, T^+ = sum s f^dag_up f^dag_dn and T^z = sum (n - 1)/2 are a
charge SU(2) that leaves every hopping as it is. The rotation by pi/2
about x, T^y -> T^z and T^z -> -T^y, turns the pairing of a site into

    Delta f^dag_up f^dag_dn + h.c. ->
        Re(Delta) (f^dag_up f^dag_dn + h.c.) - s Im(Delta) (n - 1),

and the current of the bond of lead c into

    (tD_c s_c/2) (d^dag_up f^dag_dn + f^dag_up d^dag_dn + h.c.),

s_c the sign of d_c, both real. So when the cluster commutes with the
rotation (_charge_signs) and the bands are flat (eps_n = 0), the pass is
real, with the same spectrum on every shell, the same cut and the same
labels, and it takes 0.42 of the time of the complex one (keep 600).
"""

import warnings

import numpy as np

from . import capabilities, nrgspectral, nrgsu2, wilsonchain
from .nrgthermo import _NLOC, _S2LOC, _shifted

EPS_ROUNDING = 1e-10 # Route A drops eps_n of the band up to this |eps_n|/|t_n|
STOP_GAP = 1.0/50.0 # the chain stops at stop_gap*Delta (section 3 of the plan)
GAP_BINS = 2000 # the linear bins of the in-gap background over (-Delta, Delta)
XI_FLOOR = 1e-4 # the lowest bin of xi, in units of Delta
DRIFT_TOL = 1e-4 # error of a peak level, from the last shell and the one two before
PEAK_WEIGHT = 1e-6 # a subgap peak below this share of the sum rule carries no weight
INGAP_TOL = 1e-4 # the in-gap background at T = 0, over the sum rule
KEEP_SUB_TOL = 1e-4 # E_sub_mean at keep against keep/2, over Delta
# the same two checks for junction_spectrum: two leads converge far more
# slowly in keep than one bath, and at the default keep 1600 the subgap
# level moved by 1e-3 to 3e-3 Delta between keep and keep/2 (about 1% of the
# Andreev level) and the in-gap background was 7e-5 to 2e-4 of the sum
# rule, on a level at and off its symmetric point and on a doublet
JUNCTION_SUB_TOL = 1e-2
JUNCTION_INGAP_TOL = 1e-3
PEAK_MERGE = 1e-9 # subgap peaks closer than this, in units of Delta, are one
CONT_POINTS = 8 # points per T of the w grid of the thermal continuum
DENSITY_ENTRIES = 1 << 22 # points times poles of one block of the kernel (32 MB)
# the engine operators whose spectra at w and at -w make X_a (module docstring)
MIRROR = {"tip": {"up": "dn(-U)", "dn": "up(-U)"},
          "ldos": {"up": "dn", "dn": "up"}}


def _eps_ratio(eps, t, D=1.0):
    """The largest |eps_n|/|t_n| of a real chain, t_n the larger hopping
    next to site n (D for a chain of one site), inf for an eps_n != 0 next
    to hoppings that are all zero: what Route A drops (rotated_chain)."""
    eps = np.real(np.asarray(eps)).astype(float)
    t = np.real(np.asarray(t)).astype(float)
    ta = np.abs(t)
    ref = (np.maximum(np.append(ta, 0.0), np.append(0.0, ta)) if len(t)
           else np.array([abs(D)]))
    a = np.abs(eps)
    ratio = np.divide(a, ref, out=np.where(a > 0.0, np.inf, 0.0),
                      where=ref > 0.0)
    return float(np.max(ratio))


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
    dropped = _eps_ratio(eps, t, D)
    if not dropped <= EPS_ROUNDING:
        raise ValueError("the rotated frame (Route A) needs a particle-hole "
                         "symmetric band, eps_n = 0, but this chain has "
                         "|eps_n|/|t_n| = %.3g, above rounding (EPS_ROUNDING"
                         " = %g); such a band needs Route B, "
                         "routeb_poles, or pairing_spectrum(route=\"B\")"
                         % (dropped, EPS_ROUNDING))
    s = (-1.0)**np.arange(len(eps))
    Delta = float(Delta)
    # 0.0 - x: a zero gap gives +0.0, the eps of a normal chain to the bit
    return 0.0 - Delta*s, t.copy(), Delta*float(np.sum(s)), dropped


def _xxz_shell(ns, site, Js, JK, Jz, B, U, eps0, omega, operators, pair=0.0,
               mod=None, project=None, spin=False, S=None, Dz=0.0):
    """The start shell of spin_cluster_shell (S and Dz are its own) with the exchange
    Jz S^z s^z_0 + JK (S^x s^x_0 + S^y s^y_0) of the spin under the tip
    (Jz = JK is the isotropic one, JK = 0 the Ising one). Route B passes
    pair, the pairing pair (f^dag_up f^dag_dn + h.c.) on the Wilson site,
    and mod=2, the labels (Q mod 2, 2Sz); project is that of
    spin_cluster_shell. spin=True (with project None) attaches the total
    S^+ of the shell (start.Sp), for the route on multiplets."""
    ns = int(ns)
    site = ns - 1 if site is None else int(site)
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(ns, Js, B, S=S, Dz=Dz)
    Szs, Sps = Sz[site], Sp[site]
    if project is not None:
        Hc, Szs, Sps, s2 = nrgspectral._project_cluster(Hc, Szs, Sps, s2,
                                                        int(project))
    m, I4 = Hc.shape[0], np.eye(4)
    cl = nrgspectral._local_site()
    c = {s: np.kron(np.eye(m), cl[s]) for s in (1, -1)}
    nloc = c[1].T @ c[1] + c[-1].T @ c[-1]
    szl = 0.5*(c[1].T @ c[1] - c[-1].T @ c[-1])
    spl = c[1].T @ c[-1]
    S_z, S_p = np.kron(Szs, I4), np.kron(Sps, I4)
    S_m = S_p.T
    H = (np.kron(Hc, I4) + eps0*nloc + Jz*(S_z @ szl)
         + 0.5*JK*(S_p @ spl.T + S_m @ spl))
    one = np.eye(4*m)
    cd = {s: c[s].T for s in (1, -1)}
    if pair != 0.0: # f^dag_up f^dag_dn of the Wilson site, no sign
        pr = cd[1] @ cd[-1]
        H = H + pair*(pr + pr.T)
    if operators == "tip":
        ops = {"up": 0.5*(cd[1] @ (U*one + S_z) + cd[-1] @ S_p),
               "dn": 0.5*(cd[1] @ S_m + cd[-1] @ (U*one - S_z))}
    else:
        ops = {"up": cd[1], "dn": cd[-1]}
    labels = [_shifted((0, int(s2[k])), (_NLOC[a], _S2LOC[a]), mod)
              for k in range(m) for a in range(4)]
    info = dict(ns=ns, site=site, Js=Js, JK=JK, Jz=Jz, B=B, U=U, eps0=eps0,
                operators=operators, S=S, Dz=Dz)
    if mod is not None:
        info.update(pair=pair, project=project)
    shift = {"up": (1, 1), "dn": (1, -1)}
    if spin:
        if project is not None:
            raise ValueError("the total S^+ of a projected cluster is not "
                             "built; spin=True takes project=None")
        Splus = np.kron(sum(Sp), I4) + spl
        return nrgsu2._dense_spin_shell(H, labels, c, ops, shift, Splus,
                                        omega, info, mod=mod)
    return nrgspectral._shell_from_dense(
        H, labels, c, ops, shift, omega, info=info, mod=mod)


def pairing_shell(Delta, ns=1, site=None, Js=0.5, JK=0.2, B=0.0, U=0.0,
                  omega=1.0, operators="tip", project=None, Jz=None,
                  spin=False, S=None, Dz=0.0):
    """An internal building block of pairing_poles, which is the entry
    point: this shell does not see the chain, so the check of eps in
    rotated_chain does not apply to it.

    The start shell of Route A: nrgspectral.spin_cluster_shell of the
    spins and the first Wilson site, with its onsite energy -Delta, and
    for operators="tip" two more operators, A_up and A_dn at -U
    ("up(-U)", "dn(-U)"), next to those at U ("up", "dn"). The vertex is
    linear in U, so A_s(-U) = A_s(U) - U c^dag_{0 s}, formed block by
    block from the annihilators of the shell. The other keywords are
    those of spin_cluster_shell. Jz (None: JK) is the exchange along z,
    so Jz with JK = 0 is the Ising exchange of a classical spin
    (project is not taken then). spin=True (with Jz and project None)
    builds the same shell with nrgsu2.spin_cluster_shell, which also
    holds the total S^+ (start.Sp) for the route on multiplets; E, F and
    the operators are those of nrgspectral to the bit."""
    if Jz is None and spin and project is None and \
            not nrgspectral._anisotropic(int(ns), S, Dz):
        # nrgsu2.spin_cluster_shell, through the function behind the
        # decorator of its row (this route has a row of its own)
        ns = int(ns)
        if not 1 <= ns <= nrgspectral.MAX_START_SPINS:
            raise ValueError("pairing_shell: 1 <= ns <= %d, got %r"
                             % (nrgspectral.MAX_START_SPINS, ns))
        site = ns - 1 if site is None else site
        if site != int(site) or not 0 <= site < ns:
            raise ValueError("site must be one of the spins 0..%d, got %r"
                             % (ns - 1, site))
        site = int(site)
        Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(ns, Js, B, S=S)
        eps0 = 0.0 - float(Delta)
        start = nrgsu2.cluster_shell.__wrapped__(
            Hc, s2, Sz[site], Sp[site], sum(Sp), JK=JK, U=U, eps0=eps0,
            omega=omega, operators=operators,
            info=dict(ns=ns, site=site, Js=Js, JK=JK, B=B, U=U, eps0=eps0,
                      operators=operators, project=None, S=S))
    elif Jz is None:
        start = nrgspectral.spin_cluster_shell(
            ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
            eps0=0.0 - float(Delta), omega=omega, operators=operators,
            project=project, S=S, Dz=Dz)
    else:
        if project is not None:
            raise ValueError("project is not taken with Jz")
        start = _xxz_shell(ns, site, Js, JK, float(Jz), B, U,
                           0.0 - float(Delta), omega, operators, S=S, Dz=Dz)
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


def bound_counts(e, Delta):
    """The bound states of a shell: {lab: count}, the first count states
    of each label (its energies e[lab] ascend, relative to the ground of
    the shell). A state of the parity p (2Sz mod 2, the fermion parity
    with every spin one electron) is bound when it lies below the lowest
    state of the other parity plus Delta, the threshold of a continuum
    state with one more quasiparticle, less GAP_EDGE Delta: an odd chain
    has a level at zero energy and so a quasiparticle at exactly Delta,
    which rounding puts on either side of the threshold. A parity absent
    from the shell leaves the threshold of the other at Delta."""
    low = {}
    for lab, v in e.items():
        if len(v):
            p = lab[1] % 2
            low[p] = min(low.get(p, np.inf), float(v[0]))
    thr = {p: low.get(1 - p, 0.0) + Delta*(1.0 - nrgspectral.GAP_EDGE)
           for p in (0, 1)}
    return {lab: int(np.sum(v < thr[lab[1] % 2])) for lab, v in e.items()}


def _bound_levels(e, Delta):
    """The energies of the bound states of a shell, ascending, and their
    labels."""
    k = bound_counts(e, Delta)
    pairs = sorted((float(v[i]), lab) for lab, v in e.items()
                   for i in range(k[lab]))
    return np.array([x for x, _ in pairs]), [lab for _, lab in pairs]


def _parity_split(e):
    """E_odd - E_even of a shell: the lowest energy of odd 2Sz minus that
    of even 2Sz (for one spin 1/2 the E_ysr of ysr.subgap_energies)."""
    low = {0: np.inf, 1: np.inf}
    for lab, v in e.items():
        if len(v):
            low[lab[1] % 2] = min(low[lab[1] % 2], float(v[0]))
    return low[1] - low[0]


def _physical_peaks(r, pairs):
    """The subgap peaks of X^dag_a for every tip spin a: those of A_a at w
    and those of the mirrored operator at -w, with the two states swapped,
    every weight halved (module docstring); pairs {a: (A_a, mirror)} names
    the two engine operators. On Route B the mirror is None: the engine
    operator A_a is X^dag_a itself, and its peaks are taken as they are,
    with their whole weight. Arrays omega, weight, spin and the labels
    and indices of the final and the initial state, "final" and
    "initial" with the labels (Q~, 2Sz) of the abelian route, and
    "final_multiplet" and "initial_multiplet" with the labels (Q~, 2S)
    of the route on multiplets (r.su2), whose peaks are between
    multiplets and carry the weight of all their members. On Route B the
    first entry of every label is Q mod 2: (Q mod 2, 2Sz) and
    (Q mod 2, 2S)."""
    rows = []
    for a, (p, m) in pairs.items():
        terms = ((p, 1.0),) if m is None else ((p, 1.0), (m, -1.0))
        half = 1.0 if m is None else 0.5
        for name, sign in terms:
            for pk in r.peaks.get(name, ()):
                for k in range(len(pk["weight"])):
                    f = (pk["out_label"], int(pk["out_index"][k]))
                    i = (pk["in_label"], int(pk["in_index"][k]))
                    if sign < 0:
                        f, i = i, f
                    rows.append((sign*float(pk["omega"][k]),
                                 half*float(pk["weight"][k]), a, f, i))
    rows.sort(key=lambda x: x[0])
    tag = "_multiplet" if getattr(r, "su2", False) else ""
    return {"omega": np.array([x[0] for x in rows]),
            "weight": np.array([x[1] for x in rows]),
            "spin": [x[2] for x in rows],
            "final" + tag: [x[3] for x in rows],
            "initial" + tag: [x[4] for x in rows]}


def _merged(omega, weight, tol):
    """Poles closer than tol summed into one line at their weighted mean
    (at the plain mean when the weights cancel)."""
    if len(omega) == 0:
        return np.zeros(0), np.zeros(0)
    o = np.argsort(omega)
    w, W = np.asarray(omega)[o], np.asarray(weight)[o]
    cid = np.cumsum(np.concatenate([[0], np.diff(w) > tol]))
    tot = np.bincount(cid, weights=W)
    mean = np.bincount(cid, weights=w)/np.bincount(cid)
    return mean, tot


@capabilities.experimental("stm.nrg_pairing")
def pairing_poles(ns=1, n=20, site=None, Js=0.5, JK=0.2, Delta=0.1,
                  Lambda=4.0, D=1.0, B=0.0, z=0.0, mesh="mean", wilson=None,
                  U=0.0, keep=400, T=0.0, operators="tip", project=None,
                  Jz=None, bins_per_decade=None, gap_bins=GAP_BINS,
                  stop_gap=None, check=True, su2="auto", S=None, Dz=0.0,
                  **kwargs):
    """Poles of the STM spectrum of ns spins on the Wilson chain of a
    flat BCS band with the gap Delta, by Route A (module docstring). S
    (1/2 by default) and the anisotropy Dz (S^z)^2 are one value, or one
    per spin. The
    keywords are those of nrgspectral.chain_poles, with Delta added: the
    chain is wilsonchain.wilson_chain(n, Lambda, (-D, D), z, mesh), or
    wilson=(eps, t), and extra keywords go to nrgspectral.spectral_poles.
    Jz (None: JK) is the exchange along z, so JK=0 with Jz is a classical
    spin (pairing_shell).

    The poles are raw by default (bins_per_decade=None). With
    bins_per_decade they are binned on the mesh of a gapped bath
    (nrgspectral._gap_index): gap_bins linear bins inside |w| < Delta and
    bins_per_decade logarithmic bins in xi = sqrt(w^2 - Delta^2) outside,
    from XI_FLOOR*Delta (w_min) up. At Delta != 0 the poles between two
    bound states of the last shell (bound_counts) are the subgap peaks,
    kept apart and never binned: a bound state is never discarded, so all
    the weight of a peak sits there.

    stop_gap (None: every site of the chain) stops the chain at the first
    shell below stop_gap*Delta, and at T > 0 below the smaller of that and
    T/100; pairing_spectrum passes STOP_GAP. With it, a chain that ends
    before the stop and a drift of the bound levels above DRIFT_TOL warn
    (check=True), both naming stop_gap.

    With wilson= there is no record of the band, and the check of its eps
    (rotated_chain) is the only guard of the route. The full density
    matrix at T > 0 counts the staggered energies of the later sites
    (spectral_poles, env_eps).

    su2 picks the route of the engine, as in nrgspectral.impurity_poles:
    "auto" (the default) runs on spin multiplets (nrgsu2) when the shell
    has the spin symmetry (B = 0, Jz and project None) and no keyword
    asks for what that route does not take (store other than "lean",
    device, flip=False), and on the abelian labels otherwise; True raises
    where "auto" falls back, and False is the abelian route. The two give
    the same curves to rounding at equal keep (keep counts states on
    both), and the same certificates; only the peaks one by one differ,
    since on multiplets a peak is a pair of multiplets.

    Returns omega, weight, info: the poles of
    sum_a A_X,a(w) = sum_a sum_ij (p_i + p_j) |<i|X^dag_a|j>|^2
    delta(w - E_i + E_j), the spectrum of nrgspectral.chain_poles with
    the physical vertex, the subgap peaks included. info holds
    - route: "A", and Delta;
    - by_spin: {"up": (omega, weight), "dn": (omega, weight)}, each tip
      spin alone, the peaks included;
    - peaks: the subgap peaks one by one (omega, weight, spin, and the
      final and initial states as (label, index) of the last shell, under
      "final" and "initial" with the labels (Q~, 2Sz) on the abelian
      route, and under "final_multiplet" and "initial_multiplet" with the
      labels (Q~, 2S) of the multiplets on the route on multiplets), and
      subgap: the same merged into lines (omega, weight);
    - su2: whether the engine ran on spin multiplets;
    - parts: the three parts of the spectrum, "peaks" (the subgap lines),
      "background" (every other pole with |w| < Delta, omega and weight)
      and "continuum" (|w| >= Delta: omega, weight, xi and the side, the
      sign of w);
    - bound: the bound levels of the last shell (energy above its ground,
      label (Q~, 2Sz)); E_parity: E_odd - E_even of the last shell, the
      lowest energy of odd 2Sz minus that of even 2Sz, and E_sub its
      absolute value, the energy of the subgap excitation, or None when
      that state is not bound (a warning, module docstring);
    - certificate: drift (the estimated error of the subgap levels that
      carry weight, over Delta: their change between the last shell and
      the one two before over Lambda^2 - 1, module docstring; inf when
      one has no partner, 0 with no weighted peak), edge (the lowest
      state of the other parity minus its threshold Delta, over Delta,
      positive when it is not bound; None with both parities in the
      ground manifold) and edge_resolution (xi_min^2/(2 Delta^2), the
      binding a level needs to be resolved), count_change (the parities
      whose number of bound states differs between the last shell and
      the one before), ingap (the sum of |W| of the background over the
      sum rule), elastic (the weight within DEG_TOL omega_N of w = 0 over
      the sum rule), parities (the values of 2Sz mod 2 in the ground
      manifold of the last shell), kept_bound (the lowest kept energy
      over Delta on the shells below Lambda Delta, which must exceed 2
      for no bound state to be cut), bound_top (the highest bound level
      of the last shell over Delta), xi_min (omega_N, the smallest xi the
      chain resolves), emax_last (the highest kept energy of the last
      shell over Delta), stop_omega and reached (whether the chain got
      there);
    - weights: peaks, background and continuum, which add up to total;
    - sum_rule: sum_a Tr[rho {X_a, X^dag_a}] on the start shell, and
      total, the sum of the weights, equal to it up to rounding;
    - constant: C of the last shell, Delta times the sum of (-1)^n over
      its sites, and E0: the physical ground energy of every shell, the
      engine's plus its C;
    - eps_dropped: the largest |eps_n|/|t_n| of the band dropped;
    - eps, t: the rotated chain, eps[0] = -Delta on site 0;
    - result: the nrgspectral.NRGSpectrum of the run with the engine
      operators (by_operator without the peaks, peaks, levels of every
      shell, spectrum and labels (Q~, 2Sz) of the last shell, relative
      to its ground energy, and the rest)."""
    for key in ("shells", "env_eps", "gap", "gap_bins", "bound"):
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
    _refuse_slopes(kwargs, "pairing_poles")
    ec, t, _, dropped = rotated_chain(eps, t, Delta, D=D)
    gap = abs(float(Delta)) # the sign of Delta is a gauge
    stop_omega = _stop_omega(kwargs, stop_gap, gap, T)
    omega = np.sqrt(Lambda)*abs(t[0]) if n > 1 and t[0] != 0 else D
    start = pairing_shell(Delta, ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
                          omega=omega, operators=operators, project=project,
                          Jz=Jz, spin=su2 is not False, S=S, Dz=Dz)
    # the environment of the full density matrix (module docstring); at a
    # zero gap it is ln 4 per site, today's count, and nothing is passed
    env = ec[1:] if gap != 0.0 else None
    r = _engine(start, ec[1:], t, su2, "pairing_poles", gap, keep=keep, T=T,
                bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                env_eps=env, stop_omega=stop_omega, **kwargs)
    pairs = {a: (a, m) for a, m in MIRROR[operators].items()}
    C = float(Delta)*np.cumsum((-1.0)**np.arange(n))[:r.nshells]
    coupled = JK != 0.0 or (Jz is not None and Jz != 0.0)
    om, wt, info = _assemble(r, pairs, Delta, T, C, stop_omega,
                             stop_gap is not None, check, "pairing_poles",
                             coupled=coupled)
    info.update(eps_dropped=dropped, eps=ec, t=t)
    return om, wt, info


def _refuse_slopes(kwargs, where):
    """A TypeError for the keywords of adaptive broadening (adaptive, dz,
    seed, wilson_dz), which would otherwise reach spectral_poles through
    kwargs: on a gapped bath the slopes of the rotated chain are not built
    (docs/adaptive_broadening_plan.md)."""
    given = sorted(k for k in ("adaptive", "dz", "seed", "wilson_dz")
                   if k in kwargs)
    if given:
        raise TypeError("%s does not take %s: adaptive broadening is not "
                        "built on a gapped bath"
                        % (where, ", ".join("%s=" % k for k in given)))


def _stop_omega(kwargs, stop_gap, gap, T):
    """The stop of the chain from stop_gap (pairing_poles), or the
    stop_omega of kwargs, which it takes out."""
    stop_omega = kwargs.pop("stop_omega", None)
    if stop_gap is not None:
        if stop_omega is not None:
            raise ValueError("give stop_gap or stop_omega, not both")
        if not stop_gap > 0 or gap == 0.0:
            raise ValueError("stop_gap needs a positive stop_gap and a gap")
        stop_omega = stop_gap*gap
        if T > 0.0:
            stop_omega = min(stop_omega, T/100.0)
    return stop_omega


def _engine(start, eps, t, su2, caller, gap, bins_per_decade=None,
            gap_bins=GAP_BINS, step_kw=None, **kw):
    """The run of the engine on the rotated chain (eps, t): the route on
    spin multiplets (nrgsu2.spectral_poles) when su2 and the shell allow
    it (nrgspectral._su2_route, with the conversion behind the decorator,
    since this route has its own row in the capability table), else the
    abelian route (nrgspectral.spectral_poles). With a gap the subgap
    peaks are kept apart (bound_counts) and binned poles go on the mesh of
    a gapped bath. step_kw (step and channels of several chains,
    junction_poles) goes to the route taken, outside the decision, as
    nrgspectral.impurity_poles passes them. The result carries su2, the
    route taken."""
    if "tol" in kw:
        raise TypeError("%s() got an unexpected keyword argument 'tol'"
                        % caller)
    kw["bins_per_decade"] = bins_per_decade
    if gap != 0.0:
        kw["bound"] = lambda e: bound_counts(e, gap)
        if bins_per_decade is not None:
            kw.update(gap=gap, gap_bins=gap_bins)
            kw.setdefault("w_min", XI_FLOOR*gap)
    conv, why = nrgspectral._su2_route(
        start, su2, kw, convert=nrgsu2.multiplets.__wrapped__)
    if why is not None:
        nrgspectral._warn_su2(why, caller)
    step_kw = step_kw or {}
    if conv is None:
        r = nrgspectral.spectral_poles(start, eps, t, **kw, **step_kw)
        r.su2 = False
        return r
    return nrgsu2.spectral_poles.__wrapped__(
        conv, eps, t, **nrgspectral._su2_keywords(kw), **step_kw)


def _assemble(r, pairs, Delta, T, C, stop_omega, stopped, check, caller,
              coupled=True, route="A", qmod=None):
    """The physical spectrum from the engine run r: for every physical
    operator a of pairs {a: (A_a, mirror)} half the spectrum of A_a at w
    and half that of the mirror at -w (module docstring), the subgap
    peaks, and with a gap the three parts and the certificates
    (pairing_poles). C is the constant of every shell. Returns omega,
    weight (all of pairs) and the info of pairing_poles, by_spin keyed by
    the names of pairs. On Route B (route="B", routeb_poles) every mirror
    is None and A_a is the physical operator, taken whole, and qmod = 2
    is the modulus of the first label entry, for the drift."""
    gap = abs(float(Delta))
    peaks = _physical_peaks(r, pairs)
    by_spin, rest = {}, {}
    for a, (p, m) in pairs.items():
        if m is None: # Route B: the engine operator is the vertex
            rest[a] = r.by_operator[p]
        else:
            w1, W1 = r.by_operator[p]
            w2, W2 = r.by_operator[m]
            rest[a] = (np.concatenate([w1, -w2]),
                       0.5*np.concatenate([W1, W2]))
        sel = np.array([x == a for x in peaks["spin"]], dtype=bool)
        by_spin[a] = (np.concatenate([rest[a][0], peaks["omega"][sel]]),
                      np.concatenate([rest[a][1], peaks["weight"][sel]]))
    om = np.concatenate([by_spin[a][0] for a in pairs])
    wt = np.concatenate([by_spin[a][1] for a in pairs])
    # the sum rule of the half sums: half that of every engine operator
    # times the number of half sums it enters (once for "tip", twice for
    # "ldos"), when that number is the same for all of them; on Route B,
    # with no mirror, the whole sum rule of the engine
    uses = {}
    for p, m in pairs.values():
        for x in (p, m):
            if x is not None:
                uses[x] = uses.get(x, 0) + 1
    k = set(uses.values())
    mirrored = {m is not None for p, m in pairs.values()}
    sum_rule = None
    if r.sum_rule is not None and len(k) == 1 and len(mirrored) == 1 and \
            set(uses) == set(r.by_operator):
        half = 0.5 if True in mirrored else 1.0
        sum_rule = half*float(k.pop())*r.sum_rule
    info = dict(route=route, Delta=float(Delta), by_spin=by_spin,
                total=float(np.sum(wt)), sum_rule=sum_rule,
                constant=float(C[-1]), E0=r.E0 + C, result=r, peaks=peaks,
                su2=bool(getattr(r, "su2", False)))
    if gap == 0.0:
        if check:
            nrgspectral._warn_cut(r.cut_ratio, r.keep, caller, stacklevel=5)
        return om, wt, info
    # the three parts and the certificates
    wr = np.concatenate([rest[a][0] for a in pairs])
    Wr = np.concatenate([rest[a][1] for a in pairs])
    inside = np.abs(wr) < gap*(1.0 - nrgspectral.GAP_EDGE)
    a = np.abs(wr[~inside])
    sub = _merged(peaks["omega"], peaks["weight"], PEAK_MERGE*gap)
    info["subgap"] = dict(omega=sub[0], weight=sub[1])
    info["parts"] = dict(
        peaks=info["subgap"],
        background=dict(omega=wr[inside], weight=Wr[inside]),
        continuum=dict(omega=wr[~inside], weight=Wr[~inside],
                       xi=np.sqrt(np.maximum((a - gap)*(a + gap), 0.0)),
                       side=np.sign(wr[~inside])))
    info["weights"] = dict(peaks=float(np.sum(peaks["weight"])),
                           background=float(np.sum(Wr[inside])),
                           continuum=float(np.sum(Wr[~inside])))
    e_last = r.levels[-1]
    lev, labs = _bound_levels(e_last, gap)
    info["bound"] = dict(energy=lev, label=labs)
    info["E_parity"] = _parity_split(e_last)
    info["certificate"] = _certificate(r, gap, T, sum_rule, om, wt,
                                       Wr[inside], peaks, stop_omega, qmod)
    # E_sub only for a bound state: above its threshold the lowest state of
    # the other parity is a quasiparticle at the edge of the chain. With no
    # coupling to the bath (JK = 0 and no Ising part, tD = 0, by the
    # arguments of the run) there is no bound state by construction: E_sub
    # is None and the checks of the edge do not warn
    edge = info["certificate"]["edge"]
    info["certificate"]["coupled"] = bool(coupled)
    info["E_sub"] = (abs(info["E_parity"]) if coupled and
                     (edge is None or edge < 0.0) else None)
    if check:
        _warn(info["certificate"], T, caller, stopped, stacklevel=5)
    return om, wt, info


def _drift(r, gap, peaks, scale, qmod=None):
    """The error of the subgap levels that carry weight: the largest change
    of an end state of a peak above PEAK_WEIGHT of the sum rule between the
    last shell N and the shell N - 2, matched by label and index, over
    Delta and over (omega_{N-2}/omega_N)^2 - 1 = Lambda^2 - 1. Below the
    gap a level converges geometrically, its error falling by Lambda^2
    over two sites (second order in t_n), so e_{N-2} - e_N is about
    (Lambda^2 - 1) times the error of e_N. Two more sites hold two more c
    electrons (one site at -Delta, one at +Delta), so (Q~, 2Sz) on shell N
    is (Q~ - 2, 2Sz) on shell N - 2. On Route B (qmod 2) the label is
    (Q mod 2, 2Sz) and the partner has the same one: each site below the
    gap adds its local pair state, of even parity. An end state with no
    partner there gives inf, and no weighted peak gives 0. Where the scale
    does not fall (a decoupled site) the change is taken as it is. On spin
    multiplets (r.su2) the ends are multiplets (Q~, 2S), read off the
    multiplet energies of the two shells. It needs N >= 3: the scale
    omega_0 of the start shell is set by the Lambda its builder records,
    not by the chain (for a lead given by hand it is any number), so the
    shell 0 never enters the factor; a shorter chain gives None."""
    N = r.nshells - 1
    if N < 3:
        return None
    su2 = getattr(r, "su2", False)
    tag = "_multiplet" if su2 else ""
    ends = set()
    for k, W in enumerate(peaks["weight"]):
        if abs(W) > PEAK_WEIGHT*scale:
            ends.add(peaks["final" + tag][k])
            ends.add(peaks["initial" + tag][k])
    levels = r.multiplets if su2 else r.levels
    eN, eM = levels[N], levels[N - 2]
    worst = 0.0
    for (Q, s), i in ends:
        v = eM.get(_shifted((Q, s), (-2, 0), qmod))
        if v is None or i >= len(v):
            return np.inf
        worst = max(worst, abs(float(eN[(Q, s)][i]) - float(v[i])))
    factor = (float(r.omega_n[N - 2])/float(r.omega_n[N]))**2 - 1.0
    if not factor > 0.0: # no scale to read the convergence from (t = 0)
        factor = 1.0
    return worst/gap/factor


def _parity_counts(e, gap):
    """The number of bound states of each parity (2Sz mod 2) of a shell."""
    c = {0: 0, 1: 0}
    for lab, k in bound_counts(e, gap).items():
        c[lab[1] % 2] += k
    return c


def _certificate(r, gap, T, sum_rule, om, wt, background, peaks,
                 stop_omega, qmod=None):
    """The checks of one chain (pairing_poles, info["certificate"])."""
    N = r.nshells - 1
    scale = abs(sum_rule) if sum_rule else 1.0
    omega_N = float(r.omega_n[-1])
    tol = nrgspectral.DEG_TOL*omega_N
    ground = {lab[1] % 2 for lab, v in r.levels[-1].items()
              if len(v) and v[0] <= tol}
    # the lowest state of the other parity against its threshold Delta
    edge, other = None, np.inf
    if len(ground) == 1:
        p0 = next(iter(ground))
        other = min([float(v[0]) for lab, v in r.levels[-1].items()
                     if len(v) and lab[1] % 2 != p0], default=np.inf)
        edge = (other - gap*(1.0 - nrgspectral.GAP_EDGE))/gap
    # the bound states of the two chain parities: those of the other parity,
    # the ends of the peaks at T = 0, and at T > 0 those of the ground parity
    # too once the other parity is populated
    count_change = []
    if N >= 1:
        cmp = {1 - p for p in ground}
        if T > 0.0 and np.exp(-other/T) > PEAK_WEIGHT:
            cmp |= ground
        a = _parity_counts(r.levels[N], gap)
        b = _parity_counts(r.levels[N - 1], gap)
        count_change = sorted(p for p in cmp if a[p] != b[p])
    # every bound level lies below low[1 - p] + Delta <= 2 Delta, so a
    # shell below Lambda Delta that keeps less than 2 Delta may cut one;
    # the ratio is read from shells 1 and up, since the scale of the start
    # shell follows the recorded Lambda and not the chain (see _drift)
    lam = (float(r.omega_n[-2])/omega_N)**2 if N >= 2 else np.inf
    below = [float(r.emax_kept[k])/gap for k in range(N)
             if r.omega_n[k] < lam*gap]
    top, _ = _bound_levels(r.levels[-1], gap)
    return dict(drift=_drift(r, gap, peaks, scale, qmod),
                ingap=float(np.sum(np.abs(background)))/scale,
                elastic=float(np.sum(wt[np.abs(om) <= tol]))/scale,
                parities=sorted(ground), edge=edge,
                edge_resolution=0.5*(omega_N/gap)**2,
                count_change=count_change,
                kept_bound=min(below) if below else None,
                bound_top=float(np.max(top, initial=0.0))/gap,
                xi_min=omega_N, emax_last=float(r.emax_kept[-1])/gap,
                cut_ratio=r.cut_ratio,
                stop_omega=stop_omega,
                reached=(stop_omega is None
                         or omega_N <= stop_omega*(1.0 + 1e-12)))


CROSSING = ("the meshes have ground states of both parities: the "
            "singlet-doublet crossing lies within their spread%s, so neither "
            "the ground state nor E_sub is resolved by the average (raise "
            "nz, or lower Lambda)")


def _warn(cert, T, where, stopped, stacklevel=4, junction=False):
    """The warnings of the certificates of one chain or of the worst over
    the twists (pairing_spectrum); stacklevel points at the caller of the
    entry point, through its decorator. junction=True takes the bounds of
    junction_spectrum (JUNCTION_INGAP_TOL, JUNCTION_SUB_TOL)."""
    if junction:
        ingap_tol = ("JUNCTION_INGAP_TOL", JUNCTION_INGAP_TOL)
        sub_tol = ("JUNCTION_SUB_TOL", JUNCTION_SUB_TOL)
    else:
        ingap_tol = ("INGAP_TOL", INGAP_TOL)
        sub_tol = ("KEEP_SUB_TOL", KEEP_SUB_TOL)
    msg = []
    if stopped and not cert["reached"]:
        msg.append("the chain ends at omega_N = %.3g, above the stop at "
                   "%.3g (raise n, or lower stop_gap)"
                   % (cert["xi_min"], cert["stop_omega"]))
    if stopped and cert["drift"] is not None and not cert["drift"] <= \
            DRIFT_TOL:
        msg.append("a subgap level that carries weight is off by about %.3g "
                   "Delta, from its change over the last two sites over "
                   "Lambda^2 - 1 (DRIFT_TOL %g): it is not converged in the "
                   "length, lower stop_gap" % (cert["drift"], DRIFT_TOL))
    coupled = cert.get("coupled", True)
    if coupled and cert["edge"] is not None and not cert["edge"] < 0.0:
        msg.append("no state of the other parity is bound: the lowest sits "
                   "%.3g Delta above its threshold, against the resolution "
                   "xi_min^2/(2 Delta) = %.3g Delta of the chain, so a level "
                   "bound by less is not resolved and E_sub is None; a "
                   "longer chain (lower stop_gap) if a subgap state is "
                   "expected"
                   % (cert["edge"], cert["edge_resolution"]))
    if coupled and cert["count_change"]:
        msg.append("the number of bound states of parity %s differs between "
                   "the last shell and the one before (the two chain "
                   "parities): a level at the edge is not resolved, a "
                   "longer chain (lower stop_gap)" % cert["count_change"])
    if T == 0.0 and not cert["ingap"] <= ingap_tol[1]:
        msg.append("the in-gap background at T = 0 is %.3g of the sum rule "
                   "(%s %g): weight of the early shells inside the "
                   "gap, raise keep" % ((cert["ingap"],) + ingap_tol))
    if T == 0.0 and len(cert["parities"]) > 1:
        msg.append("the ground manifold holds both parities (elastic "
                   "weight %.3g of the sum rule): the chain sits at the "
                   "singlet-doublet crossing within DEG_TOL omega_N"
                   % cert["elastic"])
    sub = cert.get("keep_change_sub")
    if sub is not None and not sub <= sub_tol[1]:
        msg.append("the subgap energy moves by %.3g Delta between keep and "
                   "keep/2 (%s %g): it is not converged in keep, "
                   "raise keep" % ((sub,) + sub_tol))
    if cert.get("parity_change"):
        msg.append("the parity of the ground state differs between keep and "
                   "keep/2 on %d of the meshes, so the side of the "
                   "singlet-doublet crossing is not converged in keep, raise "
                   "keep" % cert["parity_change"])
    if cert.get("crossing"):
        msg.append(CROSSING % " (E_sub_spread)")
    if cert["kept_bound"] is not None and not cert["kept_bound"] > 2.0:
        msg.append("a shell below Lambda Delta kept states only up to %.3g "
                   "Delta, below 2 Delta, the top of the bound levels, so a "
                   "bound state may have been cut: raise keep"
                   % cert["kept_bound"])
    # the comparison with keep/2 is the better judge where it ran
    if (cert.get("keep_change") is None
            and cert.get("keep_change_sub") is None):
        cut = nrgspectral._cut_text(cert["cut_ratio"])
        if cut is not None:
            msg.append(cut + ": raise keep")
    for m in msg:
        warnings.warn("%s: %s" % (where, m), RuntimeWarning,
                      stacklevel=stacklevel)
    return msg


def _density(x, xi, weight, b, omega0):
    """The density at x of the poles xi of ysrtk.zaverage._half_line_density,
    in blocks of points and poles of at most DENSITY_ENTRIES entries: the
    kernel is the product of the two, and the raw poles of an untruncated
    chain are millions (4.5 GB for 2048 points on five sites at T > 0)."""
    from .ysrtk.zaverage import _half_line_density
    x = np.asarray(x, dtype=float)
    out = np.zeros(len(x))
    if len(x) == 0 or len(xi) == 0:
        return out
    pc = min(len(xi), DENSITY_ENTRIES)
    rc = max(1, DENSITY_ENTRIES//pc)
    for i in range(0, len(x), rc):
        for j in range(0, len(xi), pc):
            out[i:i+rc] += _half_line_density(x[i:i+rc], xi[j:j+pc],
                                              weight[j:j+pc], b, omega0)
    return out


def _continuum_density(es, xi, side, weight, gap, b, omega0):
    """A(w) at es of the continuum poles (xi, side, weight): the
    log-Gaussian kernel of ysrtk.zaverage in xi on each side, mapped back
    by |w|/xi (zaverage.broaden_poles at the gap, read from xi so that a
    pole just above the edge keeps its xi)."""
    es = np.asarray(es, dtype=float)
    A = np.zeros(len(es))
    for s in (1.0, -1.0):
        out = s*es > gap
        sel = side == s
        if not np.any(out) or not np.any(sel):
            continue
        a = np.abs(es[out])
        xe = np.sqrt((a - gap)*(a + gap))
        A[out] = (_density(xe, xi[sel], weight[sel], b, omega0)
                  * a/np.maximum(xe, 1e-300))
    return A


def _fermi_window(e, W, es, T):
    """sum_k W_k [-f'(e_k - V)] at the biases V = es: poles of weight W
    seen through the Fermi function of a normal tip at T, in closed
    form."""
    out = np.zeros(len(es))
    for j in range(0, len(e), 4096):
        x = np.abs(e[None, j:j+4096] - np.asarray(es)[:, None])/T
        q = np.exp(-x)
        out += (q/(T*(1.0 + q)**2)) @ W[j:j+4096]
    return out


def _thermal_continuum(es, xi, side, weight, gap, T, b, omega0):
    """int dw A(w) [-f'(w - V)] of the continuum poles, as an integral in
    xi on each side, where the density is smooth (the BCS edge of A(w) is
    a 1/sqrt singularity in w). The xi grid takes the points of a grid
    uniform in w with CONT_POINTS points per T (the trapezoid rule on the
    smooth -f' is exact far below the other errors there), and
    logarithmic points from omega0/100 up, so that both the kernel and
    the Fermi window are resolved; poles more than 8 b above the grid in
    ln xi carry no weight onto it and are left out. Biases beyond
    gap + nrgspectral._thermal_cut(b)*T take A(V) itself: a pole there is at
    least NARROW_FLOOR*T wide, so high at its own peak by at most 2.5e-3. When every bias of the window is further than
    THERMAL_WINDOW*T below the edge the continuum is out of its reach, and
    the result is 0."""
    es = np.asarray(es, dtype=float)
    out = _continuum_density(es, xi, side, weight, gap, b, omega0)
    near = np.abs(es) < gap + nrgspectral._thermal_cut(b)*T
    if not np.any(near):
        return out
    out[near] = 0.0
    top = float(np.max(np.abs(es[near]))) + nrgspectral.THERMAL_WINDOW*T
    if top <= gap:
        return out
    dw = T/CONT_POINTS
    w = gap + (np.arange(int(np.ceil((top - gap)/dw))) + 0.5)*dw
    xg = np.sqrt((w - gap)*(w + gap))
    lo = max(omega0/100.0, 1e-300)
    if lo < xg[-1]:
        xg = np.concatenate([xg, np.geomspace(lo, xg[-1], int(
            40*np.log10(xg[-1]/lo)) + 2)])
    xg = np.unique(xg)
    wg = np.sqrt(xg*xg + gap*gap)
    trap = np.zeros(len(xg)) # trapezoid weights in xi
    trap[1:] += 0.5*np.diff(xg)
    trap[:-1] += 0.5*np.diff(xg)
    trap[0] += 0.5*xg[0] # from xi = 0, at the value of the first point
    reach = xg[-1]*np.exp(8.0*b)
    for s in (1.0, -1.0):
        sel = (side == s) & (xi <= reach)
        if not np.any(sel):
            continue
        dens = _density(xg, xi[sel], weight[sel], b, omega0)
        out[near] += _fermi_window(s*wg, dens*trap, es[near], T)
    return out


def pairing_curve(es, info, T=0.0, b=0.4, omega0=None, delta_sub=None):
    """The spectrum of one chain at the energies es from the parts of
    pairing_poles(bins_per_decade=...) (info). The continuum is broadened
    in xi by the log-Gaussian of ysrtk.zaverage with width b, crossing
    over at omega0 (default the smaller of omega_N and the smallest xi
    of the continuum above the lowest bin, so that the density vanishes
    at the edge but for a quasiparticle at the edge itself). At
    T = 0 the curve is that continuum, plus the subgap peaks as
    Lorentzians of half width delta_sub (left out with None; they are in
    info["subgap"]); the in-gap background is a certificate and is not
    drawn. At T > 0 it is dI/dV with the Fermi function of a normal tip:
    the continuum convolved with -f' in xi, and the peaks and the
    background, which is physics at T > 0, through -f' in closed form.
    Returns (A, omega0)."""
    es = np.asarray(es, dtype=float)
    gap = abs(info["Delta"])
    cont = info["parts"]["continuum"]
    xi, side, W = cont["xi"], cont["side"], cont["weight"]
    if omega0 is None: # the lowest bin of xi (XI_FLOOR) is the edge
        pos = xi[xi > 2.0*XI_FLOOR*gap]
        omega0 = info["certificate"]["xi_min"]
        if len(pos):
            omega0 = min(omega0, float(np.min(pos)))
    sub = info["subgap"]
    if T == 0.0:
        A = _continuum_density(es, xi, side, W, gap, b, omega0)
        if delta_sub is not None and len(sub["omega"]):
            A = A + (delta_sub/np.pi/((es[:, None] - sub["omega"][None, :])**2
                                      + delta_sub**2)) @ sub["weight"]
        return A, omega0
    bg = info["parts"]["background"]
    A = _thermal_continuum(es, xi, side, W, gap, T, b, omega0)
    A = A + _fermi_window(np.concatenate([sub["omega"], bg["omega"]]),
                          np.concatenate([sub["weight"], bg["weight"]]),
                          es, T)
    return A, omega0


def _worst_certificate(certs):
    """The certificate of a twist average: the worst of each check over
    the certificates of the meshes (_certificate)."""
    def worst(key, f):
        vals = [c[key] for c in certs if c[key] is not None]
        return f(vals) if vals else None
    return dict(drift=worst("drift", max), ingap=worst("ingap", max),
                elastic=worst("elastic", max),
                parities=max((c["parities"] for c in certs), key=len),
                edge=worst("edge", max),
                edge_resolution=worst("edge_resolution", max),
                count_change=sorted(set().union(*(c["count_change"]
                                                  for c in certs))),
                kept_bound=worst("kept_bound", min),
                bound_top=worst("bound_top", max),
                xi_min=worst("xi_min", max), emax_last=worst("emax_last", min),
                cut_ratio=worst("cut_ratio", min),
                stop_omega=certs[0]["stop_omega"],
                reached=all(c["reached"] for c in certs),
                coupled=any(c.get("coupled", True) for c in certs))


def _sub_average(out):
    """E_sub_mean and E_sub_spread of a twist average (out holds E_sub and
    E_parity of each mesh), from the signed E_parity of the meshes where
    E_sub is bound: near the 0-pi crossing two meshes can sit on its two
    sides, where the mean of |E_parity| is not the level and its spread
    hides the distance. Returns the signed mean, None with no bound mesh."""
    x = [p for s, p in zip(out["E_sub"], out["E_parity"]) if s is not None]
    mean = float(np.mean(x)) if x else None
    out["E_sub_mean"] = abs(mean) if x else None
    out["E_sub_spread"] = float(np.max(x) - np.min(x)) if x else None
    return mean


def _ground_side(E_sub, E_parity, omega_N):
    """The parity of the ground state of one mesh: +1 even, -1 odd, 0 when
    it is undecided within DEG_TOL omega_N or E_sub is None (not bound)."""
    return (0 if E_sub is None or abs(E_parity) <= nrgspectral.DEG_TOL*omega_N
            else int(np.sign(E_parity)))


def _sub_checks(cert, out, mean, half, gap):
    """The checks of the subgap level over the meshes, added to cert:
    crossing, whether the meshes have ground states of both parities, and
    against the run half at keep/2 (None without it) keep_change_sub, the
    change of the signed mean over gap, and parity_change, the number of
    meshes whose ground state has the other parity there. A mesh whose two
    parities are degenerate within DEG_TOL omega_N, the ground manifold of
    _certificate, is on neither side."""
    def side(x):
        return [_ground_side(s, p, inf["certificate"]["xi_min"])
                for s, p, inf in zip(x["E_sub"], x["E_parity"], x["poles"])]
    here = side(out)
    cert["crossing"] = {1, -1} <= set(here)
    cert["keep_change_sub"] = cert["parity_change"] = None
    if half is None:
        return
    other = _sub_average(half)
    if mean is not None and other is not None:
        cert["keep_change_sub"] = abs(mean - other)/gap
    elif (mean is None) != (other is None):
        cert["keep_change_sub"] = np.inf
    cert["parity_change"] = sum(a*b < 0 for a, b in zip(here, side(half)))


def _twist_average(es, run, zs, gap, T, b, omega0, delta_sub, keep,
                   keep_check, norm, where, stopped):
    """The curve and the info of pairing_spectrum from run(z, keep), the
    info of the poles of one mesh: the average over the twists zs, the
    subgap level with its spread, the worst certificate and the same
    average at keep/2 (keep_check). where is the entry point the warnings
    name, stopped whether the chains had a stop."""
    def average(k):
        out = dict(z=list(zs), A_z=[], subgap=[], E_sub=[], E_parity=[],
                   weights=[], sum_rule=[], total=[], omega0=[], poles=[],
                   dos_factor=norm)
        A = np.zeros(len(es))
        for z in zs:
            inf = run(z, k)
            Az, w0 = pairing_curve(es, inf, T=T, b=b, omega0=omega0,
                                   delta_sub=delta_sub)
            A = A + Az*norm
            out["A_z"].append(Az*norm)
            for key in ("subgap", "E_sub", "E_parity", "weights", "sum_rule",
                        "total"):
                out[key].append(inf[key])
            out["omega0"].append(w0)
            out["poles"].append(inf)
        return A/len(out["z"]), out
    A, out = average(keep)
    mean, half = _sub_average(out), None
    cert = _worst_certificate([p["certificate"] for p in out["poles"]])
    cert["keep_change"] = None
    if keep_check and keep is not None:
        # the same run at keep/2 (module docstring, the keep window)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            A2, half = average(max(1, keep//2))
        peak = float(np.max(np.abs(A), initial=0.0))
        if peak > 0.0:
            cert["keep_change"] = float(np.max(np.abs(A - A2)))/peak
    _sub_checks(cert, out, mean, half, gap)
    out["certificate"] = cert
    out["converged"] = not _warn(cert, T, where, stopped, stacklevel=5)
    return A, out


@capabilities.experimental("stm.nrg_pairing")
def pairing_spectrum(es, ns=1, n=None, site=None, Js=0.5, JK=0.2, Delta=0.1,
                     Lambda=4.0, D=1.0, B=0.0, mesh="mean", U=0.0, keep=1000,
                     T=0.0, nz=4, b=0.4, omega0=None, delta_sub=None,
                     stop_gap=STOP_GAP, bins_per_decade=1000,
                     gap_bins=GAP_BINS, continuum_norm=True, operators="tip",
                     Jz=None, keep_check=True, info=False, z=0.0,
                     route="auto", dos=None, potential=0.0, S=None, Dz=0.0,
                     **kwargs):
    """The STM spectrum of ns spins (S and Dz as in pairing_poles) on a BCS band with the gap Delta by
    Route A, averaged over nz twisted meshes (z + k/nz mod 1, z = 0 by
    default): for each mesh
    pairing_poles on the chain that stops at stop_gap*Delta (at T > 0 at
    the smaller of that and T/100; n, by default, enough sites to get
    there), binned on the mesh of a gapped bath, and pairing_curve with
    b, omega0 and delta_sub. At T = 0 the result is the continuum, with
    the subgap peaks as a list (info) or as Lorentzians of half width
    delta_sub; at T > 0 it is dI/dV with the Fermi function of a normal
    tip. continuum_norm multiplies by ysr.lambda_factor(Lambda) on
    mesh="mean" (1 on "zp"), as nrgspectral.stm_spectrum does. The other
    keywords are those of pairing_poles. The checks of every mesh are
    warned once, with the worst value over the meshes.

    Returns (es, A), and with info=True (es, A, info): z; A_z, the curve
    of each mesh; subgap, the subgap lines (omega, weight) of each mesh;
    E_sub, the subgap energy of each mesh (None where it is not bound),
    its mean E_sub_mean and its spread E_sub_spread (largest minus
    smallest), the error bar of the discretization, both over the meshes
    where it is bound and None when it is bound on none; E_parity of each
    mesh, the signed E_odd - E_even. The mean and the spread are those of
    the signed level (E_sub_mean is the absolute value of its mean), so
    that meshes on the two sides of the singlet-doublet crossing give a
    mean near 0 with their distance as the spread, and a warning
    (certificate["crossing"]); weights of each mesh (peaks, background,
    continuum) with sum_rule and total; omega0 of each mesh;
    certificate, the worst of each check over the meshes; converged,
    whether no check warned; dos_factor; and poles, the info of
    pairing_poles of each mesh.

    keep_check=True (the default; keep=None skips it) runs everything
    again at keep/2 and adds to the certificate keep_change, the largest
    change of the curve over its largest |A|, and keep_change_sub, the
    change of the signed mean over Delta (inf when it is bound at one keep
    only), and parity_change, the number of meshes whose ground state has
    the other parity at keep/2, where any warns. It costs about a third
    more (4.9 s against 6.5 s at keep 1000).
    keep_change_sub above KEEP_SUB_TOL warns naming keep: on five
    truncated runs the change at keep/2 was 1.6 to 57 times the error of
    E_sub_mean against keep 2000 (errors 2.1e-5 to 6.7e-2 Delta), so the
    warning sees an error above about 6e-5 Delta there, and at keep 1000
    the change was at most 1.9e-6 Delta on nine models. keep_change is only
    reported: it measures the part of the error of the curve that moves
    with keep, which on the continuum comes in windows (module docstring):
    inside one it follows the error, at keep 1000 it reads the worse
    curve of keep 500, and it does not see an error that keep does not
    move.

    With no coupling to the bath in the arguments (JK = 0 and Jz None or
    0) there is no bound state by construction: E_sub is None on every
    mesh, and the checks of the edge do not warn.

    b = 0.4 at every nz is the rule of ysrtk.zaverage for the continuum
    of a gapped bath, also for one mesh, where the normal route of
    nrgspectral takes 0.8.

    route picks the frame (pairing_route): "auto" (the default) takes
    Route A for the flat band with no dos and no potential scattering,
    and Route B (routeb_poles, the labels (Q mod 2, 2Sz)) for a band with
    dos, a function on (-D, D) that is not even, or potential, a
    potential scattering potential N_0 on the first Wilson site; "A" and
    "B" force one, and "A" refuses dos and potential. A chain given by
    hand (wilson=, through the keywords) records no symmetry: "auto" takes
    Route A while its |eps_n|/|t_n| is rounding (EPS_ROUNDING) and Route B
    with a warning above, where route="A" raises. info["route"] is the
    route taken."""
    from .ysr import lambda_factor
    from .ysrtk.zaverage import twists
    gap = abs(float(Delta))
    if gap == 0.0:
        raise ValueError("pairing_spectrum needs a gap; at Delta = 0 the "
                         "normal route is nrgspectral.stm_spectrum")
    if bins_per_decade is None:
        raise ValueError("pairing_spectrum bins its poles: give "
                         "bins_per_decade")
    if isinstance(route, str) and route == "auto":
        route = pairing_route(True, potential == 0.0, dos is not None)
        wil = kwargs.get("wilson")
        if route == "A" and wil is not None and not _eps_ratio(
                wil[0], wil[1], D) <= EPS_ROUNDING:
            # a chain given by hand records no symmetric band, and this one
            # has eps_n that Route A would refuse: the general route
            warnings.warn("pairing_spectrum: the chain given by wilson= has "
                          "|eps_n|/|t_n| = %.3g, above rounding (EPS_ROUNDING"
                          " = %g), which Route A cannot take; route=\"auto\""
                          " takes Route B (route=\"B\" without this warning)"
                          % (_eps_ratio(wil[0], wil[1], D), EPS_ROUNDING),
                          RuntimeWarning, stacklevel=3)
            route = "B"
    if route not in ("A", "B"):
        raise ValueError("route must be \"auto\", \"A\" or \"B\", got %r"
                         % (route,))
    if route == "A" and (dos is not None or potential != 0.0):
        raise ValueError("Route A needs the flat band and no potential "
                         "scattering; dos and potential take route \"B\"")
    poles = pairing_poles if route == "A" else routeb_poles
    rb = {} if route == "A" else dict(dos=dos, potential=potential)
    es = np.asarray(es, dtype=float)
    if n is None:
        so = gap*(stop_gap if stop_gap is not None else STOP_GAP)
        if T > 0.0:
            so = min(so, T/100.0)
        n = nrgspectral._chain_length(so, Lambda, D)
    norm = (lambda_factor(Lambda) if (continuum_norm and mesh == "mean")
            else 1.0)

    def run(zk, k):
        return poles(ns=ns, n=n, site=site, Js=Js, JK=JK, Delta=Delta,
                     Lambda=Lambda, D=D, B=B, z=zk, mesh=mesh, U=U, keep=k,
                     T=T, operators=operators, Jz=Jz, S=S, Dz=Dz,
                     bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                     stop_gap=stop_gap, check=False, **rb, **kwargs)[2]
    A, out = _twist_average(
        es, run, [(z + dz) % 1.0 for dz in twists(nz)], gap, T, b, omega0,
        delta_sub, keep, keep_check, norm, "pairing_spectrum",
        stop_gap is not None)
    out["route"] = route
    if info:
        return es, A, out
    return es, A


SPIN_BINS = 10000 # bins per decade of |w| of gapped_spin_spectrum: the edge
# of its continuum is known only after the run, so the mesh is fine
# everywhere, and a bin next to the edge is sqrt(2/4343) = 0.02 Delta wide
# in xi, the scale at which the chain stops
SPIN_KEEP_TOL = 2e-2 # the change of its curve between keep and keep/2
SPIN_END = 0.1 # its chain ends below this times Delta (STOP_GAP by default)


def gapped_spin_spectrum(es, Delta, ns=1, n=None, nz=8, b=0.3, omega0=None,
                         Lambda=4.0, D=1.0, mesh="mean", T=0.0, kind="chi",
                         su2="auto", delta_sub=None, keep=400,
                         keep_check=True, every=False, **kwargs):
    """nrgspectral.spin_spectrum, and with every=True spin_correlations,
    with the gap Delta in the flat band, at T = 0, by the rotated frame of
    Route A. The rotation mixes only the bath
    orbitals and keeps the spin of each of them, so S^z and S^+ of a spin
    are the same operators in both frames, and their spectrum is that of the
    normal rotated chain: no mirror is needed.

    A spin keeps the fermion parity. So the continuum of its spectrum begins
    at E_sub + Delta, where E_sub is the lowest state of the other parity
    (the subgap level of the STM spectrum, at most Delta): the spin moves the
    system to that state and one quasiparticle. A pole at w is there a
    quasiparticle of xi = sqrt((w - E_sub)^2 - Delta^2), and the log-Gaussian
    kernel acts in that xi, so nothing leaks below the edge. The poles below
    the edge are lines between bound states of one parity: a Zeeman or an
    anisotropy splitting, or two spins. They are in info["subgap"], and
    drawn as Lorentzians of half width delta_sub when it is given.

    In a field B the ground state has one S^z, and S^z, S^+ and S^- lead to
    different ones. The quasiparticle carries 1/2, so the continuum of each
    begins at the lowest state of the other parity whose S^z is 1/2 away from
    the final one, plus Delta: S^- on the doublet with S^z = -1/2 begins at
    2 Delta and not at E_sub + Delta.

    The keywords and the returns are those of the two functions, and with
    every=True static, curie, elastic, A_z and the subgap of a twist are
    keyed by the pair of spins as the curves are. info has no
    comb, and holds E_sub and E_parity (E_odd - E_even) of each twist, edge
    (E_sub + Delta of each twist), edges ({component: the threshold of the
    continuum at w > 0} of each twist, all equal to edge without a field; at
    w < 0 pm and mp trade theirs), subgap ({component: (omega, weight)} of
    each twist), background (the largest share of the weight below the edge
    that is not on a level of the last shell, warned above INGAP_TOL) and
    keep_change (the change of the curve at keep/2 over its peak, warned
    above SPIN_KEEP_TOL; keep_check=False skips that run). A chain that ends
    above SPIN_END Delta, where the gap is not resolved, warns, and so do
    twists with ground states of both parities."""
    from .ysrtk.zaverage import twists
    if T != 0.0:
        raise ValueError("the spin spectrum with a gap is at T = 0, got T = "
                         "%r" % (T,))
    nrgspectral._check_kind(kind)
    _refuse_slopes(kwargs, "spin_spectrum")
    es, gap = np.asarray(es, dtype=float), abs(float(Delta))
    wilson = kwargs.pop("wilson", None)
    kwargs.setdefault("stop_omega", STOP_GAP*gap)
    kwargs.setdefault("bins_per_decade", SPIN_BINS)
    if wilson is not None:
        n = len(wilson[0])
    elif n is None:
        n = nrgspectral._chain_length(kwargs["stop_omega"], Lambda, D)

    def run(z, k):
        eps, t = (wilson if wilson is not None else wilsonchain.wilson_chain(
            n, Lambda=Lambda, band=(-D, D), z=z, mesh=mesh))
        ec, t, _, _ = rotated_chain(eps, t, Delta, D=D)
        with warnings.catch_warnings(): # its row warned already
            warnings.simplefilter("ignore", capabilities.ExperimentalWarning)
            return nrgspectral.chain_poles(
                ns=ns, n=n, wilson=(ec, t), Lambda=Lambda, D=D, T=0.0,
                keep=k, su2=su2, env_eps=ec[1:], **ops, **kwargs)

    prefixes = ["s%d_" % i for i in range(int(ns))]
    ops = (dict(operators="spins", pairs=nrgspectral.spin_pairs(prefixes))
           if every else dict(operators="spin"))

    def views(r): # {pair of spins: (the result that holds it, the prefix)}
        if not every:
            return {None: (r, "")}
        return {(i, j): ((r, p) if i == j else
                         (nrgspectral._PairView(r, p, q), ""))
                for i, p in enumerate(prefixes)
                for j, q in enumerate(prefixes) if i <= j}

    def average(k):
        res = [views(run(z, k)) for z in zs]
        per = [_gapped_spin_curves(es, v, gap, kind, b, omega0, delta_sub,
                                   field=kwargs.get("B", 0.0) != 0.0)
               for v in res]
        return res, per, {(p, c): np.mean([x[0][p, c] for x in per], axis=0)
                          for p, c in per[0][0]}

    def keyed(d): # {(pair, component): x} as the curves are returned
        out = {}
        for (p, c), x in d.items():
            out.setdefault(p, {})[c] = x
        return out if every else out[None]
    zs = [0.0] if wilson is not None else twists(nz)
    res, per, out = average(keep)
    ends = [float(next(iter(x.values()))[0].omega_n[-1]) for x in res]
    if max(ends) > SPIN_END*gap:
        warnings.warn("spin_spectrum: the Wilson chain ends at omega_N = "
                      "%.3g, %.3g times Delta, so the gap, E_sub and the "
                      "parity of the ground state are not resolved; raise n "
                      "(None, the default, takes enough sites; with wilson= "
                      "a longer chain), or lower stop_omega if it is given"
                      % (max(ends), max(ends)/gap), RuntimeWarning,
                      stacklevel=4)
    if {1, -1} <= {_ground_side(None if abs(p[1]["E_parity"]) >= gap else 0.0,
                                p[1]["E_parity"], w)
                   for p, w in zip(per, ends)}:
        warnings.warn("spin_spectrum: " + CROSSING % "", RuntimeWarning,
                      stacklevel=4)
    change = None
    if keep_check and keep is not None:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            half = average(max(1, keep//2))[2]
        peak = max(float(np.max(np.abs(A), initial=0.0))
                   for A in out.values())
        change = max(float(np.max(np.abs(out[c] - half[c]), initial=0.0))
                     for c in out)/max(peak, 1e-300)
        if not change <= SPIN_KEEP_TOL:
            warnings.warn("spin_spectrum: the curve moves by %.2g of its peak "
                          "between keep/2 and keep=%r; raise keep"
                          % (change, keep), RuntimeWarning, stacklevel=4)
    back = max(p[1]["background"] for p in per)
    if not back <= INGAP_TOL:
        warnings.warn("spin_spectrum: %.2g of the weight of the spin lies "
                      "below the edge of the continuum and on no level of the "
                      "last shell; raise keep, or lower stop_omega"
                      % back, RuntimeWarning, stacklevel=4)
    static, curie, elastic = {}, {}, {}
    for p in res[0]:
        v = [x[p][0] for x in res]
        static[p], curie[p] = nrgspectral._static(
            v, res[0][p][1], 0.0, stacklevel=5, warn=p is None or p[0] == p[1])
        elastic[p] = nrgspectral._elastic(v, res[0][p][1])
    if not every:
        static, curie, elastic = static[None], curie[None], elastic[None]
    # a cross spectrum is a view of the result that holds the spin (0, 0)
    res = [x[(0, 0) if every else None][0] for x in res]
    rules = nrgspectral._spin_half_check(res)
    if every:
        rules = max(rules, nrgspectral._cross_half_check(res))
    info = dict(results=res, z=zs,
                A_z=keyed({k: [p[0][k] for p in per] for k in out}),
                static=static, curie=curie, elastic=elastic,
                half_rules=rules,
                cut_ratio=nrgspectral._worst_cut(r.cut_ratio for r in res),
                su2=all(r.su2 for r in res), kind=kind, Delta=gap,
                background=back, keep_change=change)
    for key in ("E_sub", "E_parity", "edge", "edges"):
        info[key] = [p[1][key] for p in per]
    info["subgap"] = [keyed(p[1]["subgap"]) for p in per]
    return es, keyed(out), info


SPIN_STEP = {"zz": 0, "pm": 2, "mp": -2} # the change of 2S^z at w > 0


def _spin_threshold(e, ground, step, gap, tol, smod=None):
    """(E, levels) of an operator that changes 2S^z by step, on the last
    shell e of a chain in a field with a ground state of parity ground (its
    states within tol): E the lowest state of the other parity from which one
    quasiparticle, of 2S^z = +-1, leads to the final 2S^z, at most gap, and
    levels the states of the parity ground with the final 2S^z. smod: the
    labels hold 2S^z modulo smod."""
    def at(m):
        return m if smod is None else m % smod
    low = {lab[1] for lab, v in e.items()
           if lab[1] % 2 == ground and len(v) and v[0] <= tol}
    final = {at(m + step) for m in low}
    E = min([float(v[0]) for lab, v in e.items() if len(v)
             and lab[1] % 2 != ground
             and {at(lab[1] + 1), at(lab[1] - 1)} & final] + [gap])
    return E, np.sort(np.concatenate([np.zeros(0)] + [
        v for lab, v in e.items() if lab[1] in final]))


def _gapped_spin_curves(es, views, gap, kind, b, omega0, delta_sub,
                        field=False, smod=None, sfx=nrgspectral.SPIN):
    """The curves {(pair, component): A} of the results views ({pair:
    (result, prefix)}) of one chain of gapped_spin_spectrum, component zz,
    pm, mp or total, and the record of the chain: E_parity, E_sub, edge,
    edges, subgap and background. field: whether the spins are in a field,
    where each component has a threshold of its own (the labels are then
    (Q, 2S^z), with 2S^z modulo smod). sfx names the pseudospin, ETA for a
    charge, which leaves S^z as it is."""
    steps = SPIN_STEP if tuple(sfx) == nrgspectral.SPIN else dict.fromkeys(
        SPIN_STEP, 0)
    r = next(iter(views.values()))[0]
    e = r.levels[-1]
    low = {0: np.inf, 1: np.inf} # the lowest state of each parity
    for lab, v in e.items():
        if len(v):
            low[lab[1] % 2] = min(low[lab[1] % 2], float(v[0]))
    ground = min(low, key=low.get)
    Es = min(low[1 - ground], gap)
    edge = Es + gap
    cut, tol = nrgspectral.zero_cut(r), 1e-3*gap
    w0 = float(r.omega_n[-1]) if omega0 is None else omega0
    if field:
        reach = {m: _spin_threshold(e, ground, m, gap, cut, smod)
                 for m in steps.values()}
    else:
        lev = np.sort(np.concatenate([v for lab, v in e.items()
                                      if lab[1] % 2 == ground]))
        reach = {m: (Es, lev) for m in steps.values()}
    curves, sub, loose, top = {}, {}, 0.0, 1e-300
    for comp, (om, wt, _) in {
            (p, c): x for p, (v, pre) in views.items()
            for c, x in nrgspectral._spin_poles(v, pre, kind, False,
                                                sfx).items()}.items():
        far = np.abs(om) >= cut # the elastic weight is in info
        om, wt = om[far], wt[far]
        A, stray = np.zeros(len(es)), 0.0
        near = np.zeros(len(om), dtype=bool)
        for s in (1.0, -1.0): # each side in the energy of its quasiparticle
            # a pole at -w is the adjoint operator at w
            Ec, lev = reach[int(s)*steps[comp[1]]]
            below = (Ec + gap)*(1.0 - nrgspectral.GAP_EDGE)
            sel = (np.sign(om) == s) & (np.abs(om) >= below)
            x = np.maximum(np.abs(om[sel]) - Ec, gap)
            A += np.where(s*es > Ec + gap, _continuum_density(
                es - s*Ec, np.sqrt((x - gap)*(x + gap)),
                np.full(len(x), s), wt[sel], gap, b, w0), 0.0)
            sel = (np.sign(om) == s) & (np.abs(om) < below)
            lev = lev[lev < below]
            if len(lev) and np.any(sel): # on a bound state of that parity
                near[sel] = np.min(np.abs(np.abs(om[sel])[:, None]
                                          - lev[None, :]), axis=1) < tol
            stray += float(np.sum(np.abs(wt[sel & ~near])))
        loose = max(loose, stray)
        top = max(top, float(np.sum(np.abs(wt))))
        line = _merged(om[near], wt[near], tol)
        sub[comp] = line
        if delta_sub is not None and len(line[0]):
            A = A + (delta_sub/np.pi/((es[:, None] - line[0][None, :])**2
                                      + delta_sub**2)) @ line[1]
        curves[comp] = A
    for p in views:
        curves[p, "total"] = curves[p, "zz"] + 0.5*(curves[p, "pm"]
                                                    + curves[p, "mp"])
    edges = {c: reach[m][0] + gap for c, m in steps.items()}
    edges["total"] = min(edges.values())
    return curves, dict(E_parity=low[1] - low[0], E_sub=Es, edge=edge,
                        edges=edges, subgap=sub, background=loose/top)


@capabilities.experimental("stm.nrg_pairing")
def cluster_pairing_poles(start, Delta, wilson, tD, D=1.0, tip=None,
                          keep=2000, T=0.0, su2="auto", bins_per_decade=None,
                          gap_bins=GAP_BINS, stop_gap=None, check=True,
                          **kwargs):
    """Poles of the spectral function of a tip orbital of a fermion
    cluster (an Anderson level, a bipartite cluster) on the Wilson chain
    of a flat BCS band with the gap Delta, by Route A.

    The frame. The transformation of the module docstring with one sign
    per orbital, s_i, rotates the cluster too
    (nrgspectral.dense_cluster_blocks with sublattice=): a hopping between
    two orbitals of opposite sign keeps its form, and so do an exchange, a
    field along z and (U/2)(N_i - 1)^2, while an onsite energy relative to
    half filling, a hopping within one sublattice and a density-density
    term between two orbitals change the number of c electrons, which
    dense_cluster_blocks refuses. A symmetric Anderson level, eps_d =
    -U/2, is the same H in both frames. The chain takes the sign opposite
    to the hybridizing orbital v on its first site and alternates, so
    that every hopping joins opposite signs.

    The vertex. A physical d^dag_{a s} = sum_i w_i d^dag_{i s} of the tip
    orbital a is the half sum of two spectra again: half that of
    sum_i w_i c^dag_{i s} at w and half that of sum_i s_i w_i c^dag_{i -s}
    at -w (E.frame of dense_cluster_blocks names the two). For the vertex
    d^dag + q f^dag_0 of ysr.get_stm_spectrum, with the level and site 0
    of opposite signs, the second is the spectrum at -q.

    start: the StartShell of nrgspectral.fermion_impurity_shell on the
    output of dense_cluster_blocks(..., sublattice=s), with mu = 0 (a
    chemical potential is a pairing in the frame) and one bath. wilson =
    (eps, t): the Wilson chain of the band, n energies and n-1 hoppings,
    whose eps are checked to be rounding (rotated_chain); tD the hopping
    from v to its first site (nrgspectral.bath_hopping for a level of half
    width Gamma). A vertex with q f^dag_0 needs site 0 inside the cluster:
    the cluster is then the level and site 0 with its pairing written out,
    v is site 0, and wilson and tD are the sites from 1 on. D (the half
    width of the band) is the scale of the start shell, as in
    nrgspectral.impurity_poles. tip names the tip orbital, one of the
    tips of dense_cluster_blocks (default the only one). keep, T, su2,
    bins_per_decade, gap_bins, stop_gap and check are those of
    pairing_poles, and extra keywords go to nrgspectral.spectral_poles,
    keep0 among them, None by default (the whole cluster, as in
    impurity_poles).

    Returns omega, weight, info as pairing_poles, for the spectral
    function of the tip summed over spin: by_spin holds each spin, and
    constant and E0 count the sites of the chain only (shell 0 is the
    cluster, which carries its own terms); info also holds tip, tD and the
    rotated chain eps, t."""
    for key in ("shells", "env_eps", "gap", "gap_bins", "bound"):
        if key in kwargs:
            raise ValueError("cluster_pairing_poles builds the rotated chain "
                             "and its shells itself, so it does not take "
                             "%s=" % key)
    info0 = getattr(start, "info", None) or {}
    frame = info0.get("frame")
    if frame is None:
        raise ValueError("cluster_pairing_poles needs a cluster in the "
                         "rotated frame: build it with nrgspectral."
                         "dense_cluster_blocks(..., sublattice=) and "
                         "fermion_impurity_shell")
    if info0.get("mu", 0.0) != 0.0:
        raise ValueError("a chemical potential is a pairing in the rotated "
                         "frame: build the shell with mu = 0")
    if getattr(start, "F2", None) is not None:
        raise ValueError("cluster_pairing_poles takes one bath")
    tips = frame["tips"]
    if tip is None:
        if len(tips) != 1:
            raise ValueError("the cluster has the tips %s: name one with tip="
                             % sorted(tips))
        tip = next(iter(tips))
    if tip not in tips:
        raise ValueError("tip must be one of %s, got %r" % (sorted(tips), tip))
    pairs = {s: tuple(tips[tip][s]) for s in ("up", "dn")}
    names = sorted({x for pr in pairs.values() for x in pr})
    gone = [x for x in names if x not in start.ops]
    if gone:
        raise ValueError("the shell has no operators %s" % gone)
    eps, t = (np.asarray(x) for x in wilson)
    if len(eps) < 1 or len(t) != len(eps) - 1:
        raise ValueError("wilson=(eps, t) needs n energies and n-1 hoppings, "
                         "got %d and %d" % (len(eps), len(t)))
    n = len(eps)
    sv = int(frame["v_sign"])
    # the first site of the chain has the sign -sv: rotated_chain puts +1
    # on its site 0, so it takes the gap -sv*Delta
    Dl = 0.0 - sv*float(Delta)
    _refuse_slopes(kwargs, "cluster_pairing_poles")
    ec, t, _, dropped = rotated_chain(eps, t, Dl, D=D)
    gap = abs(float(Delta))
    stop_omega = _stop_omega(kwargs, stop_gap, gap, T)
    st = nrgspectral.StartShell(
        start.E, start.F, {x: start.ops[x] for x in names},
        {x: start.shift[x] for x in names},
        anti=None if start.anti is None else {x: start.anti[x]
                                              for x in names},
        omega=D, info=start.info, Sp=getattr(start, "Sp", None))
    kwargs.setdefault("keep0", None)
    hops = np.concatenate([[float(tD)], t])
    env = ec if gap != 0.0 else None
    r = _engine(st, ec, hops, su2, "cluster_pairing_poles", gap, keep=keep,
                T=T, bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                env_eps=env, stop_omega=stop_omega, **kwargs)
    C = np.concatenate([[0.0], Dl*np.cumsum((-1.0)**np.arange(n))])
    om, wt, info = _assemble(r, pairs, Delta, T, C[:r.nshells], stop_omega,
                             stop_gap is not None, check,
                             "cluster_pairing_poles", coupled=tD != 0.0)
    info.update(eps_dropped=dropped, eps=ec, t=t, tD=float(tD), tip=tip)
    return om, wt, info


# the keywords of the DMRG head of nrgmps.get_stm_spectrum, which the
# exact start shell of Route A does not read
_HEAD_KEYWORDS = ("m", "k0", "n_tail", "nkry", "stop_tol", "stop_extra",
                  "symmetric", "join", "tip_fermi")


def chain_model(fc):
    """The model of the gapped NRG from what the builder of the chain fc
    recorded (never from a tolerance on its energies): the keywords of
    pairing_spectrum (ns, site, Js, JK, B, Delta, Lambda, D, mesh, route,
    and for a chain given by hand n and wilson) and the twist z of its
    mesh, None for a chain given by hand. Two builders record a flat band
    on (-D, D) with the pairing on every Wilson site and spins coupled by
    exchange only, which keeps the charge of the rotated frame:
    ysr.kondo_chain with a spin 1/2, and ysr.spin_chain_on_metal with one
    spin on one lead (site=[k]), in any order of the sites. These take
    Route A. A lead given by hand (spin_chain_on_metal(wilson=(eps, t)))
    records no symmetric band and takes Route B on its own sites, whatever
    its eps_n. The other chains of ysr on superconducting leads (a spin
    above 1/2, an Anderson level, two leads, two spins on one metal) have
    the exact start shell of ysrtk.metalnrg on Route B, and the model
    returned is then its Metal with the twist z. An island and a surrogate bath raise a ValueError
    that names what they lack; use mode="ED" there. The Hamiltonian of fc
    must be the one its builder set (ysr.check_built_hamiltonian), and
    Delta must be real."""
    if getattr(fc, "Delta_sc", 0.0) == 0.0:
        raise ValueError("Route A is the route with a gap; this chain has "
                         "Delta = 0")
    for x in (getattr(fc, "Delta_sc", 0.0), getattr(fc, "lead_Delta", 0.0)):
        if np.iscomplexobj(np.asarray(x)):
            raise ValueError("Route A needs a real Delta; this chain records "
                             "a complex one, %r" % (x,))
    why = None
    leads = getattr(fc, "bath_sites", None)
    if getattr(fc, "island", None) is not None:
        why = ("its pairing sits on an island and not on every site of the "
               "Wilson chain")
    elif getattr(fc, "surrogate", None) is not None:
        why = "its bath is a surrogate fit and not a Wilson chain"
    elif getattr(fc, "wilson_params", None) is None and leads is None:
        why = "its Wilson chain has no record of the band"
    if why is not None:
        raise ValueError("submode=\"NRG\" with a gap runs spins and "
                         "Anderson levels on Wilson chains with the "
                         "pairing on every site; this chain does not have "
                         "that record: %s. Use mode=\"ED\" on a short chain"
                         % why)
    from .ysr import (check_built_hamiltonian, conserves_sz,
                      spins_are_sites)
    check_built_hamiltonian(fc, "submode=\"NRG\" with a gap")
    if ((leads is not None and len(leads) != 1)
            or getattr(fc, "anderson", None)
            or getattr(fc, "shared_metal", None) is not None
            or getattr(fc, "DM", None) is not None or not conserves_sz(fc)
            or spins_are_sites(fc)
            or (leads is None and getattr(fc, "spin", None) != 0.5)):
        from .ysrtk import metalnrg
        model = metalnrg.Metal(fc)
        if model.gap == 0.0:
            raise ValueError("submode=\"NRG\" with a gap needs a gap on "
                             "every lead, and one lead of this chain is a "
                             "normal metal (Delta = %s): its continuum has no "
                             "gap to broaden the curve from. "
                             "ysr.get_stm_spectrum(submode=\"NRG\") takes it "
                             "on the route of a metal" % (model.delta,))
        return model, None if model.hand is not None else model.z
    wp = fc.wilson_params
    if leads is None: # kondo_chain
        model = dict(ns=1, site=0, Js=0.0, JK=float(fc.J_chain),
                     Delta=float(fc.Delta_sc))
    else: # the spins by label, whatever the order of the sites
        model = dict(ns=len(fc.spin_sites), site=int(fc.contacts[0]),
                     Js=float(fc.Js), JK=float(fc.J_chain),
                     Delta=float(fc.lead_Delta[0]))
    if wp is None: # a lead given by hand: Route B on its own sites
        eps, t = fc.wilson_chain
        model.update(B=float(getattr(fc, "B_imp", 0.0)),
                     Lambda=float(fc.lead_Lambda[0]), D=float(fc.lead_D[0]),
                     route="B", n=len(eps),
                     wilson=(np.array(eps), np.array(t)))
        return model, None
    model.update(B=float(getattr(fc, "B_imp", 0.0)), Lambda=wp["Lambda"],
                 D=wp["D"], mesh=wp["mesh"], route="A")
    return model, float(wp["z"])


def _metal_poles(model, z, n=None, tip=None, U=0.0, q=0.0, keep=1000, T=0.0,
                 su2="auto", stop_gap=None, bins_per_decade=None,
                 gap_bins=GAP_BINS, check=True, pair=0):
    """The info of the poles (pairing_poles) of a chain of ysr on
    superconducting leads beyond spins 1/2 on one lead, by Route B: model
    is its ysrtk.metalnrg.Metal, whose start shell holds the spins, the
    levels and the first site of each of the K leads with its pairing. n
    sites per chain at the twist z (those of fc on leads given by hand);
    two leads run on the interleaved step, with every site that follows
    pairing with the gap of its own lead, as in junction_poles. The mesh of
    the engine begins at the smallest gap, and the spectrum is read with the
    gap of the lead under the tip (_own_gap). pair is that of
    start_shell."""
    from .ysrtk import metalnrg
    chains, eps, t, chan, _, _ = model.chains(n, z)
    start = metalnrg.start_shell(model, [e[0] for e, _ in chains],
                                 omega=model.omega(chains), tip=tip, U=U, q=q,
                                 pair=pair)
    gap = model.gap
    delta = np.asarray(model.delta)[[0]*len(eps) if chan is None else chan]
    stop_omega = _stop_omega({}, stop_gap, gap, T)
    r = _engine(start, eps, t, su2, "get_stm_spectrum", gap, keep=keep, T=T,
                bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                step_kw=None if chan is None else dict(step="interleaved",
                                                       channels=chan),
                stop_omega=stop_omega, delta=delta,
                env_logz=site_log_partition(eps, delta))
    info = _assemble(r, ROUTE_B_PAIRS, gap, T, np.zeros(r.nshells),
                     stop_omega, stop_gap is not None, check,
                     "get_stm_spectrum", coupled=model.coupled, route="B",
                     qmod=2)[2]
    info.update(eps=eps, t=t, chains=chains, site_channels=chan)
    leads = np.flatnonzero(model.a[model.tip if tip is None else tip])
    if len(leads) == 1:
        _own_gap(info, abs(model.delta[leads[0]]))
    return info


def _own_gap(info, own):
    """Read the parts of info, split at the smallest gap of two leads, at
    the gap own of the lead under the tip. Every lead keeps its fermion
    parity, and the tip changes that of its own one. So the continuum begins
    at own, and a pole between the two gaps is a bound state of the spin
    under the tip: it goes to the subgap lines."""
    if not own > info["Delta"]*(1.0 + nrgspectral.GAP_EDGE):
        return
    parts, c = info["parts"], info["parts"]["continuum"]
    a = np.abs(c["omega"])
    line = a < own*(1.0 - nrgspectral.GAP_EDGE)
    moved = float(np.sum(c["weight"][line]))
    sub = _merged(np.concatenate([info["subgap"]["omega"], c["omega"][line]]),
                  np.concatenate([info["subgap"]["weight"],
                                  c["weight"][line]]),
                  PEAK_MERGE*info["Delta"])
    some = np.abs(sub[1]) > 1e-12*np.sum(np.abs(c["weight"])) # not empty bins
    info["subgap"] = parts["peaks"] = dict(omega=sub[0][some],
                                           weight=sub[1][some])
    a = a[~line]
    parts["continuum"] = dict(omega=c["omega"][~line],
                              weight=c["weight"][~line],
                              xi=np.sqrt(np.maximum((a - own)*(a + own), 0.0)),
                              side=c["side"][~line])
    info["weights"]["peaks"] += moved
    info["weights"]["continuum"] -= moved
    info["Delta"] = own


def _metal_sites(model, stop_gap, T):
    """Enough sites per lead for every chain of model to reach the stop."""
    so = model.gap*(stop_gap if stop_gap is not None else STOP_GAP)
    if T > 0.0:
        so = min(so, T/100.0)
    return max(nrgspectral._chain_length(so, L, D) for D, L, _ in model.bands)


@capabilities.experimental("stm.nrg_pairing")
def chain_stm_spectrum(fc, es, U=0.0, q=0.0, head=None, nz=None, b=0.4,
                       omega0=None, T=0.0, keep="default",
                       stop_gap=STOP_GAP, delta_sub=None, su2="auto",
                       keep_check=True, return_poles=False, imp=None,
                       **kwargs):
    """ysr.get_stm_spectrum(fc, es, submode="NRG") on a chain with a gap:
    pairing_spectrum on the model that the builder of fc recorded
    (chain_model), in the units of the other routes of get_stm_spectrum
    (the chain's own normalization, continuum_norm=False: multiply by
    fc.dos_factor for the continuum). On a recorded band (Route A) the
    result is averaged over nz twists from the z of fc (nz = 4 by
    default), and the NRG uses its own Wilson chain, long enough to reach
    stop_gap*Delta, and not the sites of fc. A lead given by hand has no
    mesh to twist: Route B runs once on its own sites (nz None or 1, and
    a larger nz raises), down to stop_gap*Delta or to its last site.
    A spin S > 1/2 with its anisotropy, an Anderson level and two leads,
    one per spin or level, take Route B on the start shell of
    ysrtk.metalnrg (_metal_poles), with the same twists; imp is then the
    site of the spin or level under the tip (default fc.tip_spin).
    keep (1000 by default, metalnrg.KEEP on two leads), T, b, omega0,
    stop_gap, su2 and keep_check are those of pairing_spectrum; b = 0.4
    at every nz, the rule of ysrtk.zaverage for the continuum of a gapped
    bath. delta_sub is the half width of the Lorentzian of a subgap line
    at T = 0, the meaning of delta on the ED route of get_stm_spectrum,
    and so is its default, 0.02 (max(es) - min(es)), so that one call
    draws the same lines on both routes (no line for a single energy).
    head None or "exact" (the start shell of the spins and the first
    Wilson site) is the only head with a gap, and the keywords of the
    DMRG head are refused. Returns (es, A), or with return_poles
    (es, A, info), info that of pairing_spectrum(info=True)."""
    if head not in (None, "exact"):
        raise ValueError("submode=\"NRG\" with a gap runs the exact start "
                         "shell (head=\"exact\", the default with a gap); a "
                         "DMRG head with a gap is phase 7 of docs/"
                         "nrg_pairing_plan.md and is not built")
    unread = sorted(k for k in kwargs if k in _HEAD_KEYWORDS)
    if unread:
        raise ValueError("submode=\"NRG\" with a gap has no DMRG head, so %s "
                         "is not read" % ", ".join(unread))
    if kwargs:
        raise TypeError("get_stm_spectrum(submode=\"NRG\") with a gap got an "
                        "unexpected keyword argument %r" % sorted(kwargs)[0])
    if q != 0.0 and not getattr(fc, "anderson", None):
        raise ValueError("q= is the direct tunneling of a tip on an Anderson "
                         "level; on a Kondo spin the direct path is U=")
    if U != 0.0 and getattr(fc, "anderson", None):
        raise ValueError("U is the potential scattering of the exchange "
                         "vertex of a Kondo spin; a tip on an Anderson level "
                         "takes q=")
    model, z = chain_model(fc)
    if z is None: # a lead given by hand
        if nz not in (None, 1):
            raise ValueError("nz=%r: a lead given by hand (wilson=) has no "
                             "mesh to twist, so the NRG runs once on its own "
                             "sites; leave nz=None" % (nz,))
        nz, z = 1, 0.0
    elif nz is None:
        nz = 4
    es = np.asarray(es, dtype=float)
    if delta_sub is None and len(es): # the default of the ED route
        width = 0.02*(float(np.max(es)) - float(np.min(es)))
        delta_sub = width if width > 0.0 else None
    if not isinstance(model, dict): # a metalnrg.Metal on Route B
        from .ysrtk import metalnrg
        from .ysrtk.zaverage import twists
        tip = metalnrg.tip_contact(fc, model, imp)
        n = None if model.hand is not None else _metal_sites(model, stop_gap,
                                                             T)
        if keep == "default":
            keep = 1000 if model.K == 1 else metalnrg.KEEP

        def run(zk, k):
            return _metal_poles(model, zk, n=n, tip=tip, U=U, q=q, keep=k,
                                T=T, su2=su2, stop_gap=stop_gap,
                                bins_per_decade=1000, check=False)
        A, info = _twist_average(
            es, run, [(z + dz) % 1.0 for dz in twists(nz)], model.gap, T, b,
            omega0, delta_sub, keep, keep_check, 1.0, "get_stm_spectrum",
            stop_gap is not None)
        info["route"] = "B"
        return (es, A, info) if return_poles else (es, A)
    if imp is not None:
        raise ValueError("submode=\"NRG\" puts the tip on fc.tip_spin, so imp "
                         "must be None on a chain with one Wilson chain")
    if keep == "default":
        keep = 1000
    out = pairing_spectrum(
        es, U=U, keep=keep, T=T, nz=nz, b=b, omega0=omega0,
        delta_sub=delta_sub, stop_gap=stop_gap, continuum_norm=False,
        info=return_poles, z=z, su2=su2, keep_check=keep_check, **model)
    return out


def anomalous_spectrum(fc, es, U=0.0, q=0.0, imp=None, nz=None, b=0.4,
                       omega0=None, T=0.0, keep="default", stop_gap=None,
                       delta_sub=None, keep_check=True):
    """The body of ysr.get_anomalous_spectrum. V_up adds a charge and
    V_dn^dag removes one, and both change S^z by 1/2, so with a pairing they
    share their labels and X_+- = V_up +- V_dn^dag is one operator, with the
    partner V_dn -+ V_up^dag. The spectrum of X_+ minus that of X_-, over
    four, is the cross spectrum of the two."""
    from .ysr import check_built_hamiltonian
    from .ysrtk import metalnrg
    from .ysrtk.zaverage import twists
    where = "get_anomalous_spectrum"
    check_built_hamiltonian(fc, where)
    model = metalnrg.Metal(fc)
    if model.gap == 0.0:
        raise ValueError("%s needs a gap on every lead (Delta = %s)"
                         % (where, model.delta))
    level = model.levels is not None
    if (U != 0.0 and level) or (q != 0.0 and not level):
        raise ValueError("U= is the direct path of a tip on a Kondo spin, and "
                         "q= that of a tip on an Anderson level")
    z = 0.0 if model.hand is not None else model.z
    if nz is None:
        nz = 1 if model.hand is not None else 4
    elif model.hand is not None and nz != 1:
        raise ValueError("a chain given by hand has one mesh: nz=1")
    es = np.asarray(es, dtype=float)
    if delta_sub is None and len(es):
        delta_sub = 0.02*(float(np.max(es)) - float(np.min(es))) or None
    if keep == "default":
        keep = 1000 if model.K == 1 else metalnrg.KEEP
    n = None if model.hand is not None else _metal_sites(model, stop_gap, T)
    tip = metalnrg.tip_contact(fc, model, imp)
    A, infos = np.zeros(len(es)), []
    for sign in (1, -1):
        def run(zk, k):
            return _metal_poles(model, zk, n=n, tip=tip, U=U, q=q, keep=k,
                                T=T, stop_gap=stop_gap, bins_per_decade=1000,
                                check=False, pair=sign)
        As, info = _twist_average(
            es, run, [(z + dz) % 1.0 for dz in twists(nz)], model.gap, T, b,
            omega0, delta_sub, keep, keep_check, 1.0, where,
            stop_gap is not None)
        A = A + 0.25*sign*As
        infos.append(info)
    lines = [dict(omega=np.concatenate([x["omega"], y["omega"]]),
                  weight=0.25*np.concatenate([x["weight"], -y["weight"]]))
             for x, y in zip(infos[0]["subgap"], infos[1]["subgap"])]
    return es, A, dict(subgap=lines, runs=infos)


# Route B: the labels (Q mod 2, 2Sz), for every chain with a gap

ROUTE_B_REFUSED = ("shells", "env_eps", "env_logz", "gap", "gap_bins",
                   "bound", "delta") # what routeb_poles builds itself
ROUTE_B_PAIRS = {"up": ("up", None), "dn": ("dn", None)} # no mirror


def pairing_route(symmetric_band, symmetric_impurity, dos=False):
    """The route of a chain with a gap (docs/nrg_pairing_plan.md, "The
    decision"), from what the builder of the chain recorded, never from a
    tolerance on its eps_n: "A", the rotated frame, when the band is
    particle-hole symmetric by construction (a flat band on (-D, D)) with
    no dos, and the impurity keeps the axial charge (spins with no
    potential scattering, an Anderson level at eps_d = -U/2 exactly);
    "B" for everything else. Route B also takes every chain of Route A,
    at larger blocks."""
    return "A" if (symmetric_band and symmetric_impurity and not dos) else "B"


def site_log_partition(eps, Delta):
    """env_logz of nrgspectral.spectral_poles for the sites of a chain
    with a pairing (Route B): a function of T that returns, for every
    site k, ln z_k of the site alone, eps_k N + Delta (pair + h.c.), with
    the empty site at zero energy. The singly occupied states sit at
    eps_k, and the empty and the doubly occupied state mix into
    eps_k -+ E_k, E_k = sqrt(eps_k^2 + Delta^2), so

        z_k = 2 exp(-eps_k/T) + 2 exp(-eps_k/T) cosh(E_k/T)
            = exp((E_k - eps_k)/T) (1 + exp(-E_k/T))^2.

    E_k - eps_k is formed as Delta^2/(E_k + eps_k) for eps_k > 0, which
    keeps its digits when Delta is small. At Delta = 0 it is
    2 ln(1 + exp(-eps_k/T)), the env_eps of a normal site. On a gapped
    chain eps_k is counted with Delta: a later site keeps the gap at
    every scale, and with the site counted whole a decoupled tail is
    exact (tests/test_nrg_pairing_routeb.py). Delta may also be one value
    per site, complex for a pairing with a phase (junction_poles): only
    |Delta_k| enters, since the phase of one site alone is a gauge."""
    eps = np.asarray(eps, dtype=float)
    if np.ndim(Delta) == 0 and not np.iscomplexobj(Delta):
        D2 = float(Delta)**2
    else:
        D2 = np.abs(np.asarray(Delta))**2
    E = np.sqrt(eps*eps + D2)
    pos = eps > 0.0
    lift = np.where(pos, D2/np.where(pos, E + eps, 1.0), E - eps)

    def logz(T):
        return lift/T + 2.0*np.log1p(np.exp(-E/T))
    return logz


def routeb_shell(Delta, ns=1, site=None, Js=0.5, JK=0.2, B=0.0, U=0.0,
                 eps0=0.0, omega=1.0, operators="tip", project=None,
                 Jz=None, spin=False, S=None, Dz=0.0):
    """The start shell of Route B: ns spins and the first Wilson site,
    with its physical onsite energy eps0 (the eps_0 of the band plus any
    potential scattering) and the pairing Delta (f^dag_up f^dag_dn + h.c.)
    on it, in the labels (Q mod 2, 2Sz). The vertex is the physical one,
    X^dag_a of ysr.tunneling_operators ("tip") or f^dag_{0 a} ("ldos"),
    with no half sum. The keywords are those of pairing_shell. At
    Delta = 0 it is nrgspectral.spin_cluster_shell (Jz None) with the
    labels (Q, 2Sz), the shell of the normal route bit for bit. spin=True
    (with Jz and project None) attaches the total S^+ (start.Sp) for the
    route on multiplets, labels (Q mod 2, 2S); at Delta = 0 the shell is
    then nrgsu2.cluster_shell, that of the normal route on multiplets."""
    ns = int(ns)
    if not 1 <= ns <= nrgspectral.MAX_START_SPINS:
        raise ValueError("routeb_shell: 1 <= ns <= %d, got %r"
                         % (nrgspectral.MAX_START_SPINS, ns))
    if site is not None and (site != int(site) or not 0 <= site < ns):
        raise ValueError("site must be one of the spins 0..%d, got %r"
                         % (ns - 1, site))
    if operators not in ("tip", "ldos"):
        raise ValueError("operators must be \"tip\" or \"ldos\", got %r"
                         % (operators,))
    spin = (bool(spin) and Jz is None and project is None
            and not nrgspectral._anisotropic(ns, S, Dz))
    if Delta == 0.0 and Jz is None and spin:
        s0 = ns - 1 if site is None else int(site)
        Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(ns, Js, B, S=S)
        start = nrgsu2.cluster_shell.__wrapped__(
            Hc, s2, Sz[s0], Sp[s0], sum(Sp), JK=JK, U=U, eps0=eps0,
            omega=omega, operators=operators,
            info=dict(ns=ns, site=s0, Js=Js, JK=JK, B=B, U=U, eps0=eps0,
                      operators=operators, project=None, S=S))
    elif Delta == 0.0 and Jz is None:
        start = nrgspectral.spin_cluster_shell(
            ns=ns, site=site, Js=Js, JK=JK, B=B, U=U, eps0=eps0, omega=omega,
            operators=operators, project=project, S=S, Dz=Dz)
    else:
        start = _xxz_shell(ns, site, Js, JK, JK if Jz is None else float(Jz),
                           B, U, eps0, omega, operators, pair=float(Delta),
                           mod=None if Delta == 0.0 else 2, project=project,
                           spin=spin, S=S, Dz=Dz)
    start.info.update(Delta=float(Delta), route="B")
    return start


def anderson_shell(eps_d, Ud, tD, Delta, eps0=0.0, B=0.0, q=0.0, omega=1.0,
                   operators="tip", spin=False):
    """The start shell of Route B for an Anderson level: the level d,
    eps_d N_d + Ud n_{d up} n_{d dn} + B S^z_d, that hops tD onto the
    first Wilson site, eps0 N_0 + Delta (f^dag_{0 up} f^dag_{0 dn} + h.c.).
    The Jordan-Wigner order is the level, then the site, so (-1)^Q with Q
    the electrons of both is the parity the next sites see. The labels
    are (Q mod 2, 2Sz), and (Q, 2Sz) at Delta = 0. operators="tip" gives
    X^dag_s = d^dag_s + q f^dag_{0 s}, the vertex of a tip on an Anderson
    site in ysr.tunneling_operators ("up", "dn"); "ldos" gives
    f^dag_{0 s}. spin=True attaches the total S^+ (start.Sp), for the
    route on multiplets."""
    if operators not in ("tip", "ldos"):
        raise ValueError("operators must be \"tip\" or \"ldos\", got %r"
                         % (operators,))
    cl = nrgspectral._local_site()
    P4, I4 = np.diag([1.0, -1.0, -1.0, 1.0]), np.eye(4)
    d = {s: np.kron(cl[s], I4) for s in (1, -1)}
    f = {s: np.kron(P4, cl[s]) for s in (1, -1)}
    nu, nd = d[1].T @ d[1], d[-1].T @ d[-1]
    H = eps_d*(nu + nd) + Ud*(nu @ nd) + 0.5*B*(nu - nd)
    H = H + eps0*(f[1].T @ f[1] + f[-1].T @ f[-1])
    for s in (1, -1):
        h = d[s].T @ f[s]
        H = H + tD*(h + h.T)
    pr = f[1].T @ f[-1].T # f^dag_up f^dag_dn of the site, no sign
    H = H + Delta*(pr + pr.T)
    if operators == "tip":
        ops = {"up": d[1].T + q*f[1].T, "dn": d[-1].T + q*f[-1].T}
    else:
        ops = {"up": f[1].T, "dn": f[-1].T}
    mod = None if Delta == 0.0 else 2
    labels = [_shifted((_NLOC[a], _S2LOC[a]), (_NLOC[b], _S2LOC[b]), mod)
              for a in range(4) for b in range(4)]
    shift = {"up": (1, 1), "dn": (1, -1)}
    info = dict(eps_d=eps_d, Ud=Ud, tD=tD, Delta=float(Delta), eps0=eps0,
                B=B, q=q, operators=operators, route="B")
    if spin:
        Splus = d[1].T @ d[-1] + f[1].T @ f[-1]
        return nrgsu2._dense_spin_shell(H, labels, f, ops, shift, Splus,
                                        omega, info, mod=mod)
    return nrgspectral._shell_from_dense(H, labels, f, ops, shift, omega,
                                         info=info, mod=mod)


def _routeb_chain(n, Lambda, D, z, mesh, wilson, dos):
    """The physical Wilson chain of Route B: wilson_chain of the band
    (-D, D) with dos (None flat), or wilson=(eps, t) as it is."""
    if wilson is None:
        return wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                        dos=dos, z=z, mesh=mesh)
    if dos is not None:
        raise ValueError("give wilson=(eps, t) or dos, not both")
    eps, t = (np.asarray(x) for x in wilson)
    if np.any(np.imag(t) != 0.0) or np.any(np.imag(eps) != 0.0):
        raise ValueError("Route B needs a real chain: with pairing the phase "
                         "of a hopping is not a gauge")
    eps, t = np.real(eps).astype(float), np.real(t).astype(float)
    if len(eps) != n or len(t) != n - 1:
        raise ValueError("wilson=(eps, t) needs %d energies and %d hoppings"
                         % (n, n - 1))
    return eps, t


def _routeb_run(start, eps, t, Delta, keep, T, stop_gap, bins_per_decade,
                gap_bins, where, kwargs, su2=False):
    """The engine on a start shell of Route B and the sites that follow it
    (eps, t), with the pairing Delta on every one of them (delta) and
    their partition functions in the full density matrix
    (site_log_partition). At Delta = 0 nothing of the gap is passed, and
    the run is the normal one. Returns the run and its stop; the caller
    hands them to _assemble with ROUTE_B_PAIRS, the physical vertex with
    no mirror, and no constant, so that a warning points at its own
    caller."""
    for key in ROUTE_B_REFUSED:
        if key in kwargs:
            raise ValueError("%s builds the chain and its shells itself, so "
                             "it does not take %s=" % (where, key))
    _refuse_slopes(kwargs, where)
    gap = abs(float(Delta))
    stop_omega = _stop_omega(kwargs, stop_gap, gap, T)
    if gap != 0.0:
        kwargs.update(delta=np.full(len(eps), float(Delta)),
                      env_logz=site_log_partition(eps, Delta))
    r = _engine(start, eps, t, su2, where, gap, keep=keep, T=T,
                bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                stop_omega=stop_omega, **kwargs)
    return r, stop_omega


@capabilities.experimental("stm.nrg_pairing")
def routeb_poles(ns=1, n=20, site=None, Js=0.5, JK=0.2, Delta=0.1,
                 Lambda=4.0, D=1.0, B=0.0, z=0.0, mesh="mean", wilson=None,
                 U=0.0, keep=400, T=0.0, operators="tip", project=None,
                 Jz=None, bins_per_decade=None, gap_bins=GAP_BINS,
                 stop_gap=None, check=True, dos=None, potential=0.0,
                 su2="auto", S=None, Dz=0.0, **kwargs):
    """Poles of the STM spectrum of ns spins on the Wilson chain of a BCS
    band with the gap Delta by Route B (docs/nrg_pairing_plan.md): the
    physical chain, with the labels (Q mod 2, 2Sz), for a band that is not
    particle-hole symmetric (dos, a function on (-D, D) that is not even,
    or wilson=(eps, t) with eps_n != 0) and potential scattering
    potential N_0 on the first Wilson site; it also takes every chain of
    Route A. The keywords and the result are those of pairing_poles, with
    route "B" and Delta in info, constant 0 and E0 the physical ground
    energy of every shell (no frame), eps and t the physical chain, and
    potential. The vertex is the physical one, so by_spin holds the
    engine operators as they are (no half sum), and the sum rule is that
    of the engine. The full density matrix at T > 0 counts every later
    site with its partition function (site_log_partition), and the drift
    takes the partner of a state of the last shell two shells before with
    the same label (_drift). su2 is that of pairing_poles: "auto" runs
    the multiplets (Q mod 2, 2S) of nrgsu2 at zero field with the
    isotropic exchange, True asks for them, False runs the abelian
    labels.

    At Delta = 0 the labels are (Q, 2Sz) and the run with su2=False is
    nrgspectral.chain_poles on the same chain, bit for bit."""
    eps, t = _routeb_chain(n, Lambda, D, z, mesh, wilson, dos)
    omega = np.sqrt(Lambda)*abs(t[0]) if n > 1 and t[0] != 0 else D
    eps0 = eps[0] if potential == 0.0 else eps[0] + potential
    start = routeb_shell(Delta, ns=ns, site=site, Js=Js, JK=JK, B=B, U=U,
                         eps0=eps0, omega=omega, operators=operators,
                         project=project, Jz=Jz, spin=su2 is not False,
                         S=S, Dz=Dz)
    r, stop_omega = _routeb_run(start, eps[1:], t, Delta, keep, T, stop_gap,
                                bins_per_decade, gap_bins, "routeb_poles",
                                kwargs, su2=su2)
    coupled = JK != 0.0 or (Jz is not None and Jz != 0.0)
    om, wt, info = _assemble(r, ROUTE_B_PAIRS, Delta, T, np.zeros(r.nshells),
                             stop_omega, stop_gap is not None, check,
                             "routeb_poles", coupled=coupled, route="B",
                             qmod=None if Delta == 0.0 else 2)
    info.update(eps=eps, t=t, potential=float(potential))
    return om, wt, info


@capabilities.experimental("stm.nrg_pairing")
def routeb_anderson_poles(eps_d=-0.2, Ud=0.6, Gamma=0.02, n=20, Delta=0.1,
                          Lambda=4.0, D=1.0, B=0.0, z=0.0, mesh="mean",
                          wilson=None, dos=None, q=0.0, keep=400, T=0.0,
                          operators="tip", bins_per_decade=None,
                          gap_bins=GAP_BINS, stop_gap=None, check=True,
                          su2="auto", **kwargs):
    """Poles of the spectrum of an Anderson level on the Wilson chain of a
    BCS band by Route B, at any eps_d (the level of ysr.anderson_spin_chain
    with one site): the start shell anderson_shell, with the hopping
    tD = nrgspectral.bath_hopping(Gamma, D, Lambda, mesh) onto the first
    site, and the chain of routeb_poles. operators="tip" is
    X^dag_s = d^dag_s + q f^dag_{0 s}, at q = 0 the spectral function of
    the level; "ldos" is f^dag_{0 s}. The result is that of routeb_poles,
    with tD in info. B is a field on the level only. The sum rule of
    "tip" is 2 (1 + q^2)."""
    eps, t = _routeb_chain(n, Lambda, D, z, mesh, wilson, dos)
    tD = nrgspectral.bath_hopping(Gamma, D=D, Lambda=Lambda, mesh=mesh)
    omega = np.sqrt(Lambda)*abs(t[0]) if n > 1 and t[0] != 0 else D
    start = anderson_shell(eps_d, Ud, tD, Delta, eps0=eps[0], B=B, q=q,
                           omega=omega, operators=operators,
                           spin=su2 is not False)
    r, stop_omega = _routeb_run(start, eps[1:], t, Delta, keep, T, stop_gap,
                                bins_per_decade, gap_bins,
                                "routeb_anderson_poles", kwargs, su2=su2)
    om, wt, info = _assemble(r, ROUTE_B_PAIRS, Delta, T, np.zeros(r.nshells),
                             stop_omega, stop_gap is not None, check,
                             "routeb_anderson_poles", coupled=tD != 0.0,
                             route="B", qmod=None if Delta == 0.0 else 2)
    info.update(eps=eps, t=t, tD=tD)
    return om, wt, info


# ---------------------------------------------------------------------------
# A Josephson junction: a cluster between superconducting leads with
# different phases (Route B on two or three baths, a complex pairing)
# ---------------------------------------------------------------------------

# what junction_poles builds itself, and what the complex pass does not take
JUNCTION_REFUSED = ("shells", "env_eps", "env_logz", "gap", "gap_bins",
                    "bound", "delta", "channels", "dz", "seed", "adaptive",
                    "device", "pairs")
# josephson_current warns when the current moves by more than this share of
# its largest value between keep/2 and keep: the change at keep/2 is several
# times the error at keep (a doublet level at phi = pi/4: 8.6% of the largest
# current from keep 200 to 400, then 0.8% from 400 to 800)
CURRENT_TOL = 0.1
# junction_poles and josephson_current warn when the currents of all leads,
# which add to zero for the exact state, add to more than this share of the
# largest of them (on a truncated run the sum is the sum of their errors)
CURRENT_SUM_TOL = 1e-2
# a sum or a change of currents below this share of the largest tD, the
# scale of the bond operators, is rounding: the exact current vanishes at a
# phase difference of 0 or pi, for a phase common to all leads and for one
# lead, and a ratio of two such numbers says nothing
CURRENT_ZERO = 1e-12
PHASE_ROUNDING = 4.0*np.finfo(float).eps # |Im Delta|/|Delta| of a real gap
PH_TOL = 1e-10 # of the charge rotation of a cluster: its residual, relative,
# and the splitting of a level it may join, over the scale of the energies


def _junction_leads(start, Delta, Gamma):
    """The leads of a junction on the baths of start: their number K,
    Delta as K complex gaps |Delta_c| exp(i phi_c) and Gamma as K half
    widths, checked."""
    K = len(nrgspectral._baths(start))
    Dl = np.atleast_1d(np.asarray(Delta, dtype=complex))
    G = np.atleast_1d(np.asarray(Gamma, dtype=float))
    if Dl.shape != (K,) or G.shape != (K,):
        raise ValueError("the start shell has %d bath%s, so Delta and Gamma "
                         "need one value per lead, got %r and %r"
                         % (K, "" if K == 1 else "s", Delta, Gamma))
    if not np.all(np.isfinite(Dl)) or not np.all(G >= 0.0):
        raise ValueError("Delta must be finite and Gamma >= 0, got %r and %r"
                         % (Delta, Gamma))
    if getattr(start, "info", {}).get("charge_mod") != 2:
        raise ValueError("a junction needs a start shell with the labels "
                         "(Q mod 2, 2Sz): build it with "
                         "nrgspectral.fermion_impurity_shell(..., "
                         "parity=True)")
    return K, Dl, G


def _junction_sites(K, n, Lambda, D, z, mesh, wilson, step):
    """The Wilson sites of the K chains in the order of the pass: their
    energies, the hoppings after the first site of each chain, the chain
    of each site, the keywords of the step for the engine, the step and
    the chains, as nrgspectral.impurity_poles builds them: one chain, two
    chains interleaved site by site (step="pair", both at the twist z), or
    the interleaved NRG of two or three chains (step="interleaved", the
    twists channel_twists(z, K), merged by scale). step=None is
    "interleaved" for two and three leads: on the zp mesh at z > 0 the
    first hoppings of a chain do not fall (0.59, 0.63, 0.52 at z = 0.25,
    Lambda = 4), and the pair step cuts 16 times keep states there, with
    no separation of scales (docs/development.md, "A Josephson
    junction")."""
    if step is None:
        step = "pair" if K == 1 else "interleaved"
    if step not in nrgspectral.STEPS:
        raise ValueError("step must be one of %s, got %r"
                         % (", ".join('"%s"' % x for x in nrgspectral.STEPS),
                            step))
    if K == 1 or step == "pair":
        if K == 3:
            raise ValueError("three leads take step=\"interleaved\"")
        if wilson is None:
            eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D),
                                              z=z, mesh=mesh)
        else:
            eps, t = (np.asarray(x, dtype=float) for x in wilson)
            if len(eps) != n or len(t) != n - 1:
                raise ValueError("wilson=(eps, t) needs %d energies and %d "
                                 "hoppings" % (n, n - 1))
        if K == 1:
            return eps, t, [0]*n, {}, step, [(eps, t)]
        return (np.repeat(eps, 2), np.repeat(t, 2),
                [j % 2 for j in range(2*n)], {}, step, [(eps, t)]*2)
    chains, meps, mt, chan = nrgspectral._interleaved_chains(
        n, Lambda, D, z, mesh, wilson, None, K=K)
    chan = list(range(K)) + list(chan)
    return (np.concatenate([[c[0][0] for c in chains], meps]), mt, chan,
            dict(step="interleaved", channels=chan), step, chains)


def _current_ratio(x, scale, tD):
    """x/scale, a sum or a change x >= 0 of lead currents over the largest
    current scale, and 0 when x is rounding, at most CURRENT_ZERO of the
    largest hopping tD. A NaN stays one or gives inf, so it fails a bound."""
    if x <= CURRENT_ZERO*float(np.max(np.abs(tD), initial=0.0)):
        return 0.0
    return x/scale if scale > 0.0 else np.inf


def _charge_signs(start, D):
    """The signs s_c of the orbitals d_c of the baths of a cluster shell
    under a charge rotation that commutes with its H (module docstring),
    or None when there is none. The generator X = T^x of the cluster is a
    real symmetric matrix that keeps the labels, joins degenerate states
    only (it commutes with H) and obeys, for every c,

        [X, d_c dn] = (s_c/2) d^dag_c up,  [X, d_c up] = -(s_c/2) d^dag_c dn,

    which is linear in X: it is solved by least squares for s_0 = +1 (a
    common sign is a gauge) and each choice of the others, and accepted
    when the residual is below PH_TOL. These relations are all that the
    rotation of the junction needs, whatever orbitals the cluster has
    besides the d_c. A cluster that is not particle-hole symmetric, or
    whose sectors were cut by a window, has no solution."""
    import itertools
    from scipy.sparse.linalg import LinearOperator, lsqr
    baths = nrgspectral._baths(start)
    if any(np.iscomplexobj(M) for Fc in baths for b in Fc.values()
           for M in b.values()):
        return None
    off, dim = {}, 0
    for lab in sorted(start.E):
        off[lab] = dim
        dim += len(start.E[lab])
    e = np.concatenate([start.E[lab] for lab in sorted(start.E)])
    which = np.concatenate([np.full(len(start.E[lab]), k)
                            for k, lab in enumerate(sorted(start.E))])
    mask = ((which[:, None] == which[None, :])
            & (np.abs(e[:, None] - e[None, :]) <= PH_TOL*max(np.ptp(e), D)))
    d = [(_dense_blocks(Fc[1], off, dim), _dense_blocks(Fc[-1], off, dim))
         for Fc in baths]
    ops = [M for pair in d for M in pair]
    n2 = dim*dim

    def generator(x):
        X = np.reshape(x, (dim, dim))
        return 0.5*mask*(X + X.T)

    def commutators(x):
        X = generator(x)
        return np.concatenate([(X @ M - M @ X).ravel() for M in ops])

    def adjoint(y):
        Y = np.reshape(y, (len(ops), dim, dim))
        return generator(sum(y1 @ M.T - M.T @ y1
                             for y1, M in zip(Y, ops))).ravel()
    A = LinearOperator((len(ops)*n2, n2), matvec=commutators,
                       rmatvec=adjoint, dtype=float)
    size = max(float(np.max(np.abs(M))) for M in ops)
    for rest in itertools.product((1.0, -1.0), repeat=len(d) - 1):
        signs = (1.0,) + rest
        rhs = np.concatenate([x.ravel() for s, (up, dn) in zip(signs, d)
                              for x in (-0.5*s*dn.T, 0.5*s*up.T)])
        x = lsqr(A, rhs, atol=1e-14, btol=1e-14, iter_lim=300)[0]
        if np.max(np.abs(commutators(x) - rhs)) <= PH_TOL*size:
            return np.array(signs)
    return None


def _dense_blocks(blocks, off, dim, dtype=float):
    """A dense matrix from its blocks {(out, in): M} between the labels of
    a shell, with the offsets off of each label."""
    M = np.zeros((dim, dim), dtype=dtype)
    for (lo, li), B in blocks.items():
        if lo in off and li in off:
            M[off[lo]:off[lo] + B.shape[0], off[li]:off[li] + B.shape[1]] = B
    return M


def _junction_start(start, Dl, tD, eps0, D, signs=None):
    """The start shell of a junction: the cluster of start (a shell of
    fermion_impurity_shell(parity=True), its eigenstates by label) and
    the first Wilson site of each of the K leads, in this order of the
    Jordan-Wigner string, written out densely,

        H = H_cluster + sum_c [eps0_c n_c0 + Delta_c f^dag_c0up f^dag_c0dn
            + h.c. + tD_c sum_s (d^dag_cs f_c0s + h.c.)],

    d_c the orbital of lead c (start.F, F2, F3), and diagonalized in its
    labels (Q mod 2, 2Sz). The shell carries the tip operators of start,
    the last sites of the K chains (F, F2, F3 = f_c0), the total S^+ when
    start has it (the route on multiplets), and the observables
    "current_c" = (i tD_c/2) sum_s (d^dag_cs f_c0s - h.c.), whose
    expectation value is dE/dphi_c (josephson_current). With signs, those
    of _charge_signs, Dl and eps0 are the real pairings and the energies
    of the rotated frame (module docstring), and the observables are the
    rotated ones, real."""
    from . import nrgsu2
    K = len(Dl)
    labs = sorted(start.E)
    off, dim = {}, 0
    for lab in labs:
        off[lab] = dim
        dim += len(start.E[lab])
    par = np.concatenate([np.full(len(start.E[lab]), (-1.0)**(lab[0] % 2))
                          for lab in labs])
    Pc = np.diag(par)
    one = np.eye(dim)
    cl = nrgspectral._local_site()
    P4, I4 = np.diag([1.0, -1.0, -1.0, 1.0]), np.eye(4)

    def site_op(k, m):
        """m on the site of lead k, with the strings of the cluster and of
        the sites before it."""
        out = Pc
        for j in range(K):
            out = np.kron(out, P4 if j < k else (m if j == k else I4))
        return out

    def cluster_op(M):
        out = M
        for j in range(K):
            out = np.kron(out, I4)
        return out
    f = [{s: site_op(k, cl[s]) for s in (1, -1)} for k in range(K)]
    baths = nrgspectral._baths(start)
    d = [{s: cluster_op(_dense_blocks(Fc[s], off, dim)) for s in (1, -1)}
         for Fc in baths]
    cplx = bool(np.any(np.imag(Dl) != 0.0))
    H = cluster_op(np.diag(np.concatenate([start.E[lab] for lab in labs])))
    H = H.astype(complex) if cplx else H
    for k in range(K):
        n = f[k][1].T @ f[k][1] + f[k][-1].T @ f[k][-1]
        pair = f[k][1].T @ f[k][-1].T # f^dag_up f^dag_dn, no string
        Dk = Dl[k] if cplx else float(np.real(Dl[k]))
        H = H + eps0[k]*n + Dk*pair + np.conj(Dk)*pair.T
        for s in (1, -1):
            h = d[k][s].conj().T @ f[k][s]
            H = H + tD[k]*(h + h.conj().T)
    obs = {}
    for k in range(K):
        if signs is not None:
            X = d[k][1].T @ f[k][-1].T + f[k][1].T @ d[k][-1].T
            obs["current_%d" % k] = 0.5*signs[k]*tD[k]*(X + X.T)
            continue
        X = sum(d[k][s].conj().T @ f[k][s] for s in (1, -1))
        obs["current_%d" % k] = 0.5j*tD[k]*(X - X.conj().T)
    ops = {name: cluster_op(_dense_blocks(blocks, off, dim))
           for name, blocks in start.ops.items()}
    labels = []
    for lab in labs:
        for _ in range(len(start.E[lab])):
            for a in np.ndindex(*([4]*K)):
                q = (sum(nrgspectral._NLOC[x] for x in a),
                     sum(nrgspectral._S2LOC[x] for x in a))
                labels.append(nrgspectral._shifted(lab, q, 2))
    info = dict(start.info, junction=dict(Delta=Dl, tD=tD, eps0=eps0))
    kw = dict(c2=f[1] if K > 1 else None, c3=f[2] if K > 2 else None,
              obs=obs)
    Sp = getattr(start, "Sp", None)
    if Sp is None:
        return nrgspectral._shell_from_dense(H, labels, f[0], ops,
                                             dict(start.shift), D, info=info,
                                             mod=2, **kw)
    Sd = cluster_op(_dense_blocks({(up, lab): M for (lab, up), M in
                                   Sp.items()}, off, dim))
    Sd = Sd + sum(f[k][1].T @ f[k][-1] for k in range(K))
    return nrgsu2._dense_spin_shell(H, labels, f[0], ops, dict(start.shift),
                                    Sd, D, info, mod=2, **kw)


def _tip_operators(start, tip, both=True):
    """The tip of a cluster shell, its operators, name + "_up" and, when
    the shell holds it, name + "_dn" (dense_cluster_blocks with tips=
    gives the up spin only), and the shell that holds them. Without the
    spin flip, as in a field, twice the spin up is not the sum over spin,
    so with both the spin-down partner of the tip (StartShell.down)
    joins, and an unknown one warns."""
    tips = sorted(name[:-3] for name in start.ops if name.endswith("_up"))
    if tip is None:
        if len(tips) != 1:
            raise ValueError("the shell has the tips %s: name one with tip="
                             % tips)
        tip = tips[0]
    if tip not in tips:
        raise ValueError("tip must be one of %s, got %r" % (tips, tip))
    up, dn = tip + "_up", tip + "_dn"
    if dn in start.ops:
        return tip, [up, dn], start
    down = getattr(start, "down", None)
    if down is None or not both: # the spin flip gives the other spin
        return tip, [up], start
    if up not in down:
        warnings.warn("junction_poles: the cluster breaks the spin flip (a "
                      "magnetic field?), and the spin-down partner of %s is "
                      "not known, so twice its spectrum is not the sum over "
                      "spin; give %s in ops= too, or take the blocks from "
                      "dense_cluster_blocks" % (up, dn), RuntimeWarning,
                      stacklevel=4)
        return tip, [up], start
    blocks, dq, _ = down[up]
    st = nrgspectral.StartShell(
        start.E, start.F, dict(start.ops, **{dn: blocks}),
        dict(start.shift, **{dn: dq}), omega=start.omega, info=start.info,
        F2=getattr(start, "F2", None), Sp=getattr(start, "Sp", None),
        F3=getattr(start, "F3", None))
    return tip, [up, dn], st


@capabilities.experimental("stm.nrg_junction")
def junction_poles(start, Delta, Gamma, tip=None, n=None, Lambda=4.0, D=0.5,
                   z=0.0, mesh="zp", keep=1600, T=0.0, su2="auto", step=None,
                   wilson=None, bins_per_decade=None, gap_bins=GAP_BINS,
                   stop_gap=None, check=True, **kwargs):
    """Poles of the spectral function of a tip orbital of a fermion
    cluster between superconducting leads, by the exact NRG on Route B:
    a Josephson junction, with a pairing of its own amplitude and phase on
    each lead.

    The model. start is the cluster shell of
    nrgspectral.fermion_impurity_shell(E, F, ops, v2=, v3=, parity=True)
    on the output of dense_cluster_blocks(H, cup, cdn, v=, v2=, v3=,
    tips=): the orbital d_c = sum_i v_c[i] c_i of the cluster couples to
    lead c (one, two or three leads), so different parts of the cluster
    can couple to different superconductors. Lead c is a flat band on
    (-D, D) with the half width Gamma[c] of a free level
    (nrgspectral.bath_hopping) and the pairing

        Delta[c] f^dag_up f^dag_dn + conj(Delta[c]) f_dn f_up

    on every one of its Wilson sites, Delta[c] = |Delta_c| exp(i phi_c),
    the gauge of NRG Ljubljana's pairing. A common phase of all leads is
    a gauge, so only the differences phi_c - phi_c' enter, and a single
    lead has no phase at all. Delta and Gamma hold one value per lead.

    The run. The chains are those of nrgspectral.impurity_poles, at
    Lambda = 4 and with the interleaved NRG for two and three leads by
    default (step="pair" takes the two chains site by site), since two
    leads converge slowly in keep at Lambda = 2 and in the pair step on
    the twisted meshes (docs/development.md, "A Josephson junction"),
    with
    the labels (Q mod 2, 2Sz), on spin multiplets (Q mod 2, 2S) when
    su2="auto" finds the spin symmetry. The start shell is the cluster
    with the first Wilson site of each lead (_junction_start), so that
    the bond that carries the current of each lead lives in it. A phase
    that is not 0 or pi makes the pass complex (nrgspectral.iterate);
    every check of Route B holds.
    The chain stops at stop_gap times the smallest gap (STOP_GAP by
    default), at T > 0 at the smaller of that and T/100, and n (sites
    per chain) is by default enough to get there. Three leads converge
    slowly in keep (the current of a free level 2 to 9% off at keep
    1600); read them with the keep check of josephson_current. With a
    normal lead
    (|Delta_c| = 0) there is no gap: no subgap peaks, the chain runs n
    sites (40 by default) or to T/100. Every later site counts in the
    full density matrix with its own pairing (site_log_partition).

    The output is that of pairing_poles for the spectral function of
    a_s^dag of the tip, times info["spin_factor"] the sum over spin: one
    spin, a_up, with the factor 2 when the shell holds the up operator
    only and the spin flip is a symmetry; both spins with the factor 1
    when the shell holds both, or when the cluster breaks the flip, as in
    a magnetic field, where the spin-down operator joins by itself
    (info["operators"], by_spin for each of them). The gap of the subgap
    peaks, the bound levels and the mesh is the smallest one (a
    quasiparticle in the lead of that gap is the lowest continuum state).
    info also holds leads
    (Delta, Gamma, tD, phase and gap of each lead); current, dF/dphi_c
    of every lead, the Josephson current in units of 2e/hbar
    (josephson_current), by the full density matrix at T; current_sum,
    the sum of the currents of all leads over the largest of them, zero
    for the exact state and the sum of their errors on a truncated run,
    which warns above CURRENT_SUM_TOL and is 0 when it is rounding, below
    CURRENT_ZERO of the largest tD (a lower bound of the errors: with
    three leads at keep 1600 it was 3e-3 for errors of 2 to 9%; the run
    at keep/2 of josephson_current sees them); E_gs, the
    ground energy of the last shell, an upper bound of the exact one
    whose truncation error is far larger than its phase dependence, so
    take the current from current and not from differences of E_gs;
    parity_gs, the fermion parity of the ground state, which changes at
    a 0-pi transition; the chains, the site channels and n, the number
    of sites of each chain (the interleaved step merges the chains by
    scale, so with n given the chains end within a site or two of n).

    keep, T, su2, bins_per_decade, gap_bins and check are those of
    pairing_poles; extra keywords go to nrgspectral.spectral_poles,
    keep0 among them, None by default (the whole cluster). Refused: the
    slopes of adaptive broadening, a device, operators that keep the
    fermion parity and cross spectra, which the complex pass does not
    serve."""
    for key in JUNCTION_REFUSED:
        if key in kwargs:
            raise ValueError("junction_poles builds the chains, the pairing "
                             "and the mesh itself, so it does not take %s="
                             % key)
    K, Dl, G = _junction_leads(start, Delta, Gamma)
    tip, names, start = _tip_operators(start, tip,
                                       kwargs.pop("_both_spins", True))
    run = _junction_run(start, names, Dl, G, n, Lambda, D, z, mesh, keep, T,
                        su2, step, wilson, stop_gap, kwargs,
                        bins_per_decade=bins_per_decade, gap_bins=gap_bins)
    r, gap = run["result"], run["gap"]
    pairs = {s: (x, None) for s, x in zip(("up", "dn"), names)}
    om, wt, info = _assemble(r, pairs, gap, T, np.zeros(r.nshells),
                             run["stop_omega"], run["stopped"], check,
                             "junction_poles",
                             coupled=bool(np.any(run["tD"] != 0.0)),
                             route="B", qmod=2)
    info.update(_junction_fields(run), tip=tip, operators=names,
                spin_factor=2.0 if len(names) == 1 else 1.0)
    if "certificate" in info:
        info["certificate"]["current_sum"] = info["current_sum"]
    if check and not info["current_sum"] <= CURRENT_SUM_TOL:
        warnings.warn("junction_poles: the currents of the leads add to %.2g "
                      "of the largest of them, above CURRENT_SUM_TOL = %g "
                      "(they add to zero for the exact state); raise keep "
                      "(keep=%r)" % (info["current_sum"], CURRENT_SUM_TOL,
                                     keep), RuntimeWarning, stacklevel=3)
    return om, wt, info


def _junction_fields(run):
    """The fields of a junction run that junction_poles adds to its info
    and josephson_current reads."""
    r = run["result"]
    cur = np.array([r.expectation["current_%d" % c]
                    for c in range(len(run["Delta"]))])
    e_last = r.levels[-1]
    ground = min((e[0], lab) for lab, e in e_last.items() if len(e))[1]
    scale = float(np.max(np.abs(cur), initial=0.0))
    # the constant of the frame of the run (_junction_run)
    E_gs = float(r.E0[-1] + run["C"][r.nshells - 1])
    return dict(leads=dict(Delta=run["Delta"], Gamma=run["Gamma"],
                           tD=run["tD"], phase=np.angle(run["Delta"]),
                           gap=np.abs(run["Delta"])),
                current=cur,
                current_sum=_current_ratio(float(abs(np.sum(cur))), scale,
                                           run["tD"]),
                E_gs=E_gs, parity_gs=int(ground[0]) % 2,
                chains=run["chains"], site_channels=run["chan"],
                step=run["step"], n=[len(c[0]) for c in run["chains"]],
                eps=run["eps"], t=run["t"])


def _parity_side(r, T):
    """The parity of the ground state of the last shell: 1 even, -1 odd, 0
    when the two parities are degenerate within DEG_TOL omega_N or T."""
    p = _parity_split(r.levels[-1])
    if abs(p) <= max(nrgspectral.DEG_TOL*float(r.omega_n[-1]), T):
        return 0
    return int(np.sign(p))


def _junction_run(start, names, Dl, G, n, Lambda, D, z, mesh, keep, T, su2,
                  step, wilson, stop_gap, kwargs, bins_per_decade=None,
                  gap_bins=GAP_BINS, signs=None):
    """One NRG run of a junction (junction_poles) with the tip operators
    names (none for josephson_current): the start shell of the cluster
    and the first site of each lead (_junction_start), the rest of the
    chains with their pairings, and the engine of Route B. A gap whose
    imaginary part is rounding (phi = pi) is taken as real. signs
    (_charge_signs, without tip operators only) runs a pairing with a
    phase in the rotated frame of the module docstring, real, when every
    chain is particle-hole symmetric to EPS_ROUNDING, whose eps_n are then
    dropped. Returns the result, the chains, the stop and C, the constant
    that every shell adds to the energies of the run."""
    K = len(Dl)
    Dl = np.where(np.abs(Dl.imag) <= PHASE_ROUNDING*np.abs(Dl), Dl.real, Dl)
    gaps = np.abs(Dl)
    gap = float(np.min(gaps))
    if stop_gap is None and gap > 0.0 and "stop_omega" not in kwargs:
        stop_gap = STOP_GAP
    stopped = stop_gap is not None
    stop_omega = _stop_omega(kwargs, stop_gap, gap, T)
    if stop_omega is None and T > 0.0:
        stop_omega = T/100.0
    if n is None:
        n = (nrgspectral.N_SITES if stop_omega is None else
             nrgspectral._chain_length(stop_omega, Lambda, D))
    eps, t, chan, step_kw, step, chains = _junction_sites(
        K, n, Lambda, D, z, mesh, wilson, step)
    tD = np.array([nrgspectral.bath_hopping(g, D=D, Lambda=Lambda, mesh=mesh)
                   for g in G])
    if "channels" in step_kw: # the sites after the first one of each chain
        step_kw = dict(step_kw, channels=chan[K:])
    st = nrgspectral.StartShell(
        start.E, start.F, {x: start.ops[x] for x in names},
        {x: start.shift[x] for x in names}, omega=D, info=start.info,
        F2=getattr(start, "F2", None), Sp=getattr(start, "Sp", None),
        F3=getattr(start, "F3", None))
    eps0 = np.array([c[0][0] for c in chains])
    rest = np.asarray(eps[K:], dtype=float)
    lead = np.asarray(chan[K:], dtype=int)
    delta = Dl[lead]
    C = np.zeros(len(rest) + 1)
    if (signs is not None and not names and np.any(Dl.imag != 0.0)
            and all(_eps_ratio(e, x, D) <= EPS_ROUNDING for e, x in chains)):
        # site k of lead c has the sign -s_c (-1)^k
        pos, stag = [0]*K, np.zeros(len(rest))
        for j, c in enumerate(lead):
            pos[c] += 1
            stag[j] = signs[c]*(-1.0)**pos[c]
        eps0, rest, delta = signs*Dl.imag, stag*Dl.imag[lead], delta.real
        C = -np.sum(eps0) - np.concatenate([[0.0], np.cumsum(rest)])
        st = _junction_start(st, Dl.real, tD, eps0, D, signs=signs)
    else:
        st = _junction_start(st, Dl, tD, eps0, D)
    kw = dict(kwargs)
    kw.setdefault("keep0", None)
    if np.any(gaps > 0.0) and len(rest):
        kw["env_logz"] = site_log_partition(rest, delta)
    r = _engine(st, rest, np.asarray(t, dtype=float), su2, "junction_poles",
                gap, bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                step_kw=step_kw, keep=keep, T=T, stop_omega=stop_omega,
                delta=delta, **kw)
    return dict(result=r, gap=gap, stop_omega=stop_omega, stopped=stopped,
                Delta=Dl, Gamma=G, tD=tD, chains=chains, chan=chan, C=C,
                step=step, n=n, eps=eps, t=np.concatenate([tD, t]))


@capabilities.experimental("stm.nrg_junction")
def junction_spectrum(es, start, Delta, Gamma, tip=None, T=0.0, nz=None,
                      b=0.4, omega0=None, delta_sub=None, keep=1600,
                      bins_per_decade=1000, gap_bins=GAP_BINS,
                      spin_factor=None, keep_check=True, info=False, z=0.0,
                      **kwargs):
    """The spectral function of a tip orbital of a cluster between
    superconducting leads (junction_poles), averaged over nz twisted
    meshes (z + k/nz mod 1, both or all three chains at once; nz=None is
    4 for two leads and 6 for three, so that every chain of the
    interleaved step sees the same meshes), as
    pairing_spectrum: for each mesh the poles binned on the mesh of a
    gapped bath and pairing_curve with b, omega0 and delta_sub. At T = 0
    the result is the continuum, with the subgap peaks as a list (info)
    or as Lorentzians of half width delta_sub; at T > 0 it is dI/dV with
    the Fermi function of a normal tip. The curve is times spin_factor,
    by default that of the poles, which makes it the sum over spin, also
    for a cluster in a field (junction_poles); 2 is the same for a shell
    with the up operator only, and another value then multiplies the spin
    up alone. The continuum is broadened in
    xi of the smallest gap, so with two different gaps the edge of the
    larger one is broadened as a line at finite energy. A normal lead
    (no gap) has no curve here; its poles are those of junction_poles.

    Returns (es, A), and with info=True (es, A, info): z; A_z, the curve
    of each mesh; subgap, the subgap lines (omega, weight, times the spin
    factor) of each mesh; E_sub, E_sub_mean and E_sub_spread as in
    pairing_spectrum; E_parity; E_gs and parity_gs, the ground energy and
    the fermion parity of the ground state of each mesh; weights,
    sum_rule, total and omega0 of each mesh; certificate, the worst of each
    check over the meshes, with crossing, and with keep_change,
    keep_change_sub and parity_change of keep_check (a run at keep/2, as in
    pairing_spectrum); converged; and poles, the info of junction_poles of
    each mesh. Extra keywords go to junction_poles.

    The checks are those of pairing_spectrum with two bounds of their
    own, since two leads converge far more slowly in keep than one bath:
    at the default keep the subgap level moves by 1e-3 to 3e-3 Delta
    between keep and keep/2, about 1% of the Andreev level, and warns
    above JUNCTION_SUB_TOL = 1e-2 Delta (keep 800 moves it by 2e-2), and
    the in-gap background warns above JUNCTION_INGAP_TOL = 1e-3 of the
    sum rule (7e-5 to 2e-4 at keep 1600). A level that must be known
    better needs a larger keep, not measured here: two runs of two leads
    at keep 3200 under a 4 GB cap stopped with no output at 3.6 GB. Three
    leads
    are not converged at the default keep and warn (a free level: the
    subgap level moved by 2e-2 Delta at keep/2, the background 1.6e-3)."""
    from .ysrtk.zaverage import twists
    K, Dl, G = _junction_leads(start, Delta, Gamma)
    if nz is None:
        nz = 4 if K <= 2 else 6
    gap = float(np.min(np.abs(Dl)))
    if gap == 0.0:
        raise ValueError("junction_spectrum draws the continuum of gapped "
                         "leads; with a normal lead (|Delta_c| = 0) take "
                         "the poles of junction_poles")
    if bins_per_decade is None:
        raise ValueError("junction_spectrum bins its poles: give "
                         "bins_per_decade")
    es = np.asarray(es, dtype=float)
    out = dict(z=[(z + dz) % 1.0 for dz in twists(nz)], A_z=[], subgap=[],
               E_sub=[], E_parity=[], E_gs=[], parity_gs=[], weights=[],
               sum_rule=[], total=[], omega0=[], poles=[])
    A = np.zeros(len(es))
    summed = spin_factor is None or float(spin_factor) == 2.0
    for zk in out["z"]:
        _, _, inf = junction_poles(start, Delta, Gamma, tip=tip, z=zk,
                                   keep=keep, T=T,
                                   bins_per_decade=bins_per_decade,
                                   gap_bins=gap_bins, check=False,
                                   _both_spins=summed, **kwargs)
        # both spins of a shell that holds the up operator only: their sum
        # is what spin_factor = 2 asks for
        joined = summed and any(x not in start.ops for x in inf["operators"])
        f = (inf["spin_factor"] if spin_factor is None or joined
             else float(spin_factor))
        Az, w0 = pairing_curve(es, inf, T=T, b=b, omega0=omega0,
                               delta_sub=delta_sub)
        A = A + f*Az
        out["A_z"].append(f*Az)
        out["subgap"].append(dict(omega=inf["subgap"]["omega"],
                                  weight=f*inf["subgap"]["weight"]))
        for key in ("E_sub", "E_parity", "E_gs", "parity_gs", "weights",
                    "sum_rule", "total"):
            out[key].append(inf[key])
        out["omega0"].append(w0)
        out["poles"].append(inf)
    mean, half = _sub_average(out), None
    cert = _worst_certificate([p["certificate"] for p in out["poles"]])
    A = A/len(out["z"])
    cert["keep_change"] = None
    if keep_check and keep is not None:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _, A2, half = junction_spectrum(
                es, start, Delta, Gamma, tip=tip, T=T, nz=nz, b=b,
                omega0=omega0, delta_sub=delta_sub, keep=max(1, keep//2),
                bins_per_decade=bins_per_decade, gap_bins=gap_bins,
                spin_factor=spin_factor, keep_check=False, info=True, z=z,
                **kwargs)
        peak = float(np.max(np.abs(A), initial=0.0))
        if peak > 0.0:
            cert["keep_change"] = float(np.max(np.abs(A - A2)))/peak
    _sub_checks(cert, out, mean, half, gap)
    out["certificate"] = cert
    out["converged"] = not _warn(cert, T, "junction_spectrum", True,
                                 junction=True)
    if info:
        return es, A, out
    return es, A


@capabilities.experimental("stm.nrg_junction")
def josephson_current(start, Delta, Gamma, phases, lead=None, nz=None, n=None,
                      Lambda=4.0, D=0.5, z=0.0, mesh="zp", keep=1600, T=0.0,
                      su2="auto", step=None, wilson=None, stop_gap=None,
                      keep_check=True, info=False):
    """The Josephson current of a cluster between superconducting leads
    (junction_poles) as a function of the phase phi_c of the lead
    c = lead (the last lead by default), the other leads keeping the
    phases of Delta, averaged over nz twisted meshes.

    The current. With the pairing Delta_c f^dag_up f^dag_dn + h.c. of
    junction_poles, the electrons that tunnel from the cluster into lead
    c are the pairs its condensate takes up, d<N_c>/dt = 0 in a
    stationary state, and the Hellmann-Feynman theorem gives

        dF/dphi_c = <(i tD_c/2) sum_s (d^dag_cs f_c0s - f^dag_c0s d_cs)>,

    the expectation value of the bond between the orbital d_c of the
    cluster and the first Wilson site of lead c, taken by the full
    density matrix (the ground state at T = 0, where F = E_gs). The
    electric current from lead c into the cluster is
    I_c = (2e/hbar) dF/dphi_c (e > 0, electrons of charge -e); for two
    leads with F = -E_J cos(phi_1 - phi_0) it is the DC Josephson
    relation I_1 = (2e/hbar) E_J sin(phi_1 - phi_0). The bond lives in
    the start shell of the run (the cluster and the first site of each
    lead, _junction_start), so one run per phase gives the current of
    every lead, without a difference of truncated energies (a truncated
    E_gs jumps by 1e-3 between phases 0.01 apart at keep 200, more than
    its slope). Without truncation it is dF/dphi_c of the finite chain,
    exactly. For a particle-hole symmetric cluster (a level at -U/2, a
    bipartite cluster at half filling) on flat bands a charge rotation
    makes the run at any phase real (module docstring, _charge_signs),
    with the same current and energies to rounding.

    The accuracy. nz=None takes two twists for two leads and three for
    three: with the twists of the interleaved step (lead c at
    z + c/(2K)) the current of a free level at Lambda = 4 is then 0.2%
    and 0.06% from the continuum (BdG of the same chains; two leads 0.7%
    on one twist and 0.07% on four, three leads 1.7% on two twists), and
    the interleaved step at keep 800
    within 0.5% of the untruncated chain on every twist; a doublet level
    converges more slowly in keep (3% at keep 800, below 1% at keep 1600,
    the default), since its current is a small part of the bond.
    keep_check reruns at keep/2 and gives keep_change, the largest change
    of the current of any lead on any mesh over the largest current (mesh
    by mesh, since the errors of the meshes have both signs and their
    mean hides them), and warns above CURRENT_TOL
    naming keep; that change was 5 to 10 times the error at keep. The
    currents of all leads add to zero for the exact state (the cluster
    does not charge); on a truncated run their sum is the sum of their
    errors, and current_sum, its largest value over the phases and
    meshes over the largest current, warns above CURRENT_SUM_TOL. Both are
    0 when the sum or the change is rounding, below CURRENT_ZERO of the
    largest tD, as where the exact current vanishes. The sum
    is a lower bound of the errors and the keep check the main one: with
    three leads at keep 1600 and z = 0 the sum was 3e-3 for errors of 2
    to 9%. At the defaults keep_change and current_sum were 3e-3 and
    2e-3 on a free level between two leads, 0.03 and 3e-3 on a doublet,
    and 0.18 and 0.11 on a free level on three leads, which warns. Near
    a 0-pi transition the current
    is small and its sign is the point, which a change relative to the
    largest current does not see; parity_change counts the phases and
    meshes where the parity of the ground state differs between keep and
    keep/2, and any warns. cut_ratio (nrgspectral.NRGSpectrum) warns below
    nrgspectral.CUT_RATIO_MIN. At a phase where the ground states of the
    meshes have different parities, one mesh is a 0 and another a pi
    junction and their mean is the current of neither: crossing marks these
    phases and warns naming nz. A splitting of the parities below T does not
    count, since both are then populated on every mesh.

    Returns (phases, I), I = dF/dphi_c in the energy unit of the cluster
    (the current in units of 2e/hbar), and with info=True (phases, I,
    info): current, the current of every lead at every phase (mean over
    the meshes); I_z, the current of lead c on each mesh; E_gs and
    parity, the ground energy and the fermion parity of the ground state
    (0 even, 1 odd; a 0-pi transition changes it) on each mesh;
    crossing (one boolean per phase), cut_ratio, current_sum, keep_change,
    parity_change, converged, su2 (the route taken), leads and reached.
    The length: every chain has to reach the stop at stop_gap times the
    smallest gap (at T > 0 at the smaller of that and T/100), as n=None
    gives it. A run
    with n or wilson that ends above it warns naming n and is not
    converged, unless the current is rounding (at n = 6 per lead and a
    gap of 1e-3 it was 11% off). The other keywords are those of
    junction_poles; no tip operator is computed."""
    from .ysrtk.zaverage import twists
    K, Dl, G = _junction_leads(start, Delta, Gamma)
    if lead is None:
        lead = K - 1
    if not 0 <= int(lead) < K:
        raise ValueError("lead must be one of 0..%d, got %r" % (K - 1, lead))
    lead = int(lead)
    if K < 2:
        raise ValueError("a Josephson current needs two leads at least; "
                         "with one lead the phase is a gauge")
    if nz is None:
        nz = 2 if K == 2 else 3
    phases = np.atleast_1d(np.asarray(phases, dtype=float))
    gaps = np.abs(Dl)
    zs = [(z + dz) % 1.0 for dz in twists(nz)]
    cur = np.zeros((len(zs), len(phases), K))
    E = np.zeros((len(zs), len(phases)))
    par = np.zeros((len(zs), len(phases)), dtype=int)
    side = np.zeros((len(zs), len(phases)), dtype=int)
    cuts = []
    routes, sums, tD = set(), [], 0.0
    ends = [] # (omega_N, stop) of the chains that end above their stop
    signs = _charge_signs(start, D)
    for a, zk in enumerate(zs):
        for i, p in enumerate(phases):
            Dk = Dl.copy()
            Dk[lead] = gaps[lead]*np.exp(1j*p)
            run = _junction_run(start, [], Dk, G, n, Lambda, D, zk, mesh,
                                keep, T, su2, step, wilson, stop_gap, {},
                                signs=signs)
            tD = max(tD, float(np.max(np.abs(run["tD"]))))
            fields = _junction_fields(run)
            cur[a, i] = fields["current"]
            E[a, i], par[a, i] = fields["E_gs"], fields["parity_gs"]
            side[a, i] = _parity_side(run["result"], T)
            cuts.append(run["result"].cut_ratio)
            sums.append(float(abs(np.sum(fields["current"]))))
            routes.add(bool(getattr(run["result"], "su2", False)))
            omega_N, stop = float(run["result"].omega_n[-1]), run["stop_omega"]
            if run["stopped"] and stop is not None \
                    and not omega_N <= stop*(1.0 + 1e-12):
                ends.append((omega_N, stop))
    I = np.mean(cur[:, :, lead], axis=0)
    scale = float(np.max(np.abs(cur), initial=0.0))
    out = dict(current=np.mean(cur, axis=0), I_z=cur[:, :, lead],
               current_z=cur, E_gs=E,
               parity=par, z=zs, su2=routes == {True}, keep_change=None,
               parity_change=None,
               current_sum=(_current_ratio(float(np.max(sums)), scale, tD)
                            if sums else 0.0),
               reached=not ends, cut_ratio=nrgspectral._worst_cut(cuts),
               # no crossing where both sides carry no current (phi = pi)
               crossing=(np.any(side == 1, axis=0)
                         & np.any(side == -1, axis=0)
                         & (np.max(np.abs(cur[:, :, lead]), axis=0)
                            > CURRENT_ZERO*tD)),
               leads=dict(Delta=Dl, Gamma=G, gap=gaps, lead=lead))
    if keep_check and keep is not None:
        with warnings.catch_warnings(): # the check run warns through out
            warnings.simplefilter("ignore", RuntimeWarning)
            _, I2, half = josephson_current(
                start, Delta, Gamma, phases, lead=lead, nz=nz, n=n,
                Lambda=Lambda, D=D, z=z, mesh=mesh, keep=max(1, keep//2),
                T=T, su2=su2, step=step, wilson=wilson, stop_gap=stop_gap,
                keep_check=False, info=True)
        # mesh by mesh and lead by lead: the errors of the meshes have
        # both signs, and their mean hid an error of three leads (0.06)
        out["keep_change"] = _current_ratio(float(np.max(np.abs(
            cur - half["current_z"]), initial=0.0)), scale, tD)
        out["parity_change"] = int(np.sum(par != half["parity"]))
    kc, cs = out["keep_change"], out["current_sum"]
    bad = []
    if out.get("parity_change"):
        bad.append("the parity of the ground state differs between keep "
                   "and keep/2 at %d of the phases and meshes, so a 0-pi "
                   "transition is not converged in keep"
                   % out["parity_change"])
    if kc is not None and not kc <= CURRENT_TOL:
        bad.append("the current changes by %.2g of its largest value "
                   "between keep and keep/2, above CURRENT_TOL = %g"
                   % (kc, CURRENT_TOL))
    if not cs <= CURRENT_SUM_TOL:
        bad.append("the currents of the leads add to %.2g of the largest "
                   "of them, above CURRENT_SUM_TOL = %g"
                   % (cs, CURRENT_SUM_TOL))
    # the comparison with keep/2 is the better judge where it ran, and a
    # current that is zero by symmetry is so at any cut
    if kc is None and scale > CURRENT_ZERO*tD:
        cut = nrgspectral._cut_text(out["cut_ratio"])
        if cut is not None:
            bad.append(cut)
    crossing = out["crossing"]
    # a current that is rounding vanishes by symmetry on any chain
    short = bool(ends) and scale > CURRENT_ZERO*tD
    out["converged"] = not bad and not short and not np.any(crossing)
    if bad:
        warnings.warn("josephson_current: %s; raise keep (keep=%r)"
                      % ("; ".join(bad), keep), RuntimeWarning,
                      stacklevel=2)
    if np.any(crossing):
        warnings.warn("josephson_current: at %d of the %d phases (first %.4g) "
                      "the meshes have ground states of both parities: the "
                      "0-pi transition lies within their spread, and the mean "
                      "is that of a 0 and a pi junction. Read the current of "
                      "each mesh (I_z, parity), or raise nz (nz=%r) or lower "
                      "Lambda (%g)"
                      % (np.sum(crossing), len(phases),
                         phases[crossing][0], nz, Lambda), RuntimeWarning,
                      stacklevel=3)
    if short:
        omega_N, stop = max(ends, key=lambda x: x[0]/x[1])
        warnings.warn("josephson_current: the chains end at omega_N = %.3g, "
                      "above the stop at %.3g, so the smallest gap is not "
                      "resolved and the current is that of a short chain; "
                      "raise n (n=%r), or give a longer wilson"
                      % (omega_N, stop, n), RuntimeWarning, stacklevel=2)
    if info:
        return phases, I, out
    return phases, I
