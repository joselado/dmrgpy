# Methods of NRG Ljubljana and of Zitko's other codes for dmrgpy: a plan

We will now see which methods of Rok Zitko's papers and codes are worth
building into dmrgpy, on the exact NRG route (exact shells, complete
basis, full density matrix) or on the MPS side. For each one we say what
it gives, where it goes in the code, what its test compares against, and
the license of the code we would mirror. Nothing is built yet.

## 1. What dmrgpy already has

The exact NRG of `nrgspectral.py`, `nrgsu2.py` and `nrgthermo.py` already
covers the core of NRG Ljubljana for a normal metal:

- Complete basis of discarded states and full density matrix (Anders and
  Schiller, Weichselbaum and von Delft), at T = 0 and T > 0.
- Labels (Q, 2Sz), and spin multiplets (Q, 2S) in `nrgsu2.py`. These are
  QSZ and QS of NRG Ljubljana.
- Two and three channels, by pairs or interleaved.
- The Zitko-Pruschke mesh (`mesh="zp"`), for the flat band only.
- z-averaging, and the log-Gaussian kernel with a Gaussian below omega0.
- Wilson's T_K from chi_imp (`nrgthermo.py`).
- An MPS head with an NRG tail (`nrgmps.py`, `nrgclustermps.py`).

The surrogate solver of `ysrtk/surrogate.py` is by Baran, Frost and
Paaske, not by Zitko.

## 2. What was checked

- NRG Ljubljana, github.com/rokzitko/nrgljubljana, master of 2026-12-18
  (release 2026.12), shallow clone, read and grepped. License
  GPL-3.0-or-later (`COPYING`, `CITATION.cff`). This settles the open
  license question of `nrg_mps_kondo_plan.md` section 10. dmrgpy is
  GPL-3.0-or-later too, so its code can be mirrored. Its docs pages on
  the 2026.12 release, adaptive broadening, matrix Wilson chains,
  superconducting baths and `adapt` were read in full; the parameter
  reference and the output formats only by summary.
- `rokzitko/tensor` (GPL-3 by its `LICENSE`, C++ on ITensor v3): DMRG of
  quantum dots and superconducting islands with a charging energy. README
  and `SC_BathMPO_Ec.h` read.
- `rokzitko/qdjj_solver` (BSD-3 by its `LICENSE`, Python with a pybind11
  core, TeNPy for DMRG): quasiparticle expansion and DMRG for dots with
  superconducting leads. README and the docs on models, numerics and DMRG
  read; the page on convergence in the quasiparticle number was not.
- `rokzitko/packe`: reference data for impurity problems. It shows no
  license, so we cite its numbers and do not copy them.
- Zitko's publication list (auger.ijs.si/nano/biblio), all years down to
  2005, and the abstracts of arXiv:2101.10168, 2204.12610, 2306.06001,
  2503.18902 and 2610.08557. No paper was read in full.

## 3. The candidates

### A. The Zitko-Pruschke mesh for any density of states (done 2026-12-19)

`wilsonchain._check_mesh` raises `NotImplementedError` for `mesh="zp"`
with a `dos`, and its message points at this method. Because of it,
`sharedbath.py` builds its frequency-dependent channels on `mesh="mean"`,
with the A_Lambda correction of a flat band, which is not exact for a
density that varies with energy.

NRG Ljubljana's `adapt` solves the ODE of Zitko (CPC 180, 1271) and also
has an integral form, E(x) = W^{-1}[ int_x^{x+1} W(eps(x')) dx' ], with
W the cumulative weight. In its README benchmark for the flat band the ODE
carries an absolute offset of 2.8e-13 D, which is 10.8% at x = 40, and the
integral form is exact to 1e-15. We take the integral form: one
quadrature and one inversion per interval. The source is
`tools/adapt/adapt.hpp` and `tools/common/` (GPL-3).

It feeds both routes, since the exact NRG and every MPS head use the same
chain. The test is that the flat band gives the closed form of the
`wilsonchain.py` docstring, and that for a semicircular density the
z-averaged density of states of f_0 equals rho(e) at every energy, which
is the defining property of the mesh. The size is small: one function in
`wilsonchain.py`, then `sharedbath.py` can drop its restriction.

### B. Adaptive broadening

This is the method of Lee and Weichselbaum (PRB 94, 235127), as NRG
Ljubljana 2026.12 implements it. Each state gets the slope
E_i' = <i|dH/dz|i>, and a transition at w_ij = E_j - E_i gets the
sensitivity s_ij = |E_j' - E_i'|/|w_ij|. The log-Gaussian width is
alpha s_ij/N_z, so a transition that does not move with z is broadened
less. In their resonant-level benchmark the RMS error against the exact
spectrum goes from 0.801 to 0.417.

It sharpens the lines that do not move with the mesh: a narrow level,
the Kondo peaks in a field, the steps of a cluster at Js, the band edge.
It does not sharpen a YSR gap edge: poles that follow the mesh have
s = ln(Lambda) and keep the width b, and the xi map of `zaverage.py` is
already the adaptive kernel of the BCS dispersion
(`docs/adaptive_broadening_plan.md`). On the exact route dH/dz is a chain operator,
sum_n (d eps_n/dz) N_n plus sum_n (d t_n/dz) times the hopping of bond n,
so it is carried through the shells like H. No such slope is computed
for the TASK poles of an MPS head today, so on the head-tail route only
the tail gains. The source is `c++/z_derivative.hpp`,
`tools/common/scalar-derivative.hpp` and `tools/broaden/` (GPL-3).

The test is the resonant level at J = 0 against its continuum spectrum in
closed form, as in NRG Ljubljana's own benchmark (not the Green function
of the discrete chain, which is a comb), and then a Kondo peak in a field
against the same run at large N_z. The size is medium, and the width
rule gets a Fable review before code.

### C. Pairing in the exact NRG (a superconducting bath)

NRG Ljubljana puts the BCS gap as an onsite pairing on every Wilson site,
as `wilsonchain.wilson_chain` already states and `ysr.py` uses on the DMRG
side. Charge is then lost. For spin-1/2 electrons the fermion parity is
fixed by 2Sz, so with a field along z (SPU1) the only label left is 2Sz,
and the blocks are much larger than the (Q, 2Sz) blocks of today; without
a field (SPSU2) the label is the spin S. The Jordan-Wigner sign of the
iteration uses only (-1)^Q, and that parity survives.

It gives an exact NRG reference for `ysr.py`: the subgap delta peaks and
the continuum at T = 0, and at T > 0 by the full density matrix (Zitko,
PRB 93, 195125). Today a superconducting bath is solved by DMRG and TASK,
by ED on short chains, and by the surrogate and perturbative routes of
`ysrtk`, never by NRG. Later, two channels with a phase give the
Josephson junction (`variant=SDS` in NRG Ljubljana). The same change of
labels gives 2Sz mod 4 (SPZ4), which a rhombic anisotropy E needs (Zitko
and Pruschke, NJP 12, 063040).

Two design questions go to Fable: whether a larger conserved quantity
exists at particle-hole symmetry (Satori et al. may have used one, from
memory and not checked; NRG Ljubljana itself uses only parity and spin), and whether
the iteration may stop once the chain scale is far below Delta. The
source is `howto-superconducting.md` and the SPU1 and SPSU2 code of NRG
Ljubljana (GPL-3); the physics reference is Zitko, Bodensiek and Pruschke,
arXiv:1008.1734, already cited in `ysr.py`. The test is ED of the short
chain at Delta > 0, the subgap energies of `ysr.subgap_energies` on DMRG
at a larger size, and the ratio Delta_c/T_K, which `ysr.py` measures as
3.94 with Wilson's T_K. The size is large. It is the item that
`nrg_mps_kondo_plan.md` section 9 parked.

### D. A superconducting island with a charging energy (MPS)

Pavesic, Bauernfeind and Zitko (PRB 104, L241409) couple a dot to a
Richardson island,

    H = sum_i eps_i n_i - g sum_ij y_i y_j c^dag_{i up} c^dag_{i dn} c_{j dn} c_{j up}
        + Ec (N_sc - n0)^2 + H_dot + sum_{i s} v_i (d^dag_s c_{i s} + h.c.).

The pairing and the charging term are all-to-all, but their MPO is exact
with bond dimension 9 in `SC_BathMPO_Ec.h` (dot first; channels for the
hybridization strings, the pair operators and the running N_sc). We built
this H as a MultiOperator on `Spinful_Fermionic_Chain_Native` with the
dot and 12 or 40 levels: the MPO builders give bond dimension 9 on
`"python"` and 10 on v3 at both sizes, and one sweep at 40 levels takes 2
to 4 s. So no hand-written MPO is needed.

`ysr.island_chain` treats the island by a fixed pairing Delta on a few
sites. The Richardson island conserves the electron number, so it holds
the even and odd island, Coulomb blockade, and the crossover from YSR
states to Coulomb blockade. With dmrgpy's sectors and correlators we also
get the tunneling spectra, which `tensor` does not compute. The route is
MPS on v3 and `"python"`, with ED at small size; it is a model builder
and needs no new solver. The level spacing convention has to be read in
the parameter code of `tensor` (GPL-3) first.

The test is ED in every (Nf, 2Sz) sector at small size, the Richardson
exact solution at Ec = 0 without a dot, and the flat-band limit of Zitko
and Pavesic (PRB 106, 024513), which is exactly solvable. The size is
small.

### E. The self-energy estimator for an Anderson impurity

Sigma = U F/G with F = <<[d, H_int]; d^dag>> (Bulla, Hewson and
Pruschke), and Kugler's symmetric improved estimator (PRB 105, 245132),
which NRG Ljubljana's DMFT script uses. It gives better Hubbard bands and
a Friedel sum rule check for the fermion impurities of `impurity_poles`
and the cluster NRG; it does not apply to the Kondo spin routes. It needs
cross correlators <a|A|b><b|B^dag|a>, and `nrgspectral` computes only
|<a|X|b>|^2 today. The source is
`test/c++/legacy_sigma_trick_siam_qs/` of NRG Ljubljana (the old trick
from the spectra of B_d and A_d) and `scripts/sigmatrick` of
`DMFT_NRG_KLM` (CC0) for Kugler's form. The test is U = 0 exactly, and
the Friedel sum rule A(0) = 1/(pi Gamma) at particle-hole symmetry. The
size is medium.

### F. The quasiparticle expansion (an ED-type solver)

Ilicin and Zitko (SciPost Phys. 19, 006; arXiv:2512.23015;
arXiv:2610.08557) take all dot states times the BCS vacuum of the leads
with at most q Bogoliubov quasiparticles, on a finite discretized bath,
and diagonalize H in that space. The spaces are nested in q, so the
ground energy falls monotonically, and q = all modes is ED of the finite
bath. Josephson currents come from dE/dphi. The continuum version of the
same ansatz captures the band-edge singularity that the zero-bandwidth
model misses (from the abstract). The repository has a study up to
Gamma/Delta = 10 with 2, 4 and 6 quasiparticles and DMRG; how fast it
converges in q was not read.

It is an impurity solver for dots with superconducting leads, next to the
scope of dmrgpy rather than inside it. The source is
`qdjj_solver/qp_solver/basis.py` and `common/baths.py` (BSD-3). The test
is q = all modes against ED of the finite bath, and DMRG on the same bath
at a larger size. The size is medium.

### G. Matrix-valued Wilson chains

NRG Ljubljana's `mixchain` discretizes a matrix hybridization branch by
branch (Liu et al., 2016) and maps the star to a chain with matrix
coefficients by plane rotations in double precision; a block Lanczos in
multiprecision is only the reference of its unit tests. It would lift the
refusal of `sharedbath.py` for unequal couplings and allow spin-mixing
baths. The exact NRG step would then couple the channels through
matrices. The size is large, for later.

## 4. What we do not propose

Time-dependent NRG and the Floquet model (dmrgpy has TDVP), the DMFT
loop, the Pade route to finite-T spectra (Osolin and Zitko, PRB 87,
245135; the full density matrix already gives T > 0), and `pysneg` (the
canonical form of `MultiOperator` covers what we need).

Two things to read before the certificates of the exact route change:
Zitko, PRB 84, 085142 (the discretization and truncation errors of NRG
spectra, quantitatively), and the `autotune` tool of NRG Ljubljana.

## 5. Proposed order

1. A, the mesh for any density of states. Small, and it feeds both routes.
   Done on 2026-12-19 (`wilsonchain._zp_level_dos`,
   `tests/test_wilsonchain_zp_dos.py`): on the shared metal with a
   w-dependent F the zp mesh is 2e-4 of the peak off the continuum at
   Lambda = 2, the mean mesh 1.9e-2.
2. D, the Richardson island. Small, MPS, no new solver.
3. B, adaptive broadening on the exact route, after a Fable review of the
   width rule. Built on 2026-12-20 and 21, phases 0 to 5 of
   `docs/adaptive_broadening_plan.md`, on the exact route, several baths,
   spin multiplets and the TASK heads; `adaptive="auto"` is the default
   of `impurity_didv`, `shared_bath_didv` and `stm_spectrum` for nz >= 2.
4. C, pairing in the exact NRG, designed by Fable, built by Opus. Built on
   2026-12-20, phases 1 to 5 of `docs/nrg_pairing_plan.md` (Route A, the
   rotated frame, and Route B, the parity labels, on abelian labels and
   multiplets, public through `ysr.get_stm_spectrum(submode="NRG")`);
   phase 6 waits for E and phase 7 (the MPS head) needs its own plan.
5. E, the self-energy estimator.
6. F and G only if a physics question needs them.

Each item is validated by ED at small size on two models and by a second
backend at a larger size, as `CLAUDE.md` asks, with a capability row for
every new public method. Builders run on Opus; the design reviews of B
and C run on Fable.

## 6. What goes with MPS (2026-12-19)

The author asked which of these can be integrated with MPS. On the MPS
side a Wilson chain is only a set of terms, so several items cost less
there than in the exact NRG.

- D, the Richardson island, is MPS by nature: a model builder on the
  sectors of v3 and `"python"`, with ED as the check (MPO bond 9 and 10).
- G, the matrix Wilson chain, needs no new solver on the MPS side: a
  chain with several orbitals per site and hoppings that mix them is a
  MultiOperator like any other. It gives several spins or contacts on
  ONE metal, the RKKY coupling through the metal included, with unequal
  couplings or spin-orbit coupling in the bath. Today
  `spin_chain_on_metal` gives every contact its own bath, and
  `sharedbath` refuses unequal couplings. The work is the block Lanczos
  of a matrix hybridization (NRG Ljubljana's `mixchain`, Liu et al.
  2016) and a layout of the wide chain for the head.
- B, adaptive broadening, reaches the TASK poles: the slope of a Ritz
  state is <alpha|dH/dz|alpha>, with dH/dz the MPO of the z-derivative
  of the chain coefficients, built in the Ritz basis the way `taskkondo`
  builds the spin matrices. It would sharpen the pinned lines of the
  head of `nrgmps` (not the YSR gap edge, see B).
- E, the self-energy estimator, needs the cross correlator
  <<[d, H_int]; d^dag>>, which TASK already gives (`get_poles` with
  A != B^dagger), so it applies to an Anderson level on a DMRG chain and
  to the cluster head of `nrgclustermps`.
- C, pairing in the exact NRG, joins the MPS head after C exists: the
  hand-over basis graded by parity and 2Sz instead of (Nf, 2Sz).
- F, the Bogoliubov modes of `qdjj_solver` as the basis of the leads:
  the BCS vacuum is a product state there, so an MPS of a dot on
  superconducting leads starts with no entanglement in the leads. It
  meets ROADMAP item 9 (baths with pairing in the Gaussian basis).
- A is in already for any chain built by `wilson_chain`; the builders
  of `ysr.py` take no `dos` yet, so a structured substrate on a Kondo
  chain is one keyword away.
- A with the even and odd channels of `sharedbath`: two spins on ONE
  metal, at r1 and r2, need no matrix chain. Built on 2026-12-19, the
  author's pick (`spin_chain_on_metal(shared=)`, development.md 4.8k). With e_k = e_-k the bath
  splits into two independent channels of densities rho (1 +- F(w)), and
  the orbital at r_i is (sqrt(N_+) f_{+,0} +- sqrt(N_-) f_{-,0})/sqrt2
  exactly, whatever the exchange J_i of each spin. So
  `spin_chain_on_metal` can put two spins on one metal with two Wilson
  chains, the RKKY coupling through the metal included, and since A the
  chains of a w-dependent F are exact on the zp mesh. G is needed only
  beyond that: three or more contacts, or spin-orbit coupling in the
  bath.
