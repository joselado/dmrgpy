# A superconducting bath in the exact NRG: a plan

We will now see how to put a BCS gap into the exact-shell NRG of
`nrgspectral.py`, `nrgsu2.py` and `nrgthermo.py`, so that the
Yu-Shiba-Rusinov states of a Kondo spin, a spin cluster or an Anderson
level get an NRG route next to DMRG with TASK, ED and the perturbative
routes of `ysr.py`. This is item C of `nrg_ljubljana_methods_plan.md` and
the item that `nrg_mps_kondo_plan.md` parked. Nothing is built yet, and
no number below was measured: every tolerance is a target.

The model is that of `ysr.kondo_chain`, a Wilson chain with a uniform
onsite pairing,

    H = H_imp + sum_n eps_n N_n + sum_n t_n (f^dag_n f_{n+1} + h.c.)
        + Delta sum_n (f^dag_{n up} f^dag_{n dn} + h.c.).

The main result is that at particle-hole symmetry the pairing can be
rotated away exactly, and the NRG of today then runs unchanged. A second
route with a smaller symmetry covers the rest.

## 1. The labels

### What the pairing leaves

The pairing changes Q by two, so Q is lost and its parity stays. For
spin-1/2 electrons Q and N_up - N_dn have the same parity, so the fermion
parity is fixed by 2Sz and by the number of impurity spins. With Sz
conserved the only abelian label is then 2Sz, and without a field the
multiplet S. These are SPU1 and SPSU2 of NRG Ljubljana, whose sources
(`c++/symmetry/sym-SPU1-impl.hpp`, `sym-SPSU2-impl.hpp`) label the states
by SSZ or by SS alone. A block of 2Sz is the union of all the (Q, 2Sz)
blocks of one parity. We estimate that the eigensolver then costs about
ten times more at the same keep; this is to be measured.

### The axial charge at particle-hole symmetry

Is there a larger conserved quantity? Yes, when eps_n = 0 on every site.
We checked it by derivation. Take the transformation, with s_n = (-1)^n,

    f^dag_{n up} = (c^dag_{n up} + s_n c_{n dn})/sqrt2,
    f^dag_{n dn} = (c^dag_{n dn} - s_n c_{n up})/sqrt2.

It is canonical. Four identities follow by direct algebra on one site and
on one bond:

- The spin of a site is unchanged: f^dag_up f_dn = c^dag_up c_dn, and
  N_up - N_dn is the same in f and in c.
- The hopping between two sites of opposite s is unchanged. The anomalous
  terms it generates cancel against their Hermitian conjugates.
- The pairing becomes a potential:
  f^dag_up f^dag_dn + h.c. = -s_n (N^c_n - 1).
- A potential becomes a pairing:
  N^f_n - 1 = s_n (c^dag_up c^dag_dn + h.c.).

So with eps_n = 0 the chain in the c fermions is a normal chain with a
staggered onsite energy,

    H = H_imp + sum_n t_n (c^dag_n c_{n+1} + h.c.)
        - Delta sum_n (-1)^n (N^c_n - 1),

and the charge of the c fermions, Q~ = sum_n (N^c_n - 1), is conserved.
In the f fermions Q~ is the staggered pair operator,
-sum_n (-1)^n (f^dag_{n up} f^dag_{n dn} + h.c.). You can think of it as
the x component of the isospin with the staggered sign: the hopping is an
isospin scalar, the uniform pairing is a staggered field along x, and all
the local x components commute. The pairing breaks the isospin SU(2) of
the normal chain down to this U(1), so no isospin multiplets are left.

This is the transformation of Hecht, Weichselbaum, von Delft and Bulla
(arXiv:0803.1251, eqs. 10 and 13, read on ar5iv), after which Delta is an
onsite energy (-1)^n Delta and Q~ is conserved for the symmetric model.
NRG Ljubljana does not offer it with a gap (its ISO types are for normal
baths), but its SPU1 source defines the same staggered operator, `Ixtot`,
as an observable. We could not read Satori et al., so we attribute
nothing to them.

### Which couplings keep it

- The Kondo exchange J S.s_0 keeps it, since s_0 is unchanged. So does
  every term of the impurity spins alone: Js, a field (along z for the
  abelian labels), Dz, a spin S > 1/2. Every chain of `ysr.kondo_chain`
  and of `ysr.spin_chain_on_metal` on a flat band has Q~.
- An Anderson level keeps it at eps_d = -U/2 only. The level is site -1
  of the chain, with s = -1. The term (U/2)(N_d - 1)^2 is unchanged, and
  eps_d + U/2 becomes a pairing on the level (Hecht, eq. 10).
- A fermion cluster keeps it when it is bipartite and particle-hole
  symmetric, with the hybridizing orbital on the sublattice opposite to
  site 0, and with no density-density term between two orbitals.
- It is lost with eps_n different from zero (an asymmetric band, a `dos`
  that is not even), with potential scattering in H, and with a shifted
  mu. The potential U of the tip vertex is not in H and does not break it.

### The decision

We build two routes. Route A, the rotated frame, serves every model with
Q~. The labels are (Q~, 2Sz), or (Q~, 2S) on multiplets, the blocks have
the size of today, and the engine does not change. Route B, the general
one, keeps the fermion parity and the spin, with the labels
(Q mod 2, 2Sz) and (Q mod 2, 2S). The parity is redundant, but we keep
the tuple, so that the Jordan-Wigner sign is still read from `lab[0] % 2`
and every reader of labels keeps its shape.

The route is chosen from what the builder recorded (a symmetric band, no
`dos`, a symmetric impurity), never from a tolerance on eps_n, as for the
B = 0 flip in `.claude/rules/kondo.md`. On Route A the eps_n of the
Wilson chain are rounding and are dropped; the largest |eps_n|/|t_n|
dropped goes to the info, and a value above rounding raises.

## 2. Start shells, the step, the carry, the complete basis

### Route A

The start shell of a spin cluster is `spin_cluster_shell` or
`cluster_shell` with `eps0 = -Delta`, and the chain is the normal one
with `eps[n] = -Delta (-1)^n`. `chain_poles(wilson=(eps, t))` already
takes such a chain. The step that adds a site, the carry of operators as
O x 1, the sign (-1)^Q~ of the old state on c_{n+1}, the truncation, the
complete basis, the full density matrix, the flip average, the lean
storage, the device, two and three baths: nothing changes. The spectrum
of H is the same in both frames, so the cut by keep takes the same
states. The energies of the engine differ from the physical ones by the
constant Delta sum_n (-1)^n, which the tests against ED add.

What is new is the operator. A physical creation operator is a sum of a
creation and an annihilation operator of the c fermions. The tip vertex
of `ysr.tunneling_operators` on site 0, for the tip spin a, becomes

    X^dag_a = (A_a + B_a)/sqrt2,
    A_a = sum_b c^dag_{0 b} [U + sigma.S]_{b a}/2,       dQ~ = +1,
    B_a = c_{0 dn} [U + sigma.S]_{up a}/2
          - c_{0 up} [U + sigma.S]_{dn a}/2,             dQ~ = -1.

The cross terms vanish, since the density matrix is diagonal in Q~. B^dag
is again a vertex of the present kind: up to a sign, B^dag_a is the
vertex A of the opposite spin with S replaced by -S, which has the
spectrum of that vertex at -U. So

    A_X,a(w; U) = [A_a(w; U) + A_{-a}(-w; -U)]/2,

two spectra of the present engine, from one run with four operators. At
U = 0 and B = 0 the result is even in w, as it must be.

The start shell of a fermion cluster needs one sign s_i per orbital.
`dense_cluster_blocks` gets the signs (`sublattice=`), rotates H by the
local unitary that maps |0> and |up dn> of each orbital to their sum and
difference, and checks that the rotated H conserves the electron number.
A cluster that fails raises and names Route B. For one symmetric Anderson
level the rotated H is the same H. For its vertex d^dag + q f^dag_0 the
level and site 0 have opposite s, so the second spectrum of the half sum
is the one at -q.

### Route B

The labels are added modulo 2 in the first entry. One small function
does it, and `_components`, `_block_hamiltonian`, `_carry`, `_site_f`,
`_shell_from_dense` and `_flip_average` call it. With no modulus they are
the code of today, bit for bit.

The step gains one term. In the product basis |r> x |a>, with the site
states a = 0 (empty) and a = 3 (c^dag_up c^dag_dn |0>), the pairing is
Delta times the identity between (r, 0) and (r, 3) for every old state r,
inside one new label. It carries no Jordan-Wigner sign, since it is even
in the operators of the new site. This is what
`SymmetrySPU1::make_matrix` does (hopping, number, and the onsite isospin
x with 2 Delta). `iterate` takes one Delta per added site.

The carry is unchanged, and the sign of f_{n+1} is (-1)^Q of the old
state, read from the parity label. A creation and an annihilation
operator with the same spin change now have the same shift, so X^dag_up
and X_dn join the same blocks. The complete basis and the full density
matrix do not change: four states per later site, Boltzmann factors of
shell energies, and a partial trace block by block. None of this reads
the charge.

The start shells are the dense ones with the pairing on site 0, and
`fermion_impurity_shell` merges the (Ne, 2Sz) blocks of a cluster of
equal parity. On multiplets the two site singlets, empty and doubly
occupied, mix by the same identity block, with no new coefficient: the
SPSU2 header says its tables are those of the normal case without the
charge label.

## 3. The stop of the iteration

What happens below Delta? In the rotated frame the chain is a band
insulator. A new site with t_n far below Delta adds a single-particle
level e of order omega_n, and a quasiparticle at sqrt(Delta^2 + e^2).
Two things follow. First, omega_N sets the smallest
xi = sqrt(w^2 - Delta^2) that the chain resolves, so the continuum within
omega_N^2/(2 Delta) of the gap edge is not resolved. Second, a later site
moves a subgap level only at second order in t_n over a gap, which we
estimate as omega_N^2/Delta or less. The subgap energies then converge
geometrically, and the chain can stop.

The sources differ (read in extracts). Bauer, Oguri and Hewson
(arXiv:0707.4368) stop when the scale is not much below the gap, Zitko
(arXiv:1601.04846, PRB 93, 195125) ends the chain at Delta/50, and Hecht
et al. run far past it and state that the gap does not impair the
separation of scales. NRG Ljubljana leaves it to Nmax or Tmin.

Our rule is `stop_omega = stop_gap*Delta`, with `stop_gap` = 1/50 by
default, and at T > 0 the smaller of this and the T/100 of today. It is
the `stop_omega` of `iterate`, so the rule of `_last_omega` is already
replayed and the engine does not change. A chain that ends before the
stop warns, as `fc.reaches_gap` does in `ysr.py`.

The check of the default is the drift: the change of every subgap level
between the last shell and the shell two before, in units of Delta. Above
`DRIFT_TOL` we warn and name `stop_gap`. The info also gets the smallest
xi resolved and the highest kept energy of the last shell in units of
Delta. The cut by keep is a count, so below Delta the kept states fill a
fixed window of absolute energy, and the one-quasiparticle states stay to
the last shell when keep is above their number. Zitko reports that
keeping many states below Delta was crucial.

The FLOOR of `curve` is not applied when Delta > 0: it reads |w| below 30
omega_N at the floor, which is right past a metallic fixed point and
wrong inside a gap. The binning changes too. The mesh of `_Collector` is
logarithmic in |w|, with bins of about 1% of |w|, and near |w| = Delta
this erases xi below about 0.15 Delta. The ground manifold at T = 0
stays the states within `DEG_TOL` omega_N, and a manifold with both
parities, which happens only at the singlet-doublet crossing, warns.

## 4. The operators

The operators are those of `ysr.py`: the tip vertex X^dag with U for a
Kondo spin or a spin cluster, d^dag + q f^dag_0 for an Anderson level or
a cluster orbital, and f^dag_0 for the density of states of site 0.

The normal function is all that the STM current needs at lowest order,
with a normal or a superconducting tip. On Route A it is the half sum
above. The anomalous function comes for free there,

    rho_F(w) of (f_{n up}, f_{n dn})
        = (s_n/2) [A_{c dn}(-w) - A_{c up}(w)],

a difference of the same two spectra. For the free chain the half sum is
the BCS density of states and the difference is odd in w. The overall
sign of rho_F is fixed by the test against ED, with the Nambu convention
written in the docstring.

On Route B the normal function is the present Lehmann sum. The anomalous
one needs the cross sum <a|A|b><b|B|a>, which `nrgspectral` does not
have; it comes with item E of `nrg_ljubljana_methods_plan.md`.

The sum rule stays the certificate: the total weight must equal
Tr[rho {X, X^dag}] computed on the start shell. On Route A the
anticommutator of X is the half sum of those of A and B, since the cross
terms change Q~ by two. The elastic weight, within DEG_TOL omega_N of
w = 0, is zero unless the ground manifold holds both parities, since
every vertex changes the parity. It plays the role of
`paritystate.MIXTURE_TOL`.

## 5. The output

What does the caller get? Three parts, kept apart from the start.

The subgap peaks are the transitions between bound states of the last
shell, the states below the continuum threshold. A bound state is never
discarded, so all the weight of a delta peak comes from pairs of states
of the last shell, with the Boltzmann weights of the full density matrix.
We read the positions and the weights there, with no window, and return
the peaks (energy, weight, the two labels) and the bound levels. At T > 0
this weight is below one read in a narrow window around the peak, as
Zitko does, since transitions with a spectator quasiparticle land next
to the peak and go to the background; dI/dV is the same. We do
not define a peak as a pole with |w| < Delta: kept-discarded pairs of
early shells can put a little weight inside the gap, and at T > 0 the gap
holds a real continuum (Zitko, arXiv:1601.04846: the peak coexists with a
thermally activated background).

The in-gap background is every other pole with |w| < Delta, on a linear
mesh (Zitko uses 5000 equidistant bins). At T = 0 its weight is a
certificate, warned above `INGAP_TOL` of the sum rule; at T > 0 it is
physics.

The continuum is the poles with |w| > Delta, binned on a logarithmic mesh
of xi and broadened in xi with `zaverage.broaden_poles(gap=Delta)`. The
reason is the one given in `ysrtk/zaverage.py`: the levels of the chain
are logarithmic in xi. Hecht et al. broaden in |w| - Delta, which
`kondo.md` records as 2e4 times worse on the chains of `zaverage`. The
known bias stays: exp(3 b^2/2) at the edge when a bound state is there,
1.27 at b = 0.4. Adaptive broadening (item B) does not cure it: its
phase 0 measured the bias at b = 0.4 as 1.270 with the fixed kernel and
1.256 with the adaptive one, against exp(3 b^2/2) = 1.271. The defaults
with a gap are those of `zaverage`, b = 0.4 and nz = 4, so that the two
routes draw the same continuum.

From these parts:

- At T = 0, A(w) is the continuum curve plus the peaks as a list, or
  drawn as Lorentzians of half width `delta_sub`, as `zaverage` does.
- At T > 0 the result is dI/dV with the Fermi function of a normal tip,
  as today (`kondo.md`): a peak gives its weight times -f'(e - eV) in
  closed form, and the rest is convolved numerically.
- A superconducting tip is `ysr.tip_convolution`, which gets the peaks as
  a separate argument and adds their current in closed form, with a Dynes
  width of the tip. Its T > 0 form is a later phase.
- The twist average reports the subgap energy of every z, the mean and
  the spread, which is the error bar of the discretization.

## 6. The MPS side

On Route A the DMRG head is the chain in the c fermions. It conserves the
electron number, so `head_state`, `graded_basis` by (Nf, 2Sz), the joined
basis and the NRG tail of `nrgmps.py` and `nrgclustermps.py` run as
today, and the v3 sectors with quantum numbers apply. What changes is
small: a builder that writes the chain of `spin_chain_on_metal` with the
staggered energies, the two refusals "a normal metal only" of
`nrgmps.py`, the TASK starts (A and B on the ground state, which change
Nf by +1 and -1), and the join and the output of the sections above.

On Route B the head is solved in an Sz sector, as `ysr.py` does today,
and the hand-over basis is graded by the parity of the block, a product
of local operators, and 2Sz. Both come after the exact route.

## 7. Tests

Every reference is computed in the test. A heavy case gets a small
default case, and its full size goes to `tests/full_suite.txt`.

- ED of a Kondo spin on 3 or 4 Wilson sites at Delta > 0, with no
  truncation, against a dense matrix of the physical H with the pairing
  written out: the whole spectrum (with the constant), the poles of X^dag
  with U and a field, at T = 0 and T > 0, and the sum rule. Target 1e-12.
  This fixes every sign of Route A.
- ED of an Anderson level, symmetric on Route A and asymmetric on Route
  B: spectrum, d spectral function, anomalous function. Target 1e-12.
- Route A against Route B on the same truncated chain, at keep 400 and a
  chain down to Delta/50. Curves, never pole by pole. Target 1e-10.
- J = 0: the spectrum is (U^2/2 + 3/8) times the density of states of
  site 0, against the BdG poles of the same chains
  (`zaverage.bdg_chain_dos`) and, on the zp mesh, the BCS density of
  states. Target 1e-3 at nz = 4, b = 0.4.
- The classical spin: with an Ising exchange Jz S^z s^z_0 the subgap
  energy must be the BdG level of the same chain (target 1e-6 Delta), and
  on the zp mesh the Shiba energy Delta (1 - a^2)/(1 + a^2),
  a = pi rho J S/2, the convention of `tests/test_ysr_mesh.py` (target
  1e-3 Delta).
- The subgap energies of `ysr.subgap_energies` on the same chain (eps, t)
  and the same length, with no stop rule, so that the Hamiltonians are
  equal. ED sectors at 8 sites by default, DMRG at about 20 sites in the
  full suite. Target: the spread of the DMRG restarts.
- Delta_c/T_K: bisect the crossing of the two parities in Delta, at
  Lambda = 4 over four twists, with T_K the slope definition of
  `nrgthermo.kondo_temperature` (Wilson). Compare with the 3.94 of
  `ysr.py`, target 2%. With T_K from the crossing T chi_imp = 0.07, as
  the paper reads it, `kondo.md` gives 3.83, which is the expected value;
  the 3.7 of Table I of arXiv:1008.1734 (J = 0.2) is then 3.5% away.
  Full suite.
- Delta to 0: at Delta = 0 the shells of Route A are those of today to
  the bit. The curve is a half sum of two spectra, equal to the curve of
  today only by particle-hole symmetry, target 1e-6 of the peak under
  truncation. At Delta far below T_K the curve at |w| far above Delta is
  the normal-metal one, target 1e-2 of the peak.
- T > 0: the weights of peak, background and continuum add to the sum
  rule at every T, and the ED case checks the shape on a short chain.

## 8. Phases, agents, risks, picks

### Phases

Opus builds every phase, and a different agent reviews it: Fable for
phases 1 and 7, a second Opus agent for the others. Agents run the tests
of the files they touch, never the suite.

1. Route A on short chains, about 200 lines. A module `nrgpairing.py`:
   the rotated chain, the four vertex operators, the half sum, the
   constant, raw poles only. Tests: ED Kondo, the Delta = 0 identity. The
   review is on Fable since it is a sign and convention question.
2. The output with a gap, about 700 lines: the mesh in xi with linear
   in-gap bins, the peaks from the last shell, the stop rule and its
   drift, `curve` and the twist average, the certificates and
   `info=True`. The mesh lives in four places: `_Collector`,
   `_DeviceCollector`, the forward-pass bins of `_Lean` at T > 0 and
   `nrgsu2._poles`. Tests: J = 0, the classical spin, the subgap
   energies, Delta_c/T_K. The reviewer is briefed to refute the
   certificates.
3. Anderson levels and bipartite clusters on Route A, and the multiplets
   through the present `su2="auto"`, about 300 lines. With it come the
   public entry, `get_stm_spectrum(submode="NRG")` on a chain with Delta,
   which raises today (a ledger entry), the capability row (experimental
   until its gate tests are named) and the guide section.
4. Route B on the abelian labels, about 300 lines in `nrgthermo.py` and
   `nrgspectral.py`, with the Delta = 0 path bit for bit. Tests: the
   asymmetric ED cases, Route A against Route B.
5. Route B on multiplets in `nrgsu2.py`, about 200 lines.
6. T > 0 with a superconducting tip, and the cross sums for the anomalous
   function on Route B, together with item E.
7. The MPS head, Route A first, with a plan of its own.

### Risks

- A sign of the transformation or of the vertex pieces. The untruncated
  ED tests decide, with U and a field, where no symmetry hides it.
- A model taken for symmetric that is not. The route is chosen from the
  builder's record, and a dropped eps_n above rounding raises.
- Weight inside the gap at T = 0 from early shells, and the dependence
  of the subgap energy on z. The in-gap certificate and the spread over
  the twists measure them; their sizes are not known yet.
- At T > 0 the Boltzmann weights need the subgap energy to well below T,
  which near the crossing asks for a smaller `stop_gap`, and the in-gap
  background is a comb, so only dI/dV with the thermal window of the tip
  is offered.
- Convergence in keep below Delta is not the metallic one; keep is
  measured in units of the peak. On the mean mesh the absolute Delta_c is
  off (29% in `ysr.py`), so absolute numbers use the zp mesh.

Not in this plan: a complex Delta, two leads with a phase difference,
2Sz mod 4 (SPZ4), and thermodynamics in the gapped host.

### Picks for the author

The author's picks of 2026-12-19: Routes A and B together, and the
stop at Delta/50 with the drift check.

Which route do we build first?

- Route A now, Route B when a model needs it (recommended): the NRG
  reference for every chain of `ysr.py` with the least new code.
- Routes A and B together: asymmetric bands and levels at once, and each
  route checks the other.
- Route B only: one route for every model, as NRG Ljubljana, at the
  larger blocks.

Where does the chain stop by default?

- At Delta/50 with the drift check (recommended), the value of Zitko.
- At Delta/10: a shorter chain, with a coarser gap edge.
- At the first shell whose drift is below a tolerance: no fixed number,
  but the last shell is then decided after its carry.

### Phase 4, measured

Route B is built (`nrgpairing.routeb_poles`, `routeb_anderson_poles`,
`pairing_spectrum(route=)`, and `iterate(delta=)` with the parity
labels in `nrgspectral`). Five points of section 2 were not right as
written.

- `_flip_average` does not need the label helper: the flip of
  (Q, 2Sz) to (Q, -2Sz) adds nothing, so it reads the parity labels as
  they are.
- The full density matrix does change at T > 0. A later site keeps its
  gap at every scale, so it counts with its own partition function,
  z_k = exp((E_k - eps_k)/T) (1 + exp(-E_k/T))^2 with
  E_k = sqrt(eps_k^2 + Delta^2), its onsite energy included
  (`site_log_partition`, `spectral_poles(env_logz=)`). A decoupled tail
  with eps_k != 0 is exact to 6e-15 with it, 1.9e-3 off with Delta alone
  and 2.9e-4 off with the 4 states at zero energy of a normal chain.
- "Bit for bit at Delta = 0" (on the abelian labels, su2=False) holds
  because the entry drops the modulus at Delta = 0. The merged labels with no pairing give the charge route
  to 4e-14 of the resolvent only. At Delta = 0 the later sites count with
  4 states at zero energy, the rule of the normal route, and at any
  Delta != 0 with eps_k, so on an asymmetric band at T > 0 the result
  jumps at Delta = 0 (9.7e-5 of the resolvent at n = 14, keep 100,
  T = 1e-2); this is the neglect of eps_k on the normal route, not an
  error of Route B.
- The merge of `fermion_impurity_shell` sorts the energies of a merged
  label again and moves every block with them, since the truncation
  keeps the first states of a label; Sp is dropped until phase 5.
- The eigensolver costs about what was estimated: on one spin at
  Delta = 0.1 the sum of d^3 is 7.7, 8.5 and 9.2 times that of the
  abelian Route A at keep 400, 1000 and 2000. The time is 1.4, 3.2 and
  4.7 times that of the abelian Route A (with a field), since Route A
  spends much of its time on many small blocks. At B = 0 Route A runs on
  multiplets (phase 3), and there Route B takes 2.0, 8.1 and 18.3 times
  its time, at T = 0 and one core.

On the flat band the two routes give one curve to 2e-12 of the peak, one
subgap energy to 2e-15 Delta and the same drift and edge to 1e-14, from
keep 100 to 2000, one spin and two, so the cut by keep falls in a gap of
the spectrum there. The dense tests on an asymmetric band agree to
1.1e-13 of the resolvent. The sign of a uniform Delta
is a gauge of every normal spectrum, so the dense tests fix only the
sign of the pairing of site 0 in the start shell against that of the
step. The drift matches a level by its index in its label, and a merged
label holds more bound states than a label of Route A. Where two of them
cross between shell N - 2 and shell N, the drift reads the change of the
sorted energies, which is smaller than that of the levels, so it can
read low there; this is not measured.
Left for phase 5: Route B on multiplets (`su2=True` raises, "auto"
takes the abelian labels), and for the public entry, `ysr` on a chain
that Route A refuses.

### Phase 5, measured

Route B runs on multiplets in `nrgsu2.py`, with the labels
(Q mod 2, 2S). With no field the pairing is a spin scalar. The empty
and the doubly occupied site are both singlets, and
|up dn> = c^dag_up c^dag_dn |0>, so the pairing of a new site is
Delta times the identity between the components (l, 0) and (l, 2) of
every old multiplet l, with no new coefficient and no sign. The SPSU2
symmetry of NRG Ljubljana says the same: its tables are those of the
normal case without the charge label. `su2="auto"` takes the route on
every shell of Route B that carries the total S^+ and records no field.
Without a pairing `nrgsu2` gives the same 300 arrays to the bit.

Against the abelian labels, truncated at keep 100 and 300 on the
asymmetric band with potential scattering (one spin, two spins, and a
level at eps_d = -U/4 with q): the resolvents agree to 2.6e-14 to
9.4e-14 of their largest value, E_sub to 8e-15 Delta and the drift to
rounding, at T = 0 and T = Delta/3, and the curves of `pairing_spectrum`
to 3e-14 (T = 0) and 6.6e-15 (T = Delta/3) of the peak. So the abelian
cut keeps whole multiplets here too. The untruncated ED tests at zero
field now run on multiplets, with the same 1.1e-13.

The cost on one spin with potential on the asymmetric band (two twists,
T = 0, one core), measured on `routeb_poles` at its defaults, which
return raw poles (n = 20, no stop; 2.0, 10.4 and 4.5 million poles in
the three runs with a memory column):

| keep | abelian Route B | Route B on multiplets |
|---|---|---|
| 400 | 1.7 s, 1.13 GB | 0.6 s, 0.54 GB |
| 1000 | 13.7 s, 5.70 GB | 3.6 s, 2.44 GB |
| 2000 | not measured alone | 17.4 s, 8.44 GB |

That memory is the raw pole lists, held about four times by the
assembly of the result, not the engine. On the route of
`pairing_spectrum` and of the public entry (binned poles, the stop at
Delta/50, two twists, T = 0) the peak is 0.14 and 0.36 GB on abelian
labels at keep 400 and 1000, and 0.12, 0.17 and 0.35 GB on multiplets at
keep 400, 1000 and 2000; at T = Delta/3, 0.41 GB (abelian, keep 1000)
and 0.26 and 0.47 GB (multiplets, keep 1000 and 2000). The stored lean
shells grow as keep^1.9 and linearly in the length, and nothing is held
across twists. Against Route A on the flat band at keep 1000 they are
1.9 times larger (abelian) and 1.8 times (multiplets), with 3.1 and 3.3
times the sum of d^2 of the blocks: this is the merge of Q into its
parity (the second read of phase 5).

The public entry. The ysr builders record a band that is not symmetric
in one case only: a lead given by hand, `spin_chain_on_metal(site=[k],
wilson=(eps, t))`. `kondo_chain` and `spin_chain_on_metal` build the
flat band, no builder adds potential scattering, and
`anderson_spin_chain` takes no pairing. So `get_stm_spectrum(submode=
"NRG")` takes Route B on a lead given by hand, on its own sites and
once, since it has no mesh to twist (`nz` None or 1). Against ED of the
untruncated chain (4 Wilson sites with one spin at zero field, 3 with
two spins in a field) the subgap lines agree to 3.3e-15 in energy and
4.4e-16 of the sum rule in weight, and the curve in the gap to 3.7e-14
of its peak. A gapped Anderson level, a `dos` or a potential in the
public entry need a builder that records them first. The Lambda the
builder records for such a lead sets only the scale of the first shell:
at Lambda 2, 4 and 8 on one chain, truncated at keep 100, the curve,
E_sub and the drift were the same to the bit.

Left: the anomalous function and a superconducting tip (phase 6, item
E), the MPS head (phase 7), and a pairing with two or three baths on
multiplets, which `nrgsu2.iterate(delta=)` takes but no test checks.

## 9. What was read

NRG Ljubljana (GPL-3.0-or-later, the clone of 2026-12-18): the two docs
pages and the SPU1 and SPSU2 headers in full, `check_pairing.py` in part,
`nrginit++` only by grep. Hecht et al. and Bauer et al. on ar5iv, in
extracts. Zitko, arXiv:1601.04846, by summary; its kernel was not shown.
Zitko, Bodensiek and Pruschke, arXiv:1008.1734, in part: the labels and
Table I, not the chain Hamiltonian, Lambda or keep. Not read: Satori,
Shiba, Sakai and Shimizu (the journal refused the fetch), and Yoshioka
and Ohashi (no arXiv copy found).
