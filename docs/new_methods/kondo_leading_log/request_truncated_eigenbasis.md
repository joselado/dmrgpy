# Request: the leading-log flow on a truncated eigenbasis

This note came from a user project and asked for one change in
`leadinglog.py`. It records the use case, what was measured, and what was
asked for. Written 2026-12-09.

## The use case

The project computes the STM spectrum of short Hubbard chains of 2N
spinful orbitals, with complex hoppings, built as a
`Spinful_Fermionic_Chain`. The tip couples to the spin of one orbital, and
`get_kondo_spectrum(mode="ED")` runs in the electron-number sector,
`set_conserved_sector(Nf=2N)`. For N=3 the ground state has S=1, and the
end orbital needs the leading logs, since the third order gives no large
zero-bias peak at 1 to 6 K. The sector sizes are 924 states for N=3, 12870
for N=4 and 167960 for N=5 with one electron less.

## What was measured

On N=3, `KondoSpectrum(chain, site=1, T=0)`, then
`leading_log_dIdV(ks, eV=[0, 5e-3], Jrho_s=-0.15, omega0=0.5, Gamma0=1e-3)`,
4 BLAS threads on a workstation, profiled for 240 s:

- the flow takes the complex route, because the Hamiltonian is complex
  (|Im H| up to 0.15 eV), so the eigenbasis is complex and
  `_block_is_real` is false;
- one evaluation of the right-hand side takes 8.1 s, of which 3.5 s is each
  of the two calls of `_bracket` (205 s of the 241 s);
- in 240 s the integrator made 3 steps and 29 evaluations; at the 578
  evaluations of the 9-spin chain of section 7 of the README, one flow
  would take about 80 min.

So the cost is the expected d^3 at d=924 on the complex route, and nothing
is wrong. It rules out N=4: at d=12870 the four products cost 2700 times
more, and the memory model gives about 500 GB per flow.

The spectrum of N=3 spans 2.35 eV above the ground state, while the band
cutoff is omega0 = 0.5 eV. Only 81 of the 924 states lie below 0.5 eV, and
363 below 1 eV.

## What was asked for

An option to run the flow on the states below an energy E_cut, with the
spin matrices restricted to them. An intermediate state c enters the flow
through kernels of the form 1/(omega0 + |x|) with x of the order of
e_c - e_i, so states far above omega0 are suppressed. Two things would make
it usable: a convergence check in the call, and the validation against the
full eigenbasis on N=3, where the full flow is affordable.

## Done (2026-12-09)

`leading_log_dIdV(e_cut=)` and `get_kondo_spectrum(order="LL", e_cut=)`
run the flow on the states up to e_cut above the ground state. The check
is the third order on the full spectrum minus that on the kept states,
times the growth of the sample coupling, and it warns above 1e-2 of the
peak. On N=3, at the parameters above with 41 biases over +-50 meV, the
full flow took 1392 s on the RTX A2000 of d22, and e_cut = 1 eV kept 363
states, ran in 195 s on two CPU threads and moved dI/dV by 1.9e-5 of the
peak, at T=0 and at 1 K. The table and the tests are in README.md,
section 7. N=4 was not measured.
