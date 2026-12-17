# New methods

This folder holds methods that are new in dmrgpy, in the sense that
they are not a direct implementation of one published paper. Each one
has its own folder with the derivation, the papers it rests on, the
checks it passes with their measured numbers, and what it does not
contain, so that the method can be checked again later. The user guide
describes a method only once its checks pass and it is exposed in the
public API.

- `kondo_leading_log/`: the leading-log resummation of the third-order
  STM Kondo spectrum for an impurity with any spectrum, at any
  temperature, in `kondospectrumtk/leadinglog.py` and
  `kondospectrumtk/thermalkernel.py`.
- `kondo_krylov_thermal/`: the thermal third-order STM Kondo spectrum
  without full diagonalization, from one block Krylov space per occupied
  state, in `kondospectrumtk/krylovkondo.py`
  (`get_kondo_spectrum(mode="ED", submode="KRYLOV")`).
- `kondo_nrg_mps/`: the STM spectrum of one spin or a chain of spins on
  a metal by NRG with the complete basis and the full density matrix,
  from the exact first shell or from the bond basis of a DMRG head, in
  `nrgspectral.py` and `nrgmps.py`
  (`ysr.get_stm_spectrum(submode="NRG")`).
- `su2_nrg/`: the exact-shell NRG of `nrgspectral.py` on spin
  multiplets at zero field, with reduced matrix elements: the same
  poles, 5 to 6 times faster on a cluster of 4096 states, in
  `nrgsu2.py`.
- `chains_on_metal/`: several spins of a chain on a metal, each with its
  own Wilson chain (`ysr.spin_chain_on_metal(site=[...])`), and a chain
  whose spin on the metal is an Anderson level
  (`ysr.anderson_spin_chain`), with the site orders, the TASK route on
  several baths and the NRG route on a level.
- `bug_integrator/`: a plan, with a prototype on arrays and its checks
  against exact evolution, for the basis-update and Galerkin integrator
  in place of two-site TDVP under a dissipative generator (CLIK-MPS and
  `Lindblad_Chain`). Not in `src/` yet.
- `kpm_nrg_shells/`: a feasibility study, with prototypes and measured
  costs, of the kernel polynomial method, purification and
  Chebyshev-filtered subspace iteration in place of the block `eigh`
  of the exact-shell NRG. The answer is no-go; two exact savings came
  out of it. Not in `src/`.
