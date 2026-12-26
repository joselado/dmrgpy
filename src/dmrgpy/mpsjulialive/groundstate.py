from .juliasession import Main as Mainjl

#NH_biorthoalg = "biorthoblock"
NH_biorthoalg = "fidelity"
NH_alg="onesided"

# The Krylov dimension of the two-site solves of dmrg(): the start and four
# steps, those of v3 (dmrg_niter_) and "python" (DAVIDSON_NITER). The 3 of
# ITensorMPS drains the wrong charge sectors of a random start too slowly: on
# 3 native spinful sites 12 sweeps ended up to 4.6e-3 above the ground state,
# and at 1e-14 with 5 (2026-12-26).
KRYLOVDIM = 5

# That of the penalized solves of the excited states, which have close levels:
# the residual of 5 states of the same chain was 3e-3 with 5, 1e-11 with 12.
KRYLOVDIM_EXCITED = 12

def ramp_keywords(self,warm=False):
    """The bond-ramp keywords of get_gs.jl's get_gs_dmrg, read from the
    chain (Many_Body_Chain.bond_ramp and its three settings)."""
    return dict(ramp=bool(self.bond_ramp),
            ramp_start=int(self.bond_ramp_start),
            ramp_fraction=float(self.bond_ramp_fraction),
            ramp_decay=float(self.bond_ramp_noise_decay),warm=bool(warm))


def get_gs_dmrg(self,wf0=None):
    """The ground state of a Hermitian H by DMRG, from wf0 when given and from a
    random state otherwise. Always solves: whether a stored state answers
    the call is decided by the caller (Many_Body_Chain.gs_energy() through
    groundstate.gs_is_current(), then groundstate._gs_energy_julia()).
    It used to return the stored wf0 alone when computed_gs was set, which
    its only caller unpacked as (e0,wf0), so gs_energy(wf0=x) on a solved
    chain raised instead of sweeping from x."""
    H = self.toMPO(self.hamiltonian) # get the Hamiltonian
    self._gs_sweep_record = [] # read by groundstate.check_gs_convergence
    if wf0 is None:
        # a random MPS of link dimension above one, as v3 and "python"
        # start from, not the product state self.random_state() gives:
        # see mps.start_mps (2026-09-25 hole hunt 25b, finding 7)
        from .mps import start_mps
        psi0 = start_mps(self).jlmps
    else: # from input
        # An MPS made by operator algebra (MPO.__mul__, i.e. any state a
        # caller builds as A*psi) carries a stale prime level on its Link
        # indices, which dmrg()'s environments cannot take (a
        # DimensionMismatch inside eigsolve, for a doublet member built as
        # (Sz_tot+1/2)*psi); tdvp.jl's tdvp_step clears it the same way.
        # On a copy, so the caller's MPS is left as it is.
        psi0 = Mainjl.noprime(Mainjl.copy(wf0.jlmps),"Link")
    if getattr(self,"dmrg_method","TWO_SITE")=="CBE":
        # one-site DMRG with controlled bond expansion (cbe.jl); dense
        # indices only, so not in a conserved sector
        if getattr(self,"conserved_sector",None):
            raise NotImplementedError("dmrg_method='CBE' on julia_live "
                    "does not run in a conserved sector; use "
                    "dmrg_method=\"TWO_SITE\", or itensor_version=\"python\"")
        e0,wf0 = Mainjl.get_gs_cbe(H.jlmpo,psi0,nsweeps=self.nsweeps,
            cutoff=self.cutoff,maxm=self.maxm,noise=float(self.noise),
            delta=float(self.cbe_delta),fresh=wf0 is None)
    else: # the usual two-site DMRG
        # with the chain's noise, on the first half of the schedule, as
        # the session backends run it (get_gs.jl's make_sweeps); it was
        # never passed, so self.noise did nothing on this backend
        # with the chain's bond-dimension ramp (get_gs.jl's
        # make_sweeps_ramped, pyitensor's _make_sweeps_ramped), which was
        # ignored here, every sweep running at the full maxm
        noise,ramp = float(self.noise),ramp_keywords(self,warm=wf0 is not None)
        if wf0 is None:
            from .sector import fresh_noise
            noise,raised = fresh_noise(self)
            if raised: ramp = {} # at the full maxm, as v3 in a sector
        record = Mainjl.SweepRecord()
        e0,wf0 = Mainjl.get_gs_dmrg(H.jlmpo,psi0,nsweeps=int(self.nsweeps),
            cutoff=float(self.cutoff),maxm=int(self.maxm),
            noise=noise,krylovdim=KRYLOVDIM,record=record,
            **ramp)
        self._gs_sweep_record = [tuple(float(x) for x in r)
                                 for r in record.rows]
    from .mps import MPS
    WF = MPS(wf0,MBO=self)
    self.wf0 = WF # store wavefunction
    self.e0 = e0 # store energy
    self.computed_gs = True # assume that the ground state is computed
    return e0,WF # return energy and wavefunction




