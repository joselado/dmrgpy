from .juliasession import Main as Mainjl

#NH_biorthoalg = "biorthoblock"
NH_biorthoalg = "fidelity"
NH_alg="onesided"
NH_dmrg = True

def ramp_keywords(self,warm=False):
    """The bond-ramp keywords of get_gs.jl's get_gs_dmrg, read from the
    chain (Many_Body_Chain.bond_ramp and its three settings)."""
    return dict(ramp=bool(self.bond_ramp),
            ramp_start=int(self.bond_ramp_start),
            ramp_fraction=float(self.bond_ramp_fraction),
            ramp_decay=float(self.bond_ramp_noise_decay),warm=bool(warm))


def get_gs_dmrg(self,ishermitian=True,wf0=None):
    """Compute the ground state using DMRG, from wf0 when given and from a
    random state otherwise. Always solves: whether a stored state answers
    the call is decided by the caller (Many_Body_Chain.gs_energy() through
    groundstate.gs_is_current(), then groundstate._gs_energy_julia()).
    It used to return the stored wf0 alone when computed_gs was set, which
    its only caller unpacked as (e0,wf0), so gs_energy(wf0=x) on a solved
    chain raised instead of sweeping from x."""
    H = self.toMPO(self.hamiltonian) # get the Hamiltonian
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
    # technically itensor can also run with nonhermitian=False,
    # but by default we will use the NH routine
    if ishermitian: use_dmrg = True # use conventional DMRG
    else: # non-Hermitian Hamiltonian
        if NH_dmrg: use_dmrg = False # use the NH version
        else: use_dmrg = True # use conventional DMRG
    if use_dmrg and getattr(self,"dmrg_method","TWO_SITE")=="CBE":
        # one-site DMRG with controlled bond expansion (cbe.jl); dense
        # indices only, so not in a conserved sector
        if getattr(self,"conserved_sector",None):
            raise NotImplementedError("dmrg_method='CBE' on julia_live "
                    "does not run in a conserved sector; use "
                    "dmrg_method=\"TWO_SITE\", or itensor_version=\"python\"")
        e0,wf0 = Mainjl.get_gs_cbe(H.jlmpo,psi0,nsweeps=self.nsweeps,
            cutoff=self.cutoff,maxm=self.maxm,noise=float(self.noise),
            delta=float(self.cbe_delta),fresh=wf0 is None)
    elif use_dmrg: # for Hermitian Hamiltonians, usual DMRG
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
        e0,wf0 = Mainjl.get_gs_dmrg(H.jlmpo,psi0,nsweeps=int(self.nsweeps),
            cutoff=float(self.cutoff),maxm=int(self.maxm),
            ishermitian=ishermitian,noise=noise,**ramp)
    else: # for non-Hermitian, the specialized routine, noise-free on
        # purpose (nhdmrg.jl's note), so only the start above rescues it
        e0,wfl0,wfr0 = Mainjl.get_gs_nhdmrg(H.jlmpo,psi0,
            nsweeps=self.nsweeps,
            biorthoalg = NH_biorthoalg,
            alg = NH_alg,
            cutoff=self.cutoff,maxm=self.maxm)
        wf0 = wfr0 # the right one is the chain's state
    from .mps import MPS
    WF = MPS(wf0,MBO=self)
    if not use_dmrg:
        # The left one is kept too, paired with WF, the object that
        # _gs_energy_julia() stores as self.wf0, so that NH-KPM reads the
        # pair of this solve (nonhermitian/kpm.py) instead of solving a
        # second one over it. ITensorNHDMRG's wfl solves H^T, so the left
        # state of the H^dagger convention is conj(wfl) (nhdmrg.jl's
        # header, point 1); kpm.py fixes <psil|psir> itself. A left vector
        # of the conjugate partner (point 2, a tie in the real part) has
        # overlap 0 with wfr0 and is not kept, so NH-KPM refuses.
        s = complex(Mainjl.nh_pair_overlap(wfl0,wfr0))
        if abs(s)>float(Mainjl.PAIR_OVERLAP_TOL):
            self.nh_left_wf = MPS(Mainjl.conj(wfl0),MBO=self)
            self._nh_left_for = WF
        else:
            self.nh_left_wf = None
            self._nh_left_for = None
    self.wf0 = WF # store wavefunction
    self.e0 = e0 # store energy
    self.computed_gs = True # assume that the ground state is computed
    return e0,WF # return energy and wavefunction




