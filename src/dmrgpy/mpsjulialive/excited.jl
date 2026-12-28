
# Excited states via ITensorMPS.jl's own orthogonality-penalty dmrg()
# method (dmrg(H::MPO, Ms::Vector{MPS}, psi0::MPS, sweeps; weight)) --
# mirrors pyitensor/chain.py's excited_states()/dmrg_excited(), which in
# turn mirrors mpscpp3/chain_session.h's Chain::excited_states().

function excited_state_dmrg(H,wfs,psi0,weight,nsweeps,cutoff,maxm;
		noise=0.0,krylovdim=12)
	# make_sweeps/run_quiet are defined in get_gs.jl, loaded earlier by
	# juliasession.py's initialize() -- shared rather than a third
	# copy-pasted Sweeps-construction+stdout-silencing block.
	sweeps = make_sweeps(nsweeps,maxm,cutoff; noise=noise)
	run_quiet() do
		dmrg(H,wfs,psi0,sweeps;weight=weight,
			eigsolve_krylovdim=krylovdim)
	end
end


function excited_states_dmrg(H,psi0_gs,n,weight,sites,nsweeps,cutoff,maxm,
		linkdims; noise=0.0, states=nothing, krylovdim=12)
	# whole n-state loop runs in one Julia call, same design as
	# kpm.jl/tdvp.jl -- one new random-start warm state per additional
	# excited state, deflated against every wavefunction found so far
	# via dmrg()'s own orthogonality-penalty weight. Each start is
	# dmrg_start_state's (mpsalgebra.jl) and the sweeps carry the chain's
	# noise on their first half, as mpscpp3's Chain::excited_states runs
	# them (default_mps() and make_sweeps()); both used to be missing
	# here, each state starting from a product state with no noise
	wfs = MPS[psi0_gs]
	for i=2:n
		# states: the in-sector product state of conserved-sector mode
		# (sector.py), around which every start is drawn on QN sites
		# With product states of several blocks (sector.py's block_plans)
		# there is one search per block, and the lowest state is kept:
		# no step of dmrg() joins two blocks, and one start over all of
		# them ended in a block whose states were found already
		starts = states === nothing ? [dmrg_start_state(sites,linkdims)] :
			[sector_start_state(sites,collect(p),linkdims)
			 for p in Iterators.partition(states,length(sites))]
		found = [excited_state_dmrg(H,wfs,psi0,weight,nsweeps,cutoff,maxm;
			noise=noise,krylovdim=krylovdim) for psi0 in starts]
		push!(wfs,found[argmin([real(e) for (e,_) in found])][2])
	end
	# re-evaluate exact <wf|H|wf> for every state (including the ground
	# state) rather than reusing dmrg()'s own penalized eigenvalue
	# estimate -- mirrors mpscpp3/chain_session.h's Chain::excited_states
	energies = ComplexF64[inner(w',H,w) for w in wfs]
	return energies,wfs
end
