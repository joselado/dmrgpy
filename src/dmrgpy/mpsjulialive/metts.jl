
# METTS (Minimally Entangled Typical Thermal States; E.M. Stoudenmire and
# S.R. White, "Minimally entangled typical thermal state algorithms", New
# J. Phys. 12, 055026 (2010), arXiv:1002.1305), run entirely in Julia (one
# call per full nwarmup+nsamples Markov chain, not one Python<->Julia round
# trip per sample -- same design as kpm.jl's moment recursion and tdvp.jl's
# quench_tdvp/evolve_and_measure_tdvp). A value-level port of
# pyitensor/metts.py's algorithm (see that module's own docstring for the
# full derivation of why this Markov chain's stationary distribution
# already carries the correct Boltzmann weight, so a plain sample average
# converges to the thermal average with no importance reweighting) --
# mpscpp3/chain_session.h's Chain::metts_vev is the same port onto real
# ITensor v3 via its own diagHermitian()/setElt() primitives; this file
# reaches the same result by extracting plain Julia arrays at each site
# (LinearAlgebra.eigen on a Hermitian matrix, explicit array bookkeeping)
# rather than through ITensor-level tensor primitives, since that is the
# safest direct translation of the already-validated pyitensor reference
# rather than a fresh ITensor-native derivation.
#
# Reuses tdvp.jl's tdvp_step() unchanged for the imaginary-time evolution
# step: that function's own -im*dt convention already generalizes to a
# purely real dt (its usual real-time case) or -- what is wanted here -- a
# purely imaginary dt, since -im*(-im*dtau) = -dtau gives genuine decay
# rather than rotation (same reasoning as tdz.jl's
# advance_complex_time_step, ../timedependent.py:89). No new evolution
# primitive is needed; METTS only adds the sampling/collapse machinery
# below.

using ITensors
using ITensorMPS
using Random
using LinearAlgebra


# The (dim,dim) matrix of single-site operator `opname` at site `s`, in
# the convention that plain matrix-vector multiplication reproduces
# op(opname,s) acting on a bare physical-index vector -- obtained by
# reading off the ITensor's own (primed-out, unprimed-in) index
# convention via Array(), rather than re-deriving sites.jl's operator
# tables algebraically here.
function metts_site_operator_matrix(s, opname)
	O = op(opname, s)
	return Array(O, s', s)
end


# (evals, U) for the named single-site Hermitian operator at site s: evals
# ascending, U's columns the corresponding eigenvectors expressed in the
# site's native (computational) basis. A name that is not Hermitian (S+,
# C, ...) raises, since eigen(Hermitian(M)) reads only the upper triangle
# of M and would collapse onto the eigenbasis of another operator.
function metts_eigenbasis(s, opname)
	M = metts_site_operator_matrix(s, opname)
	if norm(M - M') > 1e-12 * norm(M)
		error("METTS collapse basis operator $opname is not Hermitian, " *
		      "the collapse needs a Hermitian one")
	end
	F = eigen(Hermitian(M))
	return F.values, F.vectors
end


# {(opname,i) => (evals,U)} for every (opname,site) pair a run will ever
# need, computed once up front -- mirrors pyitensor/metts.py's
# _build_eigcache()/mpscpp3's metts_build_eigcache(): a given (opname,i)'s
# eigenbasis never changes across the whole sampling run, so this avoids
# tens of thousands of redundant eigendecompositions across
# nwarmup+nsamples iterations.
function metts_build_eigcache(sites, basis_ops)
	cache = Dict{Tuple{String,Int},Tuple{Vector{Float64},Matrix{ComplexF64}}}()
	n = length(sites)
	for opname in basis_ops
		for i in 1:n
			key = (opname, i)
			if haskey(cache, key)
				continue
			end
			cache[key] = metts_eigenbasis(sites[i], opname)
		end
	end
	return cache
end


# A classical product state (CPS: bond dimension 1 throughout) from a
# per-site vector of amplitudes. Fresh dim-1 Link indices are built
# between neighboring sites so this looks, to tdvp_step/inner/orthogonalize!
# and every other downstream routine, like any other MPS -- mirrors
# pyitensor/metts.py's product_state() and mpscpp3's build_product_state().
function metts_product_state(sites, vectors)
	n = length(sites)
	if n == 1
		return MPS([ITensor(vectors[1], sites[1])])
	end
	links = [Index(1, "Link,l=$k") for k in 1:(n-1)]
	tensors = ITensor[]
	for i in 1:n
		s = sites[i]
		v = vectors[i]
		if i == 1
			T = ITensor(reshape(v, :, 1), s, links[1])
		elseif i == n
			T = ITensor(reshape(v, 1, :), links[n-1], s)
		else
			T = ITensor(reshape(v, 1, :, 1), links[i-1], s, links[i])
		end
		push!(tensors, T)
	end
	return MPS(tensors)
end


# A random CPS: at each site, uniformly picks one eigenstate of the named
# single-site Hermitian operator. Valid seed for the METTS Markov chain
# regardless of choice -- the chain's stationary distribution doesn't
# depend on the starting CPS (paper, Sec. 2), only how many warmup steps
# are needed to reach it.
function metts_random_cps(sites, opname, eigcache, rng)
	n = length(sites)
	vectors = Vector{Vector{ComplexF64}}(undef, n)
	for i in 1:n
		_, U = eigcache[(opname, i)]
		d = size(U, 2)
		k = rand(rng, 1:d)
		vectors[i] = U[:, k]
	end
	return metts_product_state(sites, vectors)
end


# Inverse-CDF sample from a discrete distribution p (already normalized to
# sum to 1) -- the Julia-stdlib-only equivalent of numpy's
# rng.choice(d,p=p) / std::discrete_distribution, avoiding a Distributions.jl
# dependency (not declared in ../juliapkg.json) for this one use. Falls
# back to the last outcome on roundoff (u landing fractionally above the
# cumulative sum's final value of ~1), same convention as re-normalizing p
# in the callers below.
function metts_sample_categorical(rng, p)
	u = rand(rng)
	c = 0.0
	for k in 1:length(p)
		c += p[k]
		if u <= c
			return k
		end
	end
	return length(p)
end


# Sequential ("perfect sampling") collapse of MPS wf onto a new CPS built
# from eigenstates of the single-site Hermitian operator opname -- direct
# port of pyitensor/metts.py's collapse_to_cps() (see its own docstring
# for the full derivation), the paper's "quantum measurement" collapse
# step (Sec. 2.2) generalized to the whole chain via one left-to-right
# sweep.
#
# orthogonalize(wf,1) first makes every site i>1 right-orthonormal;
# contracting the running "collapsed-so-far" amplitude L into site i's
# tensor and rotating into the eigenbasis (U' * mat) then gives exactly
# the marginal probability of outcome k at site i conditioned on the
# outcomes already sampled to its left -- no explicit partial trace
# needed, right-orthonormality already performs it.
function metts_collapse_to_cps(wf, sites, opname, eigcache, rng)
	n = length(sites)
	psi = orthogonalize(wf, 1)
	vectors = Vector{Vector{ComplexF64}}(undef, n)
	L = nothing  # running collapsed-prefix amplitude (ITensor over the current left link), or nothing at site 1
	for i in 1:n
		evals, U = eigcache[(opname, i)]
		s = sites[i]
		d = length(evals)
		T = psi[i]
		if L !== nothing
			T = L * T
		end
		right_link = i < n ? commonind(psi[i], psi[i+1]) : nothing
		if right_link !== nothing
			mat = Array(T, s, right_link)
		else
			mat = reshape(Array(T, s), d, 1)
		end
		rot = U' * mat  # amplitude of each eigenbasis outcome, per remaining right-link value
		probs_raw = vec(sum(abs2.(rot), dims=2))
		total = sum(probs_raw)
		p = probs_raw ./ total
		p = p ./ sum(p)  # re-normalize away roundoff
		k = metts_sample_categorical(rng, p)
		vectors[i] = U[:, k]
		if right_link !== nothing
			Lvec = rot[k, :] ./ sqrt(probs_raw[k])
			L = ITensor(Lvec, right_link)
		end
	end
	return metts_product_state(sites, vectors)
end


# The expansion of a sample before each of its first METTS_GSE_STEPS steps
# (tdvp.jl's start_expand): a term of H that reaches beyond two neighbours
# acts on a product state as a mean field and never opens the bonds it
# crosses. gse_order comes from vevtk/mettsvev.py's expansion_order, 0 for
# an H of one-site and neighbour terms. The two constants are GSE_STEPS
# and GSE_CUTOFF of pyitensor/metts.py.
const METTS_GSE_STEPS = 2
const METTS_GSE_CUTOFF = 1e-8

function metts_expand(psi, H, k, gse_order, maxdim)
	(k <= METTS_GSE_STEPS && gse_order > 1) || return psi
	return start_expand(H, psi, gse_order, METTS_GSE_CUTOFF, maxdim)
end


# Evolve psi by e^{-dbeta_half*H}, via nsteps of imaginary-time TDVP
# (tdvp_step's own -im*dt convention with dt purely imaginary; see this
# file's header), renormalizing after every step since imaginary-time
# evolution isn't norm-preserving (unlike tdvp_step's usual real-time use).
#
# e^{-tau H} scales the state by e^{-tau E}, which the normalization
# drops, but the tolerance of KrylovKit is absolute, so with a large
# constant in H the step converges on the wrong scale or leaves the range
# of a double. Above |tau E| = 1 the step is taken under H - E, the rule
# of v3's Chain::metts_tdvp_step and of pyitensor/metts.py's _step_shift.
function metts_imaginary_time_evolve(psi, H, dbeta_half, nsteps, cutoff, maxdim;
		gse_order = 0)
	dt = -im * (dbeta_half / nsteps)
	for k in 1:nsteps
		psi = metts_expand(psi, H, k, gse_order, maxdim)
		energy = real(inner(psi', H, psi)) / real(inner(psi, psi))
		K = abs(dt) * abs(energy) > 1.0 ?
			minus_constant(H, energy, siteinds(psi)) : H
		psi = tdvp_step(K, psi, dt, cutoff, maxdim)
		psi = psi / sqrt(abs(inner(psi, psi)))
	end
	return psi
end


# The evolution of a sample to beta/2: TDVP steps when `implicit` is
# nothing, and otherwise the implicit steps of the logarithmic grid that
# imaginarytime.metts_plan built (implicit.jl's implicit_step, normalized
# after each step), as pyitensor/metts.py takes them. `implicit` is a
# NamedTuple with the fields of that plan: steps (one vector of betas per
# step), shift, shift_energy, nsweeps, tol, krylov, maxiter.
function metts_evolve(psi, H, beta_half, nsteps, cutoff, maxdim, implicit;
		gse_order = 0)
	implicit === nothing &&
		return metts_imaginary_time_evolve(psi, H, beta_half, nsteps, cutoff,
		                                   maxdim; gse_order = gse_order)
	for (k, betas) in enumerate(implicit.steps)
		psi = metts_expand(psi, H, k, gse_order, maxdim)
		psi = implicit_step(psi, H, betas, implicit.shift,
			implicit.shift_energy, maxdim, cutoff, implicit.nsweeps,
			implicit.tol, implicit.krylov, implicit.maxiter)
	end
	return psi
end


# The plan of metts_evolve from the separate arguments Python hands over,
# or nothing without steps
function metts_implicit_plan(steps, shift, shift_energy, nsweeps, tol, krylov,
		maxiter)
	steps === nothing && return nothing
	return (steps = [ComplexF64.(collect(b)) for b in steps],
		shift = Float64(shift), shift_energy = Bool(shift_energy),
		nsweeps = Int(nsweeps), tol = Float64(tol), krylov = Int(krylov),
		maxiter = Int(maxiter))
end


# Thermal <Op> for every op in opmpos, via METTS sampling -- the
# julia_live counterpart of pyitensor/metts.py's metts_thermal_average()/
# mpscpp3/chain_session.h's Chain::metts_vev(), see either for the
# algorithm's own derivation. Runs the whole nwarmup+nsamples Markov chain
# in this one call (see file header). opmpos: a Julia/Python-list of MPOs
# (any object usable as tdvp_step's H / inner()'s middle operand);
# basis_ops: a list of single-site operator name strings, cycled one per
# sample for ergodicity (paper, Sec. 3.3).
#
# Returns (means,stderrs): means[k] is the sample mean of opmpos[k],
# stderrs[k] its naive iid standard error over the nsamples retained
# samples -- likely optimistic since consecutive METTS samples are
# Markov-correlated (see pyitensor/metts.py's own docstring).
function metts_vev(H, sites, opmpos, T, nsamples, nwarmup, dbeta_half_step,
		basis_ops, seed, cutoff, maxdim; implicit = nothing, gse_order = 0)
	beta_half = 1.0 / (2.0 * T)
	nsteps = max(1, Int(ceil(beta_half / dbeta_half_step)))
	rng = MersenneTwister(seed)
	nbasis = length(basis_ops)
	eigcache = metts_build_eigcache(sites, basis_ops)
	cps = metts_random_cps(sites, basis_ops[1], eigcache, rng)

	nops = length(opmpos)
	samples = [ComplexF64[] for _ in 1:nops]
	total_iters = nwarmup + nsamples
	for it in 1:total_iters
		phi = metts_evolve(cps, H, beta_half, nsteps, cutoff, maxdim, implicit;
		                   gse_order = gse_order)
		if it > nwarmup
			for k in 1:nops
				push!(samples[k], inner(phi', opmpos[k], phi))
			end
		end
		basis = basis_ops[((it - 1) % nbasis) + 1]
		cps = metts_collapse_to_cps(phi, sites, basis, eigcache, rng)
	end

	means = ComplexF64[]
	stderrs = Float64[]
	for k in 1:nops
		vals = samples[k]
		m = sum(vals) / length(vals)
		push!(means, m)
		if length(vals) > 1
			var = sum(abs2.(vals .- m)) / (length(vals) - 1)
			push!(stderrs, sqrt(var / length(vals)))
		else
			push!(stderrs, 0.0)
		end
	end
	return means, stderrs
end


# Tr(B^dagger B)/Tr(1), divided site by site
function metts_operator_norm2(B, sites)
	E = ITensor(1.0)
	for i in 1:length(B)
		E = E * B[i] * dag(prime(B[i], "Link"))
		E = E / dim(sites[i])
	end
	return abs(E[])
end


# ||B phi||^2 with nothing truncated, read off the orthogonality centre:
# <x|x> of a sum that cancels floors at the rounding of its terms
function metts_applied_norm2(B, phi)
	x = apply_exact(B, phi)
	reset_ortho_lims!(x)
	orthogonalize!(x, 1)
	return norm(x[1])^2
end


# -- Dynamical METTS (real-time finite-T correlators), arXiv:2405.18484 --
#
# Wang, McClarty, Dankova, Honecker & Wietek, "Spectroscopy and complex-time
# correlations using minimally entangled typical thermal states" (2024),
# Sec. II / Algorithm 1 -- the julia_live counterpart of
# pyitensor/metts.py's metts_dynamical_correlator()/mpscpp3's
# Chain::metts_dynamical_correlator, generalizing metts_vev() just above
# from <A>_T to the two-time correlator C_AB(t)=<A(t)B>_T=
# <e^{iHt}Ae^{-iHt}B>_T, following the exact same Markov chain
# (metts_imaginary_time_evolve + metts_collapse_to_cps): for each retained
# sample |phi>, set |v(0)>=Bop|phi>, |w(0)>=|phi>, real-time-evolve both
# under H via tdvp_step (this time with a purely real dt -- the same
# -im*dt convention that gives decay for imaginary dt above gives genuine
# rotation here), and measure C(t)=<w(t)|Aop|v(t)>. A plain average over
# samples converges to C_AB(t), for the same reason metts_vev's plain
# average of <phi|Op|phi> converges to <Op>_T.
#
# Unlike mpscpp3's own port, no manual norm restoration is needed after
# each real-time tdvp_step on the deliberately non-unit-norm |v(t)>: this
# file's tdvp_step (tdvp.jl) already passes normalize=false to
# ITensorMPS's tdvp(), unlike ITensorTDVP's hardcoded "DoNormalize",true
# that the C++ port has to work around (see chain_session.h's own
# comment) -- so v's norm just falls out of the (truncated, but
# unitary-in-the-untruncated-limit) evolution itself, matching
# pyitensor's own tdvp_step (which never forces a renormalization
# either).
#
# A sample that B annihilates (S+ on the polarized state) contributes zero
# at every time and is not evolved, since the zero state has no Krylov
# vector. Zero means rounding against Tr(B^dagger B)/Tr(1), the mean of
# ||B x||^2 over the product states, so a small B is not mistaken for it
# (Chain::metts_dynamical_correlator in mpscpp3 has the same test).
#
# No Fourier transform/windowing here -- returns raw time-domain
# samples/statistics, same convention as metts_vev() above and
# timedependent.py's evolve_and_measure_tdvp.
function metts_dynamical_correlator(H, sites, Aop, Bop, T, nt, dt, nsamples,
		nwarmup, dbeta_half_step, basis_ops, seed, cutoff, maxdim,
		tdvp_cutoff, tdvp_maxdim; implicit = nothing, gse_order = 0)
	beta_half = 1.0 / (2.0 * T)
	nsteps = max(1, Int(ceil(beta_half / dbeta_half_step)))
	rng = MersenneTwister(seed)
	nbasis = length(basis_ops)
	eigcache = metts_build_eigcache(sites, basis_ops)
	cps = metts_random_cps(sites, basis_ops[1], eigcache, rng)

	bnorm2 = metts_operator_norm2(Bop, sites)

	samples = [ComplexF64[] for _ in 1:nt]
	total_iters = nwarmup + nsamples
	for it in 1:total_iters
		phi = metts_evolve(cps, H, beta_half, nsteps, cutoff, maxdim, implicit;
		                   gse_order = gse_order)
		if it > nwarmup && !(metts_applied_norm2(Bop, phi) > 1e-28 * bnorm2)
			for k in 1:nt
				push!(samples[k], 0.0)
			end
		elseif it > nwarmup
			v = apply_op(Bop, phi, tdvp_maxdim, tdvp_cutoff)
			# evolved at unit norm, since KrylovKit's tolerance is absolute
			# and a B in small units would end each local step early
			normv0 = sqrt(real(inner(v, v)))
			v = v / normv0
			w = phi
			for k in 1:nt
				push!(samples[k], normv0 * inner(w', Aop, v))
				if k < nt
					# two-site steps miss a term of H that skips a site
					v = metts_expand(v, H, k, gse_order, tdvp_maxdim)
					w = metts_expand(w, H, k, gse_order, tdvp_maxdim)
					v = tdvp_step(H, v, dt, tdvp_cutoff, tdvp_maxdim)
					w = tdvp_step(H, w, dt, tdvp_cutoff, tdvp_maxdim)
				end
			end
		end
		basis = basis_ops[((it - 1) % nbasis) + 1]
		cps = metts_collapse_to_cps(phi, sites, basis, eigcache, rng)
	end

	means = ComplexF64[]
	stderrs = Float64[]
	for k in 1:nt
		vals = samples[k]
		m = sum(vals) / length(vals)
		push!(means, m)
		if length(vals) > 1
			var = sum(abs2.(vals .- m)) / (length(vals) - 1)
			push!(stderrs, sqrt(var / length(vals)))
		else
			push!(stderrs, 0.0)
		end
	end
	return means, stderrs
end
