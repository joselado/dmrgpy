
# Real-time TDVP evolution, run natively in Julia (ITensorMPS.jl already
# exports tdvp() -- no separate ITensorTDVP.jl dependency needed). One
# call per full nt-step trajectory (not one Python<->Julia round trip per
# step), same design as kpm.jl's moment recursion. Mirrors
# pyitensor/chain.py's evolve_and_measure_tdvp()/quench_tdvp() (which in
# turn mirror mpscpp3/chain_session.h's C++ TDVP): one real-time step is
# exp(-i*dt*H), i.e. tdvp's evolution parameter is -im*dt.

# The Krylov exponentiator of each local step. herm=nothing keeps
# ITensorMPS's own default (KrylovKit decides, Arnoldi for a ProjMPO), the
# behaviour of every positional caller; the Python side passes herm=true
# or false, decided once by chain.is_hermitian(h), so that a Hermitian H
# takes Lanczos and a non-Hermitian one stays on Arnoldi, with a tight
# tolerance either way.
function tdvp_updater_kwargs(herm)
	herm === nothing && return (;)
	return (; ishermitian = Bool(herm), tol = 1e-12, krylovdim = 30)
end

function tdvp_step(H,psi,dt,cutoff,maxdim;herm=nothing)
	# psi isn't always straight out of dmrg() or a previous tdvp_step()
	# call (e.g. evolution_ABA()/tdz.py's first step both start from an
	# operator applied via mpsjulialive/mpo.py's MPO.__mul__, which goes
	# through mpsalgebra.jl's applyoperator() -- confirmed directly to
	# leave a stale nonzero prime level on the result's Link indices).
	# tdvp()'s internal environment bookkeeping (ProjMPO) can't handle
	# that: it aborts deep inside KrylovKit's expintegrator ("... but the
	# indices are not permutations of each other", or a related
	# broadcast-shape failure in the same call chain). orthogonalize!()
	# alone does NOT clear the stale prime (confirmed directly), so the
	# Link indices need an explicit noprime() first; copy() so this never
	# mutates the caller's own MPS in place. Sanitizing on every step
	# rather than just the first is deliberate -- cheap next to the sweep
	# itself, and keeps every caller of tdvp_step correct by construction
	# instead of relying on each call site to remember to pre-clean.
	psi = noprime(copy(psi),"Link")
	orthogonalize!(psi,1)
	iszero(dt) && return psi # tdvp() counts its steps as t/time_step
	# No mindim override: an earlier version forced mindim=2 as a guessed
	# workaround for a DimensionMismatch that turned out to be the
	# stale-prime issue above, not a degenerate dim-1 bond -- confirmed
	# never actually necessary once that real cause was fixed. Neither
	# mpscpp3/chain_session.h's own tdvp_step (no MinDim set, so ITensor's
	# own default of 1) nor pyitensor/tdvp.py's svd calls (mindim=1
	# default) force a floor either; matching them keeps this backend
	# numerically comparable to both on small/near-product-state chains,
	# where forcing mindim=2 would otherwise pad in a spurious near-zero
	# singular value at a bond whose true Schmidt rank is 1.
	return tdvp(H,-im*dt,psi;time_step=-im*dt,cutoff=cutoff,maxdim=maxdim,
	            normalize=false,outputlevel=0,
	            updater_kwargs=tdvp_updater_kwargs(herm))
end

# ---------------------------------------------------------------------
# The start of a two-site or CBE loop. An update sees a term of H only
# through the sites it updates, so when every term that changes an
# occupation skips a site (the hoppings of the interleaved spinful chain)
# no step opens a bond of dimension 1 and that occupation stays frozen.
# The first steps are then preceded by a global subspace expansion
# (arXiv:2005.06104), which leaves the state unchanged. The Python side
# decides from the terms of H (timedependent._skips_a_site) and passes
# gse_steps, gse_order and gse_cutoff; the bonds are looked at here.

# How many expansions the check of start_expand refused, read and reset by
# take_refused_expansions(), as v3's take_gse_rejections().
const REFUSED_EXPANSIONS = Ref(0)

function take_refused_expansions()
	n = REFUSED_EXPANSIONS[]
	REFUSED_EXPANSIONS[] = 0
	return n
end


# H - e as the exact direct sum, one or two more states per bond.
function minus_constant(H,e,sites)
	return add(H,(-e)*identity_mpo(sites);alg="directsum")
end


# Whether some bond of psi is below its full dimension, min(maxdim, the
# product of the local dimensions on either side):
# timedependent.bonds_below_full.
function some_bond_below_full(psi,maxdim)
	n = length(psi)
	ds = [dim(siteind(psi,i)) for i in 1:n]
	full(side) = foldl((p,d) -> min(p*d,maxdim),side;init=1)
	for b in 1:(n-1)
		l = commonind(psi[b],psi[b+1])
		k = l === nothing ? 1 : dim(l)
		k < min(full(ds[1:b]),full(ds[(b+1):n])) && return true
	end
	return false
end


# How many leading steps of a loop from psi are preceded by an expansion.
function start_expansion_steps(psi,maxdim,gse_steps,gse_order)
	(gse_steps >= 1 && gse_order > 1) || return 0
	return some_bond_below_full(psi,maxdim) ? Int(gse_steps) : 0
end


# Which steps of a loop from psi are preceded by an expansion: the rule of
# timedependent.StartExpansion. The first gse_steps ones, when some bond of
# the start is below full, and later ones, looked at every gse_every steps,
# while a bond of gse_bonds (b between the sites b and b+1, those that a
# skipping term crosses) is closed, with fewer than gse_open states where it
# can hold more, and, for a start with a closed bond, up to the step
# gse_early while a bond is below full. An expansion reaches two applications
# of H, so with the first ones alone the evolution stops there.
mutable struct StartRule
	last::Int        # the leading steps with an expansion
	bonds::Vector{Int}
	open::Int
	every::Int
	early::Int
	maxdim::Int
	low::Bool        # whether the start has a closed bond
	next::Int        # the step of the next look, 0 for none
end

function start_rule(psi,maxdim;gse_steps=0,gse_order=0,gse_bonds=Int[],
		gse_open=0,gse_every=1,gse_early=0)
	n = start_expansion_steps(psi,maxdim,gse_steps,gse_order)
	rule = StartRule(n,collect(Int,gse_bonds),min(gse_open,maxdim),gse_every,
	                 gse_early,maxdim,false,n > 0 ? 1 : 0)
	rule.low = n > 0 && start_closed(rule,psi)
	return rule
end

function start_closed(rule::StartRule,psi)
	isempty(rule.bonds) && return false
	ds = [dim(siteind(psi,i)) for i in 1:length(psi)]
	full(side) = foldl((p,d) -> min(p*d,rule.open),side;init=1)
	return any(rule.bonds) do b
		l = commonind(psi[b],psi[b+1])
		k = l === nothing ? 1 : dim(l)
		k < min(full(ds[1:b]),full(ds[(b+1):end]))
	end
end

# Whether the step it = 1, 2, ... takes an expansion
function start_due!(rule::StartRule,it,psi)
	(rule.next == 0 || it < rule.next) && return false
	if it <= rule.last
		rule.next = it + 1
		return true
	end
	due = start_closed(rule,psi) || (rule.low && it <= rule.early &&
		some_bond_below_full(psi,rule.maxdim))
	rule.next = due ? it + rule.every : 0
	return due
end


# psi, the same state, with the directions of the MPS in refs added to its
# right bases. The sweep is that of ITensorMPS's expand(psi, refs;
# alg="orthogonalize") with a cap inside: a bond keeps the states psi has
# there and takes at most maxdim minus them new ones. Do NOT cut the bonds
# by a truncate! afterwards instead: the new directions carry zero weight
# in psi, so an SVD replaces them by arbitrary vectors, on every bond as
# soon as one is above maxdim. A bond gets new directions when their
# weight in refs is above projection_cutoff.
function expand_capped(psi,refs,cutoff,projection_cutoff,maxdim)
	n = length(psi)
	psi = orthogonalize(psi,n)
	refs = [orthogonalize(r,n) for r in refs]
	for j in n:-1:2
		ltags = "Link,l=$(j-1)"
		_,lam,basis = svd(psi[j],linkinds(psi,j-1);righttags=ltags)
		rinds = uniqueinds(basis,lam)
		ipsi = only(commoninds(basis,lam))
		# the projector out of the basis of psi
		iden = prod(rinds) do r
			return denseblocks(ITensors.delta(ITensors.scalartype(psi),r',dag(r)))
		end
		proj = iden - prime(basis,rinds)*dag(basis)
		rho = sum(r -> prime(r[j],rinds)*dag(r[j]),refs)
		rho = rho/tr(rho)
		rho = apply(apply(proj,rho),proj)
		new = basis
		room = maxdim - dim(ipsi)
		if room > 0 && norm(rho) > projection_cutoff
			D,extra = eigen(rho;cutoff=cutoff,maxdim=room,ishermitian=true,
			                righttags="bref,Link")
			iextra = only(commoninds(extra,D))
			new,_ = directsum(basis => ipsi,extra => iextra;tags=ltags)
		end
		psi[j-1] = psi[j-1]*(psi[j]*dag(new))
		psi[j] = new
		for r in refs
			r[j-1] = r[j-1]*(r[j]*dag(new))
			r[j] = new
		end
	end
	return psi
end


# One global subspace expansion of psi before a step under H, the
# counterpart of pyitensor/gse.py's global_subspace_expand: the order-1
# Krylov vectors of H minus the energy of psi, which span the same space
# as those of H and keep the new directions above the cutoff when H holds
# a large constant. Each is applied at maxdim, not at maxlinkdim(psi)+1 as
# in gse_expand below. An expansion that changed the state is refused and
# counted, and psi comes back as it was. The projection cutoff of 1e-8
# keeps the rounding of the Krylov vectors out of the new directions.
function start_expand(H,psi,order,cutoff,maxdim)
	psi = noprime(copy(psi),"Link")
	orthogonalize!(psi,1)
	nrm2 = real(inner(psi,psi))
	(order > 1 && nrm2 > 0) || return psi
	energy = real(inner(psi',H,psi))/nrm2
	K = minus_constant(H,energy,siteinds(psi))
	refs = MPS[]
	cur = psi/sqrt(nrm2)
	for _ in 1:(order-1)
		cur = apply(K,cur;maxdim=maxdim,cutoff=cutoff,alg="densitymatrix")
		nrm = norm(cur)
		# an eigenstate has no new direction, only rounding
		nrm > 1e-12*abs(energy) || break
		cur = cur/nrm
		push!(refs,cur)
	end
	isempty(refs) && return psi
	out = expand_capped(psi,refs,cutoff,1e-8,maxdim)
	fidelity = abs(inner(psi,out))/sqrt(nrm2*real(inner(out,out)))
	if !(1.0-fidelity <= 1e-12)
		REFUSED_EXPANSIONS[] += 1
		return psi
	end
	return out
end


function evolve_and_measure_tdvp(Hmpo,Aop,wf,nt,dt,cutoff,maxdim;herm=nothing,
		gse_order=0,gse_cutoff=1e-8,start...)
	# tdvp_step()'s internal normalize=false is deliberate and must stay
	# false at that shared level: advance_complex_time_step() (tdz.jl's
	# TDZ caller, see tdvp_step's own docstring) reuses tdvp_step for
	# complex-time evolution, where the norm is *meant* to decay -- that
	# decay is the whole damping mechanism TDZ's method relies on
	# (arXiv:2311.10909), not a numerical artifact to correct away.
	# Renormalizing there would silently break TDZ's physics. For plain
	# real-time evolution (this function), norm drift from per-step MPS
	# truncation *is* purely numerical, so renormalize explicitly here
	# instead -- same pattern quench_tdvp already uses below.
	#
	# Renormalize back to `wf`'s OWN norm every step, not to 1: callers
	# like evolution_ABA() pass an already off-normalized wf (e.g.
	# A*ground_state for a non-unitary A), and the returned correlator
	# <psi(t)|Aop|psi(t)> is meant to carry that physical scale throughout
	# the trajectory -- forcing unit norm here silently rescaled every
	# result by 1/||wf||^2 (confirmed: this previously broke evolution_ABA
	# on this backend, and diverged from quench_tdvp's own norm0-target
	# pattern just below, and from the pure-Python reference's unnormalized
	# behavior for this same function).
	norm0 = sqrt(abs(inner(wf,wf)))
	psi = wf
	rule = start_rule(psi,maxdim;gse_order=gse_order,start...)
	correlator = ComplexF64[]
	for it=1:nt
		# Measure before evolving, so correlator[k] is C((k-1)*dt) and
		# lines up with timedependent.py's ts=[0,dt,...,(nt-1)*dt] grid --
		# see evolution_dmrg_DC()'s own comment there. Kept in lockstep with
		# the C++/pyitensor/ED copies of this loop.
		push!(correlator,inner(psi',Aop,psi))
		if start_due!(rule,it,psi)
			psi = start_expand(Hmpo,psi,gse_order,gse_cutoff,maxdim)
		end
		psi = tdvp_step(Hmpo,psi,dt,cutoff,maxdim;herm=herm)
		# norm(), not inner(psi,psi): tdvp_step's own orthogonalize!(psi,1)
		# leaves psi with a well-defined orthogonality center, so norm()
		# short-circuits to a cheap single-tensor norm (O(D^2)) instead of
		# a full O(N*D^3) chain contraction -- confirmed via ITensorMPS's
		# own norm(::AbstractMPS) source and a live benchmark (~4ms vs
		# ~1.18s on a N=40,D=60 state).
		psi = psi*(norm0/norm(psi))
	end
	return correlator,psi
end

function apply_clean(A,psi0,maxdim,cutoff;alg="densitymatrix")
	# Deliberately NOT mpsalgebra.jl's applyoperator(), and deliberately
	# apply_op()/apply() rather than contract(): confirmed directly
	# (linkinds(...) checked explicitly) that contract(A,psi0) -- what
	# applyoperator() and its "iden_op fixes a bug" follow-up both build
	# on -- leaves a stale nonzero prime level on the result's Link
	# indices, which tdvp()'s internal environment bookkeeping (ProjMPO)
	# can't handle: it aborts deep inside KrylovKit's expintegrator with
	# "... but the indices are not permutations of each other" on the
	# affected Link index. apply_op() (mpsalgebra.jl, shared with kpm.jl's
	# Chebyshev recursion) wraps ITensorMPS's own higher-level
	# MPO-application function apply() (contract() is the lower-level
	# primitive it and applyoperator() are both built on) and does not
	# have this problem. orthogonalize!() gives the result a well-defined
	# orthogonality center, which tdvp() (like dmrg()) requires of its
	# input MPS -- the one thing apply_op() itself doesn't do, since its
	# other caller (KPM) doesn't need it.
	psi1 = apply_op(A,psi0,maxdim,cutoff;alg=alg)
	orthogonalize!(psi1,1)
	return psi1
end

function quench_tdvp(Hshiftmpo,A1mpo,A2mpo,wf0,nt,dt,cutoff,maxdim;herm=nothing,
		gse_order=0,gse_cutoff=1e-8,start...)
	psi1 = apply_clean(A1mpo,wf0,maxdim,cutoff)
	psi2 = apply_clean(A2mpo,wf0,maxdim,cutoff)
	norm0 = sqrt(abs(inner(psi1,psi1)))
	rule = start_rule(psi1,maxdim;gse_order=gse_order,start...)
	correlator = ComplexF64[]
	for it=1:nt
		# Measure before evolving, so correlator[k] is C((k-1)*dt) and
		# lines up with timedependent.py's ts=[0,dt,...,(nt-1)*dt] grid --
		# see evolution_dmrg_DC()'s own comment there. Kept in lockstep with
		# the C++/pyitensor/ED copies of this loop.
		push!(correlator,inner(psi2,psi1))
		if start_due!(rule,it,psi1)
			psi1 = start_expand(Hshiftmpo,psi1,gse_order,gse_cutoff,maxdim)
		end
		psi1 = tdvp_step(Hshiftmpo,psi1,dt,cutoff,maxdim;herm=herm)
		# norm(), not inner(psi1,psi1) -- see evolve_and_measure_tdvp's
		# comment above: tdvp_step's own orthogonalize!(psi,1) guarantees
		# this short-circuits to the cheap O(D^2) path.
		psi1 = psi1*(norm0/norm(psi1))
	end
	return correlator,psi1
end

# ---------------------------------------------------------------------
# One-site TDVP with Krylov global subspace expansion
# (tevol_method="TDVP_GSE", arXiv:2005.06104), the julia_live counterpart
# of mpscpp3/TDVP/basisextension.h's addBasis() + one-site tdvp and of
# pyitensor/gse.py's from-scratch port of the same scheme.
#
# Nothing here is a port: ITensorMPS.jl already ships the algorithm as
# `expand(psi, H; alg="global_krylov")` (its own docstring cites the same
# Yang-White paper), and its `tdvp` takes `nsite=1` directly. So this is
# only the wiring -- the same "one expansion per step for the first
# gse_sweeps steps, then plain one-site TDVP" structure the other two
# backends use (see pyitensor/chain.py's quench_tdvp_gse), with the same
# measurement/renormalization bookkeeping as quench_tdvp/
# evolve_and_measure_tdvp above.
#
# One genuine difference from the other backends, deliberately not
# papered over: they hard-cap the *enlarged* bond dimension at maxm
# (`bond_maxdim=self.maxm` / `"MaxDim",maxm_`), whereas ITensorMPS's
# `expand` has no such argument -- what bounds it there is the bond
# dimension of the Krylov vectors themselves, through `apply_kwargs`.
# Capping those at maxm (below) is the closest equivalent, and is what
# keeps a long gse_sweeps run from growing the state without bound; a
# `truncate!` after the fact would be wrong, since the whole point of the
# expansion is that the newly added directions carry exactly zero weight
# in the current state and would therefore be the first thing any
# truncation discarded.

function gse_expand(H, psi, krylov_order, gse_cutoff, maxdim)
	# Same input sanitization as tdvp_step (see its own comment): psi may
	# arrive with a stale Link prime from an MPO application, which the
	# environment bookkeeping inside expand()/apply() can't handle either.
	psi = noprime(copy(psi), "Link")
	orthogonalize!(psi, 1)
	# krylov_order is the dimension of the Krylov space {psi, H psi, ...,
	# H^(order-1) psi}, as in pyitensor/gse.py and v3's addBasis, so
	# order-1 vectors are added; expand's krylovdim counts the added
	# vectors H psi ... H^krylovdim psi. Until 2026-11-15 it was handed the
	# order itself, one vector more than the other backends at the same
	# setting.
	krylov_order <= 1 && return psi
	return expand(psi, H; alg = "global_krylov", krylovdim = krylov_order - 1,
		cutoff = gse_cutoff,
		apply_kwargs = (; maxdim = min(maxlinkdim(psi) + 1, maxdim)))
end


function tdvp_step_onesite(H, psi, dt, cutoff, maxdim; herm = nothing)
	psi = noprime(copy(psi), "Link")
	orthogonalize!(psi, 1)
	iszero(dt) && return psi
	# nsite=1: one-site TDVP conserves the bond dimension exactly, which
	# is precisely why it needs the expansion above to grow at all.
	return tdvp(H, -im * dt, psi; time_step = -im * dt, cutoff = cutoff,
		maxdim = maxdim, normalize = false, outputlevel = 0, nsite = 1,
		updater_kwargs = tdvp_updater_kwargs(herm))
end


function evolve_and_measure_tdvp_gse(Hmpo, Aop, wf, nt, dt, cutoff, maxdim,
		gse_sweeps, krylov_order, gse_cutoff; herm = nothing)
	# Renormalized to wf's own norm after every step, as
	# evolve_and_measure_tdvp above and every other backend's loop: one-site
	# TDVP does no truncation, but a non-Hermitian H changes the norm, and
	# the measured <psi|Aop|psi> is meant on the normalized trajectory.
	norm0 = sqrt(abs(inner(wf, wf)))
	psi = wf
	correlator = ComplexF64[]
	for it = 1:nt
		# Measure before evolving, so correlator[k] is C((k-1)*dt) and
		# lines up with timedependent.py's ts=[0,dt,...,(nt-1)*dt] grid --
		# see evolution_dmrg_DC()'s own comment there. Kept in lockstep with
		# the C++/pyitensor/ED copies of this loop.
		push!(correlator, inner(psi', Aop, psi))
		if it <= gse_sweeps
			psi = gse_expand(Hmpo, psi, krylov_order, gse_cutoff, maxdim)
		end
		psi = tdvp_step_onesite(Hmpo, psi, dt, cutoff, maxdim; herm = herm)
		psi = psi * (norm0 / norm(psi))
	end
	return correlator, psi
end


function quench_tdvp_gse(Hshiftmpo, A1mpo, A2mpo, wf0, nt, dt, cutoff, maxdim,
		gse_sweeps, krylov_order, gse_cutoff; herm = nothing)
	psi1 = apply_clean(A1mpo, wf0, maxdim, cutoff)
	psi2 = apply_clean(A2mpo, wf0, maxdim, cutoff)
	norm0 = sqrt(abs(inner(psi1, psi1)))
	correlator = ComplexF64[]
	for it = 1:nt
		# Measure before evolving, so correlator[k] is C((k-1)*dt) and
		# lines up with timedependent.py's ts=[0,dt,...,(nt-1)*dt] grid --
		# see evolution_dmrg_DC()'s own comment there. Kept in lockstep with
		# the C++/pyitensor/ED copies of this loop.
		push!(correlator, inner(psi2, psi1))
		if it <= gse_sweeps
			psi1 = gse_expand(Hshiftmpo, psi1, krylov_order, gse_cutoff, maxdim)
		end
		psi1 = tdvp_step_onesite(Hshiftmpo, psi1, dt, cutoff, maxdim; herm = herm)
		# quench_tdvp_gse *does* renormalize, matching pyitensor's own
		# (its psi1 carries A1's physical scale through the trajectory,
		# see quench_tdvp above).
		psi1 = psi1 * (norm0 / norm(psi1))
	end
	return correlator, psi1
end
