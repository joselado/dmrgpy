
# <a|M|b>, contracted exactly: no MPO-MPS product is formed and nothing
# is truncated. inner() conjugates its first argument. The primed bra is
# the form ITensorMPS asks for, with M carrying primes 0 (in) and 1 (out).
function aMb(a,M,b)
	return inner(a',M,b)
end


# The complex conjugate as a state: the elements conjugated and the arrows of
# the QN indices as they are, where dag flips them. inner(conj_mps(x),y) is
# then the bilinear sum_i x_i y_i, the product pyitensor's and mpscpp3's
# BiCGSTAB use.
function conj_mps(psi)
	return MPS([conj(psi[i]) for i in eachindex(psi)])
end

function applyoperator(sites,A,psi0,maxdim,cutoff; alg = "densitymatrix")
	iden_op = identity_mpo(sites) # identity operator
	psi1 = contract(A,psi0,maxdim=maxdim,cutoff=cutoff,alg = alg)
	psi1 = contract(iden_op,psi1,maxdim=maxdim,alg = alg) # this fixes a bug
	return psi1
end


function apply_op(A,psi0,maxdim,cutoff;alg="densitymatrix")
	# Deliberately apply() rather than this file's own applyoperator():
	# applyoperator() does contract(A,psi0) *plus* a second contraction
	# against an identity MPO ("this fixes a bug" -- a Site/Link-index
	# priming issue, see applyoperator()'s and tdvp.jl's apply_clean()'s
	# own notes), i.e. two truncated MPO-MPS contractions per call.
	# apply() is ITensorMPS's own higher-level MPO-application function
	# (the thing applyoperator()'s contract() is the lower-level
	# primitive for) and needs only one -- confirmed correctness-safe and
	# cheaper (measured directly on a 30-site Heisenberg chain, warm: the
	# KPM dynamical correlator went from ~34.5s to ~28.4s, ~18% faster).
	# Shared by kpm.jl's Chebyshev recursion (no orthogonality
	# requirement -- its output only ever feeds more apply_op()/inner()/
	# summps() calls) and tdvp.jl's apply_clean() (which additionally
	# orthogonalizes its result, since tdvp()/dmrg() require a
	# well-defined orthogonality center on their input) -- one primitive
	# instead of two independently-written near-duplicates.
	# On QN sites a result that is zero to rounding, such as (H-E) on an
	# eigenstate, has a density matrix without blocks, and "densitymatrix"
	# raises: apply_qn (sites_qn.jl) takes it.
	try
		return apply(A,psi0;maxdim=maxdim,cutoff=cutoff,alg=alg)
	catch e
		(hasqns(psi0[1]) && qn_block_error(e)) || rethrow()
		return apply_qn(A,psi0,maxdim,cutoff)
	end
end


# A x contracted exactly, with nothing truncated (bond dimension D_A D_x)
function apply_exact(A,x)
	return apply(A,x;alg="naive",truncate=false)
end


# a + b as one direct sum, with nothing truncated
function sum_direct(a,b)
	return add(a,b;alg="directsum")
end


# ||A x - b|| formed exactly, which is how mpsalgebra.check_bicgstab
# measures a BiCGSTAB answer: A x and the difference with nothing
# truncated, and the norm of the centre tensor after an orthogonalization,
# which truncates nothing either. The densitymatrix apply and sum have a
# floor set by ||A|| ||x||, far above the residual of a converged solve
# next to a level, where ||x|| >> ||b||, and <r|r> from inner() is a
# difference of numbers of order ||b||^2.
function mps_residual_norm(A,x,b)
	r = sum_direct(apply_exact(A,x),(-1.0)*b)
	orthogonalize!(r,1)
	return norm(r[1])
end


function summps(psi1,psi2,maxdim,cutoff)
	# psi1 + psi2 as the direct sum, compressed by SVD at maxdim and
	# cutoff, so the cutoff is relative to the norm of the sum, as in the
	# sum of v3 and of pyitensor. ITensorMPS's add(alg="densitymatrix")
	# builds its density matrix from the two terms and truncates relative
	# to their weight: a cancellation below the cutoff (s + (-a) for s =
	# a + 1e-7 b) came back orthogonal to the answer. With it the KPM
	# correlator of <Sz_c Sz_c> on a 24-site Heisenberg chain at maxm=64
	# was 1.1e-2 of the peak off a maxm=160 reference, against 2.1e-3 for
	# v3; with this sum it is 2.7e-3, at the same cost. bicg_sum
	# (bicgstab.jl) is the same sum, for the same reason.
	return truncate(add(psi1,psi2;alg="directsum");maxdim=maxdim,cutoff=cutoff)
end


function overlap(wf1,wf2)
	c = inner(wf1,wf2)
	return c
end



function random_state(sites)
	return random_mps(sites)
end


# The start of every julia_live DMRG-family solve that has no state of its
# own to sweep from (get_gs_dmrg's fresh branch, both generalized solvers,
# the NH-DMRG attempts, each excited state): a random MPS of link
# dimension `linkdims`, the counterpart of mpscpp3's
# default_mps() = randomMPS(sites_,m) and of pyitensor's _default_mps at
# its ramp's first maxdim. random_state above is left as it is, a product
# state, for the consumers that want a random vector rather than a solver
# start (chain.random_state(), the random-witness probes).
#
# They used to share it, and a bond-dimension-1 start is a trap for
# two-site DMRG on a Hamiltonian that couples two sites across a site
# carrying no term (decoupled sublattices; every Thermal_Spin_Chain's
# physical H on the doubled chain): the two-site update never holds a
# coupled pair, sees the far site only through a bond of dimension 1, and
# without noise returns a product state -- -0.5 against an exact -1.0 on
# the Heisenberg chain on the even sites of 6 (2026-09-25 hole hunt 25b,
# finding 7). The non-Hermitian solves take no noise (nhdmrg.jl's note),
# so the start is the only thing that rescues them.
function dmrg_start_state(sites, linkdims)
	return random_mps(sites; linkdims = linkdims)
end


function mpstimesscalar(a,wf1)
	return a*wf1
end


