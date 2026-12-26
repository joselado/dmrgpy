# The correction vector by a direct solve of the resolvent: y solving
# (z - H) y = b by two-site sweeps, and G = <a|y>. A port of
# pyitensor/resolvent.py, whose docstring has the scheme and what the two
# certificates mean; the loop over the frequencies is the one of
# Chain.resolvent_correlator. The local problem is implicit.jl's, solved by
# GMRES, also for a Hermitian H, where "python" and v3 take Lanczos. The
# tensors may carry QN indices: b has one charge, and y keeps it.

const RESOLVENT_SWEEP_FRACTION = 0.1
const RESOLVENT_DISCARDED_FACTOR = 100.0
const RESOLVENT_WIDEN_AFTER = 3


function resolvent_certified(rec, tol)
	(isempty(rec.discarded) || rec.change < 0) && return false
	return RESOLVENT_DISCARDED_FACTOR * rec.discarded[end] <= tol &&
		rec.change <= RESOLVENT_SWEEP_FRACTION * tol
end


# X|psi> with nothing truncated
exact_apply(X, psi) = apply(X, implicit_clean(psi); alg = "naive",
	truncate = false)


# One solve at z, from y0 or from b (y0 = nothing). K is the operator of the
# expansions, nothing when no term of H skips a site. change = -1 stands for
# "none yet".
function resolvent_solve(H, K, b, a, z, y0, maxdim, cutoff, nsweeps, tol,
		imag_only, gse_order, gse_cutoff, local_tol, krylov, maxiter)
	t0 = time()
	bnorm, anorm = norm(b), norm(a)
	G_sweeps, discarded = ComplexF64[], Float64[]
	change = -1.0
	if bnorm == 0.0 || anorm == 0.0
		return b, (; G = 0.0im, G_sweeps, change, discarded, bnorm, anorm,
			seconds = time() - t0)
	end
	small = 1e-10 * anorm * bnorm / max(abs(imag(z)), 1e-300)
	n = length(b)
	y = y0 === nothing ? sim(linkinds, b) : copy(y0)
	orthogonalize!(y, n)
	truncate!(y; maxdim = maxdim, cutoff = cutoff)
	orthogonalize!(y, 1)
	if K !== nothing && y0 === nothing && some_bond_below_full(y, maxdim)
		y = start_expand(K, y, gse_order, gse_cutoff, maxdim)
		orthogonalize!(y, 1)
	end
	G, prev = 0.0im, nothing
	for k in 1:nsweeps
		if K !== nothing && k > RESOLVENT_WIDEN_AFTER && maxlinkdim(y) < maxdim
			y = start_expand(K, y, gse_order, gse_cutoff, maxdim)
			orthogonalize!(y, 1)
		end
		lost = Ref(0.0)
		implicit_sweep!(y, b, H, z, -1.0, 1.0, 0.0, maxdim, cutoff,
			local_tol, krylov, maxiter; discarded = lost)
		G = ComplexF64(inner(a, y))
		push!(G_sweeps, G)
		push!(discarded, lost[])
		q = imag_only ? ComplexF64(imag(G)) : G
		if prev !== nothing
			change = abs(q - prev) / max(abs(q), small)
			change <= RESOLVENT_SWEEP_FRACTION * tol && break
		end
		prev = q
	end
	return y, (; G, G_sweeps, change, discarded, bnorm, anorm,
		seconds = time() - t0)
end


# The records at every z of zs. A solve starts from the solution at the z
# before it when that one is a neighbour and certified, and is done again
# from b when it then misses its certificate.
function resolvent_correlator(H, K, b, a, zs, maxdim, cutoff, nsweeps, tol,
		imag_only, gse_order, gse_cutoff, local_tol, krylov, maxiter)
	b = implicit_clean(b)
	a = a === nothing ? b : implicit_clean(a)
	out = []
	y, zp, passed = nothing, nothing, false
	for z in ComplexF64.(zs)
		solve(y0) = resolvent_solve(H, K, b, a, z, y0, maxdim, cutoff,
			nsweeps, tol, imag_only, gse_order, gse_cutoff, local_tol,
			krylov, maxiter)
		warm = passed && sign(imag(z)) == sign(imag(zp)) &&
			abs(z - zp) <= abs(imag(z))
		y, rec = solve(warm ? y : nothing)
		if warm && !resolvent_certified(rec, tol)
			spent = rec.seconds
			y, rec = solve(nothing)
			rec = merge(rec, (; seconds = rec.seconds + spent))
		end
		passed, zp = resolvent_certified(rec, tol), z
		push!(out, rec)
	end
	return out
end
