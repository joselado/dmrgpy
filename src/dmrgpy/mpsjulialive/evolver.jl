# Implicit imaginary-time steps of one MPS under one MPO, one two-site
# half-sweep per step, with the environments carried from step to step: the
# Julia twin of pyitensor/implicitevol.py, whose docstring has the scheme.
# nhlevels.py runs the levels of a non-Hermitian H on it, so H need not be
# Hermitian and the shift is a complex number.
#
# The step from psi to x is (1 + beta(H-s))^-1 (1 - beta(H-s)) psi, or the
# resolvent (1 + beta(H-s))^-1 psi. Ahead of the sweep the sites of x are
# those of psi, so <x|H|psi> there is the <psi|H|psi> that the step before
# left behind it, and <x|psi> is the identity. Bras are primed on every
# index, so x and psi can share their links ahead of the sweep, and the split
# gives x a fresh link behind it. Tensors with QN indices go through as they
# are: a sector is kept by the flux of every tensor.
#
# Uses implicit.jl's implicit_clean and implicit_local_solve.


# The state psi with its orthogonality centre on site 1, normalized and
# complex, and the environments <psi|H|psi> of the sites i..n in env[i]
function evolver_start(psi, H)
	x = implicit_clean(psi)
	n = length(x)
	n >= 2 || error("implicit_evolve needs at least 2 sites")
	orthogonalize!(x, n)
	orthogonalize!(x, 1)
	nrm = norm(x[1])
	nrm > 0.0 || error("implicit_evolve: the state is zero")
	x[1] = x[1] / nrm
	T = [complex(x[i]) for i in 1:n]
	env = Vector{ITensor}(undef, n)
	E = ITensor(1.0)
	for i in n:-1:3
		E = E * T[i] * H[i] * dag(prime(T[i]))
		env[i] = E
	end
	return T, env
end


# One step in place on the tensors T, whose centre is on the first site of
# `order` (1:n or n:-1:1) and moves to the last one. env[i] is the
# environment of the sites from i to the end of `order`. Returns those of the
# way back. shift = nothing takes <psi|H|psi> and the Cayley step, a number
# the resolvent.
function evolver_step!(T, H, env, order, beta, shift, maxdim, cutoff, tol,
		krylov, maxiter)
	n = length(T)
	old = copy(T)
	one_ = ITensor(1.0)
	ahead(k) = k + 2 <= n ? env[order[k + 2]] : one_
	L, LM, LO = one_, one_, one_
	back = Vector{ITensor}(undef, n)
	a0, c0, b0, d0 = 0.0im, 0.0im, 0.0im, 0.0im
	for k in 1:(n - 1)
		i, j = order[k], order[k + 1]
		R = ahead(k)
		heff(v) = noprime(L * v * H[i] * H[j] * R)
		theta = T[i] * T[j]
		if k == 1
			hth = heff(theta)
			if shift === nothing
				s = scalar(dag(theta) * hth) / scalar(dag(theta) * theta)
				a0, c0, b0, d0 = 1.0 - beta * s, complex(beta), 1.0 + beta * s,
					-complex(beta)
			else
				a0, c0, b0, d0 = 1.0 - beta * shift, complex(beta), 1.0 + 0.0im,
					0.0im
			end
			rhs = b0 * theta + d0 * hth
			if d0 == 0
				# the solution has not the norm of psi: the multiple of psi
				# that solves best is the start
				ax = a0 * theta + c0 * hth
				theta = (scalar(dag(ax) * rhs) / scalar(dag(ax) * ax)) * theta
			end
		else
			two = old[i] * old[j]
			rhs = b0 * noprime(LO * two)
			if d0 != 0
				rhs = rhs + d0 * noprime(LM * two * H[i] * H[j] * R)
			end
		end
		theta = implicit_local_solve(heff, rhs, theta, a0, c0, tol, krylov,
			maxiter)
		U, S, V = svd(theta, uniqueinds(T[i], T[j]); maxdim = maxdim, cutoff = cutoff,
			lefttags = tags(commonind(old[i], old[j])))
		T[i], T[j] = U, S * V
		bra = dag(prime(U))
		L = L * U * H[i] * bra
		back[i] = L
		if d0 != 0
			LM = LM * old[i] * H[i] * bra
		end
		LO = LO * old[i] * noprime(bra, "Site")
	end
	last_ = order[n]
	nrm = norm(T[last_])
	nrm > 0.0 || error("implicit_evolve: the state vanished")
	T[last_] = T[last_] / nrm
	return back
end

# The normalized states after the last `keep` of the steps betas
function implicit_evolve(psi, H, betas, keep, shift, maxdim, cutoff, tol,
		krylov, maxiter)
	n = length(psi)
	T, env = evolver_start(psi, H)
	order = 1:n
	out = MPS[]
	for (k, beta) in enumerate(betas)
		env = evolver_step!(T, H, env, order, beta, shift, maxdim, cutoff,
			tol, krylov, maxiter)
		order = reverse(order)
		if k > length(betas) - keep
			push!(out, uniform_links(MPS(copy(T);
				ortho_lims = first(order):first(order))))
		end
	end
	return out
end


# psi with every link index made in one sweep to site 1. In a conserved
# sector a link carries an arrow, that of the sweep that made it, and a
# direct sum takes only links with equal arrows: a half-sweep to the right
# leaves the opposite ones of a half-sweep to the left. Dense links have none.
function uniform_links(psi)
	hasqns(psi[1]) || return psi
	return orthogonalize(orthogonalize(psi, length(psi)), 1)
end


# sum_k c_k psi_k as one direct sum, with nothing cut before the SVD sweep
# that brings it to maxdim and cutoff
function sum_weighted(psis, cs, maxdim, cutoff)
	terms = [cs[k] * uniform_links(implicit_clean(psis[k])) for k in eachindex(cs)]
	total = length(terms) == 1 ? terms[1] : add(terms...; alg = "directsum")
	return truncate(total; maxdim = maxdim, cutoff = cutoff)
end
