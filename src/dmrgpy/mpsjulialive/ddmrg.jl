# Dynamical DMRG (Jeckelmann, Phys. Rev. B 66, 045114): the correction
# vector of cvm_solver="variational" on itensor_version="julia_live".
#
# A port of mpscpp3's Chain::ddmrg_correction_vector (and of
# pyitensor/ddmrg.py): a two-site sweep minimizing
#
#     W(x) = <x|M|x> - 2 Re<b|x>,   M = K^2 + eta^2,   K = H - E0 - omega,
#
# with b = bscale B|GS>. Each two-site block is solved by conjugate gradient
# on the projected system (Hermitian positive definite, nothing truncated
# inside it), then split by SVD.
#
#   * K^2 is never built as one MPO. Its environments carry two layers of the
#     MPO of K, so M is positive at any size, as the operator sets of v3 and
#     "python" are. A compressed K^2 is not: it was negative from about 16
#     sites on a Kondo chain.
#   * In the mixed canonical gauge of the sweep the projection of eta^2*Id
#     onto the two-site block is eta^2 times the identity.
#   * b is not formed either: its overlaps go through the MPO of B, exactly.
#   * The caller (mpsjulialive/ddmrg.py) hands K, eta and bscale already in
#     the units of the solver scale rule, so this file has no scale of its own.
#
# Uses mpsalgebra.jl's apply_op, so it is loaded after it.

using ITensors
using ITensorMPS
using LinearAlgebra


# Conjugate gradient on one two-site block, M_eff theta = rhs. Same
# tolerance (1e-10 of ||rhs||) as v3 and python. Returns (theta, the
# relative residual at the exit).
function ddmrg_local_cg(mv, rhs, x1; tol = 1e-10, maxiter = 200)
	bn = norm(rhs)
	bn == 0.0 && return (0.0 * rhs, 0.0)
	r = rhs - mv(x1)
	p = r
	rs = norm(r)^2
	for it in 1:maxiter
		sqrt(rs) <= tol * bn && break
		Ap = mv(p)
		den = real(scalar(dag(p) * Ap))
		den == 0.0 && break
		alpha = rs / den
		x1 = x1 + alpha * p
		r = r - alpha * Ap
		rsn = norm(r)^2
		p = r + (rsn / rs) * p
		rs = rsn
	end
	return x1, sqrt(rs) / bn
end


# The correction vector sweep. Returns (x, rows), one row per sweep: W of the
# state after it, the loss (the sum over its updates of W after the split
# minus W after the local solve), the local solves that ended at maxiter, all
# its local solves, and the largest relative residual. nsweeps is the largest
# number of sweeps: they end by the rule of pyitensor/ddmrg.py's _settled,
# once W no longer moves.
#   K       MPO of (H - E0 - omega), in solver units
#   S2      MPO of B
#   psi0    the ground state
#   eta     the broadening, in solver units
#   bscale  b = bscale * B|GS>
#   x0      a warm start (the previous frequency's x), or nothing
function ddmrg_correction_vector(K, S2, psi0, eta, bscale, maxdim, nsweeps,
		cutoff, maxiter, x0 = nothing)
	eta2 = eta * eta
	psi = noprime(copy(psi0), "Link") # a state built by operator algebra
	                                  # can carry a stale Link prime
	x = x0 === nothing ? bscale * apply_op(S2, psi, maxdim, cutoff) : copy(x0)
	x = sim(linkinds, noprime(x, "Link"))
	n = length(x)
	orthogonalize!(x, 1)
	one_ = ITensor(1.0)
	Kp = [prime(K[i]) for i in 1:n] # the second layer
	# environments of <x|K K|x> (bra primed twice) and of <x|B|GS>
	LM = Dict{Int, ITensor}(0 => one_)
	RM = Dict{Int, ITensor}(n + 1 => one_)
	Lo = Dict{Int, ITensor}(0 => one_)
	Ro = Dict{Int, ITensor}(n + 1 => one_)
	envM(prev, i) = prev * x[i] * K[i] * Kp[i] * dag(prime(x[i], 2))
	envO(prev, i) = prev * psi[i] * S2[i] * dag(prime(x[i]))
	loss, at_cap, solves, worst, W = 0.0, 0, 0, 0.0, 0.0
	function local_update(i, right)
		theta = x[i] * x[i + 1]
		L = LM[i - 1]
		R = RM[i + 2]
		mv(v) = noprime(L * v * K[i] * Kp[i] * K[i + 1] * Kp[i + 1] * R) +
			eta2 * v
		rhs = bscale * noprime(Lo[i - 1] * psi[i] * S2[i] * psi[i + 1] *
			S2[i + 1] * Ro[i + 2])
		theta, res = ddmrg_local_cg(mv, rhs, theta; maxiter = maxiter)
		solves += 1
		at_cap += res <= 1e-10 ? 0 : 1
		worst = max(worst, res)
		wloc(t) = real(scalar(dag(t) * mv(t))) -
			2.0 * real(scalar(dag(rhs) * t))
		wsol = wloc(theta)
		if right
			li = commoninds(theta, x[i])
			U, S, V = svd(theta, li; cutoff = cutoff, maxdim = maxdim,
				lefttags = "Link,l=$i", righttags = "Link,l=$i")
			x[i] = U
			x[i + 1] = S * V
		else
			li = commoninds(theta, x[i + 1])
			U, S, V = svd(theta, li; cutoff = cutoff, maxdim = maxdim,
				lefttags = "Link,l=$i", righttags = "Link,l=$i")
			x[i + 1] = U
			x[i] = V * S
		end
		# the other sites are isometries, so this is W of the whole state
		W = wloc(x[i] * x[i + 1])
		loss += W - wsol
	end
	rows = Vector{Float64}[]
	for i in n:-1:3
		RM[i] = envM(RM[i + 1], i)
		Ro[i] = envO(Ro[i + 1], i)
	end
	for sw in 1:nsweeps
		loss, at_cap, solves, worst, Wold = 0.0, 0, 0, 0.0, W
		for i in 1:(n - 1)
			local_update(i, true)
			if i < n - 1
				LM[i] = envM(LM[i - 1], i)
				Lo[i] = envO(Lo[i - 1], i)
			end
		end
		for i in (n - 1):-1:1
			local_update(i, false)
			if i > 1
				RM[i + 1] = envM(RM[i + 2], i + 1)
				Ro[i + 1] = envO(Ro[i + 2], i + 1)
			end
		end
		push!(rows, [W, loss, at_cap, solves, worst])
		if sw > 1 && at_cap == 0 &&
				abs(W - Wold) <= max(1e-6 * abs(W), 0.05 * abs(loss))
			break
		end
	end
	return x, rows
end
