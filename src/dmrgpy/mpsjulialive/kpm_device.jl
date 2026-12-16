# The Chebyshev recursion of KPM on plain dense arrays, on the CPU and on a
# GPU (device.py): the counterpart of pyitensor/kpmdevice.py, whose docstring
# has the reasons. Each step 2 H T_k - T_{k-1} is one density-matrix pass
# over the direct sum of the two terms, with one eigh per site, where the
# recursion of kpm.jl makes an apply with one eigh per site and then a QR
# and an SVD sweep of the sum. Nothing here names CUDA: the arrays are
# whatever the operands hold, so the same code runs on Array.
module DmrgpyKPMDevice

using ITensors, ITensorMPS, LinearAlgebra

const EIGH_MEASURE_MIN = 128
const EIGH_CHOICE = Dict{Tuple{Int,DataType,DataType},String}()

# Layouts: x[a,s,b], w[k,o,s,r], exx[a,k,k',a'], exy[a,k,p], eyy[p,p'],
# with the ket legs first.
struct Site{M,Q}
	k::Int
	o::Int
	s::Int
	r::Int
	q::M    # sum_o w[k,o,s,r] conj(w[k',o,s',r']) on ((s k k'),(r r' s'))
	wsk::Q  # w on ((s k),(r o))
	wko::Q  # w on ((k o),(s r))
end

onto(like, T, a::Array) = copyto!(similar(like, T, size(a)), T.(a))

site_index(H, j) = only(filter(i -> hastags(i, "Site") && plev(i) == 0,
	inds(H[j])))

# the site tensors of the MPO on the host, w[k,o,s,r]
function mpo_arrays(H)
	n = length(H)
	return map(1:n) do j
		s = site_index(H, j)
		legs = Index[]
		j > 1 && push!(legs, linkind(H, j-1))
		push!(legs, s', s)
		j < n && push!(legs, linkind(H, j))
		reshape(Array(ITensors.array(H[j], legs...)),
			j > 1 ? dim(legs[1]) : 1, dim(s), dim(s), j < n ? dim(legs[end]) : 1)
	end
end

# the site tensors of an MPS where it is, x[a,s,b]
function vector_arrays(v, H)
	n = length(v)
	return map(1:n) do j
		s = site_index(H, j)
		legs = Index[]
		j > 1 && push!(legs, linkind(v, j-1))
		push!(legs, s)
		j < n && push!(legs, linkind(v, j))
		reshape(ITensors.array(v[j], legs...),
			j > 1 ? dim(legs[1]) : 1, dim(s), j < n ? dim(legs[end]) : 1)
	end
end

const REAL_MPO_TOL = 1e-13   # chain.py's _REAL_MPO_TOL
const REAL_STATE_TOL = 1e-13

# Whether the recursion fits: dense tensors, one site leg each and a link
# on every bond. A sector (QN tensors) does not, and takes kpm.jl.
function supported(H, vs...)
	any(hasqns, H) && return false
	for v in vs
		length(v) == length(H) || return false
		for j in eachindex(v)
			count(i -> hastags(i, "Site"), inds(v[j])) == 1 || return false
			hasind(v[j], site_index(H, j)) || return false
			j < length(v) && isnothing(linkind(v, j)) && return false
		end
	end
	return all(j -> !isnothing(linkind(H, j)), 1:length(H)-1)
end

isreal_array(a) = eltype(a) <: Real || all(iszero, imag(a))

# The MPO of a real operator with real tensors, or nothing: OpSum writes
# Sy Sy with imaginary tensors, so the MPO of a real H is complex entry by
# entry. The same construction as pyitensor's chain._real_mpo: the left
# block in a real basis of the span of its real and imaginary parts, refused
# when that span is not exactly as large as the bond.
function real_mpo(ws)
	out = Array{Float64,4}[]
	G = ones(1, 1)
	for (j, w) in enumerate(ws)
		k, o, s, r = size(w)
		X = reshape(G*reshape(w, k, o*s*r), size(G, 1), o, s, r)
		if j == length(ws)
			maximum(abs, imag(X)) > REAL_MPO_TOL*maximum(abs, X) && return nothing
			push!(out, real(X))
			break
		end
		if isreal_array(X)
			push!(out, real(X))
			G = Matrix{Float64}(I, r, r)
			continue
		end
		M = reshape(X, :, r)
		F = svd(hcat(real(M), imag(M)))
		count(>(REAL_MPO_TOL*F.S[1]), F.S) == r || return nothing
		Q = F.U[:, 1:r]
		G = Q'*M
		push!(out, reshape(Q, size(X)...))
	end
	return out
end

# (x, phase) with psi = phase*x and x real, or nothing. The state is real up
# to a phase exactly when |sum_i psi_i^2| = <psi|psi>; the part dropped has
# a weight below REAL_STATE_TOL. x is the real part, whose bonds are twice
# as large, brought back to those of psi by a QR and an SVD sweep.
function real_vector(xs)
	all(isreal_array, xs) && return [real(x) for x in xs], 1.0+0.0im
	sq, nn = ones(ComplexF64, 1, 1), ones(ComplexF64, 1, 1)
	for x in xs
		a, d, b = size(x)
		t = reshape(sq*reshape(x, a, d*b), a*d, b)
		sq = transpose(reshape(x, a*d, b))*t
		t = reshape(nn*reshape(x, a, d*b), a*d, b)
		nn = reshape(x, a*d, b)'*t
	end
	z, w = only(sq), real(only(nn))
	(w > 0 && 1-abs(z)/w < REAL_STATE_TOL) || return nothing
	phase = cis(angle(z)/2)
	n = length(xs)
	ys = Vector{Array{Float64,3}}(undef, n)
	R = ones(1, 1)
	for j = 1:n
		x = j == 1 ? xs[1] ./ phase : xs[j]
		a, d, b = size(x)
		re, im = real(x), imag(x)
		y = zeros(2a, d, 2b)
		y[1:a, :, 1:b], y[1:a, :, b+1:2b] = re, im
		y[a+1:2a, :, 1:b], y[a+1:2a, :, b+1:2b] = -im, re
		j == 1 && (y = y[1:1, :, :])
		j == n && (y = y[:, :, 1:1])
		c = size(R, 1)
		m = reshape(R*reshape(y, size(y, 1), :), c*d, :)
		if j < n
			F = qr(m)
			ys[j] = reshape(Matrix(F.Q), c, d, :)
			R = F.R
		else
			ys[n] = reshape(m, c, d, 1)
		end
	end
	for j = n:-1:2
		c, d, e = size(ys[j])
		F = svd(reshape(ys[j], c, d*e))
		keep = min(count(>(1e-14*F.S[1]), F.S), size(xs[j], 1))
		ys[j] = reshape(F.Vt[1:keep, :], keep, d, e)
		g, d, _ = size(ys[j-1])
		ys[j-1] = reshape(reshape(ys[j-1], g*d, c)*(F.U[:, 1:keep]*Diagonal(F.S[1:keep])), g, d, keep)
	end
	return ys, phase
end

function site_tensors(ws, like, T)
	return map(ws) do w
		k, d, _, r = size(w)
		a = reshape(permutedims(w, (3,1,4,2)), d*k*r, d)
		q = permutedims(reshape(a*a', d, k, r, d, k, r), (1,2,5,3,6,4))
		Site(k, d, d, r,
			onto(like, T, reshape(q, d*k*k, r*r*d)),
			onto(like, T, reshape(a, d*k, r*d)),
			onto(like, T, reshape(w, k*d, d*r)))
	end
end

function env_site(exx, exy, eyy, x, w, y)
	a, d, b = size(x)
	p, _, c = size(y)
	k, o, r = w.k, w.o, w.r
	xt = reshape(permutedims(x, (3,2,1)), b*d, a)
	xc = reshape(permutedims(conj(x), (2,1,3)), d*a, b)
	yc = reshape(permutedims(conj(y), (2,1,3)), d*p, c)
	t = xt*reshape(exx, a, k*k*a)
	t = reshape(permutedims(reshape(t, b, d*k*k, a), (2,1,3)), d*k*k, b*a)
	t = transpose(w.q)*t
	t = reshape(permutedims(reshape(t, r*r, d, b, a), (3,1,2,4)), b*r*r, d*a)
	nxx = reshape(t*xc, b, r, r, b)
	t = xt*reshape(exy, a, k*p)
	t = reshape(permutedims(reshape(t, b, d*k, p), (2,1,3)), d*k, b*p)
	t = transpose(w.wsk)*t
	t = reshape(permutedims(reshape(t, r, o, b, p), (3,1,2,4)), b*r, o*p)
	nxy = reshape(t*yc, b, r, c)
	t = reshape(permutedims(y, (3,2,1)), c*d, p)*eyy
	nyy = reshape(t, c, d*p)*yc
	return nxx, nxy, nyy
end

# (H x)[(a k),(o c)] and y[p,(o c)] with the kept basis on the right bond
function carry_products(x, w, y, px, py)
	a, d, b = size(x)
	p, _, q = size(y)
	k, o, r = w.k, w.o, w.r
	c = size(px, 3)
	t = reshape(x, a*d, b)*reshape(px, b, r*c)
	t = reshape(permutedims(reshape(t, a, d*r, c), (2,1,3)), d*r, a*c)
	hx = reshape(permutedims(reshape(w.wko*t, k, o, a, c), (3,1,2,4)), a*k, o*c)
	yy = reshape(reshape(y, p*d, q)*py, p, d*c)
	return hx, yy
end

function density_matrix(exx, exy, eyy, hx, yy, a, k)
	p, n = size(yy)
	hc = conj(hx)
	hcp = reshape(permutedims(reshape(hc, a, k, n), (2,1,3)), k*a, n)
	yc = conj(yy)
	xy = reshape(exy, a*k, p)
	t = reshape(exx, a*k, k*a)*hcp
	mul!(t, xy, yc, true, true)
	rho = transpose(hx)*t
	t = xy'*hc
	mul!(t, eyy, yc, true, true)
	mul!(rho, transpose(yy), t, true, true)
	return rho
end

hermitian_part(rho) = (rho .+ rho') ./ 2

# ascending values and vectors, on the host in double precision
function host_eigh(rho)
	A = Array(rho)
	all(isfinite, A) || error("KPM: a density matrix of the recursion has "*
		"non-finite entries")
	A = eltype(A) <: Real ? Matrix{Float64}(A) : Matrix{ComplexF64}(A)
	return LinearAlgebra.LAPACK.syevd!('V', 'L', A)
end

# in double precision too: kpmdevice.py's _eigh_desc has the reason
function device_eigh(rho)
	T = eltype(rho) <: Real ? Float64 : ComplexF64
	F = eigen(Hermitian(T.(rho)))
	return Array(F.values), F.vectors
end

function eigh_place(rho, mode)
	mode == "auto" || return mode
	(size(rho, 1) < EIGH_MEASURE_MIN || rho isa Array) && return "host"
	# one measurement per range of 64 sizes, since the bonds are not padded
	key = (cld(size(rho, 1), 64), eltype(rho), typeof(rho))
	return get!(EIGH_CHOICE, key) do
		device_eigh(rho); host_eigh(rho) # compile
		td = minimum(@elapsed(device_eigh(rho)) for _ = 1:2)
		th = minimum(@elapsed(host_eigh(rho)) for _ = 1:2)
		td < th ? "device" : "host"
	end
end

# how many of the ascending weights p to keep: at most maxdim, and the
# discarded ones sum to at most cutoff of the total
function kept(p, maxdim, cutoff)
	n = length(p)
	w = max.(Float64.(p), 0.0)
	total = sum(w)
	total > 0 || return 1
	drop = max(0, n-maxdim)
	err = sum(view(w, 1:drop))
	while drop < n-1 && err+w[drop+1] <= cutoff*total
		err += w[drop+1]
		drop += 1
	end
	return n-drop
end

function kept_basis(rho, maxdim, cutoff, mode)
	n = size(rho, 1)
	if eigh_place(rho, mode) == "host"
		p, V = host_eigh(rho)
		keep = kept(p, maxdim, cutoff)
		return onto(rho, eltype(rho), V[:, n:-1:n-keep+1])
	end
	p, V = device_eigh(rho)
	all(isfinite, p) || error("KPM: the eigh of a density matrix failed on "*
		"the device")
	keep = kept(p, maxdim, cutoff)
	return eltype(rho).(V[:, n:-1:n-keep+1])
end

# alpha H x + beta y, truncated to maxdim and cutoff: center 1
function step(w, x, y, alpha, beta, maxdim, cutoff, mode)
	n = length(w)
	T = eltype(x[1])
	one_ = fill!(similar(x[1], T, 1, 1), true)
	envs = Any[(reshape(one_, 1, 1, 1, 1), reshape(one_, 1, 1, 1), one_)]
	for j = 1:n-1
		push!(envs, env_site(envs[j]..., x[j], w[j], y[j]))
	end
	px, py = reshape(one_ .* T(alpha), 1, 1, 1), one_ .* T(beta)
	out = Vector{Any}(undef, n)
	for j = n:-1:2
		a, k = size(x[j], 1), w[j].k
		c = size(px, 3)
		hx, yy = carry_products(x[j], w[j], y[j], px, py)
		rho = hermitian_part(density_matrix(envs[j]..., hx, yy, a, k))
		envs[j] = nothing
		u = kept_basis(rho, maxdim, cutoff, mode)
		keep = size(u, 2)
		out[j] = reshape(permutedims(u, (2,1)), keep, w[j].o, c)
		uc = conj(u)
		px, py = reshape(hx*uc, a, k, keep), yy*uc
	end
	hx, yy = carry_products(x[1], w[1], y[1], px, py)
	out[1] = reshape(hx .+ yy, 1, w[1].o, size(px, 3))
	return out
end

function overlap(bra, ket)
	env = fill!(similar(ket[1], eltype(ket[1]), 1, 1), true)
	for (p, x) in zip(bra, ket)
		a, d, b = size(x)
		q = size(p, 3)
		t = reshape(env*reshape(x, a, d*b), size(p, 1)*d, b)
		env = reshape(p, size(p, 1)*d, q)'*t
	end
	return ComplexF64(only(Array(env)))
end

# The moments <vj|T_k(H)|vi>, as kpm_moments_full (n+2 of them) when
# vj is given, and (moments, direct) as kpm_moments_accelerated when it is
# nothing. check(moment, bound) raises on a diverging recursion.
function moments(H, vi, vj, n, maxdim, cutoff, single, mode, check)
	ws = mpo_arrays(H)
	vs = isnothing(vj) ? (vi,) : (vi, vj)
	xs = [vector_arrays(v, H) for v in vs]
	like = xs[1][1]
	phase = 1.0+0.0im
	T = Float64
	if !(all(isreal_array, ws) && all(x -> all(isreal_array, x), xs))
		rw = real_mpo(ws)
		rx = isnothing(rw) ? [nothing] : [real_vector(map(Array, x)) for x in xs]
		if any(isnothing, rx)
			T = ComplexF64
		else
			ws, xs = rw, [r[1] for r in rx]
			phase = isnothing(vj) ? phase : rx[1][2]*conj(rx[2][2])
		end
	end
	if single
		T = T <: Real ? Float32 : ComplexF32
	end
	put(x) = [onto(like, T, T <: Real ? real(Array(t)) : Array(t)) for t in x]
	w = site_tensors(T <: Real ? map(real, ws) : ws, like, T)
	v0 = put(xs[1])
	w0 = isnothing(vj) ? v0 : put(xs[2])
	am = v0
	a = step(w, v0, v0, 1, 0, maxdim, cutoff, mode)
	bound = sqrt(abs(real(overlap(v0, v0))*real(overlap(w0, w0))))
	mu0, mu1 = overlap(w0, v0), overlap(w0, a)
	out, direct = ComplexF64[mu0, mu1], ComplexF64[mu0, mu1]
	for i = 1:(isnothing(vj) ? div(n, 2) : n)
		ap = step(w, a, am, 2, -1, maxdim, cutoff, mode)
		if isnothing(vj)
			# a has center 1, so its norm is the one of its first tensor
			bk = 2*real(dot(a[1], a[1]))-mu0
			bk1 = 2*overlap(a, ap)-mu1
			push!(out, bk, bk1)
			push!(direct, overlap(v0, ap))
			check(bk, bound)
			check(bk1, bound)
		else
			push!(out, overlap(w0, ap))
			check(out[end], bound)
		end
		am, a = a, ap
	end
	return phase .* out, direct
end

end # module


function kpm_moments_device(H, vi, vj, n, maxdim, cutoff, single, mode)
	return DmrgpyKPMDevice.moments(H, vi, vj, Int(n), Int(maxdim),
		Float64(cutoff), Bool(single), String(mode), check_kpm_moment)
end

kpm_moments_supported(H, vs...) = DmrgpyKPMDevice.supported(H, vs...)
