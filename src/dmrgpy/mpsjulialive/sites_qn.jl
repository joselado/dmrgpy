# Conserved-sector mode on julia_live: a QN-carrying site set built from
# the same site codes as sites.jl's dense one, the in-sector random start,
# and the exact promotion of a QN state back to the dense site set.
#
# The charge of every basis state comes from pyitensor's site types
# (sector.py), so every charge "python" offers is one here: Sz in 2*Sz
# units, Nf and Nb as counts, Sz=+1 or -1 on a Fermion site that holds an up
# or a down electron, and the charges modulo n (Pf, Pb, T), as a QN of
# modulus n. Only the quantum numbers the caller asked for are conserved: an
# Electron site with Nf alone leaves Sz free. The basis states are in the
# same order on the QN and the dense index, one block per state (equal
# neighbors joined), which is what makes the promotion a relabelling and
# nothing else.

# charges: the charge of every basis state of every site, one after the
# other, length(names) numbers per state; moduli[k] is 0 for an additive one
function get_sites_qn(ls::Vector{String}, names::Vector{String},
        moduli::Vector{Int}, charges::Vector{Int})
  sites = Any[]
  nq = length(names)
  at = 0
  for s in get_sites(ls)
    space = Pair{QN,Int}[]
    for _ in 1:dim(s)
      q = QN(((names[k], charges[at + k], max(moduli[k], 1)) for k in 1:nq)...)
      at += nq
      if !isempty(space) && first(space[end]) == q
        space[end] = q => last(space[end]) + 1
      else
        push!(space, q => 1)
      end
    end
    push!(sites, Index(space, tags(s)))
  end
  # concretely typed, Vector{Index{Vector{Pair{QN,Int}}}}, unlike the
  # dense Vector{Index} of sites.jl: the method of applyoperator below is
  # chosen by that type, so QN site sets reach it and dense ones never do
  return identity.(sites)
end


# MPO times MPS on QN sites. It contracts exactly and then truncates
# ("naive"), since the "densitymatrix" algorithm raises a BoundsError on QN
# blocks that a product of a few sectors leaves empty.
# A result that is zero, exactly (N on the empty state) or to rounding
# (the total Sz on an Sz=0 state), is returned untruncated: truncate()
# raises on it, with no blocks at all or with a norm that is the square
# root of -4e-17. The untruncated product is exact, only larger.
applyoperator(sites::AbstractVector{<:Index{<:AbstractVector}}, A, psi0,
        maxdim, cutoff; alg = "naive") = apply_qn(A, psi0, maxdim, cutoff)

# what a decomposition raises on a tensor without blocks, or on a norm that
# is the square root of a rounding error
qn_block_error(e) = e isa DomainError || e isa BoundsError || e isa ArgumentError

function apply_qn(A, psi0, maxdim, cutoff)
  psi1 = apply(A, psi0; alg = "naive", truncate = false)
  try
    return truncate(psi1; maxdim = maxdim, cutoff = cutoff)
  catch e
    qn_block_error(e) || rethrow()
    return psi1
  end
end


# random MPS of link dimension linkdims inside the sector of the product
# state `states` (1-based basis-state numbers, one per site). With several
# product states one after the other it is the sum of the random MPS around
# each of them, which share linkdims
function sector_start_state(sites, states::Vector{Int}, linkdims::Int)
  n = length(sites)
  k = length(states) ÷ n
  # without its warning that a small sector cannot fill linkdims
  return Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
    k == 1 && return random_mps(sites, states; linkdims = linkdims)
    parts = [random_mps(sites, states[(j-1)*n+1:j*n];
                        linkdims = max(2, linkdims ÷ k)) for j in 1:k]
    normalize(+(parts...; alg = "directsum"))
  end
end


# true when an MPS lives on QN-carrying site indices
function mps_hasqns(psi)
  return any(hasqns, siteinds(psi))
end


# exact conversion of a QN MPS to the dense site set `dense_sites`
function promote_dense_mps(psi, dense_sites)
  phi = dense(psi)
  return replace_siteinds(phi, dense_sites)
end
