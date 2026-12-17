# Exact reference in the constrained basis (no pair of adjacent excitations).
#
# A basis state is an integer: bit j-1 is the occupation of site j.
# Julia version of reference_python/exact.py; the tests compare the two.

using KrylovKit: exponentiate

export constrained_basis, exact_hamiltonian, basis_vector, evolve, fidelity,
       cut_maps, schmidt_values, entanglement_entropy, chi_needed

function is_allowed(s::Int, N::Int, pbc::Bool)
    (s & (s >> 1)) != 0 && return false
    if pbc && N > 2 && (s & 1) == 1 && ((s >> (N - 1)) & 1) == 1
        return false
    end
    return true
end

"Allowed configurations (sorted) and the map configuration => index."
function constrained_basis(N::Int; pbc::Bool=false)
    states = [s for s in 0:(2^N - 1) if is_allowed(s, N, pbc)]
    index = Dict(s => i for (i, s) in enumerate(states))
    return states, index
end

"""
    exact_hamiltonian(N; pbc=false)

H = Σ_j P X P as a sparse matrix on the constrained basis: flipping site j is allowed
if and only if the resulting configuration is still allowed.
"""
function exact_hamiltonian(N::Int; pbc::Bool=false)
    states, index = constrained_basis(N; pbc=pbc)
    rows, cols = Int[], Int[]
    for (i, s) in enumerate(states), j in 1:N
        k = get(index, s ⊻ (1 << (j - 1)), 0)
        if k != 0
            push!(rows, k); push!(cols, i)
        end
    end
    D = length(states)
    H = sparse(rows, cols, ones(Float64, length(rows)), D, D)
    return H, states, index
end

function basis_vector(index::Dict{Int,Int}, s::Int)
    v = zeros(ComplexF64, length(index))
    v[index[s]] = 1
    return v
end

"""
    evolve(H, ψ0, times)

States exp(-iHt)ψ0 on a regular grid, by successive Krylov steps.
Returns a D × length(times) matrix.
"""
function evolve(H, ψ0::Vector{ComplexF64}, times::AbstractVector)
    dt = times[2] - times[1]
    @assert all(abs.(diff(times) .- dt) .< 1e-12) "regular time grid expected"
    out = zeros(ComplexF64, length(ψ0), length(times))
    ψ = exponentiate(H, -im * times[1], ψ0; ishermitian=true, tol=1e-12)[1]
    out[:, 1] = ψ
    for n in 2:length(times)
        ψ = exponentiate(H, -im * dt, ψ; ishermitian=true, tol=1e-12)[1]
        out[:, n] = ψ
    end
    return out
end

fidelity(ψ0, ψs::Matrix) = vec(abs2.(ψ0' * ψs))

"""
    cut_maps(states, N, L)

For the cut between sites L and L+1: left (sites 1..L) and right (sites L+1..N) index
of each basis state. Only configurations that occur are numbered.
"""
function cut_maps(states::Vector{Int}, N::Int, L::Int)
    left = [s & (2^L - 1) for s in states]
    right = [s >> L for s in states]
    lk = Dict(v => i for (i, v) in enumerate(sort(unique(left))))
    rk = Dict(v => i for (i, v) in enumerate(sort(unique(right))))
    return [lk[v] for v in left], [rk[v] for v in right], length(lk), length(rk)
end

"Schmidt weights (decreasing, summing to 1) for the left / right qubit bipartition."
function schmidt_values(ψ::AbstractVector, maps)
    li, ri, nl, nr = maps
    M = zeros(ComplexF64, nl, nr)
    for k in eachindex(ψ)
        M[li[k], ri[k]] = ψ[k]
    end
    λ = svdvals(M) .^ 2
    return λ ./ sum(λ)
end

function entanglement_entropy(λ; eps=1e-15)
    p = filter(>(eps), λ)
    return -sum(p .* log.(p))
end

"Smallest bond dimension keeping a weight ≥ 1 - eps at this cut."
chi_needed(λ, eps) = findfirst(>=(1 - eps), cumsum(λ))
