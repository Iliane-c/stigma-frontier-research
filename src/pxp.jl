# The PXP Hamiltonian written as a sum of Pauli strings.
#
# P = |0⟩⟨0| = (1 + Z)/2, so for a bulk site
#   P_{j-1} X_j P_{j+1} = (1/4) (X_j + Z_{j-1} X_j + X_j Z_{j+1} + Z_{j-1} X_j Z_{j+1}),
# i.e. 4 strings per site. With open boundaries the edge sites have a single neighbour
# (one projector, hence 2 strings with a factor 1/2).

export pxp_hamiltonian, neel_bits, polarized_bits

"""
    pxp_hamiltonian(N; pbc=false, Ω=1.0)

List of (coefficient, string) representing H = Ω Σ_j P_{j-1} X_j P_{j+1}.
"""
function pxp_hamiltonian(N::Int; pbc::Bool=false, Ω::Real=1.0)
    H = PauliSum()
    for j in 1:N
        neighbours = Int[]
        (j > 1 || pbc) && push!(neighbours, mod1(j - 1, N))
        (j < N || pbc) && push!(neighbours, mod1(j + 1, N))
        # Expand Π_{k neighbour} (1 + Z_k)/2: one string per subset of neighbours.
        nn = length(neighbours)
        for mask in 0:(2^nn - 1)
            ops = Dict(j => 'X')
            for (b, k) in enumerate(neighbours)
                (mask >> (b - 1)) & 1 == 1 && (ops[k] = 'Z')
            end
            push!(H, (ComplexF64(Ω / 2^nn), pauli(N, ops)))
        end
    end
    return H
end

"Néel configuration |1010…⟩: odd sites (1, 3, 5, …) excited."
neel_bits(N::Int) = sum(1 << (j - 1) for j in 1:2:N)

"All atoms in the ground state |000…⟩."
polarized_bits(N::Int) = 0
