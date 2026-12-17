# Pauli strings and sums of Pauli strings.
#
# A string is P = i^phase · Π_j X_j^{x_j} Z_j^{z_j}.
# Why this form: a Clifford gate maps any string to another string, acting only on
# (x, z, phase). The PXP Hamiltonian and the observables are all stored this way, then
# converted to an MPO by ITensors (evolve.jl, later).

export PauliString, PauliSum, pauli, dense

struct PauliString
    x::BitVector
    z::BitVector
    phase::Int          # power of i, taken modulo 4
end

"Sum of strings with coefficients: H = Σ_k c_k P_k."
const PauliSum = Vector{Tuple{ComplexF64,PauliString}}

"""
    pauli(N, ops)

Pauli string from a dictionary site => 'X', 'Y' or 'Z'.
Y = i X Z, so each Y adds 1 to the phase.
"""
function pauli(N::Int, ops::Dict{Int,Char})
    x = falses(N); z = falses(N); phase = 0
    for (j, c) in ops
        if c == 'X'
            x[j] = true
        elseif c == 'Z'
            z[j] = true
        elseif c == 'Y'
            x[j] = true; z[j] = true; phase += 1
        else
            error("unknown operator $c")
        end
    end
    return PauliString(x, z, mod(phase, 4))
end

# Single-site matrices.
const _I2 = ComplexF64[1 0; 0 1]
const _X2 = ComplexF64[0 1; 1 0]
const _Z2 = ComplexF64[1 0; 0 -1]

"""
    dense(p::PauliString)

2^N × 2^N matrix of the string, with site 1 on the least significant bit
(same convention as the integer configurations of exact.jl). Tests only (small N).
"""
function dense(p::PauliString)
    N = length(p.x)
    M = ones(ComplexF64, 1, 1)
    for j in N:-1:1                       # kron in the order site N, ..., site 1
        op = _I2
        p.x[j] && (op = _X2)
        p.z[j] && (op = p.x[j] ? _X2 * _Z2 : _Z2)
        M = kron(M, op)
    end
    return (im^p.phase) * M
end

dense(H::PauliSum) = sum(c * dense(p) for (c, p) in H)
