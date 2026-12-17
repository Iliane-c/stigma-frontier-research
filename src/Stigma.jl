"""
    Stigma

Code for the STIGMA project: PXP dynamics, hybrid Clifford + MPS methods, magic.
Each included file does one thing; see docs/specs for the architecture.

Convention: H = Ω Σ_j P_{j-1} X_j P_{j+1}, P = |0⟩⟨0|, Ω = 1, ħ = 1.
Sites are numbered 1..N; site j is bit j-1 of an integer configuration.
"""
module Stigma

using LinearAlgebra
using SparseArrays

include("paulis.jl")
include("pxp.jl")
include("exact.jl")
include("magic.jl")

end
