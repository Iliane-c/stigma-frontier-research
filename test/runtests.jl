# Tests of the exact reference and of the Pauli strings.
# Numerical values come from the Python reference (reference_python/), computed
# independently: a disagreement signals an error in one of the two codes.
#
# Run:  julia --project -e 'using Pkg; Pkg.test()'

using Test, LinearAlgebra, SparseArrays
using Stigma

@testset "Constrained basis" begin
    fib = [1, 2]; for _ in 1:40 push!(fib, fib[end] + fib[end-1]) end   # fib[n] = F(n+1)
    for N in (8, 12, 16)
        @test length(constrained_basis(N)[1]) == fib[N + 1]                 # F(N+2), open boundaries
    end
    @test length(constrained_basis(16; pbc=true)[1]) == 2207               # Lucas number L_16
end

@testset "PXP: Pauli sum = sparse Hamiltonian" begin
    for N in (4, 6), pbc in (false, true)
        Hd = dense(pxp_hamiltonian(N; pbc=pbc))
        H, states, _ = exact_hamiltonian(N; pbc=pbc)
        idx = states .+ 1
        @test Hd[idx, idx] ≈ Matrix(H)
        out = setdiff(1:2^N, idx)
        @test norm(Hd[out, idx]) < 1e-12        # the constrained space is invariant
        @test Hd ≈ Hd'                           # Hermitian
    end
end

@testset "Revivals from Néel (Python values)" begin
    H, states, index = exact_hamiltonian(16; pbc=true)
    ψ0 = basis_vector(index, neel_bits(16))
    ts = range(0, 12; length=1201)
    F = fidelity(ψ0, evolve(H, ψ0, ts))
    i1 = argmax(F[400:600]) + 399                # first peak, around t = 4.8
    @test isapprox(ts[i1], 4.79; atol=0.011)
    @test isapprox(F[i1], 0.799; atol=2e-3)

    H, states, index = exact_hamiltonian(22)
    ψ0 = basis_vector(index, neel_bits(22))
    ts = range(0, 6; length=601)
    F = fidelity(ψ0, evolve(H, ψ0, ts))
    i1 = argmax(F[400:end]) + 399
    @test isapprox(ts[i1], 4.75; atol=0.011)
    @test isapprox(F[i1], 0.637; atol=2e-3)
end

@testset "Schmidt spectra vs SVD of the full state" begin
    N = 10
    H, states, index = exact_hamiltonian(N)
    ψ = evolve(H, basis_vector(index, neel_bits(N)), [0.0, 1.3])[:, 2]
    full = zeros(ComplexF64, 2^N); full[states .+ 1] = ψ
    for L in (3, 5)
        # low bits = sites 1..L = left; in Julia (column-major), reshape gives
        # a 2^L × 2^(N-L) matrix whose rows are the left part.
        λref = sort(svdvals(reshape(full, 2^L, 2^(N - L))) .^ 2; rev=true)
        λ = schmidt_values(ψ, cut_maps(states, N, L))
        @test λ ≈ λref[1:length(λ)]
        @test norm(λref[length(λ)+1:end]) < 1e-12
    end
end

@testset "Nonlocal magic" begin
    @test nonlocal_magic_dist([1.0, 0.0]) < 1e-12
    @test nonlocal_magic_dist([0.5, 0.5]) < 1e-12
    @test nonlocal_magic_dist(fill(0.25, 4)) < 1e-12
    l1 = range(0.5, 1; length=20001)
    m = [nonlocal_magic_dist([a, 1 - a]) for a in l1]
    @test isapprox(maximum(m), 0.3827; atol=1e-4)
    @test isapprox(l1[argmax(m)], 0.8536; atol=1e-3)
    @test isapprox(nonlocal_magic_dist(fill(1/3, 3)), 0.5774; atol=1e-4)
end
