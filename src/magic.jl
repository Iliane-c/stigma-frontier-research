# Magic measures.
#
# Nonlocal magic in trace distance from the Schmidt spectrum: states with no nonlocal magic
# across a cut are, up to local unitaries, products of Bell pairs, hence have a flat spectrum
# of rank 2^k. The best overlap with |ψ⟩ = Σ √λ_i |ii⟩ is (von Neumann's trace inequality)
#     F_k = (Σ_{i ≤ 2^k} √λ_i)² / 2^k,
# hence M = √(1 - max_k F_k). Rank 2: F_0 = λ_1, F_1 = (√λ_1 + √λ_2)²/2 (Ebner et al. 2026, Eq. 7).

export nonlocal_magic_dist

function nonlocal_magic_dist(λ::AbstractVector)
    s = sqrt.(clamp.(sort(λ; rev=true), 0, Inf))
    best = 0.0
    k = 0
    while 2^k <= length(s)
        m = 2^k
        best = max(best, sum(s[1:m])^2 / m)
        k += 1
    end
    return sqrt(max(0.0, 1 - best))
end
