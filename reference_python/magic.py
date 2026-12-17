"""
Magic measures for the exact reference.

1. nonlocal magic in trace distance, from the Schmidt spectrum alone;
2. exact stabilizer Rényi entropy M_2 (SRE), for small systems.
"""
import numpy as np


def nonlocal_magic_dist(lam):
    """Nonlocal magic (trace distance) of a pure state with Schmidt weights lam.

    States with no nonlocal magic across a cut are, up to local unitaries, products of Bell
    pairs: their spectrum is flat with rank 2^k. The best overlap of |ψ> = Σ √λ_i |i>|i> with
    such a state is, by von Neumann's trace inequality,
        F_k = ( Σ_{i ≤ 2^k} √λ_i )² / 2^k      (λ sorted in decreasing order),
    and the trace distance between pure states is √(1 - F). Hence
        M = √( 1 - max_k F_k ).
    For a rank-2 spectrum this gives F_0 = λ_1 and F_1 = (√λ_1 + √λ_2)² / 2, as in
    Eq. 7 of Ebner et al. (2026).
    """
    lam = np.clip(np.sort(np.asarray(lam, dtype=float))[::-1], 0.0, None)
    sq = np.sqrt(lam)
    best, k = 0.0, 0
    while (1 << k) <= len(lam):
        m = 1 << k
        best = max(best, sq[:m].sum() ** 2 / m)
        k += 1
    return float(np.sqrt(max(0.0, 1.0 - best)))


def fwht(a):
    """Fast Walsh-Hadamard transform on the last axis (unnormalized)."""
    a = a.copy()
    n = a.shape[-1]
    h = 1
    while h < n:
        a = a.reshape(a.shape[:-1] + (n // (2 * h), 2, h))
        x, y = a[..., 0, :].copy(), a[..., 1, :].copy()
        a[..., 0, :], a[..., 1, :] = x + y, x - y
        a = a.reshape(a.shape[:-3] + (n,))
        h *= 2
    return a


def sre2(psi_full):
    """Order-2 SRE: M_2 = -log2( Σ_P <ψ|P|ψ>^4 / 2^N ), on the full 2^N space.

    For a Pauli string P ∝ X^x Z^z, |<ψ|P|ψ>| = |Σ_s ψ*(s⊕x) ψ(s) (-1)^{z·s}|.
    For each x, one Walsh-Hadamard transform gives all z at once: cost N·4^N, fine up to N ≈ 12.
    """
    D = len(psi_full)
    s = np.arange(D)
    total = 0.0
    for x in range(D):
        expv = np.abs(fwht(psi_full[s ^ x].conj() * psi_full))
        total += (expv ** 4).sum()
    return float(-np.log2(total / D))


def embed(psi, states, N):
    """Embed a constrained-basis vector into the full 2^N space."""
    full = np.zeros(1 << N, dtype=complex)
    full[np.asarray(states)] = psi
    return full
