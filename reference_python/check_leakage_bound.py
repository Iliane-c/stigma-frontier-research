"""
Numerical check of the leakage bound (research plan v2.0, section 4.1).

For the χ = 2 trajectory φ(t) started from Néel and the exact state ψ(t) = exp(-iHt) φ(0):

    || ψ(t) - φ(t) || ≤ √N Λ(t),      Σ_{i>2} λ_i(t) ≤ N Λ(t)²,

with γ = || φ̇ + iHφ || / √N and Λ(t) = ∫_0^t γ. Open chain, central cut.
Writes results/leakage_bound.npz.
"""
import numpy as np
import exact
from chi2 import Chi2Family, rk4

T, DT, SAMPLE = 10.0, 0.01, 5          # final time, RK4 step, keep one point every SAMPLE steps
SIZES = (12, 16, 20)
out = {}
for N in SIZES:
    fam = Chi2Family(N, pbc=False)
    n = int(round(T / DT))
    th = rk4(fam.velocity, [np.pi / 2, 0.0], DT, n)          # Néel point
    t = DT * np.arange(n + 1)
    gamma = np.array([fam.leakage(x) for x in th])
    Lam = np.concatenate([[0.0], np.cumsum(0.5 * DT * (gamma[1:] + gamma[:-1]))])

    keep = np.arange(0, n + 1, SAMPLE)
    phi0 = fam.state(th[0])
    psi = exact.evolve(fam.H, phi0, t[keep])                 # exact evolution of the same initial state
    maps = exact.cut_maps(fam.states, N, N // 2)
    dist, disc = [], []
    for k, i in enumerate(keep):
        phi = fam.state(th[i])
        dist.append(np.linalg.norm(psi[k] - phi))
        lam = exact.schmidt_values(psi[k], maps)
        disc.append(lam[2:].sum())
    dist, disc = np.array(dist), np.array(disc)
    bound_d = np.sqrt(N) * Lam[keep]
    bound_w = N * Lam[keep] ** 2
    out[f"N{N}_t"] = t[keep]; out[f"N{N}_gamma"] = gamma[keep]; out[f"N{N}_Lambda"] = Lam[keep]
    out[f"N{N}_dist"] = dist; out[f"N{N}_disc"] = disc
    viol_d = np.max(dist - bound_d); viol_w = np.max(disc - bound_w)
    i475 = np.argmin(np.abs(t[keep] - 4.75))
    print(f"N={N}: max(dist - sqrt(N)Λ) = {viol_d:+.2e}, max(disc - NΛ²) = {viol_w:+.2e}, "
          f"Λ(4.75) = {Lam[keep][i475]:.4f}, dist(4.75) = {dist[i475]:.3f}, "
          f"bound(4.75) = {bound_d[i475]:.3f}, mean γ over [0, 4.75] = {Lam[keep][i475] / 4.75:.4f}")
np.savez("../results/leakage_bound.npz", **out)
