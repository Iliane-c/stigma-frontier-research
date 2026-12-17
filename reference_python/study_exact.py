"""
Exact study of PXP dynamics (open chain), cut in the middle of the chain.

For each size N and each initial state (Néel, polarized) we record versus time:
  - the return fidelity F(t) = |<ψ0|ψ(t)>|²,
  - the entanglement entropy S(t) at the central cut,
  - the bond dimension χ_ε(t) needed for a truncation error ε,
  - the nonlocal magic M_NL(t) (trace distance) at that cut,
  - the largest Schmidt weight λ_1(t).

Usage: python study_exact.py   (writes exact_study.npz)
"""

import exact
import magic
import numpy as np

SIZES = (12, 14, 16, 18, 20, 22)
T_MAX, N_T = 20.0, 401


def run(N, which, times):
    H, states, index = exact.hamiltonian(N, pbc=False)
    psi0 = exact.neel(N, index) if which == "neel" else exact.polarized(N, index)
    psis = exact.evolve(H, psi0, times)
    maps = exact.cut_maps(states, N, N // 2)
    out = {k: [] for k in ("S", "M_NL", "chi_1e-4", "chi_1e-8", "lam1")}
    for psi in psis:
        lam = exact.schmidt_values(psi, maps)
        out["S"].append(exact.entropy(lam))
        out["M_NL"].append(magic.nonlocal_magic_dist(lam))
        out["chi_1e-4"].append(exact.chi_needed(lam, 1e-4))
        out["chi_1e-8"].append(exact.chi_needed(lam, 1e-8))
        out["lam1"].append(lam[0])
    out = {k: np.array(v) for k, v in out.items()}
    out["F"] = exact.fidelity(psi0, psis)
    return out


if __name__ == "__main__":
    times = np.linspace(0, T_MAX, N_T)
    data = {"times": times}
    for N in SIZES:
        for which in ("neel", "polarized"):
            for k, v in run(N, which, times).items():
                data[f"{which}_N{N}_{k}"] = v
            print(N, which, "done")
    np.savez("exact_study.npz", **data)
