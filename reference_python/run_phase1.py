"""
Phase 1, confirmatory: data for C0 and C1 (research plan, section 5 and amendment 2.3), and the
Schmidt data that H1 will use.

Initial states (section 8), open chain, ψ(0) = φ(0):
  family A: Néel (π/2, 0); the Néel orbit points at t = 1.2 and 2.4; eight offsets
            {-0.2, 0, 0.2}^2 \\ (0, 0) around Néel. All at μ3 = 0.
  family B: Néel with μ3 in {-0.10, -0.05, 0.05, 0.10, 0.15, 0.20, 0.25} (μ3 = 0 is "neel").
For each state and N in {12, ..., 22}: the χ = 2 orbit by RK4 (step 0.01) up to T = 10, γ, Λ and
∫γ² at every step; every 0.05: ||ψ - φ||², the Schmidt spectrum of ψ at the central cut (its
partial sums) and of φ.

Usage:
  STIGMA_CONFIRMATORY=<plan tag> python run_phase1.py      -> results/phase1.npz
  python run_phase1.py --smoke                              -> small sizes, $TMPDIR, no guard
"""

import os
import sys
import time

import exact
import numpy as np
import rigor
from chi2 import Chi2Family, rk4

T, DT, SAMPLE = 10.0, 0.01, 5
SIZES = (12, 14, 16, 18, 20, 22)
NEEL = (np.pi / 2, 0.0)
OFFSETS = [(a, b) for a in (-0.2, 0.0, 0.2) for b in (-0.2, 0.0, 0.2) if (a, b) != (0.0, 0.0)]
MU3 = (-0.10, -0.05, 0.05, 0.10, 0.15, 0.20, 0.25)
KEEP_RANKS = (2, 4, 8, 16, 32, 64)


def states(N):
    """List of (label, family, mu3, θ(0)) for this N."""
    out = [("neel", "AB", 0.0, NEEL)]
    fam0 = Chi2Family(N, pbc=False)
    orbit = rk4(fam0.velocity, NEEL, DT, int(round(2.4 / DT)))
    out.append(("orbit_t1.2", "A", 0.0, tuple(orbit[int(round(1.2 / DT))])))
    out.append(("orbit_t2.4", "A", 0.0, tuple(orbit[-1])))
    for a, b in OFFSETS:
        rigor.require_access(offset=(a, b))
        out.append((f"off_{a:+.1f}_{b:+.1f}", "A", 0.0, (NEEL[0] + a, NEEL[1] + b)))
    for m in MU3:
        rigor.require_access(mu3=m)
        out.append((f"mu3_{m:+.2f}", "B", m, NEEL))
    return out


def run_one(N, mu3, th0):
    fam = Chi2Family(N, pbc=False, mu3=mu3)
    n = int(round(T / DT))
    th = rk4(fam.velocity, th0, DT, n)
    t = DT * np.arange(n + 1)
    energy = max(abs(fam.energy(x)) for x in th[::SAMPLE])
    assert energy < 1e-10, f"<H> should vanish on the family, got {energy}"
    gamma = np.array([fam.leakage(x) for x in th])
    Lam = np.concatenate([[0.0], np.cumsum(0.5 * DT * (gamma[1:] + gamma[:-1]))])
    g2 = gamma**2
    I2 = np.concatenate([[0.0], np.cumsum(0.5 * DT * (g2[1:] + g2[:-1]))])

    keep = np.arange(0, n + 1, SAMPLE)
    psi = exact.evolve(fam.H, fam.state(th[0]), t[keep])
    maps = exact.cut_maps(fam.states, N, N // 2)
    dist2, tails, S, Sphi = [], [], [], []
    for k, i in enumerate(keep):
        phi = fam.state(th[i])
        dist2.append(np.linalg.norm(psi[k] - phi) ** 2)
        lam = exact.schmidt_values(psi[k], maps)
        tails.append([lam[r:].sum() for r in KEEP_RANKS])  # discarded weight beyond rank r
        S.append(exact.entropy(lam))
        Sphi.append(exact.entropy(exact.schmidt_values(phi, maps)))
    return dict(
        t=t[keep],
        theta=th[keep],
        gamma=gamma[keep],
        Lambda=Lam[keep],
        I2=I2[keep],
        dist2=np.array(dist2),
        tails=np.array(tails),
        S=np.array(S),
        S_phi=np.array(Sphi),
    )


def main():
    smoke = "--smoke" in sys.argv
    if smoke:
        sizes, path = (8, 10), os.path.join(os.environ.get("TMPDIR", "/tmp"), "phase1_smoke.npz")
    else:
        rigor.require_confirmatory()
        sizes, path = SIZES, os.path.join(os.path.dirname(__file__), "..", "results", "phase1.npz")
    out = {"keep_ranks": np.array(KEEP_RANKS), "sizes": np.array(sizes)}
    labels = []
    for N in sizes:
        rigor.require_access(N=N)
        for label, family, mu3, th0 in states(N):
            t0 = time.time()
            res = run_one(N, mu3, th0)
            for key, val in res.items():
                out[f"{label}|N{N}|{key}"] = val
            if N == sizes[0]:
                labels.append((label, family, mu3))
            print(f"N={N} {label}: {time.time() - t0:.1f} s", flush=True)
    out["labels"] = np.array([x[0] for x in labels])
    out["families"] = np.array([x[1] for x in labels])
    out["mu3"] = np.array([x[2] for x in labels])
    rigor.save_npz(path, **out)
    print("wrote", path)


if __name__ == "__main__":
    main()
