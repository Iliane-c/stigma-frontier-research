"""
Robustness check of phase 1 (research plan, section 9.3 and amendment 2.5).

Same states, sizes and quantities as `run_phase1.py`, whose code is reused unchanged, except the
χ = 2 orbit: instead of fixed-step RK4 (step 0.01) with the least-squares velocity, it is
integrated with DOP853 (rtol 1e-10) with the smooth velocity of `Chi2Family(reg=1e-6)`, and checked
against rtol 1e-8 (the two orbits must agree as states to 1e-8 in infidelity).

Usage:
  STIGMA_CONFIRMATORY=<plan tag> python run_phase1_robust.py  -> results/robust/phase1.npz
  python run_phase1_robust.py --smoke                          -> small sizes, $TMPDIR, no guard
Then: python analyze_phase1.py ../results/robust/phase1.npz  (and analyze_h1.py likewise).
"""

import functools
import os
import sys
import time

import chi2
import numpy as np
import rigor
import run_phase1 as p1
from scipy.integrate import solve_ivp

REG = 1e-6
RTOLS = (1e-10, 1e-8)


def adaptive_orbit(f, y0, dt, n):
    """Drop-in replacement for chi2.rk4: the orbit on the grid dt * (0..n), adaptive DOP853."""
    times = dt * np.arange(n + 1)
    fam = f.__self__
    orbits = []
    for rtol in RTOLS:
        sol = solve_ivp(
            lambda t, y: f(y),
            (0.0, times[-1]),
            y0,
            method="DOP853",
            rtol=rtol,
            atol=rtol * 1e-2,
            t_eval=times,
        )
        assert sol.status == 0, sol.message
        orbits.append(sol.y.T)
    a = np.array([fam.state(x) for x in orbits[0][::50]])
    b = np.array([fam.state(x) for x in orbits[1][::50]])
    infid = 1 - np.abs(np.sum(a.conj() * b, axis=1)) ** 2
    assert infid.max() < 1e-8, f"orbit not converged: infidelity {infid.max():.1e}"
    return orbits[0]


# reuse the frozen phase 1 code with the converged orbit
p1.rk4 = adaptive_orbit
p1.Chi2Family = functools.partial(chi2.Chi2Family, reg=REG)


def main():
    if "--smoke" in sys.argv:
        sizes, path = (8, 10), os.path.join(os.environ.get("TMPDIR", "/tmp"), "phase1_robust.npz")
    else:
        rigor.require_confirmatory()
        sizes = p1.SIZES
        path = os.path.join(os.path.dirname(__file__), "..", "results", "robust", "phase1.npz")
        os.makedirs(os.path.dirname(path), exist_ok=True)
    out = {"keep_ranks": np.array(p1.KEEP_RANKS), "sizes": np.array(sizes)}
    labels = []
    for N in sizes:
        rigor.require_access(N=N)
        for label, family, mu3, th0 in p1.states(N):
            t0 = time.time()
            for key, val in p1.run_one(N, mu3, th0).items():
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
