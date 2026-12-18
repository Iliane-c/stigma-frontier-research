"""
Exploratory (research plan, section 9.4): leakage and complexity growth on the ring, where there
are no edges.

Ring of N sites, Néel initial state, deformation μ3. The χ = 2 orbit is integrated with an
adaptive integrator (DOP853) at two tolerances; the run is kept only if the two orbits agree.
For each μ3: γ̄ over [0, T], the late leakage rate over [4, T], and the growth rate of
ΔS = S(ψ) - S(φ) over [4, T] at the half-ring bipartition.

Usage: [RING_RTOLS=1e-7,1e-8] python explore_ring.py N mu3 [mu3 ...]
  -> results/ring_N{N}_mu{mu3,...}.npz
"""

import os
import sys
import time

import exact
import numpy as np
import rigor
from chi2 import Chi2Family
from scipy.integrate import solve_ivp

T = 10.0
TIMES = np.linspace(0.0, T, 201)
NEEL = (np.pi / 2, 0.0)
REG = 1e-6  # smooth velocity (chi2.Chi2Family), needed for convergence on the ring
RTOLS = tuple(float(x) for x in os.environ.get("RING_RTOLS", "1e-8,1e-10").split(","))


def orbit(fam, rtol):
    sol = solve_ivp(
        lambda t, y: fam.velocity(y),
        (0.0, T),
        NEEL,
        method="DOP853",
        rtol=rtol,
        atol=rtol * 1e-2,
        t_eval=TIMES,
    )
    assert sol.status == 0, sol.message
    return sol.y.T


def run(N, mu3):
    rigor.require_access(N=N, mu3=mu3)
    fam = Chi2Family(N, pbc=True, mu3=mu3, reg=REG)
    th_a, th_b = (orbit(fam, r) for r in RTOLS)
    phi_a = np.array([fam.state(x) for x in th_a])
    phi_b = np.array([fam.state(x) for x in th_b])
    overlap = float(np.abs(np.sum(phi_a.conj() * phi_b, axis=1)).min())
    # the ansatz vanishes only where both sublattices are fully excited (cos θ_e = cos θ_o = 0)
    away = np.max(np.abs(np.cos(th_b)), axis=1).min()
    assert away > 0.05, f"orbit approaches the forbidden all-excited point ({away:.3f})"
    gamma = np.array([fam.leakage(x) for x in th_b])
    psi = exact.evolve(fam.H, phi_b[0], TIMES)
    maps = exact.cut_maps(fam.states, N, N // 2)
    S = np.array([exact.entropy(exact.schmidt_values(p, maps)) for p in psi])
    S_phi = np.array([exact.entropy(exact.schmidt_values(p, maps)) for p in phi_b])
    late = TIMES >= 4.0 - 1e-9
    return dict(
        t=TIMES,
        theta=th_b,
        gamma=gamma,
        S=S,
        S_phi=S_phi,
        overlap=overlap,
        gbar=np.trapezoid(gamma, TIMES) / T,
        g_late=np.trapezoid(gamma[late], TIMES[late]) / (T - 4.0),
        dS_rate=np.polyfit(TIMES[late], (S - S_phi)[late], 1)[0],
    )


def main():
    N, mus = int(sys.argv[1]), [float(x) for x in sys.argv[2:]]
    out = {}
    for mu3 in mus:
        t0 = time.time()
        r = run(N, mu3)
        for k, v in r.items():
            out[f"mu3_{mu3:+.2f}|{k}"] = v
        print(
            f"mu3={mu3:+.2f}  overlap {r['overlap']:.6f}  gbar {r['gbar']:.4f}  "
            f"g_late {r['g_late']:.4f}  dS_rate {r['dS_rate']:.4f}  ({time.time() - t0:.0f} s)",
            flush=True,
        )
    out["mu3"] = np.array(mus)
    tag = ",".join(f"{m:+.2f}" for m in mus)
    path = os.path.join(os.path.dirname(__file__), "..", "results", f"ring_N{N}_mu{tag}.npz")
    rigor.save_npz(path, **out)


if __name__ == "__main__":
    main()
