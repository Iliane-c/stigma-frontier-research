"""
Confirmatory analysis of C0 and C1 (research plan, section 5 and amendment 2.3).
Written and committed before results/phase1.npz exists.

C0, at N = 20, for each initial state, sampled times t in [2, 10]:
  κ = least-squares slope through the origin of ||ψ - φ||² against N ∫γ²;
  log-log slopes of ||ψ - φ||² and of ∫γ² against t.
  Supported if κ ∈ [0.6, 1.4] for every state and max κ / min κ < 1.5.
  Refuted if max κ / min κ > 2, or if the two log-log slopes differ by more than 0.3 for any
  state. Otherwise inconclusive.
C1: R(N) = max over states and over sampled t in [0.5, 10] of w2 / Λ², with w2 the discarded
  weight beyond rank 2. β = least-squares slope of log R against log N, N = 12..22.
  Supported if β ≤ 0.5, refuted if β ≥ 0.8, otherwise inconclusive. Per-state β descriptive.

Usage: python analyze_phase1.py [path to phase1.npz]  -> prints and writes phase1_verdicts.json
"""

import json
import os
import sys

import numpy as np


def loglog_slope(x, y):
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


def c0(d, labels, N=20):
    rows = {}
    for lab in labels:
        t = d[f"{lab}|N{N}|t"]
        win = (t >= 2.0 - 1e-9) & (t <= 10.0 + 1e-9)
        y = d[f"{lab}|N{N}|dist2"][win]
        x = N * d[f"{lab}|N{N}|I2"][win]
        kappa = float(x @ y / (x @ x))
        s_lhs = loglog_slope(t[win], y)
        s_rhs = loglog_slope(t[win], d[f"{lab}|N{N}|I2"][win])
        rows[lab] = dict(kappa=kappa, slope_lhs=s_lhs, slope_I2=s_rhs, slope_diff=s_lhs - s_rhs)
    k = np.array([r["kappa"] for r in rows.values()])
    spread = float(k.max() / k.min())
    worst_diff = float(max(abs(r["slope_diff"]) for r in rows.values()))
    if spread > 2 or worst_diff > 0.3:
        verdict = "refuted"
    elif np.all((k >= 0.6) & (k <= 1.4)) and spread < 1.5:
        verdict = "supported"
    else:
        verdict = "inconclusive"
    return dict(
        N=N,
        per_state=rows,
        kappa_min=float(k.min()),
        kappa_max=float(k.max()),
        spread=spread,
        worst_slope_diff=worst_diff,
        verdict=verdict,
    )


def c1(d, labels, sizes):
    per_state = {lab: [] for lab in labels}
    R = []
    for N in sizes:
        worst = 0.0
        for lab in labels:
            t = d[f"{lab}|N{N}|t"]
            win = (t >= 0.5 - 1e-9) & (t <= 10.0 + 1e-9)
            w2 = d[f"{lab}|N{N}|tails"][win, 0]
            ratio = float(np.max(w2 / d[f"{lab}|N{N}|Lambda"][win] ** 2))
            per_state[lab].append(ratio)
            worst = max(worst, ratio)
        R.append(worst)
    beta = loglog_slope(sizes, R)
    beta_state = {lab: loglog_slope(sizes, v) for lab, v in per_state.items()}
    verdict = "supported" if beta <= 0.5 else ("refuted" if beta >= 0.8 else "inconclusive")
    return dict(
        sizes=[int(n) for n in sizes],
        R=R,
        beta=beta,
        verdict=verdict,
        beta_per_state=beta_state,
        R_per_state=per_state,
    )


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "results", "phase1.npz")
    d = np.load(path)
    labels = [str(x) for x in d["labels"]]
    sizes = [int(n) for n in d["sizes"]]
    out = {"provenance": json.loads(str(d["provenance"]))}
    if 20 in sizes:
        out["C0"] = c0(d, labels)
    out["C1"] = c1(d, labels, sizes)
    dest = os.path.join(os.path.dirname(path), "phase1_verdicts.json")
    with open(dest, "w") as f:
        json.dump(out, f, indent=2)
    if "C0" in out:
        r = out["C0"]
        print(
            f"C0: kappa in [{r['kappa_min']:.3f}, {r['kappa_max']:.3f}], spread "
            f"{r['spread']:.2f}, worst slope diff {r['worst_slope_diff']:.2f} -> {r['verdict']}"
        )
    r = out["C1"]
    print(f"C1: R(N) = {np.round(r['R'], 3).tolist()}, beta = {r['beta']:.3f} -> {r['verdict']}")
    print("wrote", dest)


if __name__ == "__main__":
    main()
