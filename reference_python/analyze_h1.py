"""
Confirmatory analysis of H1 (research plan, section 5 and amendment 2.4).
Written and committed before any representability time is computed.

For each initial state at N = 20: γ̄ = Λ(5)/5, and for each pair (χmax, ε) the time t_rep at which
the Schmidt weight beyond rank χmax first exceeds ε. Fit ln t_rep = ln c - α ln γ̄.

Usage: python analyze_h1.py [path to phase1.npz]  -> prints and writes h1_verdicts.json
"""

import json
import os
import sys

import numpy as np

N = 20
CHI = (2, 4, 8)
EPS = (1e-4, 1e-3)
MIN_STATES = 10


def t_rep(t, tail, eps):
    """First sampled time with tail > eps, or None if it never happens."""
    above = np.nonzero(tail > eps)[0]
    return float(t[above[0]]) if len(above) else None


def fit(gbar, trep):
    x, y = np.log(gbar), np.log(trep)
    slope, intercept = np.polyfit(x, y, 1)
    r2 = 1 - np.sum((y - (slope * x + intercept)) ** 2) / np.sum((y - y.mean()) ** 2)
    return float(-slope), float(r2)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "results", "phase1.npz")
    d = np.load(path)
    labels = [str(x) for x in d["labels"]]
    ranks = list(d["keep_ranks"])
    gbar = {}
    for lab in labels:
        t = d[f"{lab}|N{N}|t"]
        gbar[lab] = float(np.interp(5.0, t, d[f"{lab}|N{N}|Lambda"]) / 5.0)

    pairs = {}
    for chi in CHI:
        for eps in EPS:
            times = {}
            for lab in labels:
                tail = d[f"{lab}|N{N}|tails"][:, ranks.index(chi)]
                times[lab] = t_rep(d[f"{lab}|N{N}|t"], tail, eps)
            ok = [lab for lab in labels if times[lab] is not None]
            row = dict(t_rep=times, n_crossing=len(ok), n_censored=len(labels) - len(ok))
            if len(ok) >= MIN_STATES:
                alpha, r2 = fit(np.array([gbar[k] for k in ok]), np.array([times[k] for k in ok]))
                passes = 0.7 <= alpha <= 1.3 and r2 >= 0.8
                fails = not (0.5 <= alpha <= 1.5) or r2 < 0.6
                row.update(
                    alpha=alpha, r2=r2, passes=passes, fails=fails, incoherent=1.5 <= alpha <= 2.5
                )
            pairs[f"chi{chi}_eps{eps:g}"] = row

    judged = [r for r in pairs.values() if "alpha" in r]
    if len(judged) and sum(r["fails"] for r in judged) > len(judged) / 2:
        verdict = "refuted"
    elif len(judged) >= 4 and all(r["passes"] for r in judged):
        verdict = "supported"
    else:
        verdict = "inconclusive"

    out = dict(
        provenance=json.loads(str(d["provenance"])), N=N, gbar=gbar, pairs=pairs, verdict=verdict
    )
    dest = os.path.join(os.path.dirname(path), "h1_verdicts.json")
    with open(dest, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    for key, r in pairs.items():
        fitted = f"alpha = {r['alpha']:.2f}, R2 = {r['r2']:.2f}" if "alpha" in r else "no verdict"
        print(f"{key:14s} crossing {r['n_crossing']:2d}/{len(labels)}  {fitted}")
    print("H1:", verdict)
    print("wrote", dest)


if __name__ == "__main__":
    main()
