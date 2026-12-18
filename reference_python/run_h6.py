"""
Confirmatory run for H6 (research plan, amendment 2.6): on the ring, leakage orders
complexity growth.

Ring, Néel initial state, μ3 on the exploratory grid and the hold-out values, N = 16, 18, 20.
Each run uses `explore_ring.run` unchanged (adaptive orbit at two tolerances, smooth velocity,
guard against the forbidden point). A run that fails a check is recorded as failed and excluded.

Usage: STIGMA_CONFIRMATORY=<plan tag> python run_h6.py  -> results/h6/ring.npz
"""

import os
import time

import explore_ring
import numpy as np
import rigor

EXPLORED = (-0.10, -0.05, 0.0, 0.05, 0.10, 0.15, 0.20)
HOLDOUT = (0.025, 0.075, 0.125)
SIZES = (16, 18, 20)
KEYS = ("gbar", "g_late", "dS_rate", "overlap")


def main():
    rigor.require_confirmatory()
    rows = []
    for N in SIZES:
        for mu3 in EXPLORED + HOLDOUT:
            t0 = time.time()
            try:
                r = explore_ring.run(N, mu3)
                rows.append((N, mu3, 1, *[float(r[k]) for k in KEYS]))
                msg = f"g_late {r['g_late']:.4f}  dS_rate {r['dS_rate']:.4f}"
            except AssertionError as err:
                rows.append((N, mu3, 0, *[np.nan] * len(KEYS)))
                msg = f"FAILED: {err}"
            print(f"N={N} mu3={mu3:+.3f}  {msg}  ({time.time() - t0:.0f} s)", flush=True)
    a = np.array(rows)
    path = os.path.join(os.path.dirname(__file__), "..", "results", "h6", "ring.npz")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    rigor.save_npz(
        path,
        N=a[:, 0].astype(int),
        mu3=a[:, 1],
        ok=a[:, 2].astype(bool),
        **{k: a[:, 3 + i] for i, k in enumerate(KEYS)},
    )
    print("wrote", path)


if __name__ == "__main__":
    main()
