"""
Confirmatory analysis of H6 (research plan, amendment 2.6). Written before the data exist.

Pairs tested: at N = 16 and 18, every pair of distinct μ3 with at least one hold-out value; at
N = 20, every pair. A pair is concordant if the state with the larger late leakage (g_late) also
has the larger growth rate of ΔS. C = concordant / tested pairs.
Supported if C ≥ 0.8; refuted if C < 0.6; otherwise inconclusive. Inconclusive as well if more
than 3 of the 30 runs failed. Failed runs are excluded and counted.

Usage: python analyze_h6.py [path to ring.npz]  -> prints and writes h6_verdict.json
"""

import itertools
import json
import os
import sys

import numpy as np

HOLDOUT = (0.025, 0.075, 0.125)


def is_holdout(m):
    return bool(np.isclose(m, HOLDOUT).any())


def concordance(d):
    tested, concordant = 0, 0
    for N in sorted(set(d["N"].tolist())):
        idx = [i for i in np.nonzero(d["N"] == N)[0] if d["ok"][i]]
        for i, j in itertools.combinations(idx, 2):
            if N != 20 and not (is_holdout(d["mu3"][i]) or is_holdout(d["mu3"][j])):
                continue
            tested += 1
            dg = d["g_late"][i] - d["g_late"][j]
            ds = d["dS_rate"][i] - d["dS_rate"][j]
            concordant += int(dg * ds > 0)
    return concordant, tested


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = (
        sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "results", "h6", "ring.npz")
    )
    d = np.load(path)
    concordant, tested = concordance(d)
    failed = int((~d["ok"]).sum())
    C = concordant / tested if tested else float("nan")
    if failed > 3 or not tested:
        verdict = "inconclusive"
    elif C >= 0.8:
        verdict = "supported"
    elif C < 0.6:
        verdict = "refuted"
    else:
        verdict = "inconclusive"
    out = dict(
        provenance=json.loads(str(d["provenance"])),
        concordant=concordant,
        tested=tested,
        C=C,
        failed_runs=failed,
        verdict=verdict,
    )
    dest = os.path.join(os.path.dirname(path), "h6_verdict.json")
    with open(dest, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(
        f"H6: {concordant}/{tested} concordant pairs (C = {C:.3f}), "
        f"{failed} failed runs -> {verdict}"
    )
    print("wrote", dest)


if __name__ == "__main__":
    main()
