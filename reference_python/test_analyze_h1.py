"""The H1 analysis recovers a known exponent from synthetic data (never from real data)."""

import json

import analyze_h1
import numpy as np


def fake_npz(path, alpha, n_states=12):
    t = np.arange(0, 10.0001, 0.05)
    gbars = np.linspace(0.04, 0.09, n_states)
    out = {
        "labels": np.array([f"s{i}" for i in range(n_states)]),
        "keep_ranks": np.array([2, 4, 8, 16, 32, 64]),
        "provenance": json.dumps({"commit": "test"}),
    }
    for i, g in enumerate(gbars):
        out[f"s{i}|N20|t"] = t
        out[f"s{i}|N20|Lambda"] = g * t
        # tail beyond rank r grows like (t / t0)^4 * 10^-3 / r, with t0 ∝ g^-alpha
        t0 = 2.0 * (g / 0.06) ** (-alpha)  # between about 1 and 5
        out[f"s{i}|N20|tails"] = np.array(
            [[1e-3 * (x / t0) ** 4 / r for r in (2, 4, 8, 16, 32, 64)] for x in t]
        )
    np.savez(path, **out)


def test_recovers_alpha(tmp_path, monkeypatch):
    for alpha in (1.0, 2.0):
        path = tmp_path / f"fake{alpha}.npz"
        fake_npz(path, alpha)
        monkeypatch.setattr("sys.argv", ["analyze_h1.py", str(path)])
        analyze_h1.main()
        res = json.load(open(tmp_path / "h1_verdicts.json"))
        fitted = [r["alpha"] for r in res["pairs"].values() if "alpha" in r]
        assert fitted and all(abs(a - alpha) < 0.05 for a in fitted)
        assert res["verdict"] == ("supported" if alpha == 1.0 else "refuted")
