"""The H6 analysis gives the expected verdict on synthetic data (never on real data)."""

import json

import analyze_h6
import numpy as np


def fake(path, sign, fail=0):
    mus = (-0.10, -0.05, 0.0, 0.05, 0.10, 0.15, 0.20, 0.025, 0.075, 0.125)
    N = np.repeat([16, 18, 20], len(mus))
    mu3 = np.tile(mus, 3)
    g = 0.03 + 0.2 * (mu3 + 0.2) + 0.001 * N  # no ties
    ok = np.ones(len(N), bool)
    ok[:fail] = False
    np.savez(
        path,
        N=N,
        mu3=mu3,
        ok=ok,
        g_late=g,
        dS_rate=sign * g,
        provenance=json.dumps({"commit": "test"}),
    )


def verdict(tmp_path, monkeypatch, sign, fail=0):
    path = tmp_path / "ring.npz"
    fake(path, sign, fail)
    monkeypatch.setattr("sys.argv", ["analyze_h6.py", str(path)])
    analyze_h6.main()
    return json.load(open(tmp_path / "h6_verdict.json"))


def test_verdicts(tmp_path, monkeypatch):
    assert verdict(tmp_path, monkeypatch, +1)["verdict"] == "supported"
    assert verdict(tmp_path, monkeypatch, -1)["verdict"] == "refuted"
    assert verdict(tmp_path, monkeypatch, +1, fail=4)["verdict"] == "inconclusive"
    assert verdict(tmp_path, monkeypatch, +1)["tested"] == 2 * (3 * 7 + 3) + 45
