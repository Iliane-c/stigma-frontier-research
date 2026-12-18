import os

import pytest
import rigor


def test_holdout_membership():
    assert rigor.is_holdout(N=24)
    assert not rigor.is_holdout(N=22)
    assert rigor.is_holdout(seed=7)
    assert not rigor.is_holdout(seed=3)
    assert rigor.is_holdout(offset=(0.1, -0.1))
    assert not rigor.is_holdout(offset=(0.1, 0.2))
    assert rigor.is_holdout(mu3=0.075)
    assert not rigor.is_holdout(mu3=0.10)


def test_holdout_needs_confirmatory_flag(monkeypatch):
    monkeypatch.delenv("STIGMA_CONFIRMATORY", raising=False)
    rigor.require_access(N=20)  # not hold-out: allowed
    with pytest.raises(PermissionError):
        rigor.require_access(N=24)
    monkeypatch.setenv("STIGMA_CONFIRMATORY", "no-such-tag-xyz")
    with pytest.raises(PermissionError):
        rigor.require_access(seed=6)


def test_provenance_fields():
    p = rigor.provenance()
    assert set(p) >= {"commit", "dirty", "script", "date_utc", "python", "numpy"}
    assert os.environ.get("STIGMA_CONFIRMATORY", "") == p["confirmatory"]
