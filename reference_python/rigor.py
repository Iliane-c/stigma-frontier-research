"""
Rigour rules of the research plan (section 9.4 and 9.5) enforced in code.

Hold-out data: initial states and sizes kept unseen during exploration. They may only be computed
in a confirmatory run, which requires
  - the environment variable STIGMA_CONFIRMATORY set to an existing git tag of the plan,
  - a clean working tree (every line of code that produced the result is committed).

Every result file stores its provenance (commit, dirty flag, script, date, versions).
"""

import os
import platform
import subprocess
import sys
from datetime import datetime, timezone

import numpy as np

HOLDOUT_SIZES = (24,)
HOLDOUT_SEEDS = (6, 7, 8, 9, 10)
HOLDOUT_OFFSETS = (-0.1, 0.1)  # family A': offsets around Néel, both angles in this set
HOLDOUT_MU3 = (0.025, 0.075, 0.125)


def _git(*args):
    # --no-optional-locks: a read-only query must never leave a stale .git/index.lock behind
    r = subprocess.run(["git", "--no-optional-locks", *args], capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else ""


def is_holdout(N=None, seed=None, offset=None, mu3=None):
    """True if any of the given parameters belongs to the hold-out set."""
    if N is not None and N in HOLDOUT_SIZES:
        return True
    if seed is not None and seed in HOLDOUT_SEEDS:
        return True
    if offset is not None and all(np.isclose(o, HOLDOUT_OFFSETS).any() for o in offset):
        return True
    if mu3 is not None and np.isclose(mu3, HOLDOUT_MU3).any():
        return True
    return False


def require_access(**params):
    """Raise unless hold-out data may be computed (confirmatory run from a clean, tagged plan)."""
    if not is_holdout(**params):
        return
    tag = os.environ.get("STIGMA_CONFIRMATORY", "")
    if not tag:
        raise PermissionError(f"{params} is hold-out data: set STIGMA_CONFIRMATORY=<plan tag>")
    if not _git("tag", "--list", tag):
        raise PermissionError(f"plan tag {tag!r} does not exist")
    if _git("status", "--porcelain"):
        raise PermissionError("hold-out data needs a clean working tree: commit first")


def require_confirmatory():
    """Raise unless this is a confirmatory run: existing plan tag and a clean working tree."""
    tag = os.environ.get("STIGMA_CONFIRMATORY", "")
    if not tag:
        raise PermissionError("confirmatory run: set STIGMA_CONFIRMATORY=<plan tag>")
    if not _git("tag", "--list", tag):
        raise PermissionError(f"plan tag {tag!r} does not exist")
    if _git("status", "--porcelain"):
        raise PermissionError("confirmatory run needs a clean working tree: commit first")
    return tag


def provenance():
    """Metadata to store with every result file."""
    return {
        "commit": _git("rev-parse", "HEAD"),
        "dirty": bool(_git("status", "--porcelain")),
        "script": os.path.basename(sys.argv[0]),
        "date_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "confirmatory": os.environ.get("STIGMA_CONFIRMATORY", ""),
        "python": platform.python_version(),
        "numpy": np.__version__,
    }


def save_npz(path, **arrays):
    """np.savez with provenance stored under the key 'provenance' (a JSON string)."""
    import json

    np.savez(path, provenance=json.dumps(provenance()), **arrays)
