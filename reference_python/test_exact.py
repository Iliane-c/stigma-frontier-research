"""Tests for the exact PXP Hamiltonian, with and without the μ3 deformation.

Run with: python test_exact.py
"""

import exact
import numpy as np

I2, X = np.eye(2), np.array([[0.0, 1.0], [1.0, 0.0]])
P = np.diag([1.0, 0.0])  # ground-state projector
SP = np.array([[0.0, 0.0], [1.0, 0.0]])  # σ+ = |1><0|
SM = SP.T


def dense(N, pbc, mu3):
    """Same Hamiltonian built from Kronecker products on the full 2^N space (site j = bit j)."""

    def op(d):
        M = np.array([[1.0]])
        for j in range(N):
            M = np.kron(d.get(j, I2), M)
        return M

    def neighbours(d, sites):
        for o in sites:
            if pbc:
                d[o % N] = P
            elif 0 <= o < N:
                d[o] = P
        return d

    H = sum(op(neighbours({j: X}, (j - 1, j + 1))) for j in range(N))
    for c in range(N):
        if not pbc and (c - 1 < 0 or c + 1 >= N):
            continue
        for a, b in ((SP, SM), (SM, SP)):
            d = neighbours({(c - 1) % N: a, c % N: b, (c + 1) % N: a}, (c - 2, c + 2))
            H = H + mu3 * op(d)
    return H


def test_matches_dense():
    for pbc in (False, True):
        for mu3 in (0.0, 0.3):
            Hs, states, _ = exact.hamiltonian(8, pbc, mu3)
            Hd = dense(8, pbc, mu3)[np.ix_(states, states)]
            assert np.allclose(Hs.toarray(), Hd)
            assert abs(Hs - Hs.T).max() < 1e-14


def test_first_revival():
    """First revival from Néel, N = 16 ring, μ3 = 0: t = 4.79, F = 0.799."""
    H, _, idx = exact.hamiltonian(16, True)
    v = exact.neel(16, idx)
    ts = np.linspace(0, 7, 701)
    F = exact.fidelity(v, exact.evolve(H, v, ts))
    k = np.argmax(np.where(ts > 3, F, 0))
    assert abs(ts[k] - 4.79) < 0.02 and abs(F[k] - 0.799) < 1e-3


if __name__ == "__main__":
    test_matches_dense()
    test_first_revival()
    print("all exact tests pass")
