"""Tests for the leakage of the χ = 2 family. Run with: python test_leakage.py"""

import exact
import numpy as np
from chi2 import Chi2Family, rk4


def test_velocity_minimizes_residual():
    """The McLachlan velocity gives the smallest residual among nearby velocities."""
    fam = Chi2Family(10, pbc=False)
    th = np.array([1.2, 0.4])
    psi, d, v = fam.state(th), fam.tangent(th), fam.velocity(th)

    def res(w):
        return np.linalg.norm(w[0] * d[0] + w[1] * d[1] + 1j * (fam.H @ psi))

    best = res(v)
    assert abs(best / np.sqrt(fam.N) - fam.leakage(th)) < 1e-12
    for dv in ([1e-3, 0], [0, 1e-3], [-1e-3, 1e-3]):
        assert res(v + np.array(dv)) >= best - 1e-12


def test_tangent_matches_finite_differences():
    """Exact derivatives agree with central differences, at a generic point and at Néel."""
    fam = Chi2Family(10, pbc=False, mu3=0.1)
    for th in ([1.2, 0.4], [np.pi / 2, 0.0]):
        h = 1e-6
        for i, d in enumerate(fam.tangent(th)):
            e = np.zeros(2)
            e[i] = h
            fd = (fam.state(np.add(th, e)) - fam.state(np.subtract(th, e))) / (2 * h)
            assert np.linalg.norm(d - fd) < 1e-7


def test_bound_holds():
    """|| ψ(t) - φ(t) || ≤ √N Λ(t) along the orbit from Néel, N = 10, t ≤ 3."""
    N, dt, n = 10, 0.01, 300
    fam = Chi2Family(N, pbc=False)
    th = rk4(fam.velocity, [np.pi / 2, 0.0], dt, n)
    gamma = np.array([fam.leakage(x) for x in th])
    Lam = np.concatenate([[0.0], np.cumsum(0.5 * dt * (gamma[1:] + gamma[:-1]))])
    psi = exact.evolve(fam.H, fam.state(th[0]), dt * np.arange(n + 1))
    dist = np.linalg.norm(psi - np.array([fam.state(x) for x in th]), axis=1)
    assert np.all(dist <= np.sqrt(N) * Lam + 1e-9)


if __name__ == "__main__":
    test_velocity_minimizes_residual()
    test_tangent_matches_finite_differences()
    test_bound_holds()
    print("all leakage tests pass")
