"""
The bond-dimension-2 family of Ho et al. (2019), in a simple numerical form.

Ansatz ("projected product state"): on a chain of N sites, two-site unit cell (even, odd),
    ψ(s) ∝ Π_j a_j(s_j),   a_j(0) = cos θ_{p(j)},   a_j(1) = -i sin θ_{p(j)},
restricted to configurations with no two adjacent 1s; p(j) = "e" if j is even, "o" otherwise.
It is an MPS of bond dimension 2 (the bond index remembers the occupation of the previous site).
    Néel |1010...>          <->  (θ_e, θ_o) = (π/2, 0)
    shifted Néel |0101...>  <->  (θ_e, θ_o) = (0, π/2)

Equations of motion. Caution: on this family the energy <H> vanishes identically (two
configurations connected by H have amplitudes whose ratio is purely imaginary, i cot θ),
so the Lagrangian form "F θ̇ = ∇E" gives no dynamics. We instead project the Schrödinger
equation onto the tangent space (McLachlan's principle):
    minimize || Σ_j θ̇_j ∂_j ψ_⊥ + i (H - E) ψ ||  over real θ̇,
i.e.  G θ̇ = b,  G_ij = Re <∂_i ψ_⊥|∂_j ψ_⊥>,  b_j = Im <∂_j ψ_⊥| H ψ>.
At the Néel point ∂_o ψ = 0 (exciting an odd site requires both even neighbours in the ground
state), so G is singular and we solve by least squares. The residual r of this projection is
the "leakage" out of the family (method `leakage`).
Derivatives are central finite differences: slow but transparent.
"""

import exact
import numpy as np


class Chi2Family:
    def __init__(self, N, pbc=True, mu3=0.0):
        self.N = N
        self.H, self.states, self.index = exact.hamiltonian(N, pbc, mu3)
        bits = np.array([[(s >> j) & 1 for j in range(N)] for s in self.states])
        even, odd = bits[:, 0::2], bits[:, 1::2]
        # numbers of excited / ground even and odd sites in each configuration
        self.n1e, self.n0e = even.sum(1), (1 - even).sum(1)
        self.n1o, self.n0o = odd.sum(1), (1 - odd).sum(1)

    def state(self, th):
        """Normalized vector ψ(θ_e, θ_o) in the constrained basis."""
        te, to = th
        amp = (
            np.cos(te) ** self.n0e
            * (-1j * np.sin(te)) ** self.n1e
            * np.cos(to) ** self.n0o
            * (-1j * np.sin(to)) ** self.n1o
        )
        return amp / np.linalg.norm(amp)

    def energy(self, th):
        psi = self.state(th)
        return float(np.real(psi.conj() @ (self.H @ psi)))

    def tangent(self, th, h=1e-6):
        """Derivatives ∂_e ψ and ∂_o ψ by central differences."""
        out = []
        for i in range(2):
            dp = np.array(th, float)
            dm = np.array(th, float)
            dp[i] += h
            dm[i] -= h
            out.append((self.state(dp) - self.state(dm)) / (2 * h))
        return out

    def _projected(self, th):
        psi = self.state(th)
        T = [d - (psi.conj() @ d) * psi for d in self.tangent(th)]
        Hpsi = self.H @ psi
        E = float(np.real(psi.conj() @ Hpsi))
        return psi, T, Hpsi, E

    def velocity(self, th):
        psi, T, Hpsi, E = self._projected(th)
        G = np.array([[np.real(a.conj() @ b) for b in T] for a in T])
        b = np.array([np.imag(a.conj() @ Hpsi) for a in T])
        return np.linalg.lstsq(G, b, rcond=1e-10)[0]

    def leakage(self, th):
        """Leakage rate γ = || Σ_j θ̇_j ∂_j ψ + i H ψ || / √N  (research plan v2.0, section 3.1).

        This is the literature convention (a norm, not squared), per site. It is the part of the
        Schrödinger velocity that the family cannot follow. On this family ⟨ψ|∂_j ψ⟩ = 0 and
        ⟨H⟩ = 0, so this residual equals the McLachlan residual minimized by `velocity`.
        """
        psi = self.state(th)
        d = self.tangent(th)
        v = self.velocity(th)
        r = v[0] * d[0] + v[1] * d[1] + 1j * (self.H @ psi)
        return float(np.linalg.norm(r)) / np.sqrt(self.N)


def rk4(f, y0, dt, n):
    """Fixed-step fourth-order Runge-Kutta integrator."""
    ys = [np.array(y0, float)]
    for _ in range(n):
        y = ys[-1]
        k1 = f(y)
        k2 = f(y + dt / 2 * k1)
        k3 = f(y + dt / 2 * k2)
        k4 = f(y + dt * k3)
        ys.append(y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
    return np.array(ys)


def schmidt_open_chain(th, N=20):
    """Schmidt spectra of the ansatz on an open chain, at the two central cuts (rank ≤ 2)."""
    fam = Chi2Family(N, pbc=False)
    psi = fam.state(th)
    res = {}
    for L in (N // 2, N // 2 + 1):
        lam = exact.schmidt_values(psi, exact.cut_maps(fam.states, N, L))
        last = "odd" if (L - 1) % 2 else "even"
        res[f"after {last} site"] = lam[:2]
    return res
