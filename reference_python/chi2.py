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
Near such points the least-squares cut-off makes θ̇ jump, which stalls adaptive integrators. With
reg > 0 the velocity is the Tikhonov solution (G² + λ²) θ̇ = G b, λ = reg · tr(G) / 2, which is
smooth; it differs from the least-squares one by O((λ/σ)²) where the singular values σ of G are
much larger than λ. reg = 0 (default) keeps the least-squares solution used in phase 1.
Derivatives are exact (product rule), checked against finite differences in the tests.
"""

import exact
import numpy as np


class Chi2Family:
    def __init__(self, N, pbc=True, mu3=0.0, reg=0.0):
        self.N = N
        self.reg = reg
        self.H, self.states, self.index = exact.hamiltonian(N, pbc, mu3)
        bits = np.array([[(s >> j) & 1 for j in range(N)] for s in self.states])
        even, odd = bits[:, 0::2], bits[:, 1::2]
        # numbers of excited / ground even and odd sites in each configuration
        self.n1e, self.n0e = even.sum(1), (1 - even).sum(1)
        self.n1o, self.n0o = odd.sum(1), (1 - odd).sum(1)

    def _amplitudes(self, th):
        """Unnormalized amplitudes a and their derivatives ∂_e a, ∂_o a (product rule).

        On a sublattice, f = cos^n0 (-i sin)^n1 depends only on the counts n0, n1 ≤ N, so the
        powers are read from small tables instead of being computed for every configuration.
        """
        k = np.arange(self.N + 2)

        def factor(x, n0, n1):
            c, s = np.cos(x) ** k, np.sin(x) ** k
            phase = np.array([1, -1j, -1, 1j])[n1 % 4]  # (-i)^n1
            f = phase * c[n0] * s[n1]
            df = phase * (n1 * c[n0 + 1] * s[n1 - 1] - n0 * c[n0 - 1] * s[n1 + 1])
            return f, df

        fe, dfe = factor(th[0], self.n0e, self.n1e)
        fo, dfo = factor(th[1], self.n0o, self.n1o)
        return fe * fo, dfe * fo, fe * dfo

    def state(self, th):
        """Normalized vector ψ(θ_e, θ_o) in the constrained basis."""
        a = self._amplitudes(th)[0]
        return a / np.linalg.norm(a)

    def energy(self, th):
        psi = self.state(th)
        return float(np.real(psi.conj() @ (self.H @ psi)))

    def flow(self, th):
        """Everything at one point of the family, from a single evaluation of the amplitudes.

        Returns ψ, the tangent vectors ∂_e ψ, ∂_o ψ (projected orthogonally to ψ), the McLachlan
        velocity θ̇ (G θ̇ = b, least squares since G is singular at Néel) and the leakage rate
        γ = || Σ_j θ̇_j ∂_j ψ + i H ψ || / √N  (research plan, section 3.1).
        """
        a, da_e, da_o = self._amplitudes(th)
        norm = np.linalg.norm(a)
        psi = a / norm
        T = [(d - (psi.conj() @ d) * psi) / norm for d in (da_e, da_o)]
        Hpsi = self.H @ psi
        G = np.array([[np.real(x.conj() @ y) for y in T] for x in T])
        b = np.array([np.imag(x.conj() @ Hpsi) for x in T])
        if self.reg > 0:
            lam = self.reg * np.trace(G) / 2
            v = np.linalg.solve(G @ G + lam**2 * np.eye(2), G @ b)
        else:
            v = np.linalg.lstsq(G, b, rcond=1e-10)[0]
        gamma = np.linalg.norm(v[0] * T[0] + v[1] * T[1] + 1j * Hpsi) / np.sqrt(self.N)
        return psi, T, v, float(gamma)

    def tangent(self, th):
        return self.flow(th)[1]

    def velocity(self, th):
        return self.flow(th)[2]

    def leakage(self, th):
        return self.flow(th)[3]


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
