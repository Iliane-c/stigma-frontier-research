"""
Linearized fluctuations around the χ = 2 orbit (research plan, section 6, pillar 2).

The exact state is written ψ(t) = φ(t) + δ(t), with φ the TDVP orbit, and δ is kept in the space
of single local excitations of φ:
    δ(t) = Σ_a c_a(t) O_a φ(t),   O_a ∈ {n_j, σ+_j, σ-_j} (flips allowed by the blockade).
δ obeys  δ̇ = -iHδ - r,  r = φ̇ + iHφ the leakage vector, projected onto that space by McLachlan's
principle (least squares on ċ at each time). This is the analogue of linear spin waves around a
classical orbit: the leakage is the source, the mode equations are linear in c.

The prediction is ψ_lin = (φ + δ) / ||φ + δ||, whose Schmidt spectrum gives w_2 and ΔS without
evolving the full state.
"""

import numpy as np
import scipy.sparse as sp


def local_operators(states, index, N):
    """Sparse n_j, σ+_j, σ-_j on the constrained basis (flips only if allowed), 3N matrices."""
    D = len(states)
    ops = []
    for j in range(N):
        bit = 1 << j
        n = sp.diags([float((s >> j) & 1) for s in states], format="csr")
        rows_up, cols_up = [], []
        for i, s in enumerate(states):
            if not s & bit:
                k = index.get(s | bit)
                if k is not None:
                    rows_up.append(k), cols_up.append(i)
        up = sp.csr_matrix((np.ones(len(rows_up)), (rows_up, cols_up)), shape=(D, D))
        ops += [n, up, up.T.tocsr()]
    return ops


class Linearized:
    def __init__(self, fam):
        self.fam = fam
        self.ops = local_operators(fam.states, fam.index, fam.N)

    def rhs(self, th, c):
        """θ̇ and ċ at one time."""
        psi, T, v, _ = self.fam.flow(th)
        H = self.fam.H
        phidot = v[0] * T[0] + v[1] * T[1]
        r = phidot + 1j * (H @ psi)
        B = np.array([op @ psi for op in self.ops]).T
        Bdot = np.array([op @ phidot for op in self.ops]).T
        delta = B @ c
        target = -(Bdot @ c + 1j * (H @ delta) + r)
        cdot = np.linalg.lstsq(B, target, rcond=1e-10)[0]
        return v, cdot

    def evolve(self, th0, dt, n):
        """RK4 for (θ, c) with c(0) = 0; returns θ(t), c(t) on the grid dt * (0..n)."""
        th = np.array(th0, float)
        c = np.zeros(len(self.ops), complex)
        ths, cs = [th.copy()], [c.copy()]
        for _ in range(n):
            k1 = self.rhs(th, c)
            k2 = self.rhs(th + dt / 2 * k1[0], c + dt / 2 * k1[1])
            k3 = self.rhs(th + dt / 2 * k2[0], c + dt / 2 * k2[1])
            k4 = self.rhs(th + dt * k3[0], c + dt * k3[1])
            th = th + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            c = c + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            ths.append(th.copy()), cs.append(c.copy())
        return np.array(ths), np.array(cs)

    def state(self, th, c):
        """ψ_lin = (φ + Σ c_a O_a φ), normalized."""
        phi = self.fam.state(th)
        psi = phi + sum(ca * (op @ phi) for ca, op in zip(c, self.ops))
        return psi / np.linalg.norm(psi)


def excitation_projector(ops, phi, rcond=1e-10):
    """Orthonormal basis Q of span{O_a φ} (rank-revealing, so a basis that degenerates is fine)."""
    B = np.array([op @ phi for op in ops]).T
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    return U[:, s > rcond * s[0]]


def evolve_projected(fam, ops, thetas, dt):
    """δ(t) kept as a vector in span{O_a φ(t)}: midpoint step of δ̇ = -iHδ - r, then projection.

    `thetas` is the orbit on the half-step grid dt/2 * (0..2n). Returns δ on the grid dt * (0..n).
    Unlike `Linearized`, nothing depends on a choice of basis, so the passages of the orbit through
    singular points of the family (Néel, mirrored Néel) are handled.
    """
    H = fam.H

    def phi_r(th):
        psi, T, v, _ = fam.flow(th)
        return psi, v[0] * T[0] + v[1] * T[1] + 1j * (H @ psi)

    n = (len(thetas) - 1) // 2
    delta = np.zeros(H.shape[0], complex)
    out = [delta.copy()]
    _, r0 = phi_r(thetas[0])
    for i in range(n):
        _, r_mid = phi_r(thetas[2 * i + 1])
        phi_new, r_new = phi_r(thetas[2 * i + 2])
        half = delta + dt / 2 * (-1j * (H @ delta) - r0)
        delta = delta + dt * (-1j * (H @ half) - r_mid)
        Q = excitation_projector(ops, phi_new)
        delta = Q @ (Q.conj().T @ delta)
        out.append(delta.copy())
        r0 = r_new
    return np.array(out)
