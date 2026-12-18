"""
Exploratory (research plan, section 9.4): where along the chain does the leakage come from?

The leakage vector r = Σ_p θ̇_p ∂_p φ + iHφ is split into site contributions
    ρ_j = θ̇_{p(j)} T_j + i h_j φ ,     Σ_j ρ_j = r ,
with h_j the terms of H centred on site j and T_j the derivative with respect to the angle of
site j alone (projected orthogonally to φ). From these: the share of |r|² carried by the edges,
and the local leakage near the central cut, γ_loc,ℓ = ||Σ_{|j - c| ≤ ℓ} ρ_j|| (not divided by √N).

Uses the orbits stored in results/phase1.npz (N = 20, every 0.05).
Writes results/local_leakage.npz.
"""

import os

import numpy as np
import rigor
import scipy.sparse as sp
from chi2 import Chi2Family

N = 20
L = N // 2  # cut between sites L-1 and L
EDGE = 3  # sites counted as edge on each side
ELLS = (1, 2, 4)
SKIP = ("off_+0.0_+0.2", "off_+0.0_-0.2", "orbit_t2.4")  # duplicates of Néel (logbook)


def local_terms(N, mu3, states, index):
    """Sparse matrices h_j: the PXP flip at j plus the μ3 term centred on j (open chain)."""
    D = len(states)
    terms = []
    for j in range(N):
        rows, cols, vals = [], [], []
        for i, s in enumerate(states):
            k = index.get(s ^ (1 << j))
            if k is not None:
                rows.append(k), cols.append(i), vals.append(1.0)
            if mu3 != 0.0 and 0 < j < N - 1:
                pattern = tuple((s >> x) & 1 for x in (j - 1, j, j + 1))
                outer_free = all(not (0 <= x < N and (s >> x) & 1) for x in (j - 2, j + 2))
                if pattern in ((0, 1, 0), (1, 0, 1)) and outer_free:
                    k = index.get(s ^ (7 << (j - 1)))
                    if k is not None:
                        rows.append(k), cols.append(i), vals.append(mu3)
        terms.append(sp.csr_matrix((vals, (rows, cols)), shape=(D, D)))
    return terms


def site_tangents(bits, th):
    """φ and T_j for every site j (projected orthogonally to φ, array (N, D)); bits[s, j]."""
    f = np.empty(bits.shape, complex)
    df = np.empty(bits.shape, complex)
    for j in range(bits.shape[1]):
        x = th[j % 2]
        c, s = np.cos(x), np.sin(x)
        f[:, j] = np.where(bits[:, j], -1j * s, c)
        df[:, j] = np.where(bits[:, j], -1j * c, -s)
    left = np.cumprod(np.hstack([np.ones((len(f), 1)), f[:, :-1]]), axis=1)
    right = np.cumprod(np.hstack([np.ones((len(f), 1)), f[:, ::-1][:, :-1]]), axis=1)[:, ::-1]
    a = left[:, -1] * f[:, -1]
    norm = np.linalg.norm(a)
    phi = a / norm
    T = (left * df * right).T / norm
    T -= np.outer(T @ phi.conj(), phi)
    return phi, T


def main():
    d = np.load(os.path.join(os.path.dirname(__file__), "..", "results", "phase1.npz"))
    labels = [str(x) for x in d["labels"] if str(x) not in SKIP]
    mus = {str(x): float(m) for x, m in zip(d["labels"], d["mu3"])}
    out = {}
    for lab in labels:
        fam = Chi2Family(N, pbc=False, mu3=mus[lab])
        h = local_terms(N, mus[lab], fam.states, fam.index)
        assert abs(sum(h) - fam.H).max() < 1e-12, "local terms must add up to H"
        bits = (np.array(fam.states)[:, None] >> np.arange(N)) & 1
        t, th = d[f"{lab}|N{N}|t"], d[f"{lab}|N{N}|theta"]
        g_tot, edge_share, g_loc = [], [], []
        for x in th:
            phi, T = site_tangents(bits, x)
            _, _, v, gamma = fam.flow(x)
            rho = np.array([v[j % 2] * T[j] + 1j * (h[j] @ phi) for j in range(N)])
            r = rho.sum(0)
            assert abs(np.linalg.norm(r) / np.sqrt(N) - gamma) < 1e-8
            edge = rho[:EDGE].sum(0) + rho[-EDGE:].sum(0)
            g_tot.append(np.linalg.norm(r))
            edge_share.append(np.linalg.norm(edge) ** 2 / np.linalg.norm(r) ** 2)
            g_loc.append([np.linalg.norm(rho[L - ell : L + ell].sum(0)) for ell in ELLS])
        out[f"{lab}|t"] = t
        out[f"{lab}|r_norm"] = np.array(g_tot)
        out[f"{lab}|edge_share"] = np.array(edge_share)
        out[f"{lab}|g_loc"] = np.array(g_loc)
        print(f"{lab:15s} edge share of |r|^2: mean {np.mean(edge_share):.2f}", flush=True)
    out["labels"] = np.array(labels)
    out["ells"] = np.array(ELLS)
    rigor.save_npz(
        os.path.join(os.path.dirname(__file__), "..", "results", "local_leakage.npz"), **out
    )


if __name__ == "__main__":
    main()
