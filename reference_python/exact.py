"""
Exact reference for the PXP model.

Convention (used throughout STIGMA):
    H = Ω Σ_j P_{j-1} X_j P_{j+1},   P = |0><0|,   Ω = 1,   ħ = 1.
Ho et al. (2019) write Ω Σ P S^x P with S^x = X/2: their times are twice ours.

We work in the basis of configurations with no two adjacent 1s (the "constrained basis").
A basis state is an integer whose bit j is the occupation of site j (1 = Rydberg).
"""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply

# ----------------------------------------------------------------------------- basis


def is_allowed(s, N, pbc):
    """True if configuration s has no two adjacent 1s."""
    if s & (s >> 1):
        return False
    if pbc and N > 2 and (s & 1) and (s >> (N - 1)) & 1:
        return False
    return True


def basis(N, pbc=False):
    """Sorted list of allowed configurations, and the map configuration -> index."""
    states = [s for s in range(1 << N) if is_allowed(s, N, pbc)]
    index = {s: i for i, s in enumerate(states)}
    return states, index


# ----------------------------------------------------------------------- Hamiltonian


def hamiltonian(N, pbc=False, mu3=0.0):
    """H = Σ_j P X P (+ the μ3 deformation) as a sparse matrix in the constrained basis.

    Flipping site j is allowed if and only if the resulting configuration is still allowed:
    this is exactly the action of P_{j-1} X_j P_{j+1} on the constrained basis.

    The deformation of Michailidis et al. (PRX 10, 011055, 2020) is
        μ3 Σ_i P_{i-2} (σ+_{i-1} σ-_i σ+_{i+1} + h.c.) P_{i+2},   σ+ = |1><0|,
    i.e. 010 <-> 101 on sites (i-1, i, i+1) when sites i-2 and i+2 are in the ground state.
    On an open chain, a projector on a site outside the chain is dropped.
    """
    states, index = basis(N, pbc)
    rows, cols, vals = [], [], []
    for i, s in enumerate(states):
        for j in range(N):
            k = index.get(s ^ (1 << j))
            if k is not None:
                rows.append(k)
                cols.append(i)
                vals.append(1.0)
    if mu3 != 0.0:
        for i, s in enumerate(states):
            for c in range(N):
                sites = [c - 1, c, c + 1]
                if not pbc and (sites[0] < 0 or sites[2] >= N):
                    continue
                sites = [x % N for x in sites]
                pattern = tuple((s >> x) & 1 for x in sites)
                if pattern not in ((0, 1, 0), (1, 0, 1)):
                    continue
                outer = [c - 2, c + 2]
                if pbc:
                    outer = [x % N for x in outer]
                if any(0 <= x < N and (s >> x) & 1 for x in outer):
                    continue
                k = index.get(s ^ sum(1 << x for x in sites))
                if k is not None:
                    rows.append(k)
                    cols.append(i)
                    vals.append(mu3)
    D = len(states)
    H = sp.csr_matrix((vals, (rows, cols)), shape=(D, D))
    return H, states, index


# -------------------------------------------------------------------- initial states


def neel(N, states_index):
    """Néel state |1010...>: even sites excited (site 0 = bit 0)."""
    s = sum(1 << j for j in range(0, N, 2))
    v = np.zeros(len(states_index), dtype=complex)
    v[states_index[s]] = 1.0
    return v


def polarized(N, states_index):
    """All atoms in the ground state |0000...>."""
    v = np.zeros(len(states_index), dtype=complex)
    v[states_index[0]] = 1.0
    return v


# ------------------------------------------------------------------------- dynamics


def evolve(H, psi0, times):
    """States exp(-iHt)|ψ0> on a regular time grid; array of shape (n_times, D)."""
    times = np.asarray(times)
    dt = times[1] - times[0]
    assert np.allclose(np.diff(times), dt), "regular time grid expected"
    return expm_multiply(
        -1j * H, psi0, start=times[0], stop=times[-1], num=len(times), endpoint=True
    )


def fidelity(psi0, psis):
    """|<ψ0|ψ(t)>|² at each time."""
    return np.abs(psis @ psi0.conj()) ** 2


# -------------------------------------------------------------------------- Schmidt


def cut_maps(states, N, L):
    """For the cut between sites L-1 and L: left and right indices of every basis state.

    Left = bits 0..L-1, right = bits L..N-1. Only configurations that actually occur are
    numbered, so the Schmidt matrix stays small.
    """
    left = [s & ((1 << L) - 1) for s in states]
    right = [s >> L for s in states]
    lkeys = {v: i for i, v in enumerate(sorted(set(left)))}
    rkeys = {v: i for i, v in enumerate(sorted(set(right)))}
    li = np.array([lkeys[v] for v in left])
    ri = np.array([rkeys[v] for v in right])
    return li, ri, len(lkeys), len(rkeys)


def schmidt_values(psi, maps):
    """Schmidt weights λ_1 ≥ λ_2 ≥ ... (summing to 1) for the left / right qubit bipartition."""
    li, ri, nl, nr = maps
    M = np.zeros((nl, nr), dtype=complex)
    M[li, ri] = psi
    lam = np.linalg.svd(M, compute_uv=False) ** 2
    return lam / lam.sum()


def entropy(lam, eps=1e-15):
    """Von Neumann entropy (natural log)."""
    lam = lam[lam > eps]
    return float(-(lam * np.log(lam)).sum())


def chi_needed(lam, eps):
    """Smallest number of Schmidt values keeping a weight ≥ 1 - eps.

    This is the bond dimension an MPS would need at this cut for a truncation error eps:
    the direct measure of MPS cost.
    """
    return int(np.searchsorted(np.cumsum(lam), 1.0 - eps) + 1)
