# STIGMA: research plan

**Version 1.0, draft of 2026-12-11. Status: awaiting team approval, then frozen.**
Freezing means: this file is committed and tagged `plan-v1.0` in git *before* any confirmatory
simulation is run. After that, the research question, hypotheses, predictions, thresholds and
analysis below may only change through a dated amendment (section 9) that says what changed and
why. Analyses not listed here are reported as *exploratory*.

---

## 1. Research question

> **For quantum many-body scar dynamics in the PXP model, do Clifford-augmented matrix product
> state methods (CA-TDVP) extend the time over which a simulation stays reliable, at equal
> computational cost, compared with standard TDVP, and which property of the quantum state,
> computable without running the hybrid method, predicts the size of that gain?**

Sub-questions:

- **Q1 (gain).** Is there a gain, is it specific to scars, and how does it scale with system size
  and bond dimension?
- **Q2 (predictor).** Which candidate quantity (section 4.3) tracks the part of the entanglement
  that Clifford circuits can remove?
- **Q3 (mechanism).** Does the Rydberg blockade itself limit what Clifford circuits can remove,
  and can this be proven?

## 2. Background and what motivates the hypotheses

### 2.1 Literature (read in full; see the state-of-the-art documents)

- Scar revivals come from a tower of nearly equally spaced eigenstates and from an unstable
  periodic orbit in a bond-dimension-2 family of MPS; leakage out of that family damps the
  revivals (Turner et al. 2018; Ho et al. 2019).
- Scar states carry high magic, especially nonlocal magic, while being weakly entangled
  (Smith et al. 2025; Ebner et al. 2026; Liu et al. 2026). A flat Schmidt spectrum whose rank is
  not a power of 2 necessarily carries nonlocal magic (Ebner et al. 2026).
- CA-TDVP removes much short-time entanglement after quenches, less at long times
  (Qian et al. 2025; Mello et al. 2025). Clifford circuits fully disentangle states produced with
  up to about N non-Clifford gates (Fux et al. 2025); beyond that, three regimes appear and larger
  or deeper Clifford circuits do not help much (Masot-Llima et al. 2026).
- The only hybrid simulation of scars is on AKLT scars: error comparable to a standard MPS of about
  twice the bond dimension, short times, no cost comparison, no magic predictor (Nakhl et al. 2026).
- Nonlocal magic is bounded by entanglement-spectrum anti-flatness from below and by Schmidt rank
  from above (Cao et al. 2025); averaged over Clifford orbits, anti-flatness is proportional to the
  linear SRE (Tirrito et al. 2024).

### 2.2 Pilot results (exploratory, disclosed because they shaped the hypotheses)

From `docs/logbook.md`, 2026-12-11:

1. Néel dynamics is already about 3 times cheaper for a standard MPS than the thermalizing
   polarized state (mean bond dimension 31 vs 91 at error 10⁻⁴, N = 22, t ≤ 20).
2. Single-cut trace-distance nonlocal magic rises from revival to revival (0.23 → 0.53) but
   **saturates near 0.5** for both initial states: it does not track MPS cost.
3. Along the χ = 2 orbit, the state is almost a product at every cut (λ₁ ≥ 0.973): all the
   simulation difficulty comes from leakage out of the family.
4. At late times the bond dimension needed for error 10⁻⁸ equals the full dimension of the
   constrained half-chain space: **21, 34, 55, 89, 144, 233 for N = 12, …, 22: Fibonacci numbers,
   never powers of 2.**

Observation 4 is the seed of hypothesis H4.

## 3. Hypotheses and pre-registered predictions

Each hypothesis has a prediction with a threshold, and a statement of what would refute it.
Simulations are deterministic; "uncertainty" means sensitivity to numerical parameters, handled by
the robustness checks of section 6.3.

### H1: The hybrid gain exists and is scar-specific

- **Prediction.** For PXP from Néel, the equal-cost gain satisfies G_cost ≥ 1.2 for every
  N ∈ {24, 28, 32, 36, 40} and both thresholds ε ∈ {10⁻³, 10⁻²}; for the polarized state,
  G_cost ≤ 1.1.
- **Refuted if** G_cost(Néel) < 1.05 for a majority of (N, ε), or if G_cost(polarized) ≥ G_cost(Néel)
  for a majority of (N, ε).
- **Why we expect it.** Scars are weakly entangled but highly magic; part of their entanglement
  should be stabilizer-like. Weak expectation: pilot result 1 shows standard MPS is already efficient,
  so the margin for improvement may be small.

### H2: The gain is bounded

- **Prediction.** At fixed N = 32 and ε = 10⁻², the gain at equal bond dimension does not keep
  growing with χ: G_χ(χ = 256) / G_χ(χ = 64) < 1.25.
- **Refuted if** that ratio is ≥ 1.25 and the trend is still increasing at χ = 256.
- **Why.** Once leakage has produced more than about N effective non-Clifford rotations, Clifford
  disentangling enters the saturating regimes of Masot-Llima et al. (2026); pilot result 3 says the
  hard part of the state is generic leakage, not the orbit.

### H3: A cheap predictor exists, and it is not single-cut nonlocal magic

The target quantity is the **Clifford-removable entanglement fraction**
f(t) = 1 − S_res(t) / S(t), where S is the half-chain entanglement of the exact state and S_res the
half-chain entanglement left after the CAMPS Clifford sweep (an NSEE-type quantity), computed on
exact states for N ≤ 22.

- **Prediction (negative, from pilot result 2).** Single-cut nonlocal magic (P2) has
  |Spearman ρ| < 0.5 with f across the pooled dataset (section 5.2).
- **Prediction (comparative, no direction pre-specified between P1, P3, P4).** At least one of the
  candidates P1 (SRE density), P3 (entanglement anti-flatness), P4 (non-dyadic weight, new) reaches
  |ρ| ≥ 0.7 with f. We pre-register that we will report all four correlations, and name the best one
  only if it beats the second best by Δρ ≥ 0.1; otherwise we report a tie.
- **Refuted if** no candidate reaches |ρ| ≥ 0.7.
- **Then, check the predictor predicts the gain.** The best predictor's time average over [0, t*]
  must rank the initial states of section 5.2 in the same order as their measured G_cost
  (Kendall τ ≥ 0.6).

### H4: The blockade sets a floor on nonlocal magic (theory, original)

- **Statement to prove.** For any pure state in the blockaded subspace of an open chain, cut after
  site L, whose Schmidt rank equals the constrained dimension F(L+2) (a power of 2 only for
  L = 1 and L = 4, since the only Fibonacci numbers that are powers of 2 are 1, 2 and 8) and whose spectrum is within trace distance δ of flat, the trace-distance nonlocal magic satisfies
  M_NL ≥ m(F(L+2)) − O(δ), where m(r) is the nonlocal magic of a flat rank-r spectrum
  (m(r) > 0 iff r is not a power of 2; m(3) = 0.577).
  Closed form: m(r) = √(1 − 2^⌊log₂ r⌋ / r). The floor is not monotonic in L: it is small when
  F(L+2) sits just above a power of 2 (m(34) = 0.24) and large otherwise (m(21) = 0.49,
  m(55) = 0.65). This non-monotonic pattern is itself a sharp, testable signature.
- **Numerical prediction.** In the exact dynamics (N ≤ 22), whenever the Schmidt rank saturates
  F(L+2), M_NL stays above m(F(L+2)) minus the computed δ-correction, for both initial states.
- **Comparative prediction (the physical claim).** At matched half-chain entanglement S, the
  Clifford-removable fraction f is lower for blockaded PXP states than for an unconstrained control
  (mixed-field Ising chain quenched from a product state), in at least 80 % of matched pairs.
- **Refuted if** the comparative prediction fails (f_PXP ≥ f_control in more than 50 % of pairs).
  The proof part stands or falls on its own.
- **Inspired by:** Ebner et al. 2026 (non-dyadic flat spectra) and pilot result 4.

### H5: Exploratory (not confirmatory): leakage controls reliability

We will measure the integrated leakage of the χ = 2 family along the exact trajectory and report its
relation to t* for both methods, without a pre-set threshold. Reformulated theory track T2: magic and
entanglement of the leaked component to first order around the orbit.

## 4. Definitions (operational)

### 4.1 Reliability

- Error: e(t) = 1 − |⟨ψ_exact(t)|ψ_sim(t)⟩|² for N ≤ 26 (exact Krylov reference); for N > 26,
  e(t) = 1 − |⟨ψ_χ(t)|ψ_2χ(t)⟩|² (convergence in bond dimension).
- Reliable time t*(ε) = first time with e(t) > ε. Thresholds ε ∈ {10⁻³, 10⁻²}. Horizon t ≤ 30.
- Secondary observable check: the staggered density ⟨Z_even − Z_odd⟩ within 10⁻² of the reference.

### 4.2 Cost and gain

- Cost = wall-clock time to reach t* (same machine, `BLAS.set_num_threads(1)`, same dt, same
  truncation cutoff, median of 3 repeats). Peak memory is reported alongside.
- G_χ = t*(CA-TDVP, χ) / t*(TDVP, χ) at equal maximal bond dimension.
- G_cost = t*(CA-TDVP, χ_CA) / t*(TDVP, χ_T), where χ_T is chosen so that the TDVP run costs as much
  as the CA-TDVP run (interpolated on the grid χ ∈ {16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512}).
  **G_cost is the headline quantity.**

### 4.3 Candidate predictors (all computed from the exact or TDVP state, never from CA-TDVP)

| | Name | Definition | Source |
|---|---|---|---|
| P1 | SRE density | M₂(t)/N; exact for N ≤ 12, MPS method for larger N | Leone et al. 2022; Haug & Piroli 2023 |
| P2 | Single-cut nonlocal magic | √(1 − max_k F_k), F_k = (Σ_{i≤2^k} √λ_i)²/2^k | Cao et al. 2025; Ebner et al. 2026 |
| P3 | Entanglement anti-flatness | Tr ρ_A³ − (Tr ρ_A²)² at the central cut | Tirrito et al. 2024 |
| P4 | Non-dyadic weight (new) | min_k ‖λ − λ^(k)‖₁, distance of the spectrum to the best flat rank-2^k spectrum, multiplied by S so that it scales with entanglement | this work, from H4 |

P4 is our original candidate: it is zero exactly when a local Clifford could flatten the spectrum
into Bell pairs, and it is designed to grow with entanglement, unlike P2.

## 5. Systems and initial states

### 5.1 Main system

PXP chain, open boundaries, even N; H = Σ P X P, Ω = 1.

### 5.2 Initial states (the pooled dataset for H3)

1. Néel |1010…⟩: scar, main case.
2. Polarized |000…⟩: thermalizing, **negative control**.
3. The ScarFinder initial state for PXP (Ren et al. 2025): near-perfect revivals; a "stronger scar".
4. Five random product states in the blockaded subspace (fixed seeds 1–5): generic states.
5. Points along the χ = 2 orbit used as initial states (θ_e, θ_o at t = 1.2 and t = 2.4).

### 5.3 Controls and benchmarks

- **Positive control (sanity of our CA-TDVP).** A product state evolved by C† H_Ising C with C a
  fixed random Clifford circuit of depth 4 (seed 1): CA-TDVP must recover G_χ ≥ 5. If it does not,
  the implementation is wrong and no result is reported.
- **Literature benchmark.** Reproduce the qualitative XXZ result of Qian et al. (2025) (same precision
  at 2–3 times smaller χ) before running any PXP simulation.
- **Unconstrained comparison for H4.** Mixed-field Ising chain (h_x = 0.9045, h_z = 0.809) quenched
  from |000…⟩, matched to PXP states by half-chain entropy.

## 6. Analysis plan

### 6.1 Order of work (confirmatory runs start only after steps 1–3 pass)

1. Julia tests pass (`Pkg.test()`), agreeing with the Python reference.
2. Standard TDVP matches exact evolution (infidelity < 10⁻⁸ for t ≤ 10 at large χ, N = 16).
3. Positive control and XXZ benchmark pass.
4. Confirmatory runs: H3 and H4 numerics on exact states (N ≤ 22), then H1/H2 on N = 24–40.

### 6.2 Statistics

- Correlations: Spearman ρ over the pooled time series (all initial states of 5.2, times on a grid
  of step 0.5, N ∈ {16, 18, 20, 22}). Because time points are not independent, we report ρ together
  with a block bootstrap over initial states (1000 resamples) and use the bootstrap 5th percentile
  in the threshold tests.
- No p-value hunting: the thresholds of section 3 are the only tests. Every other number is
  descriptive.

### 6.3 Robustness checks (a result counts only if it survives all of them)

- Halving dt changes t* by less than 5 %.
- Tightening the truncation cutoff by 10× changes t* by less than 5 %.
- Results hold for both ε values.
- Clifford search: 720 gates vs 20 classes give the same S_res to 10⁻⁸.

## 7. Possible outcomes and the paper each one gives

| Outcome | Paper |
|---|---|
| H1 and H3 supported | "Which magic predicts when Clifford-augmented MPS help: the case of quantum many-body scars" |
| H1 refuted, H4 supported | "Blockade-induced nonlocal magic makes quantum many-body scars resist Clifford disentangling" (theorem + numerics) |
| H1 supported, H3 refuted | A careful equal-cost benchmark of CA-TDVP on scars, with a negative result on predictors |
| Everything refuted | A short benchmark note: CA-TDVP gives no equal-cost advantage on PXP scars, with the reasons |

Every outcome is reported. A negative result is a result.

## 8. Original directions drawn from the 2025–2026 papers

1. **Fibonacci ranks and non-dyadic spectra (H4).** Combines Ebner et al.'s non-power-of-2 result
   with the blockade: the constrained half-chain dimension is a Fibonacci number, so Clifford-based
   disentangling cannot reach a flat spectrum once the rank saturates.
2. **Equal-cost methodology.** No published hybrid study compares at equal wall-clock cost
   (Qian, Mello, Nakhl compare bond dimensions); we make G_cost the headline.
3. **A predictor that scales with entanglement (P4).** Addresses the saturation of single-cut
   nonlocal magic that our pilot found.
4. **Circuit-budget null model.** Trotterized PXP is a sequence of Pauli rotations of angle dt/4
   (4 per site and step), so the accumulated rotation angle per site grows as Ω t for every
   initial state. Masot-Llima et al. relate disentangling regimes to rotation counts and angles.
   If CA-TDVP breakdown were set by this budget alone, G would not depend on the initial state;
   H1's scar-specificity therefore tests the budget model directly.
5. **Leakage-resolved theory (H5).** Builds on Ho et al.'s orbit and our pilot result 3.
6. **Stabilizer scars as a contrast (optional).** Hartse et al. (2025) and Gupta et al. (2026)
   found scars that are exact stabilizer states; if time allows, they provide a scar family where
   G should be very large, the opposite end from PXP.

## 9. Amendments

Format: the date, what changed, why, and whether any confirmatory data had been seen.

*(none yet)*

## 10. Timeline (indicative)

| Weeks | Work |
|---|---|
| 1–2 | Julia set-up, tests, TDVP validation |
| 3–4 | Cliffords, CAMPS, positive control, XXZ benchmark |
| 5–6 | H3/H4 numerics on exact states; H4 proof attempt |
| 7–9 | H1/H2 production runs (cluster if available) |
| 10–12 | Analysis, figures, writing |
