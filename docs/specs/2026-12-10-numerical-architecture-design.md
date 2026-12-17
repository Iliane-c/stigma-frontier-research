# STIGMA: Numerical architecture

Date: 2026-12-10 (translated 2026-12-11). Status: approved by the team (development started).
The scientific question, hypotheses and protocol are frozen separately in `docs/research_plan.md`.

## 1. Why this code exists

The code must produce what the paper needs:

1. **The gain G**: how much longer CA-TDVP stays reliable than standard TDVP for PXP dynamics
   from the Néel state, at equal computational cost.
2. **The predictor**: which magic measure best tracks this gain.
3. **Theory checks**: computations on the bond-dimension-2 family (orbit of Ho et al.) and tests of
   the hypotheses about blockade-induced magic.

The code is read by researchers and by a team learning Julia: it must stay simple, read like the
equations, and every result must be checkable by a second route.

## 2. Goals, non-goals, anti-goals

**Goals**
- An exact reference (constrained-space diagonalization / Krylov evolution) up to N ≈ 26–28.
- A standard TDVP and a CA-TDVP sharing the same integrator, so the comparison is fair.
- All candidate magic measures, computable on exact states (small N) and on MPS.
- Experiment scripts that run on a laptop or a cluster and store everything needed to remake a figure.

**Non-goals**
- A general-purpose library reusable by others.
- Two-dimensional models, finite temperature, noise.
- Heavy optimization (GPU, fine-grained parallelism) unless a computation requires it.

**Anti-goals** (what would make the project fail even if the code "works")
- A gain produced by an unfair comparison: different χ at unverified equal cost, different thread
  counts, different error criteria.
- A result that cannot be reproduced: lost parameters or code version.
- Code that only an AI understands.

## 3. Constraints

- **Language:** Julia with ITensors.jl and ITensorMPS.jl (team choice). An independent Python
  reference (`reference_python/`) provides cross-checks.
- **Machines:** development on the cloud workspace (2 cores, 7 GB) once Julia's servers are allowed,
  otherwise on the team's laptop; long series later on a cluster.
- **Target sizes:** N ≤ 40 for MPS, χ ≤ 512; N ≤ 26–28 exact.
- **Boundaries:** MPS runs and their exact reference use open boundaries with even N (TDVP handles
  the wrap-around term of periodic chains poorly). Periodic chains are for tests and literature
  comparison only.

## 4. Approaches considered

| Approach | Pros | Cons |
|---|---|---|
| A. Python + numpy, our own TDVP | Very readable; no heavy dependency | Slower; TDVP to validate entirely ourselves |
| B. Python + TeNPy or quimb | Reliable TDVP immediately | Inserting Cliffords into a large library makes the code hard to read |
| **C. Julia + ITensors (chosen)** | Fast; named indices prevent contraction errors; proven TDVP, DMRG and MPO construction; field standard | New language for the team |

**Choice: C**, because the team wants to learn Julia and because building MPOs from a sum of terms
(OpSum) matches exactly how we handle Cliffords (section 5.3).

## 5. Architecture

### 5.1 Tree

```
stigma-frontier-research/
├── Project.toml, Manifest.toml   # exact package versions (reproducibility)
├── src/
│   ├── Stigma.jl     # main module
│   ├── paulis.jl       # Pauli strings and sums of strings
│   ├── pxp.jl          # PXP Hamiltonian as a Pauli sum; initial states
│   ├── exact.jl        # constrained basis, sparse H, exact evolution, Schmidt spectra
│   ├── clifford.jl     # two-qubit Clifford gates, action on Pauli strings
│   ├── camps.jl        # "Clifford + MPS" state, greedy choice of disentangling gates
│   ├── evolve.jl       # standard TDVP and CA-TDVP, same integrator, timing
│   ├── magic.jl        # SRE, nonlocal magic, NSEE and the new candidates
│   └── chi2.jl         # χ = 2 family of Ho et al.: ansatz, orbit, λ₁(θ), leakage
├── test/               # one test set per src file
├── scripts/            # one experiment = one script, parameters on the command line
├── data/               # raw results (not versioned), one file per run
├── results/            # figures produced by scripts, never by hand
└── docs/               # research plan, logbook, this document
```

Rule: a `src/` file does one thing, stays within a few hundred lines, and every public function
has a test.

### 5.2 Building blocks, in dependency order

1. **`paulis.jl`**: A string is two bit vectors (x, z) and a phase; a sum is a list of
   (coefficient, string). Conversion to an ITensors `OpSum`, hence to an MPO.
2. **`pxp.jl`**: PXP with open and periodic boundaries, written with P = (1 + Z)/2, i.e. 4 strings
   per bulk site. Convention H = Ω Σ P X P (Ho et al.'s factor 1/2 noted in comments).
   States: Néel, polarized.
3. **`exact.jl`**: Basis of configurations with no two adjacent 1s (Fibonacci size), sparse
   Hamiltonian, Krylov evolution, return fidelity, Schmidt spectra at any cut.
4. **`clifford.jl`**: Two-qubit Clifford gates as their action on Paulis (4 × 4 binary
   symplectic matrices plus signs). Two uses: transform a Pauli sum (H → C† H C) and build the
   4 × 4 unitary to apply to an MPS. Enumerate the 720 elements of Sp(4, F₂) (Cliffords up to
   Paulis, 11520/16); since a single-qubit gate applied afterwards does not change entanglement,
   the search can be reduced to 20 classes (11520/24²). Implement the 720, and test that both
   searches give the same minimal entropy. Check the count used by Qian et al. (2024).
5. **`camps.jl`**: A state is a pair (Clifford circuit C, MPS φ) with |ψ⟩ = C|φ⟩. Try all
   candidates on a bond and keep the one minimizing φ's entropy; sweep the chain. Observables:
   ⟨φ| C† O C |φ⟩ with O transformed by `clifford.jl`.
6. **`evolve.jl`**: One TDVP integrator (ITensorMPS: two-site while χ grows, one-site after),
   called either plainly or with a Clifford sweep after each step (CA-TDVP). Each call records
   wall-clock time and memory, with a fixed thread count.
7. **`magic.jl`**: Nonlocal magic from a Schmidt spectrum; exact SRE for N ≤ 12 and MPS SRE by a
   published method; NSEE approximated by φ's entropy after the Clifford sweep; the new candidate
   predictors defined in the research plan.
8. **`chi2.jl`**: χ = 2 ansatz in (θ_e, θ_o), McLachlan projection, orbit, λ₁(θ), leakage.

### 5.3 Why the Hamiltonian is a Pauli sum

A Clifford gate maps every Pauli string to a Pauli string, so the number of Hamiltonian terms does
not change (Qian et al. 2025). Transforming H by a Clifford is then transforming a list of strings,
and ITensors rebuilds the MPO. Short and checkable: on N = 4 we compare with C† H C as matrices.
Cost to watch: strings get longer, so the MPO grows; we record its bond dimension at every step.

### 5.4 Equal-cost comparison

Defined precisely in `docs/research_plan.md` (section "Measurement protocol").

### 5.5 Reproducibility

- Each script takes its parameters on the command line and writes a result file containing the
  parameters, timings, code version (git commit) and date.
- `Manifest.toml` pins package versions.
- Figures are produced only by scripts from `data/`.
- The logbook (`docs/logbook.md`) records every result, every failure and why.

## 6. Tests (how we know it is right)

| Test | Expected value |
|---|---|
| Constrained basis size, N = 16 periodic | 2207 |
| First revival from Néel, N = 16 periodic | t = 4.79, F = 0.799 (Python reference) |
| PXP Pauli sum vs dense matrix, N = 4 to 8 | exact equality |
| C† H C via strings vs matrix product, N = 4 | exact equality |
| Two-qubit Cliffords | 720 elements of Sp(4, F₂); 20 classes up to local gates; same minimal entropy |
| CAMPS state without truncation reproduces the exact state | fidelity 1 to 10⁻¹⁰ |
| TDVP at large χ vs exact, N = 16 | infidelity < 10⁻⁸ for t ≤ 10 |
| SRE of |T⟩^⊗n, of a stabilizer state | n log₂(4/3); 0 |
| Rank-2 nonlocal magic | zero at λ₁ = 1 and 1/2, maximum ≈ 0.383 at λ₁ ≈ 0.854 |
| χ = 2 orbit | return to Néel at t ≈ 4.8 in our convention |

## 7. Decisions taken by Claude (to be checked by the team)

- Rewrite the exact diagonalization in Julia rather than keep only the Python one: it is short,
  and comparing the two is a first cross-validation.
- One TDVP implementation (ITensorMPS) for both methods, rather than writing our own: this
  guarantees a fair comparison.
- Local git repository first; a GitHub repository later if the team wishes.
