# STIGMA: numerical code

Research question (frozen version in `docs/research_plan.md`): for quantum many-body scar
dynamics of the PXP model from the Néel state, do hybrid Clifford + MPS methods (CA-TDVP)
simulate reliably for longer than standard TDVP at equal computational cost, and which
magic measure predicts the gain?

The software architecture is described in `docs/specs/2026-12-10-numerical-architecture-design.md`.

## Layout

```
stigma-frontier-research/
├── Project.toml            # Julia package (exact versions in Manifest.toml after Pkg.add)
├── src/                    # Julia code: one file = one building block
│   ├── Stigma.jl         #   main module
│   ├── paulis.jl           #   Pauli strings, sums of strings          (step 2, written, not yet run)
│   ├── pxp.jl              #   PXP as a Pauli sum, initial states      (step 2, written, not yet run)
│   ├── exact.jl            #   constrained basis, evolution, Schmidt   (step 2, written, not yet run)
│   ├── magic.jl            #   nonlocal magic                          (step 2, written, not yet run)
│   ├── clifford.jl         #   two-qubit Clifford gates                (step 4, to do)
│   ├── camps.jl            #   Clifford + MPS state                    (step 4, to do)
│   ├── evolve.jl           #   TDVP and CA-TDVP                        (steps 3 and 5, to do)
│   └── chi2.jl             #   bond-dimension-2 family                 (to port from Python)
├── test/runtests.jl        # Julia tests; reference values come from the Python code
├── reference_python/       # independent Python reference, already run and validated
│   ├── exact.py            #   same role as src/exact.jl
│   ├── magic.py            #   nonlocal magic, exact SRE (N ≤ 12)
│   ├── chi2.py             #   χ = 2 family: orbit, leakage
│   └── study_exact.py      #   exact dynamics study (N = 12 to 22)
├── results/                # figures and data produced by the scripts
└── docs/
    ├── research_plan.md    # frozen research question, hypotheses, protocol
    ├── logbook.md          # results, failures, decisions, dated
    └── specs/              # software design
```

## Running

Python reference:

```bash
cd reference_python
python study_exact.py          # about 40 s, writes exact_study.npz
```

Julia (once Julia is installed):

```bash
julia --project -e 'using Pkg; Pkg.add(["ITensors", "ITensorMPS", "KrylovKit", "JLD2", "LinearAlgebra", "SparseArrays", "Test"])'
julia --project -e 'using Pkg; Pkg.test()'          # everything should pass
```

## Conventions

H = Ω Σ_j P_{j-1} X_j P_{j+1}, P = |0⟩⟨0|, Ω = 1, ħ = 1. Ho et al. (2019) write
Ω Σ P S^x P with S^x = X/2: their times are twice ours. In Julia, site j (1..N) is bit j-1
of the integer configuration; in Python, site j (0..N-1) is bit j.

## Golden rule

No result counts as established until it has been obtained by two independent routes
(Python and Julia, analytics and numerics, small-N exact and MPS).
