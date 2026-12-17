# STIGMA: numerical code

**Research question** (current draft in `docs/research_plan.md`). When the classical dynamics
obtained by projecting quantum dynamics onto weakly entangled states is stable (zero Lyapunov
exponent), does leakage off the variational manifold replace chaos as the driver of complexity
growth, and does it set the frontier of classical simulability? We study this question for the
quantum many-body scars of the PXP model.

The software architecture is described in `docs/specs/2026-12-10-numerical-architecture-design.md`.

## Layout

```
stigma-frontier-research/
├── Project.toml            # Julia package (exact versions in Manifest.toml after Pkg.add)
├── src/                    # Julia code: one file = one building block
│   ├── Stigma.jl           #   main module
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
│   ├── magic.py            #   nonlocal magic, exact SRE (up to 12 sites)
│   ├── chi2.py             #   bond-dimension-2 family: orbit, leakage
│   └── study_exact.py      #   exact dynamics study (12 to 22 sites)
├── results/                # figures and data produced by the scripts
└── docs/
    ├── research_plan.md    # research question, hypotheses, protocol (frozen once approved)
    ├── state_of_the_art.md # everything the project builds on, with references
    ├── classical_to_quantum.md # mechanisms of the classical-to-quantum transition; why leakage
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

The Hamiltonian is

```math
H = \Omega \sum_{j} P_{j-1}\, X_j\, P_{j+1}, \qquad P = |0\rangle\langle 0|, \qquad \Omega = 1, \quad \hbar = 1 .
```

Ho et al. (2019) write $\Omega \sum_j P\, S^x_j\, P$ with $S^x = X/2$, so their times are twice ours.
In Julia, site $j \in \{1, \dots, N\}$ is bit $j-1$ of the integer configuration; in Python, site
$j \in \{0, \dots, N-1\}$ is bit $j$.

## Golden rule

No result counts as established until it has been obtained by two independent routes: Python and
Julia, analytics and numerics, or small exact systems and MPS.
