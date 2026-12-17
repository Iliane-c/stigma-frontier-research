# STIGMA logbook

Each entry: what was done, with which code, what came out, what it changes.

---

## 2026-12-11: Exact reference, dynamics study, $\chi = 2$ orbit

### 1. Exact reference validated (`reference_python/exact.py`, `magic.py`)

| Test | Result |
|---|---|
| Constrained basis size (open boundaries) | $F(N+2)$ for $N = 8, 12, 16$ |
| Basis size, $N = 16$ periodic | 2207 |
| Sparse $H$ vs $\sum PXP$ built as a dense matrix on $2^N$ states ($N = 6$, open and periodic) | exact equality; constrained space invariant |
| Schmidt spectra vs SVD of the full state ($N = 10$, two cuts) | equal |
| First revival from Néel, $N = 16$ periodic | $t = 4.79$, $F = 0.799$ |
| First revival from Néel, $N = 22$ open | $t = 4.75$, $F = 0.637$ |
| Nonlocal magic (trace distance), rank-2 spectrum | zero at $\lambda_1 = 1$ and $\lambda_1 = 1/2$, maximum $0.3827$ at $\lambda_1 = 0.8536$ |
| Flat spectrum of rank 3 | $0.5774$ (non-zero: the rank is not a power of 2) |
| SRE $M_2$: product state, Bell pair, $\lvert T\rangle^{\otimes n}$ | $0$; $0$; $n \log_2(4/3)$ |

Nonlocal magic formula, derived in `magic.py`. States without nonlocal magic across a cut are, up
to local unitaries, products of Bell pairs. By von Neumann's trace inequality, the best overlap with
$k$ Bell pairs is

```math
F_k = \frac{1}{2^k} \Big( \sum_{i \le 2^k} \sqrt{\lambda_i} \Big)^2 ,
\qquad
M_{\mathrm{NL}} = \sqrt{1 - \max_k F_k} .
```

It reproduces Eq. 7 of Ebner et al. (2026) for rank 2.

### 2. Exact dynamics, $N = 12$ to $22$, open chain, central cut (`study_exact.py`)

Data: `results/exact_study.npz`. Figure: `results/fig_exact_dynamics.png`.

$N = 22$, $t$ from 0 to 20:

| | Néel | All ground |
|---|---|---|
| Entropy at $t = 20$ | 1.20 | 4.32 |
| Bond dimension for error $10^{-4}$, mean over $[0, 20]$ | 31 | 91 |
| Bond dimension for error $10^{-4}$, at $t = 20$ | 97 | 206 |
| Nonlocal magic at $t = 20$ | 0.53 | 0.49 |

Revivals from Néel ($N = 22$): $t = 4.75, 9.45, 14.1, 18.75$ with $F = 0.64, 0.44, 0.28, 0.17$.
At the same times the nonlocal magic is $0.23, 0.34, 0.43, 0.51$ and the entropy
$0.25, 0.52, 0.79, 1.11$. The nonlocal magic at $t = 5$ and $t = 20$ is essentially independent
of $N$ from $N = 16$ on ($0.230$, and $0.531$ to $0.533$).

**What it says.**

- Scars are already much cheaper for a standard MPS than the thermalizing state: about three times
  less bond dimension on average over $[0, 20]$.
- The nonlocal magic of the Néel state rises from revival to revival and reaches, then slightly
  exceeds, that of the thermalizing state, while its entanglement stays four times lower. This is
  consistent with Ebner et al. and Liu et al. (2026): little entanglement, much nonlocal magic.
- **Important limitation.** Single-cut trace-distance nonlocal magic is an $O(1)$ quantity that
  saturates quickly (around $0.5$), even for highly entangled states. It does not grow with MPS
  cost, so in this form it is probably not a good predictor of simulation cost.

### 3. Bond-dimension-2 family of Ho et al. (`chi2.py`)

Data: `results/chi2_orbit.npz`. Figure: `results/fig_chi2_orbit.png`.

- **Pitfall.** On this family the energy $\langle H \rangle$ vanishes identically: two
  configurations connected by $H$ have amplitudes in the purely imaginary ratio $i \cot\theta$.
  The Lagrangian form $F \dot\theta = \nabla E$ therefore gives no dynamics (first attempt: NaN).
  We use the projection of the Schrödinger equation onto the tangent space (McLachlan), solved by
  least squares since $\partial_{\theta_o} \psi = 0$ at the Néel point.
- Orbit from Néel (20-site ring): return to Néel at $t \approx 4.8$ with fidelity $0.996$
  ($0.997$ for $N = 16$). Consistent with the period of Ho et al. ($\approx 9.5$ in their
  convention, $\approx 4.75$ in ours) and with the first exact revival ($4.75$ to $4.79$).
- Overlap of the variational state with the exact state ($N = 20$): $0.985$ at $t = 1$, $0.89$ at
  $t = 2$, $0.75$ at $t = 4.75$, $0.56$ at $t = 9.5$.
- Schmidt spectrum at the central cut (20-site open chain, same $\theta$): rank 2 checked; both
  central cuts give the same spectrum. Along the orbit $\lambda_1 \ge 0.973$, so the maximal
  entropy is $0.126$ (compared with $\ln 2 = 0.693$). Nonlocal magic oscillates between $0$ (at the
  Néel points) and $0.166$, far below the rank-2 maximum $0.383$; $\lambda_1$ never approaches $1/2$.
- Integrated leakage over one period: $0.0104$ per site. This value uses our first convention
  (squared norm integrated in time); it must be recomputed with the convention of plan v2.0.

**What it says.** The orbit itself is almost a product state at every cut. All the simulation
difficulty comes from leakage out of the family, which makes the entanglement of the exact state
grow.

## 2026-12-16: Project renamed STIGMA; research question reframed

- Project renamed from FRONTIER to STIGMA (Greek *stigma*: mark, scar).
- Research question reframed: how does a state pass from quasi-classical dynamics (the $\chi = 2$
  scar orbit) to genuinely quantum complexity, and does leakage off the orbit set the rate?
- The arithmetic nonlocal-magic result (Ivanov-Motrunich scar, flat spectrum of Lucas rank) is kept
  as an exact result but demoted: it is below 1 bit per cut and does not grow with $N$.
- `docs/research_plan.md` v1.0 is superseded by v2.0 (draft, 2026-12-17).
