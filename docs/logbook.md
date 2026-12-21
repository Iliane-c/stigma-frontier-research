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

## 2026-12-17: Leakage in the new convention; numerical check of the bound

Code: `reference_python/chi2.py` (method `leakage`, replacing `leakage_rate`),
`reference_python/check_leakage_bound.py`, tests in `reference_python/test_leakage.py` (pass).
Data: `results/leakage_bound.npz`. Open chain, central cut, orbit from Néel, $t \le 10$,
RK4 step $0.01$, $N = 12, 16, 20$.

Convention of plan v2.0: $\gamma = \lVert \dot\varphi + iH\varphi \rVert / \sqrt{N}$ and
$\Lambda(t) = \int_0^t \gamma$. The exact evolution starts from $\varphi(0)$ itself (the Néel
point of the family carries a global phase $(-i)^{N/2}$ that the bound requires to match).

| | $N = 12$ | $N = 16$ | $N = 20$ |
|---|---|---|---|
| $\Lambda(4.75)$ | 0.291 | 0.272 | 0.259 |
| Mean $\gamma$ over $[0, 4.75]$ | 0.061 | 0.057 | 0.055 |
| $\lVert\psi - \varphi\rVert$ at $t = 4.75$ | 0.529 | 0.579 | 0.622 |
| Bound $\sqrt{N}\,\Lambda$ at $t = 4.75$ | 1.008 | 1.089 | 1.159 |

**Both bounds hold at every sampled time** for all three sizes (largest excess at round-off level).

**How tight they are.**

- The distance bound is almost saturated at short times: $\lVert\psi - \varphi\rVert / (\sqrt{N}\Lambda)$
  lies between $0.92$ and $0.99$ for $t \le 1$, and between $0.35$ and $0.99$ over $[0, 10]$.
- The discarded-weight bound is loose: $\sum_{i>2} \lambda_i$ never exceeds $2\,\%$ of $N\Lambda^2$.
  Guaranteed and actual times at which two Schmidt values stop sufficing, identical for the three sizes:

| $\varepsilon$ | Guaranteed by $N\Lambda^2 \le \varepsilon$ | Actual |
|---|---|---|
| $10^{-4}$ | 0.30 to 0.35 | 1.45 |
| $10^{-3}$ | 0.50 | 1.75 |
| $10^{-2}$ | 0.75 to 0.80 | 4.05 |

**What it says (exploratory, before the freeze).** Leakage controls the distance to the orbit
almost exactly at short times, but most of that distance stays among rank-2 states (the exact state
drifts along the family) instead of creating new Schmidt values. A sharper bound must therefore
use the distance to the *nearest* rank-2 state, not to $\varphi(t)$. The actual rank-2 frontier
does not depend on $N$ in this range, as expected for a per-site leakage. These observations are
disclosed now because they bear on how H1 is measured.

## 2026-12-17 (later): Distance to the whole family; correction of the previous interpretation

Exploratory computation (before the freeze), same runs as the previous entry. For each sampled time
we maximize $\lvert\langle \psi_\theta \vert \psi(t) \rangle\rvert$ over $(\theta_e, \theta_o)$
(Nelder-Mead, started from the TDVP point and from the previous optimum) and compare three numbers.

| $N$ | $t$ | $\sqrt{N}\,\Lambda$ | $\lVert\psi - \varphi\rVert$ (TDVP point) | Distance to the family | Discarded weight $\sum_{i>2}\lambda_i$ |
|---|---|---|---|---|---|
| 12 | 2 | 0.487 | 0.394 | 0.345 | 0.0045 |
| 12 | 4.75 | 1.008 | 0.529 | 0.474 | 0.0215 |
| 12 | 10 | 2.054 | 0.712 | 0.655 | 0.0706 |
| 20 | 2 | 0.558 | 0.447 | 0.398 | 0.0046 |
| 20 | 4.75 | 1.159 | 0.622 | 0.574 | 0.0215 |
| 20 | 10 | 2.349 | 0.838 | 0.762 | 0.0669 |

**Correction.** The previous entry suggested that the exact state mostly drifts *along* the
family. This is wrong: the distance to the whole family is only about 10 % smaller than the distance
to the TDVP point, so the state really leaves the family.

**Better explanation: locality.** The distance is a global quantity. Leakage happens on every site,
so the distance grows like $\sqrt{N}$. The discarded weight at the central cut only sees what happens
near that cut. Consistently, the discarded weight is close to the *per-site* quantity $\Lambda^2$,
without the factor $N$: at $t = 2, 4.75, 10$ for $N = 12, 16, 20$, $\sum_{i>2}\lambda_i / \Lambda^2$ lies
between $0.20$ and $0.32$, with a weak increase with $N$, and the discarded weight itself is the same
for $N = 12, 16, 20$ at equal time.

**Consequence for the theory.** The rigorous bound $\sum_{i>2}\lambda_i \le N\Lambda^2$ is loose
by a factor of order $N$. The natural target is a local version, $\sum_{i>2}\lambda_i \le C\,\Lambda^2$
with $C$ independent of $N$, to be proved with a Lieb-Robinson argument (only the leakage inside the
light cone of the cut matters). Added to the research plan as conjecture C1.

## 2026-12-18: Leakage accumulates incoherently; local complexity starts after a delay

Exploratory (before the freeze), from `results/leakage_bound.npz` (orbit from Néel, open chain,
$N = 12, 16, 20$, $t \le 10$). Question: do the leaked pieces add up coherently, as in the bound
$\lVert\psi - \varphi\rVert \le \sqrt{N}\Lambda$ (deviation growing like $\Lambda^2 \propto t^2$), or
incoherently, like a decay governed by Fermi's golden rule (deviation growing like
$\int_0^t \gamma^2 \propto t$)?

**Global deviation: incoherent.** The squared distance to the orbit grows like $t^{0.9}$ for
$t \ge 1$, the same exponent as $\int_0^t \gamma^2$ ($0.90$ to $0.97$), not as $\Lambda^2$
($1.85$ to $1.95$). Quantitatively,

```math
\lVert \psi(t) - \varphi(t) \rVert^2 \;\approx\; N \int_0^t \gamma(s)^2 \, ds ,
```

with a ratio between $0.83$ and $1.04$ for the three sizes at $t = 2, 4.75, 7, 10$. The implicit
correlation time of the leaked pieces is of order $1/\Omega$. The rigorous bound is therefore
loose by a factor that grows with time; it remains valid.

**Local complexity: delayed onset.** The weight beyond rank 2 at the central cut grows very
steeply at first (log-log slope about $11$ for $t \in [0.3, 1]$, about $5.3$ for $t \in [1, 4]$),
then like $t^{1.75}$ for $t \in [4, 10]$, identically for the three sizes. For $t \ge 2$,
$w_2 / \Lambda^2$ stays between $0.13$ and $0.37$ (a factor of about 2 in time), so the local bound
C1 holds with $C \approx 0.4$ in this range, but $w_2$ is not a function of $\Lambda$ alone before
$t \approx 2$: correlations need time to build up across the cut.

**What it changes.** (1) The natural variable for the global deviation is the incoherent leakage
$\int \gamma^2$, which gives a simple law (hypothesis C0 in the plan). (2) C1 remains a bound, not
an equality. (3) The frontier law H1 must be measured after the onset, which is why the
representability frontier is tested at $\chi_{\max} \ge 2$ only for times beyond the first
half-period.

## 2026-12-18: Family B, the $\mu_3$ deformation

Code: `exact.hamiltonian(N, pbc, mu3)` and `Chi2Family(N, pbc, mu3)`; test `reference_python/test_exact.py`
(the sparse Hamiltonian equals a Kronecker-product construction on $2^N$ states for $N = 8$, both
boundary conditions; passes).

Deformation of Michailidis et al. (2020):
$\mu_3 \sum_i P_{i-2}(\sigma^+_{i-1}\sigma^-_i\sigma^+_{i+1} + \mathrm{h.c.})P_{i+2}$, with
$\sigma^+ = |1\rangle\langle 0|$ (1 = Rydberg).

First revival from Néel, ring, exact:

| $\mu_3$ | $-0.10$ | $-0.06$ | $0$ | $0.06$ | $0.10$ | $0.15$ | $0.20$ | $0.25$ | $0.30$ |
|---|---|---|---|---|---|---|---|---|---|
| $F$, $N = 16$ | 0.621 | 0.676 | 0.799 | 0.931 | 0.985 | 0.981 | 0.885 | 0.721 | 0.531 |
| $F$, $N = 20$ | 0.551 | 0.612 | 0.756 | 0.915 | 0.982 | 0.976 | 0.859 | 0.665 | 0.453 |

$-\ln F / N$ is identical for the two sizes at every $\mu_3$ (to the 4 digits printed), as expected
for an intensive decay rate.

**Discrepancy to resolve.** Michailidis et al. report the best revivals at $\mu_3 \approx -0.06$
(exact) and the minimum of integrated leakage at $\mu_3 \approx -0.11$ (TDVP). We find the best
revivals at $\mu_3 \approx +0.12$ and leakage decreasing with $\mu_3$ up to at least $0.10$. The
sign and the magnitude differ, so this is a convention difference we have not identified (the
summary of the paper we read gives $P = (1 - \sigma^z)/2$, which matches ours, but does not define
$\sigma^\pm$). To resolve by reading Fig. 6 and Appendix of the paper in full. It does not affect
the role of family B, which only needs a knob that tunes leakage.

## 2026-12-18: amendment 2.1, leakage as an effective Planck constant

After the plan freeze, a second literature pass suggested a unifying conjecture: leakage plays the
role of $\hbar_{\mathrm{eff}}$ for scars, which have no small parameter of their own. Added as an
exploratory pillar 4 (plan section 12, hypothesis H5) with three knobs: the $\mu_3$ deformation,
squeezed initial states (one-axis twisting of the even sublattice), and the spin-$S$ PXP model.
Key point noted while writing it: squeezing does not change the TDVP orbit, so it does not change
$\bar\gamma$; it changes the initial fluctuations. H5b therefore tests the growth rate of the
deviation and $t_E$, not $\bar\gamma$. Next: implement `spin_s.py` and the squeezed state, then a
small-$N$ pilot.

## 2026-12-18: amendment 2.2, rigour rules

Hold-out set defined ($N = 24$, random seeds 6 to 10, family A' with offsets $\pm 0.1$,
$\mu_3 \in \{0.025, 0.075, 0.125\}$) and enforced by `rigor.require_access`: computing it needs
`STIGMA_CONFIRMATORY=<plan tag>` and a clean working tree. Results now store provenance through
`rigor.save_npz`. None of the hold-out data has been computed.

## 2026-12-18: phase 1 code, before the confirmatory run

Amendment 2.3 fixes how C0 and C1 combine initial states (worst case over states for C1).
`run_phase1.py` computes the data of C0, C1 and H1 for the 18 states of families A and B,
$N = 12$ to $22$; `analyze_phase1.py` applies the frozen thresholds. Both are committed before the
run. Smoke test at $N = 8, 10$: the pipeline runs end to end (its verdicts mean nothing at these
sizes).

Speed-up of `chi2.py` before the run: exact derivatives (product rule) instead of finite
differences, powers read from small tables (they depend only on the counts of excited sites), and
one `flow` method that evaluates the amplitudes once per point. The orbit and $\gamma$ agree with
the previous version to $10^{-6}$ in $\theta$ and $1.5 \times 10^{-10}$ in $\gamma$
($N = 16, 20$, $\mu_3 = 0, 0.1$); a new test checks the derivatives against finite differences.
One orbit with $\gamma$ up to $T = 10$: 14 s before, 4 s now at $N = 20$; 10 s at $N = 22$.

## 2026-12-18: phase 1 confirmatory verdicts, C0 and C1

Run under `STIGMA_CONFIRMATORY=plan-v2.3` from commit `b6d8f01` (clean tree), 18 states, $N = 12$
to $22$, 8 minutes. Data: `results/phase1.npz` (not in git, 2.9 MB; sha256 `bb532bbd661e84ea0c2f763c85b90981d4ad59637993d5afc6ffea48a35901d7`); verdicts: `results/phase1_verdicts.json`, written by
the frozen `analyze_phase1.py`.

**C1 supported.** Worst case over states,
$R(N) = 0.495, 0.509, 0.522, 0.534, 0.544, 0.553$ for $N = 12, \dots, 22$; $\beta = 0.184$
(prediction $\beta \le 0.5$, refutation $\beta \ge 0.8$). The worst state is $\mu_3 = -0.10$ at
every $N$.

**C0 refuted.** $\kappa \in [0.449, 1.093]$, spread $2.43 > 2$; worst difference of log-log slopes
$0.68 > 0.3$. Both frozen refutation criteria are met. The incoherent law of pilot result 6 holds
for Néel ($\kappa = 0.86$) but is not universal.

### Exploratory reading (not confirmatory)

- C0 fails on three states: offset $(-0.2, -0.2)$ ($\kappa = 0.45$, slope of $\int\gamma^2$ 1.84
  against 1.16 for the deviation), offset $(0, +0.2)$ ($\kappa = 0.60$, slopes 1.45 against
  1.03) and the orbit point $t = 1.2$ (slopes 1.00 against 1.43). The 15 others have
  $\kappa \in [0.74, 1.09]$ and slope differences below 0.12.
- For the two offset states $\gamma$ grows along the trajectory ($\Lambda(10) = 0.95$ and $0.81$
  against $0.53$ for Néel): the deviation grows more slowly than $N\int\gamma^2$, so part of the
  leaked amplitude does not add up. Candidate reading: trajectories that leave the regular region
  of the $\chi = 2$ dynamics. To be checked against the classical phase portrait.
- The orbit point $t = 1.2$ lies on the Néel orbit, so its failure shows that the log-log slope
  criterion depends on the time origin of the window. Noted as a weakness of the criterion; the
  threshold is not changed.
- C1 per state: $R(N)$ of offset $(-0.2, -0.2)$ is not monotonic ($0.145, 0.12, \dots, 0.04$ at
  $N = 18$, then $0.33, 0.41$); a per-state power fit gives $\beta = 1.6$. Extrapolated naively it
  would exceed the worst case near $N \approx 27$. The worst-case verdict therefore rests on sizes
  up to 22; the hold-out size $N = 24$ is the natural test.
- Disclosure for H1: while reading these data we printed $\Lambda(5)/5$ for every state at
  $N = 20$ (between 0.049 and 0.089). No representability time $t^{\mathrm{rep}}$ has been computed
  or looked at.

## 2026-12-18: H1 analysis written before computing it

Amendment 2.4 fixes the analysis of H1 ($\bar\gamma = \Lambda(5)/5$, censoring, decision over the
six pairs $(\chi_{\max}, \varepsilon)$). `analyze_h1.py` implements it and is tested on synthetic
data only: it recovers $\alpha = 1.00 \pm 0.03$ (verdict supported) and $\alpha = 1.97 \pm 0.03$
(verdict refuted) from data built with $\alpha = 1$ and $2$. It has not been run on
`results/phase1.npz`.

## 2026-12-18: H1 confirmatory verdict

Run of `analyze_h1.py` from commit `3924501` (tag `plan-v2.4`, clean tree) on `results/phase1.npz`
(same sha256 as above). Verdicts: `results/h1_verdicts.json`.

| $\chi_{\max}$ | $\varepsilon$ | crossing | $\alpha$ | $R^2$ | pair |
|---|---|---|---|---|---|
| 2 | $10^{-4}$ | 18/18 | 1.82 | 0.53 | fails |
| 2 | $10^{-3}$ | 18/18 | 1.09 | 0.19 | fails |
| 4 | $10^{-4}$ | 18/18 | 0.90 | 0.40 | fails |
| 4 | $10^{-3}$ | 18/18 | 0.25 | 0.03 | fails |
| 8 | $10^{-4}$ | 18/18 | 0.42 | 0.14 | fails |
| 8 | $10^{-3}$ | 14/18 | 0.51 | 0.67 | neither |

**H1 refuted** (5 of 6 pairs fail, mostly by $R^2 < 0.6$): the mean leakage rate $\bar\gamma$ does
not predict the representability time across states. Design weakness, noted for the paper:
$\bar\gamma$ spans less than a factor 2 (0.049 to 0.089) over the 18 states, which gives a power-law
fit little leverage. Next, exploratory: does the cumulative leakage $\Lambda(t)$, which C1 ties to
$w_2$, predict $t^{\mathrm{rep}}$?

## 2026-12-18: exploratory, does $\Lambda(t)$ predict $t^{\mathrm{rep}}$?

$N = 20$, phase 1 data. With $C = 0.544$ (worst case of C1 at $N = 20$), the guaranteed time
$t_g$ is the first time with $C\Lambda(t)^2 > \varepsilon$.

- The bound holds for every state and pair: $t^{\mathrm{rep}} \ge t_g$. For $\chi_{\max} = 2$ this is
  close to circular ($C$ comes from the same data); for $\chi_{\max} = 4, 8$ it follows from
  $w_\chi \le w_2$.
- The bound is loose ($t^{\mathrm{rep}}/t_g$ from 2.1 to 7.2 at $\chi_{\max} = 2$,
  $\varepsilon = 10^{-4}$; up to 50 at $\chi_{\max} = 8$) and does not order the states
  (Spearman 0.46 at best for $\chi_{\max} = 2$, near 0 for $\chi_{\max} = 4, 8$).
- At these tolerances $t^{\mathrm{rep}}(\chi_{\max} = 2, \varepsilon = 10^{-4})$ lies between 0.55
  and 1.8, inside the delayed-onset window of pilot result 6 where $w_2$ grows like $t^{11}$, much
  faster than $\Lambda^2 \propto t^2$. Reading: with $\varepsilon = 10^{-4}$ to $10^{-3}$ the frontier
  probes the onset of $w_2$, which is set by how leakage reaches the cut, not by how much has
  leaked. The leakage-driven regime ($w_2 \propto t^{1.75}$) starts later.
- $\mu_3 \ge 0.15$ cross early ($t^{\mathrm{rep}} \approx 0.55$) although their revivals are among
  the best: the deformation is itself a longer-range term that creates rank above 2 at the cut
  directly.

Open question this raises: what sets the onset time of $w_2$ at a cut?

## 2026-12-18: exploratory, the onset of $w_2$ is a power law with an even integer exponent

Exact evolution, central cut, $t \in [0, 0.4]$, step 0.005; log-log slopes on $[0.02, 0.1]$ and
$[0.1, 0.4]$. $w_1$ and $w_2$ are the Schmidt weights beyond rank 1 and 2.

| state | rank at $t = 0$ | slope of $w_1$ | slope of $w_2$ |
|---|---|---|---|
| Néel, $N = 12, 16, 20$ | 1 | 5.99 | 11.99 |
| offset $(+0.2, +0.2)$, $N = 16$ | 2 | (rank 2 at start) | 6.03 |
| offset $(-0.2, -0.2)$, $N = 16$ | 2 | (rank 2 at start) | 5.57 |
| $\mu_3 = +0.20$, Néel, $N = 16$ | 1 | 1.97 | 6.01 |
| $\mu_3 = -0.10$, Néel, $N = 16$ | 1 | 2.03 | 5.96 |

- At short times $w_2 \simeq a\,t^{2m}$ with $m$ an integer: $m = 6$ from Néel under PXP, $m = 3$
  from a rank-2 state or with the $\mu_3$ term. The amplitude beyond rank 2 appears at order $t^m$,
  after $m$ applications of $H$ across the cut.
- For Néel the values of $w_2$ agree to all printed digits for $N = 12, 16, 20$
  ($w_2(0.1) = 7.603 \times 10^{-18}$): at short times only the neighbourhood of the cut matters.
- This explains the delayed onset of pilot result 6 and the failure of H1 at
  $\varepsilon = 10^{-4}, 10^{-3}$: $t^{\mathrm{rep}} \approx (\varepsilon / a)^{1/2m}$ depends on the
  local structure ($m$, $a$), not on the leakage. Rough check for Néel: $a \approx 6 \times 10^{-6}$
  from $w_2(0.4)$ gives $(10^{-4}/a)^{1/12} \approx 1.26$ against $t^{\mathrm{rep}} = 1.45$.

**Design flaw found in family A.** At $\theta_e = \pi/2$ every even site is excited, so the blockade
forces every odd site to the ground state whatever $\theta_o$: the offsets $(0, \pm 0.2)$ are the
Néel state itself (rank 1 at $t = 0$, identical $w_2$). Their $\chi = 2$ reference orbits differ
from the Néel orbit, because $\theta_o$ is a redundant coordinate at that point and the McLachlan
velocity leaves it where it starts. So the reference orbit is not a function of the state at the
Néel point. This is one cause of the C0 outlier at offset $(0, +0.2)$. In the same way the orbit
point $t = 2.4$ gives results identical to Néel in every column of the C0 table: half a period
brings the orbit to the shifted Néel state, its mirror image. Families A and B thus hold 15
distinct physical situations, not 18, and the leakage depends on the chart at singular points. To be fixed in
any later amendment: drop $\theta_o$ offsets at $\theta_e = \pi/2$.

## 2026-12-18: exploratory, leading-order onset law and size independence of $t^{\mathrm{rep}}$

- The onset coefficient is local: for Néel $a = 7.7058 \times 10^{-6}$ already at $N = 10$
  ($7.7056 \times 10^{-6}$ at $N = 8$).
- The leading term alone does not predict $t^{\mathrm{rep}}$: $t_{\mathrm{pred}} = (\varepsilon/a)^{1/2m}$
  against measured gives $R^2 = 0.27$ ($\varepsilon = 10^{-4}$) and $0.03$ ($10^{-3}$) over the 18
  states. $t^{\mathrm{rep}} \approx 1$ to $2$ lies beyond the range where one term dominates; e.g.
  the orbit point $t = 2.4$, close to the mirrored Néel state, starts as $t^6$ with
  $a \approx 3 \times 10^{-12}$ and crosses over to $t^{12}$.
- $t^{\mathrm{rep}}(\chi_{\max} = 2)$ is identical for $N = 12$ to $22$ for every state (spread 0 at
  $\varepsilon = 10^{-4}$, at most 0.05 at $10^{-3}$); for $\chi_{\max} = 4, 8$ the median spread is
  0.05 to 0.33 and the largest 2.2. $w_2(t)$ at $N$ departs from $N = 22$ by more than 1 % only
  after $t \approx 3$ ($N = 12$) to $7$ ($N = 16$) for Néel.
- Assessment: this size independence is what Lieb-Robinson bounds lead one to expect for a local
  quantity at early times; it is a useful check, not a new result. The frontier defined at
  $\varepsilon = 10^{-4}, 10^{-3}$ and small $\chi_{\max}$ sits in the early, local regime, where
  leakage is not the controlling quantity. A test of the leakage picture needs a frontier set in
  the late regime (larger $\chi_{\max}$, or growth rates over $t \in [4, 10]$).

## 2026-12-18: exploratory, late regime and edges of the open chain

**Late regime ($t \in [4, 10]$, 15 distinct states, $N = 20, 22$).** The growth rate of
$\Delta S$ does not follow the leakage: $R^2 \approx 0$ against the late leakage rate or
$\bar\gamma$. Striking case: $\mu_3 = +0.10$ has a larger late leakage than Néel (0.063 against
0.049) but a growth of $\Delta S$ seven times smaller (0.0076 against 0.056).

**Edges.** `explore_local_leakage.py` splits the residual into site contributions
$\rho_j = \dot\theta_{p(j)} T_j + i h_j\varphi$ (checked: $\sum_j \rho_j = r$). The six edge sites
carry 74 % to 92 % of $\lVert r\rVert^2$ for Néel and family B, but the ratio exceeds 1 (up to 30)
for four offset states: site contributions cancel strongly there, so this split is not unique and
is not used further. Unambiguous check, open chain against ring, $N = 20$, Néel, $\bar\gamma$ over
$[0, 10]$:

| $\mu_3$ | open | ring | ring: growth of $\Delta S$ |
|---|---|---|---|
| 0 | 0.0525 | 0.0350 | 0.106 |
| +0.05 | 0.0576 | 0.0259 | 0.055 |
| +0.10 | 0.0637 | 0.0233 | 0.011 |

On the ring the leakage decreases with $\mu_3$ and the growth of $\Delta S$ decreases with it; on
the open chain the leakage increases. The global leakage of the open chain is dominated by its
edges (about half of $\lVert r\rVert^2$ for Néel from the open/ring difference). This is a likely
cause of the failures of H1 and of the late-regime test.

**Suspect.** On the ring, $\bar\gamma$ jumps erratically for other $\mu_3$ (0.119 at $-0.05$,
0.104 at $+0.15$, 0.39 at $+0.25$). Probably an ill-defined McLachlan velocity (near-singular $G$)
or an unstable TDVP orbit, not physics. Not interpreted until checked.

Next: diagnose those orbits; then define a local, edge-free leakage and test it on all states.

## 2026-12-18: exploratory, the erratic ring orbits were a numerical artefact

Diagnosis ($N = 20$, Néel, fixed-step RK4, step 0.01 against 0.005): on the open chain the angles
agree to $10^{-6}$ to $2 \times 10^{-5}$; on the ring they differ by 0.2 to 69. The energy on the
family is exactly 0 in both cases. On the ring the orbit passes near points where $G$ is nearly
singular (as at the Néel point, where $\theta_o$ is redundant) and the fixed step fails; the edges
of the open chain lift that degeneracy.

With an adaptive integrator (DOP853, `solve_ivp`), ring $N = 16$, $\bar\gamma$ over $[0, 10]$:

| $\mu_3$ | rtol $10^{-6}$ | rtol $10^{-9}$ | min overlap of the two orbits | fixed step (wrong) |
|---|---|---|---|---|
| $-0.05$ | 0.0475 | 0.0475 | 1.000000 | 0.119 |
| 0 | 0.0350 | 0.0350 | 1.000000 | 0.035 |
| $+0.10$ | 0.0235 | 0.0238 | 0.999999 | 0.023 |
| $+0.15$ | 0.0276 | 0.0277 | 0.999994 | 0.104 |

$\mu_3 = 0.25$ did not finish in 15 minutes (stiff). On the ring the leakage is smallest between
$\mu_3 = 0.10$ and $0.15$, where the revivals are best ($\mu_3 \approx 0.12$). The growth rates of
$\Delta S$ on the ring computed earlier used the wrong orbits (through $S_\varphi$) and are
discarded. Rule from now on: TDVP orbits on the ring use the adaptive integrator with a
two-tolerance check.

## 2026-12-18: smooth velocity, and phase 1 integration not converged at $N = 16$

- `Chi2Family(reg=...)`: Tikhonov velocity $(G^2 + \lambda^2)\dot\theta = G b$,
  $\lambda = \mathrm{reg}\cdot\mathrm{tr}\,G/2$; default `reg = 0` keeps phase 1 reproducible. New test
  `test_chi2_reg.py`. With `reg = 1e-6` the adaptive integrator converges on the ring for every
  $\mu_3$ (two tolerances agree, overlap 1.000000, a few seconds each).
- Ring, $N = 16$, Néel, $\bar\gamma$ over $[0, 10]$ with `reg = 1e-6`:
  $-0.10$: 0.0603, $-0.05$: 0.0475, $0$: 0.0350, $+0.05$: 0.0266, $+0.10$: 0.0244, $+0.15$: 0.0277,
  $+0.20$: 0.0383. Minimum at $\mu_3 = 0.10$, near the best revivals. (`reg = 1e-4` shifts these
  by up to 0.003: too strong.)
- Uniqueness check, open chain $N = 16$, Néel: RK4 step 0.005 (least squares), RK4 0.01 and 0.005
  with `reg = 1e-6`, and DOP853 at rtol $10^{-10}$ all give the same orbit to infidelity
  $\le 10^{-11}$ ($\bar\gamma = 0.0553$). The orbit passes exactly through the mirrored Néel state at
  $t = 2.38, 7.14$ and through Néel at $4.76, 9.52$. Only the phase 1 setting (RK4 step 0.01,
  least squares) departs, at $t = 7.15$ (infidelity up to $3.8 \times 10^{-3}$,
  $\bar\gamma = 0.0603$). My earlier convergence check was done at $N = 20$ only and missed this.
- Consequence: amendment 2.5, robustness rerun of phase 1 with the converged orbit
  (`run_phase1_robust.py`, smoke-tested at $N = 8, 10$).

## 2026-12-18: phase 1 robustness check (amendment 2.5), result

Run from commit `58ad709` (tag `plan-v2.5`, clean tree), 13 minutes; data
`results/robust/phase1.npz`, verdicts `results/robust/phase1_verdicts.json` and
`results/robust/h1_verdicts.json`.

- Frozen analyses on the robust data: C1 supported with the same numbers as before
  ($R(N) = 0.495, \dots, 0.553$, $\beta = 0.184$); C0 refuted ($\kappa \in [0.024, 0.929]$); H1 refuted
  ($R^2 \le 0.16$).
- Per state at $N = 20$: 12 of 18 states (Néel, orbit points, offsets $(0, \pm 0.2)$, all of family
  B) give results identical to the original run. The 6 genuine offsets end at
  $\theta = (\pm\pi/2, \pm\pi/2)$, where every site is excited: the blockade forbids it and the
  ansatz amplitude vanishes. Their $\bar\gamma$ (about 0.6), deviation (up to 2) and $\kappa$
  (about 0.03) are artefacts. The two-tolerance check did not catch it: both runs fell into the
  same point.
- Correction: in the chat I first read the robust verdicts as "C0 and H1 refuted more strongly".
  That was premature. The robustness check is inconclusive for the 6 offset states and confirms the
  original data for the other 12. C1 is robust (its worst case, $\mu_3 = -0.10$, is unaffected).
- Lessons: the smooth velocity fixes the ring but can drive generic open-chain orbits into the
  zero-norm point; any later use needs a guard on the norm of the unnormalized amplitude. Family A
  has now shown three defects (redundant coordinate, duplicates, zero-norm attractor). Next
  hypotheses use the ring, family B and offset grids that avoid these points.

## 2026-12-18: exploratory, ring grid, and H6

Ring, Néel, smooth velocity, orbits checked at two tolerances (`explore_ring.py`):

| $\mu_3$ | $g_{\mathrm{late}}$ | growth of $\Delta S$, $N = 16$ | $N = 18$ |
|---|---|---|---|
| $+0.10$ | 0.0238 | 0.0105 | 0.0111 |
| $+0.05$ | 0.0248 | 0.0499 | 0.0528 |
| $+0.15$ | 0.0285 | 0.0221 | 0.0225 |
| $0$ | 0.0319 | 0.0895 | 0.0985 |
| $+0.20$ | 0.0392 | 0.0858 | (stopped by the guard, see below) |
| $-0.05$ | 0.0435 | 0.1085 | 0.1279 |
| $-0.10$ | 0.0559 | 0.1036 | 0.1323 |

Spearman correlation about 0.89 at $N = 16$ (7 points): without edges, leakage orders complexity
growth, though not proportionally, with two inversions ($+0.05$ against $+0.15$, $0$ against
$+0.20$). The ring leakage is the same at $N = 16$ and 18. The run at $N = 18$, $\mu_3 = 0.20$ was
stopped by the first guard (unnormalized norm $4.8 \times 10^{-4} < 10^{-3}$); the orbit stays far
from the forbidden point ($\max_p\lvert\cos\theta_p\rvert \ge 0.43$, against 0 there) and the norm is
just small at that size. The guard now tests $\max_p\lvert\cos\theta_p\rvert > 0.05$. These
observations are turned into hypothesis H6 (amendment 2.6), to be tested on the hold-out $\mu_3$
and on the new size $N = 20$.

## 2026-12-18: H6 confirmatory verdict, inconclusive

Run from commit `69df6ff` (tag `plan-v2.6`, clean tree), 30 runs, none failed, 10 minutes. Data
`results/h6/ring.npz`, verdict `results/h6/h6_verdict.json`.

**H6 inconclusive:** 73 of 93 pairs concordant, $C = 0.785$ (supported at $C \ge 0.8$, refuted at
$C < 0.6$). The threshold is not moved.

Ring, $N = 20$: $g_{\mathrm{late}}$ / growth of $\Delta S$:
$-0.10$: 0.0559 / 0.159; $-0.05$: 0.0435 / 0.144; $+0.20$: 0.0392 / 0.092; $0$: 0.0319 / 0.106;
$+0.15$: 0.0285 / 0.023; $+0.025$: 0.0277 / 0.081; $+0.125$: 0.0254 / 0.0072; $+0.05$: 0.0248 / 0.055;
$+0.10$: 0.0238 / 0.012; $+0.075$: 0.0235 / 0.030. $g_{\mathrm{late}}$ is identical at $N = 16, 18,
20$; the growth of $\Delta S$ changes by at most 25 % between them.

Exploratory reading: far from the optimum the leakage orders complexity growth well; between
$\mu_3 = 0.05$ and $0.15$ the leakage barely changes (0.0235 to 0.0285) while the growth of $\Delta S$
changes eightfold, and the two minima differ ($\mu_3 \approx 0.075$ for leakage, $0.125$ for
complexity). Nearly all discordant pairs lie there. A single leakage number is too coarse near the
optimum; which fluctuations leak, not only how much, seems to matter. This motivates pillar 2.

## 2026-12-21: state of the art rewritten; first exploratory test of the linearized theory

**State of the art.** `docs/state_of_the_art.md` rewritten for a reader with a first course in
quantum mechanics: glossary (section 0), every technical word explained at first use, same claims and
same references (70 cited keys, all in the reference list), our results updated (C1, C0, H1, H6),
pillar 4 references added, reading status updated.

**Linearized theory, exploratory** (`linear.py`). $\delta(t) = \sum_a c_a O_a\varphi(t)$ with
$O_a \in \{n_j, \sigma^+_j, \sigma^-_j\}$ ($3N$ operators), McLachlan projection of
$\dot\delta = -iH\delta - r$, RK4 step 0.005. Néel, open chain, against exact evolution:

| $t$ | $1-F(\varphi)$ | $1-F(\psi_{\mathrm{lin}})$ | $w_2$ exact | $w_2$ lin | $\Delta S$ exact | $\Delta S$ lin |
|---|---|---|---|---|---|---|
| 0.6 ($N=12$) | $2.9\times10^{-3}$ | $4.3\times10^{-6}$ | $9.9\times10^{-9}$ | $1.5\times10^{-6}$ | $-0.0082$ | $-0.0082$ |
| 1.0 ($N=12$) | $2.8\times10^{-2}$ | $4.8\times10^{-4}$ | $2.0\times10^{-6}$ | $1.7\times10^{-4}$ | $-0.0182$ | $-0.0163$ |
| 2.0 ($N=12$) | 0.149 | 0.041 | $4.5\times10^{-3}$ | $9.6\times10^{-3}$ | 0.085 | 0.118 |
| 2.0 ($N=16$) | 0.170 | 0.055 | $4.6\times10^{-3}$ | $1.1\times10^{-2}$ | 0.085 | 0.126 |

- The linear correction captures most of what the orbit misses at early times: the infidelity drops
  by a factor 60 to 700 up to $t = 1$, and $\Delta S$ is right to 10 % up to $t = 1$.
- $w_2$ is overestimated at early times (100 times at $t = 1$): the exact $w_2$ starts as $t^{12}$
  (onset law, 2026-12-18), the linear state does not reproduce the cancellations that delay it.
  Between $t = 1.6$ and $2.2$, $w_2$ is overestimated by a factor 1.5 to 12 and $\Delta S$ by 25 % to
  100 %.
- At $t \approx 2.4$, when the orbit passes through the mirrored Néel state (a singular point of the
  family), the linear state breaks down ($1 - F$ jumps to 0.95). Writing $\delta = B c$ fails when
  the basis $B = \{O_a\varphi\}$ loses rank. Next: evolve $\delta$ as a vector projected onto the
  excitation space at each step, which does not depend on a basis.

## 2026-12-21: projected linearized theory, and the need for pair excitations

`linear.evolve_projected` keeps $\delta$ as a vector, takes a midpoint step of
$\dot\delta = -iH\delta - r$ and projects it on $\mathrm{span}\{O_a\varphi\}$ through a rank-revealing
SVD, so no basis has to stay regular. Néel, open chain, $t \le 6$; step 0.005 against 0.0025 differ by
$4 \times 10^{-4}$.

- No breakdown at the singular points any more; $1 - F$ to the exact state is reduced by a factor 60
  to 700 up to $t = 1$, and by 1.5 to 3 afterwards.
- At each passage of the orbit through the mirrored Néel state ($t \approx 2.4$) and Néel
  ($t \approx 4.8$), the predicted entanglement drops abruptly ($N = 16$: $\Delta S$ from 0.134 to
  0.057 at $t = 2.4$, from 0.298 to 0.070 at $t = 4.8$; exact: 0.100 to 0.104, 0.246 to 0.251). Néel
  and its mirror are product states: single-site excitations of a product state carry no
  entanglement, so the projection erases what had been built. This is a limit of first-order
  (single-excitation) theory, not a numerical defect. Spin-wave theories create fluctuations in
  pairs; pair excitations are the natural next step.
- Relevance to H2 (frozen in v2.0 for single excitations, family A, $N = 20, 22$): on these
  exploratory runs (Néel, $N = 12, 16$) the error on $\Delta S$ exceeds 25 % from $t \approx 1.2$,
  where $\Lambda \approx 0.07 \le 0.3$. H2 has not been tested; the amendment that prepares its test
  must disclose these runs.
