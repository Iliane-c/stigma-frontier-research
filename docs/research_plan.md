# STIGMA: research plan

**Version 2.0, frozen on 2026-12-18 (git tag `plan-v2.0`). Amendment 2.1 of the same day adds an
exploratory pillar 4 (section 12); amendment 2.2 adds rules for exploration, hold-out data and
reproducibility (sections 9.4 and 9.5); amendment 2.3 fixes how C0 and C1 combine initial states; amendment 2.4 fixes the analysis of H1; amendment 2.5 fixes the robustness check of phase 1; amendment 2.6 adds the confirmatory hypothesis H6.
None changes a confirmatory hypothesis or threshold.**

Freezing means that this file is committed and tagged `plan-v2.0` in git *before* any confirmatory
computation is run. After that, the research question, hypotheses, thresholds and analysis below
may only change through a dated amendment (section 11) that says what changed and why. Analyses not
listed here are reported as *exploratory*. All thresholds marked must be confirmed
before the freeze.

---

## 1. Research question

> **When the classical dynamics obtained by projecting quantum dynamics onto weakly entangled
> states is stable (zero Lyapunov exponent), does leakage off the variational manifold replace
> chaos as the driver of complexity growth, and does it set the frontier of classical
> simulability?**

We answer it for the quantum many-body scars of the PXP model.

**Angle of attack.** We treat the scar dynamics as a classical orbit plus small quantum
fluctuations that leak out of it, in the spirit of rotor/spin-wave theory, where a collective
variable carries the nonlinear dynamics and linearized spin waves describe the dynamics leaking
out of the collective sector (Roscilde, Comparin and Mezzacapo 2023). Three pillars, plus an exploratory fourth:

1. **Rigour.** Prove that leakage bounds the complexity seen at a cut, with a constant independent
   of system size (Lieb-Robinson argument).
2. **Prediction.** Linearize the fluctuations around the periodic orbit and predict, without
   running a many-body simulation, the growth of entanglement, the required bond dimension and the
   time at which a classical description fails.
3. **A map of the frontier.** Test whether leakage predicts the breakdown time of several classical
   methods: MPS with TDVP, Clifford-augmented MPS (CA-TDVP) and time-dependent variational Monte
   Carlo with a pair-product wave function.
4. **Unification (exploratory, section 12).** Test whether leakage plays the role of an effective
   Planck constant: three independent ways of making a scar more classical (deforming the
   Hamiltonian, squeezing the initial state, increasing the spin) should act through one quantity.

## 2. Background

### 2.1 Literature

The full review is in `docs/state_of_the_art.md`. In short:

- The TDVP projection of PXP has a stable periodic orbit that explains the revivals (Ho et al.
  2019), inside a mixed phase space (Michailidis et al. 2020); requantizing the orbit gives the scar
  states (Turner et al. 2021).
- Leakage measures how fast the exact state leaves the manifold. Its link to entanglement growth is
  only intuitive, and a bound on fidelity decay is conjectured (Michailidis et al. 2020). The decay
  of revivals has been computed from the lowest-order quantum fluctuations around the orbit with the
  truncated Wigner method (Werman 2020).
- In chaotic regions, entanglement growth is set by the Lyapunov exponents of the projected
  dynamics (Hallam et al. 2019; Leontica and Green 2025). On the stable orbits of PXP these exponents
  vanish (Michailidis et al. 2020), so this mechanism does not apply to scars.
- Magic and the limits of Clifford-augmented methods: Shao et al. 2026; Masot-Llima et al. 2026.
  Magic barrier during thermalization: Ebner et al. 2026; Minar et al. 2026.

### 2.2 Pilot results (exploratory, disclosed because they shaped the hypotheses)

From `docs/logbook.md`, open chain, orbit from Néel:

1. A standard MPS needs about three times less bond dimension from Néel than from the polarized
   state ($N = 22$, $t \le 20$).
2. Single-cut nonlocal magic saturates near $0.5$ for both initial states.
3. The global bound of section 4.1 holds for $N = 12, 16, 20$ and is almost saturated for
   $t \le 1$ (ratio $0.92$ to $0.99$).
4. The exact state really leaves the $\chi = 2$ family: its distance to the whole family is only
   about 10 % below its distance to the TDVP point.
5. The discarded weight at the central cut does not depend on $N$ at equal time and lies between
   $0.20\,\Lambda^2$ and $0.32\,\Lambda^2$ at $t = 2, 4.75, 10$ for $N = 12, 16, 20$, with a weak
   increase with $N$ (a power law in $N$ between $N = 12$ and $20$ gives exponents between $0.36$ and $0.50$, depending on the time point).
6. Leakage accumulates incoherently: $\lVert\psi - \varphi\rVert^2 \approx N\int_0^t \gamma^2$ (ratio
   $0.83$ to $1.04$ for $N = 12, 16, 20$ and $2 \le t \le 10$), while $w_2$ starts after a delay
   and then grows like $t^{1.75}$ (logbook, 2026-12-18).

## 3. Definitions

### 3.1 Orbit and leakage

$\varphi(t) = \psi_{\theta(t)}$ is the trajectory of the bond-dimension-2 family
$\theta = (\theta_e, \theta_o)$ of Ho et al., obtained by the McLachlan principle. The **leakage
rate** and the **cumulative leakage** are

```math
\gamma(t) = \frac{1}{\sqrt{N}} \big\lVert \dot\varphi(t) + i H \varphi(t) \big\rVert ,
\qquad
\Lambda(t) = \int_0^t \gamma(s)\, ds ,
\qquad
\bar\gamma = \frac{\Lambda(T)}{T},
```

with $T$ the period of the orbit (or $T = 5$ for trajectories that are not periodic).

### 3.2 Complexity of the exact state

For $\psi(t) = e^{-iHt}\psi(0)$ with $\psi(0) = \varphi(0)$, at the central cut, with Schmidt values
$\lambda_1 \ge \lambda_2 \ge \dots$ and reduced state $\rho_A$:

- discarded weight beyond rank 2, $w_2(t) = \sum_{i > 2} \lambda_i(t)$;
- entanglement entropy $S(t)$ and the excess over the orbit, $\Delta S(t) = S(t) - S_\varphi(t)$;
- required bond dimension $\chi_\varepsilon(t)$, the smallest $\chi$ with
  $\sum_{i > \chi} \lambda_i \le \varepsilon$, for $\varepsilon \in \{10^{-4}, 10^{-3}\}$;
- trace-distance nonlocal magic $M_{\mathrm{NL}}(t)$ and anti-flatness
  $\mathcal{A}(t) = \mathrm{Tr}\,\rho_A^3 - (\mathrm{Tr}\,\rho_A^2)^2$.

### 3.3 Frontier

- **Representability frontier** (exact states): $t^{\mathrm{rep}}_\varepsilon(\chi_{\max})$ is the
  first time with $\chi_\varepsilon(t) > \chi_{\max}$, for $\chi_{\max} \in \{2, 4, 8, 16, 32\}$.
- **Method frontier** (phase 2): for each classical method $m$ at fixed cost,
  $t^*_m(\varepsilon)$ is the first time at which
  $1 - \lvert\langle \psi_{\mathrm{exact}} \vert \psi_m \rangle\rvert^2 > \varepsilon$
  (for $N \le 26$), or at which a local observable deviates by more than $\varepsilon$ from a
  converged reference (larger $N$).

## 4. Established results (not hypotheses)

### 4.1 Global bound

With $\delta = \psi - \varphi$, one has $\dot\delta = -iH\delta - (\dot\varphi + iH\varphi)$. Since
$H$ is Hermitian,

```math
\lVert \psi(t) - \varphi(t) \rVert \le \sqrt{N}\, \Lambda(t)
\qquad\Longrightarrow\qquad
w_2(t) \le N\, \Lambda(t)^2 ,
```

the second inequality by the Eckart-Young theorem, since $\varphi(t)$ has Schmidt rank 2. Checked
numerically for $N = 12, 16, 20$ (`reference_python/check_leakage_bound.py`).

### 4.2 Arithmetic nonlocal magic of an exact scar

The projection onto the blockaded space of the stabilizer eigenstate of Dooley (2026) is the exact
scar of Ivanov and Motrunich (2024), with a flat Schmidt spectrum of Lucas rank $L_L$; its nonlocal
magic is $\log_2\big(L_L / 2^{\lfloor \log_2 L_L \rfloor}\big)$, nonzero for $L > 3$
(Bugeaud, Mignotte and Siksek 2006). It stays below 1 bit and is not a driver of simulation cost.

## 5. Pillar 1: leakage and complexity (laws and bounds)

### C0: the global deviation follows the incoherent leakage

**Statement.** The leaked pieces add up incoherently, as in a decay governed by Fermi's golden rule:

```math
\lVert \psi(t) - \varphi(t) \rVert^2 \;=\; \kappa\, N \int_0^t \gamma(s)^2\, ds ,
```

with $\kappa$ of order 1 and independent of $N$ and of the initial state.

- **Fit.** For each initial state, $\kappa$ is the least-squares slope through the origin of
  $\lVert\psi - \varphi\rVert^2$ against $N\int_0^t\gamma^2$ over the sampled times
  $t \in [2, 10]$, at $N = 20$; the log-log slopes are fitted on the same window.
- **Prediction**. Over family A and family B, the fitted
  $\kappa$ lies in $[0.6, 1.4]$ for every initial state, with a spread across states below a factor 1.5.
- **Refuted if** $\kappa$ varies by more than a factor 2 across initial states, or if the
  log-log slope of the left-hand side differs from that of $\int \gamma^2$ by more than $0.3$.
- Pilot result 6 is the Néel case only; the confirmatory test is across states and deformations.
- **Theory.** Derive $\kappa$ from the time correlation of the leakage vector
  $\dot\varphi + iH\varphi$ along the orbit (a golden-rule estimate).

### C1: leakage bounds the complexity at a cut, independently of $N$

**Statement to prove.**

```math
w_2(t) \;\le\; C\, \Lambda(t)^2 ,
```

with $C$ independent of $N$, possibly up to a correction that vanishes when $\Lambda$ is small.
Strategy: only the leakage inside the Lieb-Robinson light cone of the cut can create Schmidt values
there; leakage far from the cut contributes to $\lVert \psi - \varphi \rVert$ but not to $w_2$.

**Numerical test.** For each $N \in \{12, 14, 16, 18, 20, 22\}$, let
$R(N) = \max_{t \in [0, 10]} w_2(t) / \Lambda(t)^2$ (excluding $t < 0.5$, where both sides are at
round-off level). Fit $R(N) \propto N^{\beta}$.

- **Prediction**. $\beta \le 0.5$.
- **Refuted if** $\beta \ge 0.8$, which would mean the global factor $N$ is essentially needed.
- Pilot result 5 gives $0.36$ to $0.50$ on three time points only, close to the threshold; the confirmatory test uses the
  full time scan and six sizes.

### H1: the frontier scales as the inverse leakage rate

C1 alone is an upper bound: it gives a lower bound on the frontier, not its value. If, in
addition, the local complexity tracks the coherent leakage ($w_2 \approx C\,\Lambda^2$, as the
pilot suggests after the onset, $w_2 \propto t^{1.75}$) and $\gamma$ is roughly constant, then
$w_2 \approx C\bar\gamma^2 t^2$ and

```math
t^{\mathrm{rep}}_\varepsilon(2) \;\approx\; \sqrt{\varepsilon / C}\;\bar\gamma^{-1} ,
```

that is $\alpha = 1$. If instead the local complexity followed the incoherent leakage of C0
($w_2 \propto (\int\gamma^2)^2 \propto \bar\gamma^4 t^2$), one would find $\alpha = 2$. The test
below discriminates between the two pictures.

Fit $t^{\mathrm{rep}}_\varepsilon(\chi_{\max}) = c\,\bar\gamma^{-\alpha}$ across the initial states
of family A and the deformations of family B (section 8).

- **Prediction**. $0.7 \le \alpha \le 1.3$ with $R^2 \ge 0.8$, for
  $\chi_{\max} \in \{2, 4, 8\}$ and both values of $\varepsilon$.
- **Refuted if** $\alpha$ lies outside $[0.5, 1.5]$ or $R^2 < 0.6$ for a majority of the six
  $(\chi_{\max}, \varepsilon)$ pairs.
- Comparisons across sizes alone do not count as support: pilot result 5 shows they are
  trivially similar. The test is across initial states and deformations, at $N = 20$.
- If $\alpha$ falls in $[1.5, 2.5]$ instead, H1 is refuted and the outcome is reported as
  evidence for the incoherent picture (section 10).

## 6. Pillar 2: orbit plus linearized fluctuations (prediction)

### Method

Write $\psi(t) = \varphi(t) + \delta(t)$ and keep $\delta$ to first order in the space of single
local excitations of $\varphi$: states obtained by acting on $\varphi$ with one local operator,
labelled by momentum $k$ in a translation-invariant chain. This is the analogue of linear spin
waves around the classical orbit. The source term is the leakage
$-(\dot\varphi + iH\varphi)$, and the mode equations are linear with coefficients that are
periodic in time (period $T$ of the orbit). We compute:

- the Floquet spectrum of the linearized modes, to see whether some modes grow (parametric
  instability) or all stay bounded;
- the predicted mode populations, entanglement $\Delta S(t)$ and discarded weight $w_2(t)$, using
  the Gaussian (quasi-free) approximation for the fluctuations.

### H2: the linearized theory predicts complexity while leakage is small

- **Prediction**. For $\Lambda(t) \le 0.3$, the predicted $w_2(t)$ and
  $\Delta S(t)$ agree with the exact values within 25 % for family A at $N = 20$ and $22$.
- **Refuted if** the relative error exceeds 50 % for more than half of the sampled times with
  $\Lambda(t) \le 0.3$.
- **Exploratory.** Whether the Floquet spectrum has unstable bands, and whether their growth rates
  explain the change of slope of $w_2(t)$ at later times.

## 7. Pillar 3: a map of the frontier (phase 2)

### H3: leakage predicts the breakdown of every classical method

For each initial state of families A and B, measure $t^*_m(\varepsilon)$ for three methods at
equal wall-clock cost: MPS with TDVP, CA-TDVP, and time-dependent variational Monte Carlo with a
pair-product wave function.

- **Prediction** (exploratory until a later amendment). For each method, the Spearman correlation between $t^*_m$ and
  $\bar\gamma^{-1}$ is at least $0.6$.
- **Refuted if** it is below $0.3$ for at least two of the three methods.
- **Secondary prediction** (exploratory until a later amendment). The gain of CA-TDVP over TDVP is correlated (Spearman at
  least $0.6$) with the reduction of cumulative leakage obtained in the best Clifford frame (a
  translation-invariant layer of identical two-qubit Cliffords, 20 classes).

### H4 (secondary): scars avoid the magic barrier

Overshoot $B = \max_{t \le 30} \mathcal{A}(t) / \overline{\mathcal{A}}_{[20, 30]}$.

- **Prediction** (exploratory until a later amendment). $B_{\mathrm{pol}} \ge 1.2$ and $B_{\text{Néel}} < B_{\mathrm{pol}}$.
- **Refuted if** $B_{\text{Néel}} \ge B_{\mathrm{pol}}$; inconclusive if $B_{\mathrm{pol}} < 1.2$.

## 8. Systems and initial states

- **Model.** PXP, open chain, even $N$; exact computations for $N \le 22$, $t \in [0, 30]$, time
  step $0.05$ (RK4 step $0.01$ for the orbit); MPS and Monte Carlo for $N = 24$ to $40$ in phase 2.
- **Family A (on the manifold).** Néel, $(\theta_e, \theta_o) = (\pi/2, 0)$; the orbit points at
  $t = 1.2$ and $t = 2.4$; the eight other points of the $\chi = 2$ manifold with offsets
  $(\Delta\theta_e, \Delta\theta_o) \in \{-0.2, 0, 0.2\}^2$ around the Néel point (eleven states
  in total). Each initial state is $\psi(0) = \varphi(0) = \psi_{\theta(0)}$.
- **Family B (deformations).** PXP plus the deformation of Michailidis et al. (2020),

  ```math
  H_{\mu_3} = \mu_3 \sum_i P_{i-2}\big(\sigma^+_{i-1}\sigma^-_i\sigma^+_{i+1} + \mathrm{h.c.}\big)P_{i+2},
  \qquad \sigma^+ = |1\rangle\langle 0| ,
  ```

  which exchanges $010 \leftrightarrow 101$ on three sites whose outer neighbours are in the ground
  state. Grid: $\mu_3 \in \{-0.10, -0.05, 0, 0.05, 0.10, 0.15, 0.20, 0.25\}$, Néel initial state.
  In our convention the first revival is best near $\mu_3 \approx 0.12$ ($F = 0.985$ at
  $\mu_3 = 0.10$, $N = 16$ ring) and degrades on both sides, so the grid spans leakage rates from
  very small to larger than at $\mu_3 = 0$.
- **Controls.** Polarized state (thermalizing); five random product states of the blockaded space
  (seeds 1 to 5).

## 9. Analysis plan

### 9.1 Order of work

1. Phase 0 (before the freeze): fix family B; confirm the thresholds.
2. Phase 1 (exact states, Python, then cross-checked in Julia): C1 numerics, H1, H4; write the
   proof attempt for C1.
3. Phase 1b: linearized theory (H2), first in Python on small chains.
4. Phase 1c (exploratory, section 12): spin-$S$ PXP and squeezed initial states; pilot at small
   $N$, then thresholds by amendment before any confirmatory run.
5. Phase 2 (Julia): TDVP, CA-TDVP and Monte Carlo; H3.

### 9.2 Statistics

Fits by least squares in log-log scale; uncertainties by bootstrap over initial states (1000
resamples). The thresholds above are the only tests; every other number is descriptive.

### 9.3 Robustness checks

- Halving the time step changes $\Lambda$, $w_2$ and $t^{\mathrm{rep}}$ by less than 5 %.
- Results hold for both values of $\varepsilon$ and for the two central cuts.
- Clifford search: 720 gates and 20 classes give the same result to $10^{-8}$.

### 9.4 Exploration and hold-out data

Exploration is free, but it is never allowed to confirm itself.

- **Hold-out set.** The following data are not computed during exploration:
  size $N = 24$; random blockaded product states with seeds 6 to 10; family A', the four points
  with offsets $(\Delta\theta_e, \Delta\theta_o) \in \{-0.1, 0.1\}^2$ around Néel; and
  $\mu_3 \in \{0.025, 0.075, 0.125\}$. The list lives in `reference_python/rigor.py`, whose
  `require_access` refuses to compute them unless the run is confirmatory (below).
- **Promotion.** An exploratory finding becomes a hypothesis only through a dated amendment that
  states the prediction, the threshold and the refutation criterion, committed and tagged before
  the hold-out data are computed. It is then tested on the hold-out set only. A finding that fails
  there is reported as a failed prediction.
- **Exploratory log.** Every exploratory analysis gets a logbook entry, including those that show
  nothing. The paper reports how many exploratory analyses were run.
- **No moving thresholds.** A threshold is never changed after the data it applies to have been
  seen. A changed threshold is a new hypothesis, tested on new data.
- **C0, C1, H1, H2** keep the data of sections 5, 6 and 8, which are not hold-out.

### 9.5 Reproducibility

- A confirmatory run needs `STIGMA_CONFIRMATORY=<plan tag>` and a clean working tree, so that the
  exact code is in git. Every result file stores its provenance (commit, dirty flag, script, date,
  versions) through `rigor.save_npz`.
- Before a confirmatory run, the code it uses has passing tests against an independent
  construction (dense matrices, known analytic limits or published values).
- Every confirmatory number is recomputed independently in Julia before publication; a
  disagreement beyond the stated tolerance blocks the result until explained.
- Each figure in the paper is produced by one committed script from stored result files.

## 10. Possible outcomes and the paper each one gives

| Outcome | Paper |
|---|---|
| C1 proved or supported, H1 and H2 supported | "Leakage, not chaos, sets the classical frontier of quantum many-body scars" (theorem, predictive theory, numerics) |
| H1 refuted with $\alpha \approx 2$ | Local complexity follows the incoherent leakage: the frontier scales as $\bar\gamma^{-2}$, a golden-rule law |
| C1 supported, H2 refuted | The bound holds but linear fluctuations are not enough: identify the missing nonlinear mechanism |
| C1 refuted | Leakage far from the cut matters: report the size dependence and what replaces the local bound |
| H5 supported (section 12) | "Leakage is the effective Planck constant of quantum many-body scars": one quantity unifies Hamiltonian deformations, squeezing and the large-spin classical limit |
| H3 supported | One classical quantity predicts the breakdown of three classical methods: a practical tool for benchmarking Rydberg simulators |

Every outcome is reported. A negative result is a result.

## 11. Amendments

Format: the date, what changed, why, and whether any confirmatory data had been seen.

- **2026-12-17, version 2.0.** The research question changed from a methods question (does
  CA-TDVP extend reliable simulation time, and which magic measure predicts the gain) to the
  question of section 1, because the literature review showed that the leakage-complexity link is
  open and the arithmetic magic floor of section 4.2 is too small to explain simulation cost.
  Restructured the same day around three pillars (local bound, linearized theory, map of the
  frontier) after pilot results 4 and 5; the former frontier hypothesis became a consequence of C1,
  and the Clifford hypothesis moved to phase 2. No confirmatory data had been seen.
- **2026-12-18, freeze.** Thresholds of C0, C1, H1 and H2 confirmed by the team as proposed.
  Family B fixed to the $\mu_3$ deformation (section 8). H3 and H4 are kept as exploratory until
  their thresholds are confirmed by a later amendment, before any phase 2 run. Data seen before the
  freeze: pilot results 1 to 6 (Néel only, $N \le 22$) and the $\mu_3$ revival scan of the logbook;
  no run of families A or B for C0, C1, H1 or H2.
- **2026-12-18, version 2.1.** Added pillar 4 (section 12), exploratory, after a second reading of
  recent literature: squeezing enhances PXP scars (Windt and Pichler 2022), genuine scars along
  classical orbits exist in local spin chains (Pizzi et al. 2025), and the many-body Ehrenfest time
  is only understood for chaotic collective systems, where it grows as $\ln N$. Nothing in C0, C1,
  H1 or H2 changed. Data seen: none for pillar 4.
- **2026-12-18, version 2.2.** Added sections 9.4 (exploration, hold-out set, promotion of
  findings) and 9.5 (reproducibility), enforced by `reference_python/rigor.py`. Reason: the project
  will explore many directions, and findings born in exploration must be confirmed on data that
  were not seen. No hold-out data had been computed.
- **2026-12-18, version 2.3.** Clarifications fixed before any confirmatory run, because the frozen
  text left them open. C1: $R(N)$ is the worst case over the initial states of families A and B
  and over the sampled times, $R(N) = \max_{\text{states}} \max_{t \in [0.5, 10]} w_2/\Lambda^2$,
  since the bound claims one constant for all states; $\beta$ per state is reported as
  descriptive. C0: the refutation by log-log slopes applies if the slopes differ by more than
  $0.3$ for any initial state; a result that is neither supported nor refuted is reported as
  inconclusive. Family A orbit points are taken on the $\mu_3 = 0$ Néel orbit at the same $N$;
  family B shares its $\mu_3 = 0$ member with the Néel state of family A (18 distinct states).
  The confirmatory code (`run_phase1.py`, `analyze_phase1.py`) is committed with this amendment,
  before any confirmatory data exist. Data seen: a smoke test at $N = 8, 10$ only.
- **2026-12-18, version 2.4.** Analysis of H1 fixed before any representability time is computed.
  (a) $\bar\gamma = \Lambda(5)/5$ for every state (no per-state period). (b) $N = 20$, data of the
  phase 1 run; $t^{\mathrm{rep}}_\varepsilon(\chi_{\max})$ is the first sampled time at which the
  Schmidt weight beyond rank $\chi_{\max}$ exceeds $\varepsilon$. A state that does not cross before
  $t = 10$ is excluded from that fit and counted; a pair $(\chi_{\max}, \varepsilon)$ with fewer than
  10 crossing states gets no verdict. (c) Fit of $\ln t^{\mathrm{rep}}$ against $\ln\bar\gamma$ by
  least squares, $R^2$ in log scale. A pair passes if $0.7 \le \alpha \le 1.3$ and $R^2 \ge 0.8$ and
  fails if $\alpha \notin [0.5, 1.5]$ or $R^2 < 0.6$. H1 is supported if every pair with a verdict
  passes and at least 4 pairs have one; refuted if more than half of the pairs with a verdict fail;
  otherwise inconclusive. Pairs with $\alpha \in [1.5, 2.5]$ are reported as the incoherent
  picture. Data seen: $\bar\gamma$ of every state at $N = 20$ (logbook, phase 1 verdicts); no
  $t^{\mathrm{rep}}$.
- **2026-12-18, version 2.5.** Robustness check of phase 1 (section 9.3), fixed before it is run. The
  fixed-step integration of the $\chi = 2$ orbit used in phase 1 (RK4, step 0.01, least-squares
  velocity) is not converged at $N = 16$ after $t \approx 7.1$ (infidelity $4 \times 10^{-3}$ to the
  converged orbit, $\bar\gamma$ too large by 9 %), so the check of section 9.3 fails there. The
  phase 1 data are recomputed with the orbit integrated by DOP853 (rtol $10^{-10}$, checked against
  $10^{-8}$) and the smooth velocity of `Chi2Family(reg=1e-6)`, everything else unchanged
  (`run_phase1_robust.py`), and analysed by the frozen scripts. Both sets of verdicts are reported;
  where they differ, the converged one is the verdict of record. Data seen: the convergence test at
  $N = 16$ (Néel) only; no robust phase 1 data.
- **2026-12-18, version 2.6.** New confirmatory hypothesis H6, from exploration on the ring (logbook,
  2026-12-18), fixed before any hold-out or $N = 20$ ring data exist.
  *Statement.* Without edges, leakage orders complexity growth: on the ring, of two Néel states
  with different $\mu_3$, the one with the larger late leakage rate
  $g_{\mathrm{late}} = \frac{1}{6}\int_4^{10}\gamma\,dt$ has the larger growth rate of
  $\Delta S = S(\psi) - S(\varphi)$ (least-squares slope over $t \in [4, 10]$, half-ring
  bipartition). *Data.* Ring, Néel, $\mu_3 \in \{-0.10, -0.05, 0, 0.05, 0.10, 0.15, 0.20\}$ and the
  hold-out values $\{0.025, 0.075, 0.125\}$, at $N = 16, 18$ and at the new size $N = 20$; orbits by
  `explore_ring.run` (DOP853 at rtol $10^{-8}$ and $10^{-10}$, smooth velocity `reg = 1e-6`, guard
  against the forbidden all-excited point). *Pairs tested.* At $N = 16, 18$, every pair with at
  least one hold-out $\mu_3$; at $N = 20$, every pair. *Prediction.* The fraction $C$ of concordant
  pairs is at least 0.8. *Refuted if* $C < 0.6$; inconclusive otherwise, or if more than 3 of the 30
  runs fail a check (failed runs are excluded and counted). Code: `run_h6.py`, `analyze_h6.py`,
  committed with this amendment. Data seen: the ring runs at $N = 16, 18$ for the exploratory
  $\mu_3$ grid ($C \approx 0.9$ among them); no hold-out $\mu_3$, no ring data at $N = 20$.

## 12. Pillar 4 (exploratory): leakage as an effective Planck constant

### Idea

In a collective system the classical limit is controlled by a small parameter
$\hbar_{\mathrm{eff}} \sim 1/S$ or $1/N$, and the time over which the classical description holds
(the Ehrenfest time) is set by it: $\tau_E \sim \lambda^{-1}\ln(1/\hbar_{\mathrm{eff}})$ when the
classical flow is chaotic, a power of $1/\hbar_{\mathrm{eff}}$ when it is regular. A chain of
spins $1/2$ has no such parameter, yet its scars behave quasi-classically for a finite time. We
conjecture that the leakage rate plays this role:

```math
\hbar_{\mathrm{eff}} \;\longleftrightarrow\; \bar\gamma
\qquad\text{(or } \textstyle\int_0^T \gamma^2\,dt / T \text{ in the incoherent picture of C0)} .
```

If this is right, every way of making the scar more classical acts through leakage, and the time
at which the state stops following the orbit is a single function of the leakage rate.

### Three independent knobs

1. **Hamiltonian deformation.** Family B ($\mu_3$, section 8). Changes the dynamics.
2. **Squeezed initial states.** Changes the initial fluctuations, not the orbit. With the Néel state
   written as the even sublattice fully excited and the odd sublattice in the ground state, define

   ```math
   |\psi_\zeta\rangle = \exp\!\Big(-i\,\frac{\zeta}{N_e}\,\big(S^x_e\big)^2\Big)\,|\text{Néel}\rangle ,
   \qquad S^x_e = \tfrac12 \sum_{j\ \mathrm{even}} X_j ,
   ```

   (one-axis twisting of the even sublattice). It stays in the blockaded space because even sites
   are never adjacent and odd sites stay in the ground state. The axis of twisting and its
   generalization to points of the orbit are fixed by the linearized theory of pillar 2 (the
   squeezing that best matches the stable Floquet direction). This definition is our choice and
   will be compared with the construction of Windt and Pichler (2022) before use.
3. **Larger spin.** Spin-$S$ PXP model, the standard classical limit with
   $\hbar_{\mathrm{eff}} = 1/S$:

   ```math
   H_S = \Omega \sum_j P_{j-1}\,\frac{S^x_j}{S}\,P_{j+1}, \qquad P = |{-S}\rangle\langle{-S}| ,
   ```

   which reduces to our PXP at $S = 1/2$ (since $X = 2S^x$). Néel generalizes to even sites in
   $|{+S}\rangle$ and odd sites in $|{-S}\rangle$; the variational family is the same product of
   spin coherent states on two sublattices (Hu and Wu 2025 study its TDVP).
   Sizes: $S = 1/2$ up to $N = 22$; $S = 1$ and $S = 3/2$ up to the largest $N$ whose blockaded
   space fits in memory (to be fixed by the pilot).

### Observables

- The orbit fidelity $F_{\mathrm{orb}}(t) = |\langle\varphi(t)|\psi(t)\rangle|^2$ and the
  **many-body Ehrenfest time** $t_E$, the first time at which
  $F_{\mathrm{orb}}(t) \le F_{\mathrm{orb}}(0)/2$. For a squeezed state $\varphi$ is the TDVP orbit
  started from the product state with the same mean angles.
- The method frontier $t^{\mathrm{rep}}$ of section 3.3, the leakage $\gamma$, $\Lambda$, and the
  deviation $\|\psi - \varphi\|^2$ of C0.

### H5 (exploratory): one leakage law for three knobs

- **H5a (collapse).** For knobs 1 and 3, $t_E$ and $t^{\mathrm{rep}}$ plotted against $\bar\gamma$
  (or against the incoherent rate) fall on one curve, within the spread between system sizes.
- **H5b (squeezing).** Squeezing along the stable direction predicted by pillar 2 lowers the
  growth rate of $\|\psi - \varphi\|^2$ and delays $t_E$; squeezing along the orthogonal
  direction does the opposite. The optimal $\zeta$ is predicted by the linearized theory before
  it is measured.
- **What would refute the idea.** No collapse: two knobs that give the same $\bar\gamma$ give
  $t_E$ differing by more than a factor 2. Then leakage is not the effective Planck constant and we
  report which extra variable is needed.
- **Status.** Exploratory. A pilot at small $N$ fixes the sizes, the squeezing grid and the
  threshold for "one curve"; a later amendment turns H5 into a confirmatory hypothesis before any
  confirmatory run.

### References for this pillar

- B. Windt, H. Pichler, Squeezing quantum many-body scars, Phys. Rev. Lett. 128, 090606 (2022). https://doi.org/10.1103/PhysRevLett.128.090606
- A. Pizzi, L.-H. Kwan, B. Evrard, C. B. Dag, J. Knolle, Genuine quantum scars in many-body spin systems, Nat. Commun. (2025). https://doi.org/10.1038/s41467-025-61765-3
- Z. Hu, B. Wu, Variational method for $\mathbb{Z}_K$ wavefunctions in spin-$J$ PXP model, arXiv:2501.09301 (2025). https://arxiv.org/abs/2501.09301
- A. L. Corps, S. Gómez, P. Stránský, A. Relaño, P. Cejnar, Chaos, thermalization and breakdown of quantum-classical correspondence in a collective many-body system, arXiv:2601.05627 (2026). https://arxiv.org/abs/2601.05627
