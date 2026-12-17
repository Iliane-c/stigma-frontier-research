# STIGMA: research plan

**Version 2.0, draft of 2026-12-17. Status: awaiting approval, then frozen.**

Freezing means that this file is committed and tagged `plan-v2.0` in git *before* any confirmatory
computation is run. After that, the research question, hypotheses, thresholds and analysis below
may only change through a dated amendment (section 10) that says what changed and why. Analyses not
listed here are reported as *exploratory*. Version 2.0 replaces version 1.0 (2026-12-11); the
reasons are given in section 10.

All thresholds marked *(proposed)* are proposals and must be confirmed before the freeze.

---

## 1. Research question

> **When the classical dynamics obtained by projecting quantum dynamics onto weakly entangled
> states is stable (zero Lyapunov exponent), does leakage off the variational manifold replace
> chaos as the driver of complexity growth, and does it set the frontier of classical
> simulability?**

We answer it for the quantum many-body scars of the PXP model. Sub-questions:

- **Q1 (complexity law).** Are entanglement, magic and required bond dimension functions of the
  cumulative leakage alone, independently of the initial state and of the system size?
- **Q2 (frontier).** Does the mean leakage rate predict the time at which a classical
  representation of fixed size stops being accurate?
- **Q3 (two paths).** Does a scar reach complexity without the transient magic peak observed during
  thermalization?
- **Q4 (Cliffords).** Does a Clifford-augmented method help exactly when a Clifford change of frame
  reduces the leakage?

## 2. Background

### 2.1 Literature

- Projecting the dynamics onto a manifold of weakly entangled states (time-dependent variational
  principle, TDVP) gives a classical Hamiltonian system. For PXP it has a periodic orbit that
  explains the scar revivals (Ho et al. 2019), inside a mixed phase space (Michailidis et al. 2020).
  Quasimodes are obtained by requantizing the orbit (Turner et al. 2021).
- **Leakage** measures how fast the exact state leaves the manifold (Ho et al. 2019; Michailidis
  et al. 2020). Michailidis et al. link it to entanglement growth only intuitively, and conjecture,
  without proof in the thermodynamic limit, a bound on the fidelity decay in terms of the square of
  the integrated leakage. Deformations of PXP that reduce leakage are known (Michailidis et al.
  2020; Embedding semiclassical periodic orbits, 2023).
- In chaotic regions, entanglement growth is tied to the Kolmogorov-Sinai entropy of the projected
  dynamics (Hallam, Morley and Green 2019), and Leontica and Green (2025) prove a bound of this
  type through squeezing on the MPS manifold. On the stable orbits of PXP the Lyapunov exponents
  vanish (Michailidis et al. 2020), so this mechanism says nothing about scars.
- Magic growth is known for random circuits and ergodic Hamiltonians (Turkeshi, Tirrito and
  Sierant 2025; Tirrito, Turkeshi and Sierant 2025), with a transient peak during thermalization
  (Ebner et al. 2026; Minar et al. 2026). The bond dimension of a Clifford-augmented MPS is bounded
  by magic quantities (Shao et al. 2026). A 60-atom Rydberg experiment already reaches a regime
  beyond exact classical simulation (Shaw et al. 2024).

### 2.2 Pilot results (exploratory, disclosed because they shaped the hypotheses)

From `docs/logbook.md`, 2026-12-11, $N = 22$ open chain unless stated:

1. From Néel, a standard MPS needs about three times less bond dimension than from the polarized
   state (mean 31 vs 91 at discarded weight $10^{-4}$, $t \le 20$).
2. Single-cut nonlocal magic saturates near $0.5$ for both initial states.
3. Along the $\chi = 2$ orbit, $\lambda_1 \ge 0.973$ at every cut: the orbit is almost a product
   state, and the overlap between the variational and exact states decays
   ($0.985$, $0.89$, $0.75$, $0.56$ at $t = 1, 2, 4.75, 9.5$; $N = 20$).
4. At late times the required bond dimension at precision $10^{-8}$ equals the dimension of the
   constrained half-chain space (Fibonacci numbers).

## 3. Definitions

### 3.1 Orbit and leakage

Let $\varphi(t) = \psi_{\theta(t)}$ be the trajectory of the bond-dimension-2 family
$\theta = (\theta_e, \theta_o)$ of Ho et al., obtained by the McLachlan principle: at each time,
$\dot\theta$ minimizes $\lVert \dot\varphi + i H \varphi \rVert$. The **leakage rate** and the
**cumulative leakage** are

```math
\gamma(t) = \frac{1}{\sqrt{N}} \,\big\lVert \dot\varphi(t) + i H \varphi(t) \big\rVert ,
\qquad
\Lambda(t) = \int_0^t \gamma(s)\, ds .
```

This is the norm convention of the literature (not squared), normalized per site.

### 3.2 Complexity of the exact state

For the exact state $\psi(t) = e^{-iHt}\psi(0)$, at the central cut with Schmidt values
$\lambda_1 \ge \lambda_2 \ge \dots$ and reduced state $\rho_A$:

- entanglement entropy $S(t) = -\sum_i \lambda_i \log_2 \lambda_i$;
- trace-distance nonlocal magic
  ```math
  M_{\mathrm{NL}}(t) = \sqrt{1 - \max_k F_k},
  \qquad
  F_k = \frac{1}{2^k}\Big(\sum_{i \le 2^k} \sqrt{\lambda_i}\Big)^2 ;
  ```
- entanglement anti-flatness $\mathcal{A}(t) = \mathrm{Tr}\,\rho_A^3 - \big(\mathrm{Tr}\,\rho_A^2\big)^2$;
- required bond dimension $\chi_\varepsilon(t)$, the smallest $\chi$ such that
  $\sum_{i > \chi} \lambda_i \le \varepsilon$, with $\varepsilon \in \{10^{-4}, 10^{-3}\}$;
- the same quantity after the best Clifford disentangling sweep, $\chi^{\mathrm{C}}_\varepsilon(t)$
  (phase 2).

### 3.3 Frontier

- **Representability frontier** (phase 1, exact states):
  $t^{\mathrm{rep}}_\varepsilon(\chi_{\max})$ is the first time with
  $\chi_\varepsilon(t) > \chi_{\max}$, for $\chi_{\max} \in \{2, 4, 8, 16, 32\}$.
- **Simulation frontier** (phase 2, MPS codes): $t^*_\varepsilon(\chi_{\max})$ is the first time at
  which $1 - \lvert\langle \psi_{\mathrm{exact}} \vert \psi_{\mathrm{sim}} \rangle\rvert^2 > \varepsilon$,
  for TDVP and CA-TDVP at equal wall-clock cost.

## 4. Exact results (not hypotheses)

### 4.1 Leakage bounds the distance to the orbit

Writing $\delta(t) = \psi(t) - \varphi(t)$, one has
$\dot\delta = -iH\delta - (\dot\varphi + iH\varphi)$. Since $H$ is Hermitian, the norm of
$\delta$ grows at most as fast as the second term, hence

```math
\lVert \psi(t) - \varphi(t) \rVert \;\le\; \sqrt{N}\, \Lambda(t) .
```

**Consequence for the required bond dimension.** $\varphi(t)$ has Schmidt rank 2 at the central
cut. By the Eckart-Young theorem, the weight discarded when $\psi(t)$ is truncated to rank 2 is at
most $\lVert \psi - \varphi \rVert^2$. Therefore

```math
\sum_{i > 2} \lambda_i(t) \;\le\; N\, \Lambda(t)^2
\qquad\Longrightarrow\qquad
t^{\mathrm{rep}}_\varepsilon(2) \;\ge\; \Lambda^{-1}\!\big(\sqrt{\varepsilon / N}\big) .
```

Leakage alone gives a rigorous lower bound on how long a two-dimensional classical description
stays accurate. Combined with the Fannes-Audenaert inequality, the same distance bounds
$\lvert S(t) - S_\varphi(t) \rvert$ as long as $\sqrt{N}\,\Lambda(t) < 1$. The proof must be
written out in full and checked numerically (phase 1, step 2).

**Conjecture C1 (local bound).** Pilot runs (logbook, 2026-12-17) show that the bound above is
loose by a factor of order $N$: the central cut only sees the leakage near it. We conjecture

```math
\sum_{i > 2} \lambda_i(t) \;\le\; C\, \Lambda(t)^2 ,
```

with $C$ independent of $N$, and will try to prove it with a Lieb-Robinson argument. In the pilot
runs, the ratio of the two sides lies between $0.20$ and $0.32$ for $N = 12, 16, 20$ at $t = 2, 4.75, 10$ (a full time scan is still to do).

### 4.2 Arithmetic nonlocal magic of an exact scar

The PXP ring of $N = 2L$ sites has a stabilizer eigenstate made of antipodal Bell pairs (Dooley
2026). Its projection onto the blockaded space is the exact volume-law scar of Ivanov and Motrunich
(2024), whose Schmidt spectrum across two halves is flat of rank equal to the Lucas number $L_L$.
With the stabilizer-fidelity nonlocal magic of Sierant (2026),

```math
M^{\mathrm{fid}}_{\mathrm{NL}} = \log_2 \frac{L_L}{2^{\lfloor \log_2 L_L \rfloor}} ,
```

which vanishes only for $L \le 3$, since the only perfect powers among Lucas numbers are 1 and 4
(Bugeaud, Mignotte and Siksek 2006). Exact values: $0.807$, $0.459$, $0.170$ bit for
$N = 8, 10, 12$. This value stays below 1 bit and does not grow with $N$: it is a floor, not the
driver of simulation cost.

## 5. Hypotheses and pre-registered predictions

Simulations are deterministic; "uncertainty" means sensitivity to numerical parameters, handled by
the robustness checks of section 7.3.

### H1: complexity is a function of cumulative leakage

For each measure $C \in \{S, \log_2 \chi_\varepsilon\}$ and each run $r$ (size $N$, initial
state), consider the curve $C_r$ as a function of a variable $x$. The **spread** $Q_x$ is the
standard deviation of $C_r(x)$ across runs, averaged over a common grid of $x$ and divided by the
range of $C$.

- **Prediction** *(proposed)*. $Q_\Lambda \le 0.5\, Q_t$ for both measures: curves collapse much
  better against cumulative leakage than against time.
- **Refuted if** $Q_\Lambda \ge 0.8\, Q_t$ for both measures.
- $M_{\mathrm{NL}}$ and $\mathcal{A}$ are analysed the same way but reported as exploratory
  (pilot result 2: $M_{\mathrm{NL}}$ saturates).

### H2: the mean leakage rate predicts the frontier

Fit $t^{\mathrm{rep}}_\varepsilon(\chi_{\max}) = c\, \bar\gamma^{-\alpha}$ across the initial
states of family A and the deformations of family B (section 6), where $\bar\gamma$ is the mean
leakage rate over the first period.

- **Prediction** *(proposed)*. $0.7 \le \alpha \le 1.3$ with $R^2 \ge 0.8$, for
  $\chi_{\max} \in \{4, 8, 16\}$ and both values of $\varepsilon$.
- **Refuted if** $\alpha$ lies outside $[0.5, 1.5]$ or $R^2 < 0.6$ for a majority of the six
  $(\chi_{\max}, \varepsilon)$ pairs.

### H3: scars avoid the magic barrier

Define the overshoot $B = \max_{t \le 30} \mathcal{A}(t) \,/\, \overline{\mathcal{A}}_{[20, 30]}$,
the peak of anti-flatness divided by its mean over the late window.

- **Prediction** *(proposed)*. $B_{\mathrm{pol}} \ge 1.2$ (barrier present for the thermalizing
  state) and $B_{\text{Néel}} < B_{\mathrm{pol}}$.
- **Refuted if** $B_{\text{Néel}} \ge B_{\mathrm{pol}}$. If $B_{\mathrm{pol}} < 1.2$, the test is
  inconclusive and is reported as such.

### H4: Cliffords help exactly when they reduce leakage (phase 2)

For each initial state of families A and B, compute the cumulative leakage $\Lambda^{\mathrm{C}}$
in the best Clifford frame (a translation-invariant layer of identical two-qubit Cliffords on even
then odd bonds, 20 classes), the reduction $\rho_\Lambda = 1 - \Lambda^{\mathrm{C}}/\Lambda$ at
$t = 10$, and the equal-cost gain $G = t^*(\text{CA-TDVP}) / t^*(\text{TDVP})$.

- **Prediction** *(proposed)*. Spearman correlation between $G$ and $\rho_\Lambda$ at least $0.6$.
- **Refuted if** the correlation is below $0.3$.

## 6. Systems and initial states

- **Model.** PXP, open chain, even $N \in \{14, 16, 18, 20, 22\}$ for exact computations,
  $t \in [0, 30]$, time step $0.05$.
- **Family A (on the manifold).** Néel; the orbit points at $t = 1.2$ and $t = 2.4$; nine points of
  the bond-dimension-2 manifold with offsets $(\Delta\theta_e, \Delta\theta_o) \in \{-0.2, 0, 0.2\}^2$
  around the Néel point.
- **Family B (deformations).** PXP plus a one-parameter deformation known to tune leakage, its form
  and parameter grid fixed from Michailidis et al. (2020) before the freeze.
- **Controls.** Polarized state (thermalizing); five random product states of the blockaded space
  (seeds 1 to 5).

## 7. Analysis plan

### 7.1 Order of work

1. Port and test the leakage computation in the new convention; recompute the pilot value.
2. Check the bound of section 4.1 numerically for every run (it must never be violated).
3. Phase 1 (exact states, Python then Julia): H1, H2, H3.
4. Phase 2 (MPS codes, Julia): simulation frontier, H4, sizes $N = 24$ to $40$.

### 7.2 Statistics

Fits by least squares in log-log scale; uncertainty by bootstrap over initial states (1000
resamples). The thresholds of section 5 are the only tests; every other number is descriptive.

### 7.3 Robustness checks

- Halving the time step changes $\Lambda$ and $t^{\mathrm{rep}}$ by less than 5 %.
- Results hold for both values of $\varepsilon$ and for the two central cuts.
- Clifford search: 720 gates and 20 classes give the same result to $10^{-8}$.

## 8. Possible outcomes and the paper each one gives

| Outcome | Paper |
|---|---|
| H1 and H2 supported | "Leakage, not chaos, sets the classical frontier of quantum many-body scars" |
| H1 supported, H2 refuted | Leakage organizes complexity, but the frontier needs a second ingredient (identified from the data) |
| H1 refuted | The orbit picture does not control complexity growth; report which quantity does, with the rigorous bound of section 4.1 |
| H3 supported | Scars reach complexity without the magic barrier: a new dynamical signature of scarring |

Every outcome is reported. A negative result is a result.

## 9. Timeline (indicative)

| Weeks | Work |
|---|---|
| 1 | Leakage in the new convention, numerical check of the bound, freeze of this plan |
| 2 to 4 | Phase 1: H1, H2, H3 on exact states |
| 5 to 8 | Julia set-up, TDVP and CA-TDVP validation, phase 2 and H4 |
| 9 to 12 | Analysis, figures, writing |

## 10. Amendments

Format: the date, what changed, why, and whether any confirmatory data had been seen.

- **2026-12-17, version 2.0.** The research question changed from a methods question (does CA-TDVP
  extend reliable simulation time, and which magic measure predicts the gain) to the question of
  section 1. Reason: the literature review showed that the leakage-complexity link is open, and the
  arithmetic magic floor of section 4.2 turned out too small to explain simulation cost. No
  confirmatory data had been seen; the pilot data of section 2.2 were seen and are disclosed.
