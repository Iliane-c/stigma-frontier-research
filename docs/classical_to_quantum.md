# STIGMA: how a system goes from classical to quantum

Status: 2026-12-17. This document reviews the mechanisms that physics uses to explain how a system
passes from classical to quantum behaviour (or the reverse), says what each one tells us about
quantum many-body scars, and explains why STIGMA focuses on leakage. Full references for the scar
literature are in `docs/state_of_the_art.md`.

## In short

Quantum many-body scars first behave almost like a classical object, a pendulum that keeps coming
back, and then slowly become genuinely quantum, to the point where a classical computer can no
longer follow them. The question of STIGMA is: **what drives this transition, and how fast is it?**

Each mechanism below explains part of the phenomenon, but none gives both an explanation and a
prediction for a *stable* classical orbit. This is the gap that justifies our approach, built on
**leakage** off the classical orbit, which we read as a many-body version of the **Ehrenfest time**,
the standard notion of the boundary between classical and quantum dynamics.

## 1. The six mechanisms studied in the literature

| Mechanism | Idea in one sentence | What it measures | What it says about scars |
|---|---|---|---|
| 1. Chaos | Nearby trajectories separate exponentially, which amplifies the quantum uncertainty up to the scale of the system. | Lyapunov exponents; short (logarithmic) Ehrenfest time | Nothing: on the scar orbit the Lyapunov exponents vanish. |
| 2. Wave-packet spreading | Even without chaos, the quantum "blob" around a trajectory spreads slowly when the frequency depends on the amplitude. | Long (power-law) Ehrenfest time | The right regime, but formulated for few degrees of freedom, not for a chain of atoms. |
| 3. Dephasing between levels | Revivals come from nearly equally spaced levels; small spacing defects desynchronize the oscillations. | Deviation of the scar tower from equal spacing | Explains the damping of revivals, not the growth of complexity. |
| 4. Quasiparticles | Pairs of excitations fly apart; each pair crossing a cut adds entanglement. | Linear growth of entanglement | Describes ordinary states well, not why scars stay simple for so long. |
| 5. Magic and scrambling | The dynamics creates magic and spreads information, which makes the state hard to simulate. | Stabilizer Rényi entropy, nonlocal magic, scrambling | Measures the difficulty without giving its cause. |
| 6. Decoherence | The environment keeps "measuring" the system and erases its superpositions. | Decoherence time | The opposite direction (quantum to classical), in an open system. Useful as a contrast. |

## 2. Each mechanism in more detail

### 2.1 Chaos and the Ehrenfest time

The **Ehrenfest time** is the time during which a quantum wave packet follows the classical
trajectory. For a chaotic flow with Lyapunov exponent $\lambda$, an initial quantum uncertainty of
order $\hbar$ grows as $\hbar\, e^{\lambda t}$, so the quantum and classical flows separate after

```math
t_E \sim \frac{1}{\lambda} \ln \frac{I}{\hbar},
```

where $I$ is a typical action of the system [Cametti 2002]. In many-body systems, the same logic
appears in the projected dynamics: in chaotic regions, entanglement grows at a rate set by the
Kolmogorov-Sinai entropy of the TDVP dynamics [Hallam 2019], and this is proved through squeezing
on the MPS manifold [Leontica 2025].

**For scars:** on the stable orbits of PXP the Lyapunov exponents vanish [Michailidis 2020]. The
chaotic mechanism is silent exactly where scars live.

### 2.2 Wave-packet spreading on regular orbits

For a regular (non-chaotic) flow, the Ehrenfest time is much longer: it grows as a power of
$1/\hbar$ instead of its logarithm, and for wave packets near stable equilibrium points the exponent
depends on the shape of the potential [Cametti 2002]. The mechanism is the slow spreading of the
packet along the orbit when neighbouring orbits have slightly different frequencies.

**For scars:** this is the right regime, since the scar orbit is stable. But these results are
derived for systems with a few degrees of freedom and an explicit $\hbar$. A chain of spin-1/2
atoms has no small $\hbar$: the role of the "quantum blob" has to be played by something else.

### 2.3 Dephasing between energy levels

Revivals come from a tower of scar eigenstates with almost equal energy spacing [Turner 2018].
Small deviations from equal spacing make the oscillations drift out of phase, which damps the
revivals. Exact towers are exactly equally spaced, as locality forces [O'Dea 2026], so the damping
in PXP measures how far its tower is from an exact one.

**For scars:** this explains why revivals fade, but it is a statement about the overlap with a
few eigenstates. It does not say how the entanglement, magic and simulation cost of the state grow.

### 2.4 Quasiparticles and entanglement growth

After a quench, pairs of quasiparticles with opposite momenta fly apart; each pair crossing a cut
adds entanglement, which grows linearly in time and then saturates [Calabrese 2005].

**For scars:** this is the standard picture for ordinary states. It does not explain why the Néel
state stays weakly entangled for so long (about three times less bond dimension than the polarized
state in our pilot data), nor what sets the rate.

### 2.5 Magic and scrambling

Magic measures what Clifford operations cannot produce, and it grows under generic dynamics
[Turkeshi 2025], with a transient peak during thermalization [Ebner 2026b].

**For scars:** magic tells *how hard* the state is to simulate, but not *why* it became hard. It is
a symptom, not a mechanism.

### 2.6 Decoherence

Interaction with an environment selects classical "pointer" states and suppresses superpositions;
this is the standard explanation of why the macroscopic world looks classical [Zurek 2003].

**For scars:** the scar chain is isolated, and the transition goes the other way, from classical
to quantum. Decoherence is useful as an analogy: the leaked part of the state acts like an
environment for the orbit, as in a system that decoheres into its own fluctuations.

## 3. Our approach: leakage as a many-body Ehrenfest time

The table shows a gap. Mechanism 1 gives a quantitative rate, but only for chaotic dynamics.
Mechanism 2 covers stable orbits, but only for few degrees of freedom with an explicit $\hbar$.
Mechanisms 3 to 5 describe consequences, not the cause. Nothing gives a predictive, many-body
theory of how a state on a *stable* orbit becomes complex.

STIGMA fills this gap with one quantity, the **leakage**: the part of the Schrödinger velocity that
the classical orbit cannot follow,

```math
\gamma(t) = \frac{1}{\sqrt{N}} \big\lVert \dot\varphi + iH\varphi \big\rVert ,
\qquad
\Lambda(t) = \int_0^t \gamma(s)\, ds .
```

It plays the role that $\hbar$ plays in mechanism 2: the size of what the classical description
misses. Our frontier of simulability is then a many-body Ehrenfest time:

- we have proved that the distance between the exact state and the orbit is at most
  $\sqrt{N}\,\Lambda(t)$, so the state stays close to the classical description while leakage is small;
- we conjecture a local version (C1): the complexity at a cut is bounded by $C\,\Lambda^2$, with $C$
  independent of $N$;
- consequence (H1): the time at which a description of fixed size fails scales as $1/\bar\gamma$,
  the analogue of the Ehrenfest time.

**Coherent or incoherent leakage: first answer.** Do the leaked pieces add up coherently (the
deviation grows like $t^2$, as in our worst-case bound) or incoherently, like a decay governed by
Fermi's golden rule (the deviation grows like $t$)? Our exact data from Néel answer: incoherently.
The squared distance to the orbit follows $N\int_0^t \gamma^2$ within 20 % for $N = 12, 16, 20$
and $2 \le t \le 10$ (logbook, 2026-12-18). The complexity at a cut starts after a short delay and
then grows like $t^{1.75}$. This makes the decoherence analogy concrete: the orbit decays into its
own leakage at a golden-rule rate.

## 4. What we keep from the other approaches

| Mechanism | How STIGMA uses it |
|---|---|
| Chaos | Contrast: the polarized state (chaotic region) is our control, where the Lyapunov picture should apply. |
| Wave-packet spreading | Template: our linearized theory of fluctuations around the orbit (pillar 2) is its many-body version, in the spirit of rotor/spin-wave theory [Roscilde 2023]. |
| Dephasing between levels | Cross-check: the decay of revivals predicted by leakage must agree with the spacing defects of the scar tower. |
| Quasiparticles | Language: the leaked excitations are quasiparticles of the linearized theory, and their Floquet spectrum tells whether some of them grow. |
| Magic | Measure: magic is one of the complexity measures we follow along the orbit (H4, magic barrier). |
| Decoherence | Analogy: the orbit "decoheres into its own leakage"; the incoherent-accumulation test above makes this precise. |

## References

- [Calabrese 2005] P. Calabrese, J. Cardy, Evolution of entanglement entropy in one-dimensional systems, J. Stat. Mech. P04010. https://doi.org/10.1088/1742-5468/2005/04/P04010
- [Cametti 2002] F. Cametti et al., Quantum breaking time near classical equilibrium points. https://arxiv.org/abs/quant-ph/0201147
- [Ebner 2026b] Ebner et al., Magic barrier before thermalization, Phys. Rev. Lett. 136, 230403. https://doi.org/10.1103/wtq7-qy11
- [Hallam 2019] A. Hallam, J. G. Morley, A. G. Green, The Lyapunov spectra of quantum thermalisation. https://doi.org/10.1038/s41467-019-10336-4
- [Leontica 2025] S. Leontica, A. G. Green, Entanglement growth from squeezing on the MPS manifold. https://doi.org/10.1038/s41467-025-56959-8
- [Michailidis 2020] A. A. Michailidis et al., Slow quantum thermalization and many-body revivals from mixed phase space. https://doi.org/10.1103/PhysRevX.10.011055
- [O'Dea 2026] Locality forces equal energy spacing of quantum many-body scar towers. https://arxiv.org/abs/2601.14206
- [Roscilde 2023] T. Roscilde, T. Comparin, F. Mezzacapo, Rotor/spin-wave theory for quantum spin models with U(1) symmetry. https://doi.org/10.1103/PhysRevB.108.155130
- [Turkeshi 2025] X. Turkeshi, E. Tirrito, P. Sierant, Magic spreading in random quantum circuits. https://arxiv.org/abs/2407.03929
- [Turner 2018] C. J. Turner et al., Weak ergodicity breaking from quantum many-body scars. https://doi.org/10.1038/s41567-018-0137-5
- [Zurek 2003] W. H. Zurek, Decoherence, einselection, and the quantum origins of the classical, Rev. Mod. Phys. 75, 715. https://doi.org/10.1103/RevModPhys.75.715

Reading status: Cametti 2002, Calabrese 2005 and Zurek 2003 were seen through their abstracts and
introductions only; the other references are discussed in `docs/state_of_the_art.md`.
