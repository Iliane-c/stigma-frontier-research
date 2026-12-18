# STIGMA: state of the art

Status of knowledge on 2026-12-17. This document gathers, in one place, everything the project
builds on. Each section says what is known, with its references, and ends with what is still open
for STIGMA. The full reference list, with DOI links, is at the end.

**Our research question** (see `docs/research_plan.md`). When the classical dynamics obtained by
projecting quantum dynamics onto weakly entangled states is stable (zero Lyapunov exponent), does
leakage off the variational manifold replace chaos as the driver of complexity growth, and does it
set the frontier of classical simulability?

---

## 1. Thermalization and its exceptions

An isolated system of many interacting particles usually thermalizes: information about its initial
state spreads into ever larger correlations, and local measurements end up giving thermal values.
The standard explanation is the eigenstate thermalization hypothesis (ETH): in a chaotic system,
each energy eigenstate already looks thermal locally [Deutsch 1991; Srednicki 1994; Rigol 2008].

In 2017, a chain of 51 Rydberg atoms prepared in the Néel state (every other atom excited) showed
persistent periodic revivals instead of thermalizing [Bernien 2017]. Rydberg atoms obey a
**blockade**: two neighbouring atoms cannot be excited at the same time. The model that encodes it
is the **PXP model**,

```math
H = \Omega \sum_{j} P_{j-1}\, X_j\, P_{j+1}, \qquad P = |0\rangle\langle 0| .
```

The revivals come from a small set of non-thermal eigenstates, nearly equally spaced in energy, the
**quantum many-body scars** [Turner 2018]. The name recalls single-particle scars: wave functions
of chaotic billiards that are enhanced along unstable classical periodic orbits [Heller 1984].
Revivals can be stabilized by periodic driving, in experiments with up to 200 atoms
[Bluvstein 2021].

**Open for STIGMA.** Why scars resist thermalization is well understood; how fast and through which
mechanism they eventually become complex is not.

## 2. The quasi-classical picture of scars

Projecting the Schrödinger equation onto a manifold of weakly entangled states (time-dependent
variational principle, TDVP) gives a classical Hamiltonian system. For PXP, a family of matrix
product states of bond dimension $\chi = 2$, with two angles $(\theta_e, \theta_o)$, already
contains a periodic orbit that reproduces the revivals [Ho 2019]. The projected dynamics generally
has a mixed phase space, with regular islands around stable orbits and chaotic regions
[Michailidis 2020]. Restoring quantum fluctuations to all orders around the orbit ("requantization")
reproduces the scar eigenstates, which establishes a correspondence principle for many-body scars
[Turner 2021]. Scars can be seen as remnants of stable many-body periodic orbits [Omiya 2025], and
periodic orbits can be found systematically in projected dynamics [Petrova 2025].

**Exact scar states** exist in PXP: matrix product states of small bond dimension [Lin 2019] and a
volume-law entangled exact eigenstate [Ivanov 2024]. The PXP ring also has an exact eigenstate that
is a stabilizer state, made of Bell pairs between antipodal sites [Dooley 2026]. Locality forces
exact scar towers to be exactly equally spaced [O'Dea 2026].

**Open for STIGMA.** These works describe the orbit and the scar states; they do not describe the
complexity of the state once it leaves the orbit.

## 3. Leakage off the variational manifold

**Leakage** measures how fast the exact state leaves the variational manifold. Along a trajectory
$\varphi(t)$ of the manifold, we use

```math
\gamma(t) = \frac{1}{\sqrt{N}} \big\lVert \dot\varphi + iH\varphi \big\rVert ,
\qquad
\Lambda(t) = \int_0^t \gamma(s)\, ds .
```

Leakage was introduced to quantify the accuracy of the TDVP orbit [Ho 2019]. Michailidis et al.
link it to entanglement growth only intuitively, and conjecture, without proof in the thermodynamic
limit, a bound on the fidelity decay in terms of the square of the integrated leakage
[Michailidis 2020]. On the stable orbits of PXP, Lyapunov exponents vanish, so orbits are classified
by their leakage instead [Michailidis 2020]. Deformations of the Hamiltonian can be designed to
suppress leakage and even make scarred dynamics exact [Embedding orbits 2023]. In integrable XXZ
and XYZ chains, leakage grows with the energy of the orbit, and $\chi = 2$ becomes insufficient
at high energy [Petrova 2026].

**Our own result** (research plan, section 4.1). Since $H$ is Hermitian, the distance between the
exact state and the orbit is bounded by the cumulative leakage,
$\lVert \psi(t) - \varphi(t) \rVert \le \sqrt{N}\,\Lambda(t)$. Numerically this bound is almost
saturated at short times (logbook, 2026-12-17).

**Fluctuations around the orbit.** The decay of the revivals has been computed from the lowest-order
quantum fluctuations around the semiclassical orbit, with the truncated Wigner method [Werman 2020].
In a different setting, rotor/spin-wave theory separates a nonlinear collective variable from
linearized spin waves that describe the dynamics leaking out of the collective sector, valid while
the spin-wave population stays small [Roscilde 2023]. This is the template for our linearized
theory of leakage.

**Open for STIGMA.** No quantitative law links leakage to entanglement, magic or simulation cost.

## 4. Entanglement growth from projected classical dynamics

In chaotic regions, the growth rate of entanglement is related to the Kolmogorov-Sinai entropy of
the projected dynamics, that is to its Lyapunov exponents [Hallam 2019]. Leontica and Green prove
this link analytically: beyond the entanglement that the manifold can hold, a localized
distribution on the MPS manifold gets squeezed along unstable directions, and the entropy of that
distribution bounds the entanglement entropy [Leontica 2025].

**Open for STIGMA.** This mechanism needs nonzero Lyapunov exponents. On the stable orbits of scars
they vanish, so it says nothing about how scars become complex. This is the central gap of the
project.

## 5. Classical simulation: entanglement and magic

**Tensor networks.** Matrix product states represent weakly entangled states efficiently
[Vidal 2003]; when entanglement grows, their cost grows exponentially [Schuch 2008].

**Stabilizer states.** By the Gottesman-Knill theorem, states produced by Clifford gates are
simulated efficiently however entangled they are [Aaronson 2004]. What Clifford gates lack for
universal quantum computation is **magic** (nonstabilizerness) [Bravyi 2005; Veitch 2014], and
simulation cost along this route grows with magic [Bravyi 2016].

**Measuring magic.** The stabilizer Rényi entropy (SRE) makes magic computable for many qubits
[Leone 2022]. Its value for $n$ copies of the $T$ state is $n \log_2(4/3)$. Several algorithms
compute it for MPS of tens of sites [Haug 2023; Lami 2023; Tarabunga 2024].

**Nonlocal magic.** Part of the SRE sits on individual sites and costs nothing to a tensor network.
Nonlocal magic keeps only the magic that cannot be removed by unitaries acting separately on the
two halves of a bipartition [Cao 2025]. It is related to the anti-flatness of the entanglement
spectrum [Tirrito 2024]. Sierant gives an exact formula: the nonlocal magic of a pure state depends
only on its Schmidt spectrum, and vanishes exactly when the spectrum is flat with a rank that is a
power of 2. It stays bounded for area-law states, grows as $\tfrac12 \log_2 S$ at critical points,
and stays small for Haar-random states [Sierant 2026]. In trace-distance form,

```math
M_{\mathrm{NL}} = \sqrt{1 - \max_k F_k},
\qquad
F_k = \frac{1}{2^k} \Big( \sum_{i \le 2^k} \sqrt{\lambda_i} \Big)^2 .
```

The non-stabilizer entanglement entropy (NSEE) counts the entanglement left after the best Clifford
circuit [Huang 2025].

**Open for STIGMA.** Neither entanglement nor magic alone says whether a state is hard; their
combination does, and it has never been followed along a scar orbit.

## 6. Hybrid Clifford and tensor network methods

Writing a state as a Clifford circuit applied to an MPS lets the circuit absorb the "easy" part of
the entanglement. For ground states this reduces the error by about a factor 5 at little extra cost
[Qian 2024]. Two groups extended it to time evolution (CA-TDVP) [Qian 2025; Mello 2025]: on spin
chains, the same accuracy is reached with a bond dimension 2 to 3 times smaller, with a large gain
at short times and a small one at long times.

Limits are now known. A Clifford circuit with up to about $N$ non-Clifford gates can be fully
disentangled [Fux 2025]; beyond that, residual entanglement rises again and larger or deeper
Clifford circuits do not help much [Masot-Llima 2026]. For critical ground states the gain is
often a constant that does not grow with system size [Frau 2025; Fan 2025]. The bond dimension of
a Clifford-augmented MPS is bounded above and below by magic quantities, and random Clifford+T
circuits beyond a linear number of $T$ gates need exponential bond dimension [Shao 2026]. In a 2D
lattice gauge theory, Clifford augmentation reduces the ground-state bond dimension by a factor of
about 20, but string states and free-boson critical states are hard to disentangle
[Bacciconi 2026]. Fermionic Gaussian circuits can play the same role as Cliffords [Puri 2026].

The only hybrid simulation of scars so far concerns AKLT scars: accuracy comparable to a standard
MPS of about twice the bond dimension, at short times, without cost comparison [Nakhl 2026].

**Open for STIGMA.** No hybrid study of PXP scars, no equal-cost comparison, and no explanation of
when the Clifford layer helps.

## 7. How magic grows in time

In random circuits, magic saturates on times logarithmic in system size, unlike entanglement
[Turkeshi 2025]. Ergodic Hamiltonian dynamics is slower, with saturation times roughly linear in
system size [Tirrito 2025]. During thermalization, magic shows a transient peak, the "magic
barrier" [Ebner 2026b], which random matrix theory explains as universal, with anti-flatness
peaking when entanglement grows fastest [Minar 2026]. The equilibrium magic of thermal states is
known when energy is the only conserved quantity [Sarma 2026].

**Open for STIGMA.** Magic growth along a stable orbit has not been studied, and constrained Hilbert
spaces are outside the equilibrium results. Whether scars avoid the magic barrier is untested.

## 8. Magic of scars

The magic of scars has been measured only since 2025. In a 51-atom chain, magic oscillates with the
revivals and reaches high values [Smith 2025]. In PXP and related gauge theories, total magic is
close to that of ordinary states, while nonlocal magic stays higher and keeps rising
[Ebner 2026a]; entanglement and nonlocal magic decouple in scars [Liu 2026]. Some scars of other
models carry no magic at all and are trivially simulable [Hartse 2025; Gupta 2026].

**Our own exact result** (research plan, section 4.2). Projecting the stabilizer eigenstate of
[Dooley 2026] onto the blockaded space gives the scar of [Ivanov 2024], whose Schmidt spectrum is
flat with a rank equal to a Lucas number $L_L$. By [Sierant 2026] its nonlocal magic is
$\log_2\big(L_L / 2^{\lfloor \log_2 L_L \rfloor}\big)$, which vanishes only for $L \le 3$ because
the only perfect powers among Lucas numbers are 1 and 4 [Bugeaud 2006]. This value stays below 1
bit: a floor, not the driver of simulation cost.

## 9. Experiments and the frontier of classical simulation

Rydberg simulators have entered a regime where classical computers must approximate: a 60-atom
experiment reaches an entanglement regime beyond exact classical simulation, and only an
approximate algorithm introduced by the authors keeps pace with it [Shaw 2024].

**Open for STIGMA.** The frontier is measured after the fact; nobody predicts it from a property of
the dynamics.

## 10. Bridges to other fields

- **Gauge theories.** PXP is equivalent to a lattice version of one-dimensional quantum
  electrodynamics, where scars appear as string oscillations [Surace 2020]. Magic and string
  breaking have been studied in the Schwinger model [Grieninger 2026a; Grieninger 2026b].
- **Conformal field theory.** The entanglement spectrum of a critical chain is a universal function
  of the central charge [Calabrese 2008], and nonlocal magic appears in conformal field theory
  [White 2021] and in holography [Cao 2025].
- **Anyons.** The blockaded space is the fusion space of a chain of Fibonacci anyons
  [Blakeney 2026]; in 2D, a ground-state degeneracy that is not a power of 2 forces long-range
  magic [Wei 2025].

## 11. Summary: what is known and what is open

| Topic | Known | Open, addressed by STIGMA |
|---|---|---|
| Scars as orbits | TDVP orbit, mixed phase space, requantization | What happens off the orbit |
| Leakage | Definition; intuitive link to entanglement; conjectured fidelity bound | A quantitative law, a proved bound |
| Entanglement growth | Lyapunov / Kolmogorov-Sinai mechanism in chaotic regions | The stable regime, where Lyapunov exponents vanish |
| Magic | Measures, exact nonlocal formula, growth in ergodic dynamics, magic barrier | Magic along a stable orbit; whether scars avoid the barrier |
| Hybrid methods | Gains and limits on generic states | When they help on scars, and why |
| Frontier | Measured in experiments | Predicted from leakage |

## 12. Reading status

Added for pillar 4, abstract only so far: Windt 2022, Pizzi 2025 (summary of the full text), Hu 2025, Corps 2026.

All references were checked against their DOI. Most papers were read through their full text.
The following were seen only through their abstract or landing page and must be read before the
paper is written: Turner 2021, Omiya 2025, Hallam 2019, Tirrito 2025, Shaw 2024, Calabrese 2008,
Heller 1984, Werman 2020, Roscilde 2023. Preprints (arXiv) are not yet peer reviewed. In the reference list, entries without the full author list give the topic of the paper rather than its exact title; complete them from the DOI page before citing them in the paper.

## References

- [Aaronson 2004] S. Aaronson, D. Gottesman, Improved simulation of stabilizer circuits. https://doi.org/10.1103/PhysRevA.70.052328
- [Bacciconi 2026] Clifford-augmented MPS and TDVP for string dynamics in a 2D Z2-Higgs gauge theory. https://arxiv.org/abs/2608.27561
- [Bernien 2017] H. Bernien et al., Probing many-body dynamics on a 51-atom quantum simulator. https://doi.org/10.1038/nature24622
- [Blakeney 2026] Blakeney, Corcoran, de Leeuw, constrained integrable chains from anyonic chains. https://arxiv.org/abs/2605.28946
- [Bluvstein 2021] D. Bluvstein et al., Controlling quantum many-body dynamics in driven Rydberg atom arrays. https://doi.org/10.1126/science.abg2530
- [Bravyi 2005] S. Bravyi, A. Kitaev, Universal quantum computation with ideal Clifford gates and noisy ancillas. https://doi.org/10.1103/PhysRevA.71.022316
- [Bravyi 2016] S. Bravyi, D. Gosset, Improved classical simulation of quantum circuits dominated by Clifford gates. https://doi.org/10.1103/PhysRevLett.116.250501
- [Bugeaud 2006] Y. Bugeaud, M. Mignotte, S. Siksek, Fibonacci and Lucas perfect powers. https://doi.org/10.4007/annals.2006.163.969
- [Calabrese 2008] P. Calabrese, A. Lefevre, Entanglement spectrum in one-dimensional systems. https://doi.org/10.1103/PhysRevA.78.032329
- [Cao 2025] Nonlocal magic. https://doi.org/10.1103/z3vr-w5c5
- [Deutsch 1991] J. M. Deutsch, Quantum statistical mechanics in a closed system. https://doi.org/10.1103/PhysRevA.43.2046
- [Dooley 2026] Parent Hamiltonians for stabilizer quantum many-body scars. https://arxiv.org/abs/2601.10805
- [Ebner 2026a] Ebner et al., magic of quantum many-body scars in Z2 and U(1) gauge theories. https://arxiv.org/abs/2610.00129
- [Ebner 2026b] Ebner et al., Magic barrier before thermalization, Phys. Rev. Lett. 136, 230403. https://doi.org/10.1103/wtq7-qy11
- [Embedding orbits 2023] Embedding semiclassical periodic orbits into chaotic many-body Hamiltonians. https://arxiv.org/abs/2303.01359
- [Fan 2025] Clifford-augmented ground states, Phys. Rev. B 111, 085121. https://doi.org/10.1103/PhysRevB.111.085121
- [Frau 2025] Clifford-augmented ground states, SciPost Phys. 18, 165. https://doi.org/10.21468/SciPostPhys.18.5.165
- [Fux 2025] Disentangling Clifford circuits with few non-Clifford gates. https://doi.org/10.1103/ggp1-byj1
- [Grieninger 2026a] Grieninger, Savage, Zemlevskiy, magic and string breaking in the Schwinger model. https://arxiv.org/abs/2601.08825
- [Grieninger 2026b] Grieninger, nonlocal magic of Schwinger pair production in holography. https://doi.org/10.1103/p43j-kz83
- [Gupta 2026] Stabilizer quantum many-body scars. https://doi.org/10.1103/hvdp-4m6f
- [Hallam 2019] A. Hallam, J. G. Morley, A. G. Green, The Lyapunov spectra of quantum thermalisation. https://doi.org/10.1038/s41467-019-10336-4
- [Hartse 2025] Stabilizer quantum many-body scars. https://doi.org/10.1103/n5hb-l5p5
- [Haug 2023] T. Haug, L. Piroli, Stabilizer entropies and nonstabilizerness monotones. https://doi.org/10.1103/PhysRevB.107.035148
- [Heller 1984] E. J. Heller, Bound-state eigenfunctions of classically chaotic Hamiltonian systems: scars of periodic orbits. https://doi.org/10.1103/PhysRevLett.53.1515
- [Ho 2019] W. W. Ho, S. Choi, H. Pichler, M. D. Lukin, Periodic orbits, entanglement, and quantum many-body scars in constrained models. https://doi.org/10.1103/PhysRevLett.122.040603
- [Huang 2025] Non-stabilizer entanglement entropy. https://doi.org/10.1103/gxdn-zwrw
- [Ivanov 2024] Ivanov, Motrunich, volume-entangled exact scar states in the PXP model. https://arxiv.org/abs/2403.05515
- [Lami 2023] G. Lami, M. Collura, Nonstabilizerness via perfect Pauli sampling of MPS. https://doi.org/10.1103/PhysRevLett.131.180401
- [Leone 2022] L. Leone, S. F. E. Oliviero, A. Hamma, Stabilizer Rényi entropy. https://doi.org/10.1103/PhysRevLett.128.050402
- [Leontica 2025] S. Leontica, A. G. Green, Entanglement growth from squeezing on the MPS manifold. https://doi.org/10.1038/s41467-025-56959-8
- [Lin 2019] C.-J. Lin, O. I. Motrunich, Exact quantum many-body scar states in the Rydberg-blockaded atom chain. https://doi.org/10.1103/PhysRevLett.122.173401
- [Liu 2026] Decoupling of entanglement and nonlocal magic in scars. https://arxiv.org/abs/2607.10714
- [Masot-Llima 2026] Limits of Clifford disentangling. https://doi.org/10.1103/5g5b-5rrz
- [Mello 2025] Clifford-augmented time-dependent variational principle. https://doi.org/10.1103/PhysRevLett.134.150403
- [Michailidis 2020] A. A. Michailidis, C. J. Turner, Z. Papić, D. A. Abanin, M. Serbyn, Slow quantum thermalization and many-body revivals from mixed phase space. https://doi.org/10.1103/PhysRevX.10.011055
- [Minar 2026] The magic barrier: a universal feature of quantum thermalization. https://arxiv.org/abs/2610.20768
- [Nakhl 2026] Clifford-augmented simulation of AKLT scars. https://arxiv.org/abs/2609.38848
- [O'Dea 2026] Locality forces equal energy spacing of quantum many-body scar towers. https://arxiv.org/abs/2601.14206
- [Omiya 2025] K. Omiya, Quantum many-body scars as remnants of stable many-body periodic orbits. https://doi.org/10.1103/b83y-h128
- [Petrova 2025] E. Petrova, M. Ljubotina, G. Yalnız, M. Serbyn, Finding periodic orbits in projected quantum many-body dynamics. https://arxiv.org/abs/2504.12472
- [Petrova 2026] Petrova, Serbyn, Ljubotina, Periodic orbits and quantum many-body scars in integrable spin chains. https://arxiv.org/abs/2607.15132
- [Puri 2026] Puri, Tarabunga, Sierant, random Gaussian-augmented MPS. https://arxiv.org/abs/2609.25458
- [Qian 2024] X. Qian et al., Augmenting density matrix renormalization group with Clifford circuits. https://doi.org/10.1103/PhysRevLett.133.190402
- [Qian 2025] Clifford-augmented MPS for time evolution. https://doi.org/10.1103/PhysRevLett.134.150404
- [Roscilde 2023] T. Roscilde, T. Comparin, F. Mezzacapo, Rotor/spin-wave theory for quantum spin models with U(1) symmetry. https://doi.org/10.1103/PhysRevB.108.155130
- [Rigol 2008] M. Rigol, V. Dunjko, M. Olshanii, Thermalization and its mechanism for generic isolated quantum systems. https://doi.org/10.1038/nature06838
- [Sarma 2026] Sarma, Haug, Preskill, Mok, universal equilibrium magic. https://arxiv.org/abs/2608.22939
- [Schuch 2008] N. Schuch et al., Entropy scaling and simulability by matrix product states. https://doi.org/10.1103/PhysRevLett.100.030504
- [Shao 2026] Shao et al., Stabilizer tensor networks: advantages and limitations. https://arxiv.org/abs/2612.05603
- [Shaw 2024] A. L. Shaw et al., Benchmarking highly entangled states on a 60-atom analogue quantum simulator. https://doi.org/10.1038/s41586-024-07173-x
- [Sierant 2026] P. Sierant, exact quantification of nonlocal magic. https://arxiv.org/abs/2608.28563
- [Smith 2025] Smith, Papić, Hallam, nonstabilizerness in kinetically constrained Rydberg atom arrays. https://doi.org/10.1103/jz4d-vdhj
- [Srednicki 1994] M. Srednicki, Chaos and quantum thermalization. https://doi.org/10.1103/PhysRevE.50.888
- [Surace 2020] F. M. Surace et al., Lattice gauge theories and string dynamics in Rydberg atom quantum simulators. https://doi.org/10.1103/PhysRevX.10.021041
- [Tarabunga 2024] P. S. Tarabunga et al., Nonstabilizerness via matrix product states. https://doi.org/10.1103/PhysRevLett.133.010601
- [Tirrito 2024] E. Tirrito et al., Quantifying nonstabilizerness through entanglement spectrum flatness. https://doi.org/10.1103/PhysRevA.109.L040401
- [Tirrito 2025] E. Tirrito, X. Turkeshi, P. Sierant, Anticoncentration and nonstabilizerness spreading under ergodic quantum dynamics. https://doi.org/10.1103/1jzy-sk9r
- [Turkeshi 2025] X. Turkeshi, E. Tirrito, P. Sierant, Magic spreading in random quantum circuits. https://arxiv.org/abs/2407.03929
- [Turner 2018] C. J. Turner et al., Weak ergodicity breaking from quantum many-body scars. https://doi.org/10.1038/s41567-018-0137-5
- [Turner 2021] C. J. Turner, J.-Y. Desaules, K. Bull, Z. Papić, Correspondence principle for many-body scars in ultracold Rydberg atoms. https://doi.org/10.1103/PhysRevX.11.021021
- [Veitch 2014] V. Veitch et al., The resource theory of stabilizer quantum computation. https://doi.org/10.1088/1367-2630/16/1/013009
- [Vidal 2003] G. Vidal, Efficient classical simulation of slightly entangled quantum computations. https://doi.org/10.1103/PhysRevLett.91.147902
- [Wei 2025] Wei, Liu, long-range nonstabilizerness and quantum dimensions. https://arxiv.org/abs/2503.04566
- [White 2021] C. D. White, C. Cao, B. Swingle, Conformal field theories are magical. https://doi.org/10.1103/PhysRevB.103.075145
- [Werman 2020] Y. Werman, Quantum chaos in a Rydberg atom system. https://arxiv.org/abs/2001.06110
- [Windt 2022] B. Windt, H. Pichler, Squeezing quantum many-body scars, Phys. Rev. Lett. 128, 090606 (2022). https://doi.org/10.1103/PhysRevLett.128.090606
- [Pizzi 2025] A. Pizzi, L.-H. Kwan, B. Evrard, C. B. Dag, J. Knolle, Genuine quantum scars in many-body spin systems, Nat. Commun. (2025). https://doi.org/10.1038/s41467-025-61765-3
- [Hu 2025] Z. Hu, B. Wu, Variational method for Z_K wavefunctions in spin-J PXP model, arXiv:2501.09301 (2025). https://arxiv.org/abs/2501.09301
- [Corps 2026] A. L. Corps et al., Chaos, thermalization and breakdown of quantum-classical correspondence in a collective many-body system, arXiv:2601.05627 (2026). https://arxiv.org/abs/2601.05627
