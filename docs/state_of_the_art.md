# STIGMA: state of the art

Status of knowledge on 2026-12-21. This document reviews the work on which the project builds.
Each section states what is established, with its references, and closes with the question it
leaves open. Technical notions are defined where they first appear and collected in section 0. The
reference list, with DOI links, is at the end.

The research question is stated in full in `docs/research_plan.md`. Some quantum systems behave, for a while,
almost like a simple classical system that moves along a stable, regular trajectory. When the
classical motion is stable (no chaos), what makes the quantum state eventually become too complex
for a classical computer? Our candidate is the *leakage*: the rate at which the true quantum
state escapes from the family of simple states that carries the classical motion. Does leakage play
the role that chaos plays elsewhere, and does it fix the moment when classical simulation fails?

---

## 0. Key notions

- Many-body system: many particles (here atoms) that interact with each other. Its state lives
  in a space whose dimension grows exponentially with the number of particles, which is why
  computers quickly struggle.
- Entanglement: quantum correlations between two parts of a system that cannot be described by
  giving each part its own state. Cut a chain into a left and a right half: the state can be written
  as $\sum_i \sqrt{\lambda_i}\, |a_i\rangle|b_i\rangle$ (the *Schmidt decomposition*). The numbers
  $\lambda_i$ (the *Schmidt spectrum*) say how entangled the two halves are. One nonzero
  $\lambda_i$ means no entanglement; many comparable ones mean a lot.
- Matrix product state (MPS): a way to store the state of a chain with small matrices, one per
  site. The size of these matrices is the *bond dimension* $\chi$: it is the number of Schmidt
  values kept at each cut. Small $\chi$ means cheap to store and simulate; the cost grows quickly with
  $\chi$.
- Variational manifold: a family of simple states described by a few parameters (here, MPS
  with $\chi = 2$ described by two angles). Restricting the dynamics to such a family is an
  approximation.
- TDVP (time-dependent variational principle): the rule that tells how to move inside the
  variational manifold so as to follow the true Schrödinger dynamics as closely as possible. It turns
  quantum dynamics into the classical motion of the parameters.
- Leakage: the part of the true motion that the manifold cannot follow; it measures how fast the
  exact state leaves the family of simple states (defined in section 3).
- Lyapunov exponent: the rate at which two nearby classical trajectories separate. Positive
  means chaos (small errors grow exponentially); zero means stable, regular motion.
- Stabilizer states, Clifford gates, magic: stabilizer states are a special family of quantum
  states, produced by a restricted set of operations called Clifford gates, that a classical computer
  can simulate efficiently even when they are very entangled. *Magic* measures how far a state is
  from this family: it is the other ingredient, besides entanglement, that makes a state hard.
- Eigenstate: a state that does not change in time except for a phase; the stationary states of
  the system.

---

## 1. Thermalization and its exceptions

Prepare an isolated system of many interacting particles in a simple state and let it evolve. In
general it *thermalizes*: the information about the initial state spreads into ever larger
correlations between particles, and any measurement on a few particles ends up giving the same
result as in thermal equilibrium. Nothing is lost, since quantum evolution is reversible, but the
memory hides in correlations that no local measurement can see. The standard explanation is the
*eigenstate thermalization hypothesis (ETH)*: in a chaotic system, each stationary state already
looks thermal when one looks at a few particles [Deutsch 1991; Srednicki 1994; Rigol 2008].

In 2017, a chain of 51 *Rydberg atoms* (atoms excited to very large orbits, which makes them
interact strongly) was prepared in the *Néel state*, with every other atom excited. Instead of
thermalizing, it came back periodically close to its initial state [Bernien 2017]. Rydberg atoms obey
a *blockade*: two neighbouring atoms cannot be excited at the same time. The model that encodes
this rule is the *PXP model*,

```math
H = \Omega \sum_{j} P_{j-1}\, X_j\, P_{j+1}, \qquad P = |0\rangle\langle 0| ,
```

which reads: atom $j$ can flip ($X_j$) only if both of its neighbours are in the ground state
($P_{j\pm1}$).

These *revivals* come from a small set of special stationary states that do not look thermal and
are almost equally spaced in energy: the *quantum many-body scars* [Turner 2018]. The name comes
from single-particle physics: in a chaotic billiard, some wave functions are concentrated along
unstable classical periodic orbits, which leave a "scar" on them [Heller 1984]. Revivals can be
stabilized by periodic driving, in experiments with up to 200 atoms [Bluvstein 2021].

Why scars resist thermalization is therefore well understood. How fast they eventually become
complex, and through which mechanism, is not.

## 2. Scars as a classical orbit

The idea of the TDVP (glossary) is to force the quantum state to stay in a family of simple states
and to ask how its parameters must move. The result is a classical system: the parameters follow
classical equations of motion. For PXP, Ho et al. use a family of MPS of bond dimension
$\chi = 2$, described by only two angles $(\theta_e, \theta_o)$, one for even and one for odd sites.
This family already contains a *periodic orbit* (a closed classical trajectory) that reproduces
the revivals [Ho 2019].

In general the classical motion obtained this way has a *mixed phase space*: regions of regular
motion around stable orbits ("islands"), surrounded by chaotic regions [Michailidis 2020]. Putting
back the quantum fluctuations around the orbit to all orders ("requantization") gives back the scar
stationary states: this is a correspondence principle for many-body scars [Turner 2021]. Scars can be
seen as remnants of stable many-body periodic orbits [Omiya 2025], and such orbits can be searched
for systematically [Petrova 2025]. Genuine scars, concentrated along classical orbits, also exist in
spin chains whose stationary states are otherwise thermal and highly entangled [Pizzi 2025].

Exact scar states are also known in PXP: MPS of small bond dimension [Lin 2019] and a highly entangled
exact stationary state [Ivanov 2024]. The PXP ring (a chain closed on itself) also has an exact
stationary state that is a stabilizer state, made of pairs of maximally entangled sites facing each
other across the ring [Dooley 2026]. Locality forces exact towers of scars to be exactly equally
spaced in energy [O'Dea 2026].

These works describe the orbit and the scar states. None of them describes how complex the state
becomes once it leaves the orbit.

## 3. Leakage off the family of simple states

The TDVP keeps the state inside the family; the true state does not stay there. *Leakage* measures
how fast it escapes. If $\varphi(t)$ is the TDVP trajectory and $H$ the Hamiltonian, the exact
Schrödinger equation would require $\dot\varphi = -iH\varphi$. The difference is the part the family
cannot follow, and its size per site is the leakage rate $\gamma$; summed over time it gives the
cumulative leakage $\Lambda$:

```math
\gamma(t) = \frac{1}{\sqrt{N}} \big\lVert \dot\varphi + iH\varphi \big\rVert ,
\qquad
\Lambda(t) = \int_0^t \gamma(s)\, ds .
```

Leakage was introduced to measure how accurate the TDVP orbit is [Ho 2019]. Michailidis et al. relate
it to entanglement growth only intuitively, and conjecture, without a proof for large systems, a
bound on the decay of the revivals in terms of the square of the cumulative leakage
[Michailidis 2020]. On the stable orbits of PXP the Lyapunov exponents vanish (no chaos), so they
classify orbits by their leakage instead [Michailidis 2020]. One can also modify the Hamiltonian so
as to suppress leakage, and even make the scar dynamics exact [Embedding orbits 2023]. In integrable
XXZ and XYZ chains, leakage grows with the energy of the orbit, and $\chi = 2$ becomes insufficient at
high energy [Petrova 2026].

A complementary view treats the true state as the orbit plus
small quantum fluctuations around it. The decay of the revivals has been computed from the lowest
order of these fluctuations with the truncated Wigner method, which samples classical trajectories
with quantum noise in their initial conditions [Werman 2020]. In a different setting, the
rotor/spin-wave theory of Roscilde et al. separates one collective variable, which carries the
nonlinear motion, from small linear waves (spin waves) that describe what leaks out of the
collective motion; it is valid as long as the spin waves stay few [Roscilde 2023]. This is the
template for the linearized theory of STIGMA (pillar 2). Preparing the initial state with reduced
fluctuations in one direction (*squeezing*) is predicted to enhance PXP scars [Windt 2022], which
supports the idea that fluctuations, not only the orbit, decide how long scars live.

The project has so far obtained four results (research plan and logbook).
- Since $H$ is Hermitian, the distance between the exact state and the orbit is bounded by the
  cumulative leakage, $\lVert \psi(t) - \varphi(t) \rVert \le \sqrt{N}\,\Lambda(t)$, and this bound
  is almost reached at short times.
- C1, confirmed: the entanglement beyond what the orbit holds, at a cut in the middle of the
  chain, is bounded by $C\Lambda^2$ with $C \approx 0.55$, the same for chains of 12 to 22 atoms. A
  proof attempt (`docs/proofs/c1.md`) shows that this size independence follows from locality.
- C0 and H1, refuted: on a chain with open ends, the global leakage neither follows a universal
  law of accumulation nor predicts when a classical description fails. Part of the reason: most of
  the leakage of an open chain comes from its two ends.
- H6, inconclusive: on a ring (no ends), the leakage orders the growth of complexity well far from
  the best scars, but not among the best ones.

No established law yet links leakage quantitatively to entanglement, magic or simulation cost.

## 4. Entanglement growth when the classical motion is chaotic

When the classical motion obtained by TDVP is chaotic, the rate at which entanglement grows is set by
how chaotic it is, through the *Kolmogorov-Sinai entropy* (the sum of the positive Lyapunov
exponents, which measures how fast the motion creates information) [Hallam 2019]. Leontica and Green
prove this link: once the state holds more entanglement than the family can, a small cloud of states
in the family gets stretched along the unstable directions, and the entropy of that cloud bounds the
entanglement [Leontica 2025]. More generally, in collective systems the classical description holds
up to the *Ehrenfest time*, which grows like the logarithm of the number of particles when the
classical motion is chaotic [Corps 2026].

This mechanism needs chaos (nonzero Lyapunov exponents). On the stable orbits of
scars there is none, so it says nothing about how scars become complex. This is the central gap of
the project.

## 5. What makes a state hard for a classical computer: entanglement and magic

Two families of states are easy for a classical computer. The first is weakly entangled states: an MPS stores a weakly entangled state efficiently [Vidal 2003]. When
entanglement grows, the bond dimension needed, and hence the cost, grows exponentially
[Schuch 2008].

The second is stabilizer states. By the *Gottesman-Knill theorem*, states produced by Clifford gates are
simulated efficiently however entangled they are [Aaronson 2004]. What Clifford gates lack to perform
any quantum computation is *magic* (also called nonstabilizerness) [Bravyi 2005; Veitch 2014], and
the cost of simulating along this route grows with magic [Bravyi 2016]. So entanglement and magic are
two different ingredients of hardness: an MPS handles low entanglement, a stabilizer simulator
handles low magic.

Magic can be measured. The *stabilizer Rényi entropy* (SRE) makes magic computable for many qubits
[Leone 2022]. For $n$ copies of the standard magic state $|T\rangle$ it equals $n \log_2(4/3)$.
Several algorithms compute it for MPS of tens of sites [Haug 2023; Lami 2023; Tarabunga 2024].

Part of the SRE sits on individual sites, and that part costs nothing to a tensor
network (one can rotate each site separately). *Nonlocal magic* keeps only the magic that cannot
be removed by operations acting separately on the two halves of the chain [Cao 2025]. It is related
to how uneven the Schmidt spectrum is (its *anti-flatness*) [Tirrito 2024]. Sierant gives an exact
formula: the nonlocal magic of a pure state depends only on its Schmidt spectrum, and vanishes exactly
when the spectrum is flat (all $\lambda_i$ equal) with a number of terms that is a power of 2. It
stays bounded for weakly entangled states (area law), grows as $\tfrac12 \log_2 S$ at critical points,
and stays small for random states [Sierant 2026]. In its trace-distance form,

```math
M_{\mathrm{NL}} = \sqrt{1 - \max_k F_k},
\qquad
F_k = \frac{1}{2^k} \Big( \sum_{i \le 2^k} \sqrt{\lambda_i} \Big)^2 .
```

The *non-stabilizer entanglement entropy (NSEE)* counts the entanglement that remains after the
best possible Clifford circuit has removed what it can [Huang 2025].

Neither entanglement nor magic alone says whether a state is hard; their combination does. It has
never been followed along a scar orbit.

## 6. Hybrid methods: Clifford circuits plus tensor networks

Since Clifford gates are cheap and can carry a lot of entanglement, one can write a state as a
Clifford circuit applied to an MPS. The circuit absorbs the "easy" part of the entanglement, and the
MPS only needs to hold the rest. For ground states (lowest-energy states) this reduces the error by
about a factor 5 at little extra cost [Qian 2024]. Two groups extended the idea to time evolution, a
method called *CA-TDVP* (Clifford-augmented TDVP) [Qian 2025; Mello 2025]: on spin chains, the same
accuracy is reached with a bond dimension 2 to 3 times smaller, with a large gain at short times and
a small one at long times.

The limits are now known. A Clifford circuit with up to about $N$ non-Clifford gates can be fully
disentangled [Fux 2025]; beyond that, the remaining entanglement rises again, and larger or deeper
Clifford circuits do not help much [Masot-Llima 2026]. For critical ground states the gain is often a
constant factor that does not grow with system size [Frau 2025; Fan 2025]. The bond dimension of a
Clifford-augmented MPS is bounded above and below by magic quantities, and random Clifford+T circuits
beyond a number of $T$ gates proportional to $N$ need an exponentially large bond dimension
[Shao 2026]. In a two-dimensional lattice gauge theory, Clifford augmentation reduces the bond
dimension of the ground state by a factor of about 20, but string states and free-boson critical
states are hard to disentangle [Bacciconi 2026]. Fermionic Gaussian circuits, another efficiently
simulable family, can play the same role as Clifford circuits [Puri 2026].

The only hybrid simulation of scars so far concerns the scars of the AKLT model: accuracy comparable
to a standard MPS of about twice the bond dimension, at short times, without a comparison of cost
[Nakhl 2026].

PXP scars have not yet been studied with hybrid methods. No comparison at equal cost exists, and it
is not known when the Clifford layer helps.

## 7. How magic grows in time

In random quantum circuits, magic saturates after a time that grows only like the logarithm of the
system size, unlike entanglement [Turkeshi 2025]. Evolution under an ergodic Hamiltonian (one
that thermalizes) is slower, with saturation times roughly proportional to the system size
[Tirrito 2025]. During thermalization, magic first overshoots and then comes down: the "magic
barrier" [Ebner 2026b]. Random matrix theory explains this peak as universal, with anti-flatness
largest when entanglement grows fastest [Minar 2026]. The magic of thermal equilibrium states is
known when energy is the only conserved quantity [Sarma 2026].

Magic growth along a stable orbit has not been studied, and systems with a
blockade fall outside the equilibrium results. Whether scars avoid the magic barrier is untested.

## 8. Magic of scars

The magic of scars has been measured only since 2025. In a 51-atom chain, magic oscillates with the
revivals and reaches high values [Smith 2025]. In PXP and related gauge theories, total magic is close
to that of ordinary states, while nonlocal magic stays higher and keeps rising [Ebner 2026a];
entanglement and nonlocal magic behave independently in scars [Liu 2026]. Some scars of other models
carry no magic at all and are trivially simulable [Hartse 2025; Gupta 2026].

The project adds one exact result (research plan, section 4.2). Projecting the stabilizer stationary state of
[Dooley 2026] onto the states allowed by the blockade gives the scar of [Ivanov 2024], whose Schmidt
spectrum is flat with a number of terms equal to a *Lucas number* $L_L$ (the sequence
2, 1, 3, 4, 7, 11, ... where each term is the sum of the two before). By [Sierant 2026] its nonlocal
magic is $\log_2\big(L_L / 2^{\lfloor \log_2 L_L \rfloor}\big)$. It vanishes only for $L \le 3$,
because the only perfect powers among Lucas numbers are 1 and 4 [Bugeaud 2006]. This value stays
below 1 bit: a floor, not what drives simulation cost.

## 9. Experiments and the frontier of classical simulation

Rydberg simulators have entered a regime where classical computers can only approximate: a 60-atom
experiment reaches an entanglement regime beyond exact classical simulation, and only an approximate
algorithm introduced by the authors keeps pace with it [Shaw 2024].

The frontier is thus measured after the fact. No method yet predicts it from a property of the
dynamics.

## 10. Bridges to other fields

- Gauge theories: PXP is equivalent to a lattice version of one-dimensional quantum
  electrodynamics, where scars appear as oscillating strings of electric field [Surace 2020]. Magic
  and string breaking have been studied in the related Schwinger model [Grieninger 2026a;
  Grieninger 2026b].
- Conformal field theory (the theory of systems at a critical point): the Schmidt spectrum of a
  critical chain is a universal function of one number, the central charge [Calabrese 2008].
  Nonlocal magic appears in conformal field theory [White 2021] and in holography [Cao 2025].
- Anyons (exotic particles that exist only in two dimensions): the space of states allowed by
  the blockade is the same as that of a chain of Fibonacci anyons [Blakeney 2026]; in two dimensions,
  a number of degenerate ground states that is not a power of 2 forces long-range magic [Wei 2025].
- Larger spins: a spin-$J$ version of PXP has a TDVP description whose results become simple at
  $J = 1/2$ and as $J \to \infty$, the usual classical limit [Hu 2025]. It is the testbed for our
  exploratory pillar 4.

## 11. Summary: what is known and what is open

| Topic | Known | Open, addressed by STIGMA |
|---|---|---|
| Scars as orbits | TDVP orbit, mixed phase space, requantization | What happens off the orbit |
| Leakage | Definition; intuitive link to entanglement; conjectured fidelity bound | A quantitative law; a proved bound (C1 confirmed, proof in progress) |
| Entanglement growth | Lyapunov / Kolmogorov-Sinai mechanism when the motion is chaotic | The stable regime, where Lyapunov exponents vanish |
| Magic | Measures, exact nonlocal formula, growth in ergodic dynamics, magic barrier | Magic along a stable orbit; whether scars avoid the barrier |
| Hybrid methods | Gains and limits on generic states | When they help on scars, and why |
| Frontier | Measured in experiments | Predicted from leakage |

## 12. Reading status

All references were checked against their DOI. Most papers were read through their full text. The
following were seen only through their abstract, landing page or a summary, and must be read in full
before the paper is written: Turner 2021, Omiya 2025, Hallam 2019, Tirrito 2025, Shaw 2024,
Calabrese 2008, Heller 1984, Werman 2020, Roscilde 2023, Windt 2022, Pizzi 2025 (summary of the full
text), Hu 2025, Corps 2026. Preprints (arXiv) are not yet peer reviewed. In the reference list,
entries without the full author list give the topic of the paper rather than its exact title;
complete them from the DOI page before citing them in the paper.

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
