# How fast does entanglement diverge in the semiclassical Newtonian six-body problem?

Literature survey, 1 January 2027. The question is whether the six-body setting determines a rate of divergence. We measure Planck's constant in a fixed unit of action, write the dimensionless parameter as $h$, and measure entropy in bits.

**This search found no follow-up that determines the rate in the same six-body setting.** Requiring a Gaussian classical limit still leaves freedom in the preparation of the wave function at each $h$. The [supplementary calculation](rate-note.md) explores how this freedom can affect the logarithmic coefficient. That calculation is a separate proposal by the authors of these notes.

## 1 What the original paper establishes

OpenAI's [Paper V](https://github.com/openai/math/tree/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026) is a preprint dated 29 December 2026, listed under 31 December in the [release history](https://github.com/openai/math/blob/main/history.md). This section reports what the paper states. An independent check of the proofs across the series lies outside this survey.

- [Section 12.5, Theorem 12.3](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6435-L6552) considers $N\ge6$ particles in the plane or in three dimensions with arbitrary positive masses. The initial Husimi limit has an everywhere positive continuous density with respect to the specified laboratory-frame volume measure. For a pure state, the divergence is uniform over all nontrivial particle bipartitions and all times in any nonempty compact set $J$ excluding $0$.
  $$
  \lim_{h\downarrow0}\inf_{t\in J}\min_A S_A(h,t)=+\infty,\qquad
  S_A=-\operatorname{Tr}\rho_A\log_2\rho_A .
  $$
  The statement does not address entanglement after tracing out all but two particles or establish six as the minimum number of particles.
- [Section 1.2](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L287-L300) and the [example in §12.5](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6553-L6579) superpose coherent packets for each particle and take the product across particles. For six equal masses in three dimensions, positions and velocities have independent standard Gaussian limits. One can arrange $S_A(h,0)=0$ and finite entropy at every finite time for each $h>0$. A single minimum-uncertainty packet concentrates at one classical point.
- [Immediately after Corollary 12.4](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6632-L6644), the authors write, “Neither argument gives a rate of divergence in $1/h$.” The qualification applies to those two arguments. Other methods might yield a rate.

### Where the proof loses the rate

Proposition 4.4 of [Paper IV](https://github.com/openai/math/tree/main/preprints/Universal-computation-and-algorithmic-randomness-in-Newtonian-gravity-December-29-2026) selects a collection of classical trajectories that **exist for all time**. Two observers can recover the same long bit string by measuring one position coordinate of their respective particles at fixed resolution. Even a small contribution from these matching outcomes gives a lower bound on mutual information.

In the [argument around equation (12.4) of Paper V](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6480-L6552), first fix $j$. One may use $n_j=4^j$ bits with weight $w_j=c\,2^{-j-2}$. For sufficiently small $h$,

$$
2S_A(h,t)\ \ge I(Y_i;Y_l)\ \ge w_j n_j-1 .
$$

The right-hand side diverges with $j$. The proof gives no estimate of how small $h_j$ must be to guarantee simultaneous lower bounds on probabilities for every word at level $j$. Substituting $\log(1/h)$ for $j$ would require such an estimate. Moreover, the mutual information from these position measurements gives only a lower bound on entanglement entropy.

### Which quantities raise computability questions?

| Source | Quantity | Conclusion |
|---|---|---|
| [Corollary 12.4](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6580-L6644) | Approximation by sums of product vectors at fixed accuracy | An obstruction to bounding the Schmidt rank needed as $h\to0$ uniformly by a computable function of accuracy alone |
| [Theorem 13.1](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6696-L6736) | A detection window for obtaining survival probability to prescribed accuracy after taking the semiclassical limit | In the standard Gaussian six-body example, supplying sufficient window sizes for all accuracies is equivalent to the halting problem. |
| Open question C | A threshold such that $S_A(h,t)>K$ for every $0<h<h_*(K)$ | Neither result establishes noncomputability here. One must also specify how the initial family is given and how effective its convergence is. |

## 2 Related work

| Source | Problem studied | Relation to the six-body question |
|---|---|---|
| [Jacquod (2004)](https://arxiv.org/abs/quant-ph/0308099), [Petitjean and Jacquod (2006)](https://arxiv.org/pdf/quant-ph/0510157#page=2) | Reduced purity over time, chaos and Lyapunov exponents for bipartite systems starting in a product state | Time is the principal variable. A purity decay rate leaves open the dependence of $S_A$ on $h$ at fixed time. |
| [Angelo and Furuya (2005)](https://arxiv.org/pdf/quant-ph/0410103) | Initial coherent states, short-time expansion and long-time behavior of linear entropy | Linear entropy $1-\operatorname{Tr}\rho_A^2$ is bounded. The initial classical distribution need not be spread out. |
| [Matzkin (2011), equations (3)–(4)](https://arxiv.org/pdf/1101.5937#page=4) | Particle-rotor scattering with varying effective Planck constant and a fixed classical map | A closely related question about $h$ dependence. The measure is normalized linear entropy, with an approximation to scattering-channel populations. |
| [Ambrosio, Friesecke and Giannoulis (2010)](https://arxiv.org/abs/0907.1205) | Classical limit of molecular dynamics with repulsive internuclear Coulomb interactions | The focus is transport of the limiting distribution. Finite-time escape under attraction and the spectrum of the reduced state are outside its scope. |
| [Mussardo and Viti (2022)](https://arxiv.org/pdf/2112.06840#page=2) | Finite entropy limit for an eigenstate in a one-dimensional external field, partitioned into a spatial region and its complement | Here the state evolves and the partition is by particle labels. |
| [Kumar et al. (2023), equations (8), (52)–(53)](https://arxiv.org/pdf/2206.12897#page=3) | Covariance and entropy of Gaussian states for two equal masses in one dimension with Newtonian gravity expanded to second order in displacement | The logarithmic law below follows from these formulas. The singular six-body potential and a nondegenerate Gaussian classical limit are outside that model. |

A [2019 American Physical Society meeting abstract](https://meetings-archive.aps.org/mar/2019/h27/2/) entitled “Gravitational entanglement with Gaussian states” discusses trapped and freely falling spheres. For the following comparison, Kumar et al. give explicit formulas for both the covariance and the entropy.

### A check using known two-body formulas

We substitute into the [covariance formulas of Kumar et al.](https://arxiv.org/pdf/2206.12897#page=3) and their [Appendix C](https://arxiv.org/pdf/2206.12897#page=10). This calculation concerns the quadratic model only. Physical $\hbar$ and dimensionless $h$ differ by a fixed factor. Let $\sigma$ be the initial position width, $m$ the mass, and $\omega>0$ the frequency set by the gravitational coupling. Then $\omega_0=\hbar/(2m\sigma^2)$. Write $\alpha$ for the one-particle covariance block.

At fixed $t>0,\sigma>0$,

$$
\det\alpha\ \longrightarrow\ \frac{m^2\sigma^4\omega^2}{4}\sinh^2(\omega t)>0 .
$$

Equations (52)–(53) give $S_A=f(\sqrt{\det\alpha}/\hbar)$, where $f(x)=\log_2 x+O(1)$. Thus $S_A=\log_2(1/h)+O(1)$ in this quadratic model. If $\sigma\propto\sqrt{\hbar}$, then $\omega_0$ is constant, $\alpha\propto\hbar$, and $S_A=O(1)$. The initial momentum width tends to zero in the first case, and the position width also tends to zero in the second. The classical distribution in Paper V has nonzero spread in both position and velocity.

## 3 What a further study should specify

1. **State preparation.** Give the number, spacing, weights and phases of the points approximating the Gaussian as functions of $h$. Matching upper and lower bounds for one family and finding a law common to all families are distinct problems.
2. **Observable.** Alongside total entanglement, study the growth of information obtained at the fixed position resolution of Theorem 12.3. This can distinguish contributions that require resolving fine differences in position.
3. **Comparison protocol.** To study a short-distance modification, hold the initial wave function and time fixed while varying only the modification length. Even the quadratic two-body model can exhibit logarithmic divergence. Observing that behavior alone does not identify explosions or noncomputability as its cause.

The survey covered the official repository and release history, arXiv and public web searches using paper titles and terms including Newtonian six-body entanglement, semiclassical limit, entropy divergence, purity and gravitational entanglement. Recent unindexed material and private manuscripts may have been missed. Priority remains open.
