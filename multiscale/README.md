# How much can initial information tell us about entanglement divergence?

**[Research map](../trails/README.md)** · [Three-body arguments and checks](../review/README.md) · [Information recovery model](../island/README.md)

Updated 2 January 2027. This draft follows the [earlier research note](../log/verification/entropy-audit.md) and [independent checks](../review/audit-review.md). Part II was revised in response to Claude's comments on the first draft. Expert peer review of the revision, formal verification, and an assessment of priority are pending.

**For one arrangement of wave packets in the three-dimensional Newtonian two-body problem, varying only the phases while keeping the centers and weights fixed realizes every logarithmic divergence coefficient in $[0,1]$.** Consequently, no universal equality based solely on information quantities that omit phase can hold, however finely the scales are resolved. There are formulas for the maximum attainable value and for the behavior of typical phases.

- [Part I. General laws, hypotheses, and proofs](law.md) covers bounds from scale-dependent data, attainment of the upper bound, random product phases, and an estimate retaining phase information.
- [Part II. Varying the Newtonian two-body divergence coefficient through phase alone](phase.md) ([PDF](../output/pdf/phase.pdf)) gives a self-contained presentation of the theorems and proofs. Section 1 states both theorems, §§2–7 develop the common lemmas, §8 proves the main theorem (11) on a single lattice, and §9 proves the comparison theorem for a different curve (8).
- [Part III. Initial phase errors in the Newtonian two-body problem](noise.md) ([PDF](../output/pdf/noise.pdf)) studies independent Gaussian phase errors on the common lattice. Section 7 explains the [finite-model checks](noise_checks.py) and [results](noise-results.txt).
- [Finite-model checks](finite_checks.py) and [output](finite-results.txt) independently illustrate how phases change the outcome and why minimization and averaging need not commute.

## Attainability, typicality and prediction on one wave-packet layout

[Synthesis](../ja/multiscale/three-way.md) · [PDF](../ja/output/pdf/three-way.pdf) · [Figure](../ja/multiscale/three-way-map.png) · [Finite checks](three_way_checks.py) · [Reference output](three-way-results.txt)

How much initial information do we fix? Sections 2–4 consider two particles in three dimensions under Newtonian gravity, starting from pure product states with uniformly bounded second moments. Assume that almost every classical trajectory is regular up to a positive time chosen in advance. The draft derives a range of $[0,3]$ for the logarithmic entanglement coefficient at fixed classical limits. Fixing both information curves to $6(\alpha-1/3)_+$ narrows it to $[0,1]$.

Sections 5–11 use a single layout for three equal masses with pure product inputs, standard Gaussian classical limits, the same information curves and equal packet counts across particles.

| Question | Result for this layout |
|---|---|
| What can we reach by choosing phases? | Every triple in the unit cube satisfying the triangle inequalities. |
| What happens under independent uniform phases? | The coefficients concentrate at $(1,1,1)$. The distinct triples $(1,1,1/2)$ and $(1/2,1/2,1/2)$ have the same large deviation rate. |
| What can phase autocorrelations predict? | Identical autocorrelations at every lag within each packet group can give $(1,1,z)$ for any $z$ from 0 to 1. |

The three-body argument relies on the simultaneous exchange lemma in Part VI, Addendum 2. The exact two-body upper endpoint with positive mass on collision trajectories and the full asymmetric region for four or more particles remain open.

## Part VI, Addenda 2–5 · Can entropy diverge with a zero logarithmic coefficient?

Three distinguishable particles of equal mass start in a pure product state and evolve under Newtonian gravity. Fix a positive observation time in advance. Each initial distribution has a standard Gaussian classical limit and the information curve of Part II. Write $S_i$ for the entropy in bits of particle $i$ against the other two and $L=\log_2(1/h)$. Together, the draft arguments in Addenda 2 and 3 give a family with

$$
\frac{(S_1,S_2,S_3)}{L}\longrightarrow(1,1,0),\qquad S_3\longrightarrow\infty.
$$

| Question | Manuscript and result |
|---|---|
| Can only the third coefficient vanish? | [Addendum 2](../ja/multiscale/gaussian-swap.md) ([PDF](../ja/output/pdf/gaussian-swap.pdf)) constructs one arrangement of centers and weights for which varying only the phases achieves this. |
| Can the third entropy stay bounded? | [Addendum 3](../ja/multiscale/gaussian-divergence.md) ([PDF](../ja/output/pdf/gaussian-divergence.pdf)) derives divergence under the initial conditions above, independently of the construction in Addendum 2. |
| How slowly can it diverge? | In the integer-box construction covered by Theorem A of [Addendum 4](../ja/multiscale/gaussian-slow.md) ([PDF with appendices](../ja/output/pdf/gaussian-slow.pdf)), $S_3\le L/(\log_2 L)^{100}$ is attainable. The stronger bound $S_3\le\sqrt L$ is impossible in that class. |
| What if we prescribe only the growth of the third entropy? | [Addendum 5](../ja/multiscale/gaussian-arith.md) ([PDF with appendices](../ja/output/pdf/gaussian-arith.pdf)) and [Appendix D, §6 of Addendum 4](../ja/multiscale/gaussian-slow-common.md) reduce arbitrarily slow divergence to the density of arrays satisfying algebraic conditions on initial points, endpoints and derivatives of the classical flow. |

Two notes examine [simultaneous exchange across all triples](../ja/review/gaussian-swap-audit.md) ([PDF](../ja/output/pdf/gaussian-swap-audit.pdf)) and [the passage from finite digits to three-body evolution](../ja/review/gaussian-tail-audit.md) ([PDF](../ja/output/pdf/gaussian-tail-audit.pdf)) in Addendum 2.

**Open questions.** The notes on [degree and height in approximation](../ja/multiscale/gaussian-box-quant.md) and [algebraic independence along scattering trajectories](../ja/multiscale/gaussian-box-scattering.md) leave density at a fixed time with unrestricted degree and height open. Whether general product inputs can combine $(1,1,0)$ with arbitrarily slow divergence also remains open.

## Parts VII–XI · Choosing, sampling and recording phases

On the common grid of Part II, independent uniform phases concentrate the coefficient at 1. [Part VII](../ja/multiscale/typicality.md) studies the probability of rare departures. Its [addendum](../ja/multiscale/typicality-centers.md) treats errors in positions and momenta.

In [Part VIII](../ja/multiscale/information.md), identical phase autocorrelations for every lag of each particle can still yield the whole interval from 0 to 1. [Part IX](../ja/multiscale/universal.md) asks which two-point coherences suffice at regular classical limits without prescribing a packet layout.

At collision, [Part X](../ja/multiscale/kepler.md) constructs coefficients from 0 to 1/2 with the same classical limit. Maximality is open. [Part XI](../ja/multiscale/obstruction.md) bounds prediction error for specified measurement classes. Section 8 distinguishes arbitrary nonlinear joint records designed for one time.

## Observation time, interaction and particle count

The following manuscripts and PDFs are in Japanese. All seven accompanying programs and their reports are in English.

- [Part IV. Harmonic interaction](../ja/multiscale/harmonic.md) fixes a countable set of nonzero times in advance and constructs one family attaining a common coefficient at all of them. The original PDF predates the four addenda.
- [Part V. Interaction potentials and the rank of the classical flow](../ja/multiscale/universality.md) ([revised PDF](../ja/output/pdf/universality.pdf)) gives the upper endpoint and a construction for countably many times in §1, central forces in §§2–3 and a spring acting along one axis in §14. Section 15 shows why the unequal-mass formula in §13 can overestimate the endpoint for equal masses. A smooth noncentral potential exchanges the particles’ data on a set of positive Gaussian measure. The revision and the additional [reflection checks](universality_checks.py) postdate v1.2.0.
- [Part VI. Simultaneous control across bipartitions](../ja/multiscale/many.md) and its [addendum](../ja/multiscale/many-symmetric.md) ([combined PDF](../ja/output/pdf/many.pdf)) cover three particles initially at rest on a line, the region of permutation averages for general particle counts and simultaneous upper endpoints under the stated hypotheses. Addendum 2 treats the standard Gaussian classical limit.

The successive Part IV lower bounds below concern $\liminf_{n\to\infty} S_1(2^{-n},t)/n$ for almost every time in three dimensions with maximal initial information for both particles. See Addendum 4, §1 for the assumptions and §8 for other profiles.

| Part IV | Method | Bound | PDF |
|---|---|---|---|
| [Paper](../ja/multiscale/harmonic.md) | Time average of purity | $1/2$ | [Paper](../ja/output/pdf/harmonic.pdf) |
| [Addendum 1](../ja/multiscale/harmonic-midpoint.md) | Comparison at two times | $2/3$ | [Addendum 1](../ja/output/pdf/harmonic-midpoint.pdf) |
| [Addendum 2](../ja/multiscale/harmonic-gram.md) | Three-time correlations and small singular values | $3/4$ → $9/10$ | [Addendum 2](../ja/output/pdf/harmonic-gram.pdf) |
| [Addendum 3](../ja/multiscale/harmonic-endpoint.md) | Integration over symmetric matrices | $1$ | [Addendum 3](../ja/output/pdf/harmonic-endpoint.pdf) |
| [Addendum 4](../ja/multiscale/harmonic-return.md) | Short-time overlaps of Schmidt components | **$13/12$** | [Addendum 4](../ja/output/pdf/harmonic-return.pdf) |

### Revisions to Addendum 4

On 1 January 2027, following an AI review by Claude, the [manuscript](../ja/multiscale/harmonic-return.md) and [PDF](../ja/output/pdf/harmonic-return.pdf) were revised without changing the conclusions or the numbering of equations (1)–(26). Expert peer review and formal verification remain pending.

| Location | Clarification |
|---|---|
| §§2–3, (3)–(8) | The proof specifies the threshold for discarding heavy cells, bounds both reduced states after Schmidt truncation and controls the integrated smoothing error. |
| §5.2, (17)–(19) | Cover the outputs by balls of radius $D^3$. For each output, count cells on a fixed input grid. At fixed input and output, apply the time fraction once. At $D=U=h^{1/6}$ the margin over the estimate giving a lower bound of 1 is one power of $U$. |
| §6.1, (24)–(25) | The proof gives the weights of the time bands and an explicit positive decay exponent. A common truncation form, mass bound for translated cells and bound on the centers give uniform constants for all admissible product inputs and all sufficiently small real $h$. |
| §§7–8, (26) | The proof handles cells crossing coarse boundaries and applies (25) at $\widehat h=h^{s/3}$ for each term. Even after summing the products, the estimate is summable along the original dyadic sequence, yielding $13s/36$ for almost every time. |

The [independent script](review_checks_IV_4.py) and [report](review-results-IV-4.txt) cover the finite counterparts of (6) at all 169 centers modulo 13. The direct comparison in (7) uses three representative centers. The short-time geometry check uses a fixed width. Uniformity of (13) in the continuum and optimality of $13/12$ lie outside the scope of these tests.

## Revisions to Part III

The [revision notes](noise-revision.md) assess five comments from Claude. The main changes cover the common lattice in §2, the error bound at each stage in §5.3 and the comparison between sample means and bounds on the population mean in §7.1.

## Revisions to Part II

Equation numbers (8)–(11) are unchanged from the first draft. Section numbers below refer to the revision.

| Issue raised on the first draft | Revised sections | Argument added |
|---|---|---|
| 1. Lower bound for preparation R | §§5.1–5.2, Lemmas 8–9 | At a fixed stage, truncate the Gaussians under quadratic evolution and split the fourth moment over particle phases into four cases. Transfer the result to the sum of the leading eigenvalues of the exact state. |
| 2. Error relative to exact Newtonian evolution | §§4.3–4.4, Lemmas 6–7 | Establish the constant term in moving coordinates, the operator domain, the estimate obtained by summing inside the ball first, control of the singularity outside the ball, and uniformity in the phases including partial sums. |
| 3. Phases for preparation P | §4.2 | Give the phase of each parent and child explicitly in the initial Gaussian convention. |
| 4. Upper bound from low-rank approximation | §§4.1–4.2, §6, Lemmas 5 and 10 | Control the tail using the energy of the exact state and make the contribution $9\varepsilon_h^2$ of the squared error explicit. |
| 5. Order of limits and uniformity | §§3, 7, Lemma 11 | Use the same stage thresholds for all targets. Prove a uniform total variation estimate and phase interpolation at fixed $h$. |
| 6. Hypotheses of the main theorem | §§8–9 | Distinguish the sequence of length $m$ used in (11) from its extension used only for D. Compare the upper bound $1-6\eta$ with the lower bound $1-12\eta$. |

In the generalization in Part II, the supremum over phases on a particular fixed lattice is $6b_0$. If only the common curve $6\min\{b_0,(\alpha-a_0)_+\}$ is prescribed for both particles and the centers may be chosen anew, the upper bound in Part I, equation (1), is $\min(12b_0,3-6a_0)$. The proof in Part II is independent of the upper bound in Part I and of higher-order wave packet expansions.

## What each type of input determines

Take $h$ dimensionless and set $L=\log_2(1/h)$. Read the initial position and momentum of particle $i$ in cells of side $h^\alpha$. Write $f_i(\alpha)$ for the limit of the Shannon entropy of the cell index divided by $L$. We consider pure product initial states with uniformly bounded initial second moments, an absolutely continuous classical limit, and fixed $t>0$. Let $S_1$ denote the single-particle entanglement entropy in the two-body problem.

**Information at each scale.** For two particles,
$$
\int_0^{1/2}|f'_1-f'_2|\,d\alpha
\le\liminf S_1/L\le\limsup S_1/L
\le\min_{\alpha\in[0,1/2]}(f_1+f_2+3-6\alpha).
$$
Evaluate both $f_i$ on the right at the same $\alpha$. The upper endpoint can be attained for any pair of admissible curves while preserving a standard Gaussian classical limit. Whether the lower endpoint is optimal for every pair of curves remains open. The two endpoints coincide if the scales at which the particles gain information are disjoint up to a null set.

**Centers and weights.** For separated coherent wave packets, propagate each input tuple by the classical flow and find the output cell weights on both sides. For each tuple take the smaller of the two surprisals, then take the weighted average. This gives the maximum coefficient and the coefficient for typical phases up to an error of $o(1)$. See Part I, equations (2)–(3), for the precise dimensional cap and the formulation covering cases where the sequence fails to converge. Choosing independent phases for the individual particles preserves the initial product structure.

**Specific phases.** Part I, equation (7), builds a superposition of wave packets incorporating the classical action and linearized flow and integrates the approximation error over rank scales. This requires more computation than a formula using only scalar information quantities. The six-body estimate retains an error depending on the probability that a classical solution fails to exist through time $t$.

## Hypotheses tested by counterexamples

| Hypothesis | Finding |
|---|---|
| The sum of the initial Wehrl coefficients of the particles determines the answer. | Preparations A and B in the earlier note violate this. |
| Information at every scale determines the answer uniquely. | The same curve in Part II, equation (8), allows $0,1/2,1$. |
| Cap the rate of increase of total information at 6 at each scale, then integrate. | For (8), $\int\min(6,f'_1+f'_2)d\alpha=1/2$, yet both 0 and 1 are possible. Information overlapping at a coarse level can sometimes be distinguished at a finer output scale. |
| Equal output cell weights under classical propagation determine the answer. | In Part II, §8, varying phases realizes $[0,1]$ with all centers and label weights held fixed. |
| Convergence of the initial curves implies convergence of the output coefficient. | Alternating two phase choices on the same lattice gives upper limit 1 and lower limit 0. |
| A zero coefficient implies bounded entanglement. | Section 17 of the earlier note gives a divergent example. For preparation P in Part II boundedness remains undecided. |

The counterexamples are existence results for each fixed positive time. The initial family may depend on the chosen time, and the Husimi distributions need not agree exactly at finite $h$. At each stage, the lattice construction in Part II selects parameters satisfying number-theoretic conditions and takes $h$ sufficiently small. It yields no specific value of $h$ for an experiment.

## Finite-model checks

The checks use Python 3 and NumPy. From the project root run `python -B multiscale/finite_checks.py`. The following entries are entropies in bits. The continuum coefficients are separate quantities.

| Map | Size | Constant phase | Quadratic phase on particle 1 only | Mean of 32 draws of independent phases per particle |
|---|---:|---:|---:|---:|
| $(x+y,x-y)\bmod p$ | $p=127$ | 0 | 6.988685 | 6.272269 |
| $(x+y,x-y)$ over the integers | $n=129$ | 2.258558 | 7.069140 | 6.903935 |

For an odd prime $p$ the map is bijective, so input and output label probabilities are uniform. With constant phases the output is a product. Multiplying by $\exp(2\pi i x^2/p)$ gives a scalar multiple of the Fourier matrix up to local phases, with entropy $\log_2 p$. For $p=3$, enumerating all $3^6$ assignments of cube roots of unity to the individual particle labels confirmed a mean purity of $5/9$.

On the integer box, the allowed output columns in each row run through an interval with the same parity as that row. For constant phases, grouping rows into representative rows by $r$ intervals and parity gives rank $\le2r$ and squared error $O(1/r)$. Hence the eigenvalues satisfy $\lambda_j=O(j^{-2})$ and the entropy is $O(1)$. For odd $n$, adding the quadratic phase to particle 1 gives matrix entries $\exp(\pi i ab/n)/n$ up to local phases. A geometric sum bounds the absolute inner product of distinct rows of the same parity by $n^{-2}/|\sin(\pi(a-a')/n)|$. Within each parity class the row indices are distinct modulo $n$, so the sum of squares gives purity $O(1/n)$ and entropy $\log_2 n+O(1)$.

For the nonuniform input test modulo 65537 with eight ternary digits, both marginal entropies are 9.155151. Averaging the smaller surprisal for each tuple gives 8.044799. This illustrates the effect of the order of minimization and averaging.

These computations concern finite models only. They do not simulate quantum Newtonian two-body or six-body dynamics or the large lattices of Part II. The claims in Part II rest on analytical proofs.

## Relation to prior work

- [Nakata–Turner–Murao](https://arxiv.org/abs/1111.2747) studied random-phase states with a fixed basis and amplitudes. Here independent phases for joint particle labels are unavailable, so §4 of Part I includes the cross terms.
- [De Tomasi–Khaymovich](https://arxiv.org/abs/2001.03173) studied connections between fractal dimensions and entanglement in sparse pure states. [Hochman–Shmerkin](https://arxiv.org/abs/0910.1956) provide earlier work on local entropy averages and projection dimensions. The present setting involves families of packets prepared as a function of $h$ and a Newtonian flow at a prescribed time.
- [Cheng et al., Corollary 4.14](https://arxiv.org/pdf/2206.10482#page=55) give a related result involving the minimum of information spectra in random tensor networks. A similar structure is therefore known in another setting.
- Part II uses an established metric theorem of [Kleinbock–Margulis](https://arxiv.org/pdf/math/9810036#page=3), the idea of alignment over the reals from [Motahari et al.](https://arxiv.org/abs/1001.3403), and covariance of quadratic propagation from [Combescure–Robert](https://arxiv.org/pdf/math-ph/0509027#page=8). An assessment of novelty should distinguish these known ingredients from their application to the Newtonian two-body problem.
