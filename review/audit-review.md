# Independent checks of the logarithmic divergence coefficient of quantum entanglement

1 January 2027. This review covers the preliminary claims and the accompanying [research note](../log/verification/entropy-audit.md), [PDF](../log/verification/entropy-audit.pdf), and [Python code](../log/verification/entropy_checks.py). Line numbers match the Japanese and English Markdown versions. Page numbers refer to the original Japanese PDF.

**Assessment.** The checks support the main results, with one addition. We found no counterexample or gap undermining the two-body formula, the two lattice constructions, or the short-time separation in the six-body case. The earlier claim of exact realization of arbitrary coefficients requires an interpolation argument linking several sections of the new note. Section 4 below supplies it. This mathematical check leaves external peer review, formal proof, and priority unresolved.

## 1. Scope of the results

Write $L=\log_2(1/h)$ and $R_A=S_A/L$. The masses and the gravitational constant are all 1. We work in three dimensions with bipartitions of labeled particles. Fix a positive observation time before taking the limit.

| Claim | Assessment and conditions |
|---|---|
| For two particles, $S_1=W_h(\rho_1(0))+o(L)$ | Supported. The state starts as a pure product, the initial second moments of position and momentum are uniformly bounded, the initial Husimi limit is absolutely continuous, and the other particle has cell entropy $H(X_2)=o(L)$. The standard Gaussian is one example. The measure for $W_h$ is $(2\pi h)^{-3}dz$. |
| Any $b\in[0,3]$ is attainable for two particles | Supported. For just one particle, use $h^{-b+o(1)}$ separated children of equal weight per parent. For $b=0$, the parents alone suffice. A zero coefficient does not imply bounded entropy. |
| Even if each particle has information coefficient $1.5$, the output can be $3$ or $1.5$ | Supported. Preparation A works for arbitrary phases. For B the upper limit is $\le1.5$ for all phases, with equality attainable by a sequence of phases. The same sequence can be used for both preparations. |
| The coarse six-body family and the family with one finely structured particle separate for all bipartitions | Supported for the standard Gaussian at each fixed $0<t\le10^{-3}$. The original bounds $\limsup R_{\rm coarse}\le0.00486$ and $\liminf R_{\rm fine}\ge2.99946$ use conservative rounding. |
| Exact realization of $S_A(h,t)=cL$ for six particles | The earlier account needs clarification. This holds as an existence result for a fixed time, partition, and $c$, choosing an initial state for each sufficiently small $h$. It does not establish simultaneous prescription for all times and partitions. |
| Vanishing short-range modification | Supported within the scope of §16. For two particles satisfying the hypotheses of the main estimate, the leading term is unchanged for any $\varepsilon(h)\to0$. In the six-body problem, the exceptional mass $e(t)$ of the Newtonian flow remains in the estimate. |

In particular, **when both particles have fine structure, their individual leading information coefficients are insufficient**. Preparations A and B differ in the phase-space scales at which they encode information. Their initial Husimi distributions need not coincide at finite $h$. The counterexample identifies structure lost when each particle is described by a single number.

## 2. Checking the main estimate

### Comparing information quantities (lines 63–99, pp. 3–4)

Positive constants independent of $h$ bound the cell volume $v$ above and below. Expanding $\rho^{1/2}g_z$ by the coherent-state resolution of the identity, the Gaussian kernel integrates to $2^m$ against $d\nu$. Cauchy–Schwarz gives the coefficient on line 73. A lattice Gaussian sum bounds the sum of $a_C=v\sup_C Q_\rho$ uniformly, and

$$
0\le H(X)+\log_2 v-W_h
\le \sum_C p_C\log_2(a_C/p_C)\le\log_2\sum_C a_C .
$$

Thus $W_h=H(X)+O_m(1)$. Applying the Holevo bound to the ensemble induced on one side by a local measurement on the other gives $I(Y_A;Y_B)\le S_A$. This corresponds to [Hall et al., equation (4)](https://arxiv.org/pdf/quant-ph/0609076#page=4). The infinite-dimensional case and countable measurements can be handled in the order on line 85. The factor 1 matters here. Using only the full quantum mutual information $2S_A$ would halve the lower bound.

Relabel the smaller side as $A$ and set $d=3\min(|A|,|B|)$. Hardy's inequality and the conservation laws give $\|P\psi(t)\|=O(h^{-1})$ and $\|Q\psi(t)\|=O_t(h^{-1})$. The output cell index has $2d$ coordinates and second moment $O_t(h^{-3})$. Condition on a failure event of probability $u$, add independent uniform noise of width one lattice unit, and apply the Gaussian maximum-entropy property to get

$$
uH(Y_A\mid F)\le du\log_2(C_t h^{-3}/u)\le3duL+O_t(1).
$$

The same computation in $m$ initial configuration dimensions gives $muL+O(1)$. Weak convergence alone cannot replace this uniform estimate.

### Degeneracy of the classical flow (lines 103–133, pp. 4–5)

In the derivative between distinct particles, divide the output position rows by $t^2$, the velocity rows by $t$, and additionally the input velocity columns by $t$. The Schur correction for common labels remains $O(t)$ after this scaling. For $r=|J\setminus R|$ remaining labels and the cross derivative $B$ of the force, the leading term after reordering is

$$
t^{12r}\det\begin{pmatrix}B/2&B/6\\ B&B/2\end{pmatrix}
=t^{12r}12^{-3r}(\det B)^2 .
$$

The $1/12$ on line 121 is the determinant of the $2\times2$ matrix of scalar coefficients. Bringing the members of each pair close together while keeping different pairs apart makes the scaled $B$ approach an invertible block-diagonal matrix. Analyticity makes the exceptional set null in position space. Discreteness of zeros in time along each regular initial point alone does not establish a null exceptional set at a prescribed time. Lines 125–127 resolve this by adding the scaling transformation $D_a$ and Fubini's theorem. This is consistent with the example in which the vertical variation vanishes after one period of a circular orbit.

### Phase interference and coupling of probabilities (lines 139–185, pp. 6–7)

On the region cut out around a classical trajectory, derivatives of the potential of each finite order are uniformly bounded. Set $f_0(0,y)=\pi^{-D/4}e^{-|y|^2/2}$ and $f_{\ell>0}(0)=0$. The uncanceled terms $V_{r+2}f_\ell$ have $r+\ell\ge D+1$. The residual in the original equation is $O_K(h^{(D+3)/2})$, and the error for one packet after Duhamel's formula is $O_K(h^{(D+1)/2})$. Terms involving derivatives of the cutoff at a fixed distance from the trajectory are exponentially small. See [Berra et al.](https://arxiv.org/abs/1501.04949) for background on higher-order wave packet approximations. Here we require a positive distance from singularities.

The crucial step preserves interference by avoiding a direct sum of individual packet probabilities. Let $F$ be any union of intersections of input cells with $K$, and $T$ the union of their neighboring output cells. Then

$$
\|1_{T^c}WU_hW^*1_F\|_{\rm op}
\le\|1_{T^c}WU_hW^*1_F\|_{\rm HS}
\le C_K h^{-D/2}h^{(D+1)/2}=C_K\sqrt h .
$$

Thus $q(T)\ge p(F)-O_K(\sqrt h)$ holds with the same error bound for every subset. The [max-flow min-cut theorem](https://math.mit.edu/~goemans/18453S17/flowscuts.pdf) for a finite network limits the mass deficit to one copy of this error, with no factor for the number of cells. Success $E$ is an auxiliary indicator attached to the transported mass. The argument requires no record of successive physical measurements at the initial and final times.

### Multiscale decoding and the remaining mass (lines 193–241, pp. 8–9)

At level width $\delta_j=2^{-n_j}$, given the cells of the unselected particles and the final cell on one side, the number of candidates for the selected particles from each local inverse is at most
$C_K(1+R_h/\delta_j)^{6|J_j|}\le C_K(1+L^2)^{6k}$. Combining finitely many inverses and fixing the number of levels, the additional entropy is $O_K(\log L)$. Applying this estimate on both sides produces the term $2B_E$ in the lower bound. Moreover,

$$
pI(Y_A;Y_B\mid E)-1\le I(Y_A;Y_B),\qquad
2pB_E+uB_F\le2B_h .
$$

These give the upper and lower bounds on line 229. A weighted conditional term is defined to be zero when its conditioning event has probability zero. If $\mu(\Omega_t)=0$, one can conclude directly from the input and output moment estimates without conditioning on success.

**A small improvement.** With a single level and a fixed $J$, the input dimension $3|J|$ suffices on failure. Thus the left endpoint on line 49 can be sharpened to $-3|J|e(t)$. For the six-body example with coefficient 3 assigned to a single particle, this directly gives the lower bound $3-3e(t)$ for every bipartition. In the two-body case, the initial points of zero relative angular momentum form a null set. Elsewhere the centrifugal barrier prevents finite-time collisions, so $e(t)=0$. This completes the single-particle Wehrl formula.

## 3. Checking the two preparations and their phases (lines 259–367, pp. 10–14)

- **Meaning of equal weights.** The probability weights assigned to the parent and child labels agree. The inner products of separated coherent packets are never exactly zero. The normalization factors of the superpositions differ by $O(h^\infty)$. One cannot conclude that the Husimi densities are identical at finite $h$.
- **Moment correction.** On a symmetric lattice, the covariance of the centers is a scalar matrix. Choose the scaling factor for each preparation and each particle separately. The derivative in symmetric matrix directions is multiplication by $2(1-h/2)$. Since the $C^1$ error from cross terms is small to arbitrary order, the correction on line 287 applies. This separation argument excludes the overlapping packets on line 279.
- **Preparation A.** Near the intermediate width $h^{1/4}$ the children of particle 1 are distinguishable, while the cluster of children of particle 2 has diameter $O(h^{1/4}L^{-3})$. Selecting particle 2 at the next level gives additional information $o(L)$ from the unselected particle. A total of $3L+o(L)$ survives in the output.
- **Upper bound for B.** On either side, the six-dimensional region reachable from a given parent pair has radius $O_K(h^{1/4})$. There are $O_K(h^{-3/2})$ final cells, and the number of parents is polynomial in $L$. Taking $h\to0$ first and then $\mu(K)\to1$ bounds the upper limit by $1.5$.
- **Lower bound for B.** Fix the label of particle 1 and the parent of particle 2. The final centers of distinct children of particle 2 are separated by at least $c_K\sqrt h L^3$ on both sides. Cutting each branch to radius $\sqrt h L^2$ separates both row and column supports. The operator norm for each parent is $O(M^{-1/2})$, and the truncation error after summing over parents is $O_K(h^{7/2})h^{-3/4+o(1)}$. This agrees with $\max_i\|B_i\|_{\rm op}\le h^{3/4-o(1)}$.
- **Phase average.** Read the left-hand side of line 339 as $\mathbb{E}\operatorname{Tr}[(GG^*)^m]$. Phase averaging leaves only pairs of equal multisets, with at most $m!$ permutations. Bound two factors in Hilbert–Schmidt norm and the others in operator norm. The failure probability on a time grid of $O(h^{-4})$ points has exponent $2m\xi-11/2-o(1)$. The error between grid points is small, of order $h^{3/2-o(1)}$. The diagonal argument over countably many regular sets and time intervals also works. One may choose phases at each $h$ common to all fixed positive times. This does not establish the lower bound for arbitrary phases.

Consequently, in preparation B the sum of the largest $\lfloor h^{-3/2+\eta}\rfloor$ reduced eigenvalues is at most $1-\mu(K)+o(1)$. The remaining weight and the upper bound on each remaining eigenvalue give a lower limit of at least $\mu(K)(1.5-\eta)$. Taking $\mu(K)\to1$ and $\eta\to0$ gives the result. The argument supplies no explicit sequence of phases.

In the divergent example with zero coefficient in §17, the uniform child label $U$ with $M=2^{\sqrt L+o(1)}$ choices satisfies $pH(U\mid E)\ge p\log_2 M-1$. The $o(1)$ decoding error rate costs $o(\sqrt L)$, and the terms from particle 2 and transport contribute $O_K(\log L)$. This avoids the error of assuming that a general $o(L)$ term is smaller than $\sqrt L$.

## 4. Completing the earlier argument for exact equality

The earlier claim of exact equality $S_A(h,t)=cL$ is stronger than prescribing the limit of a coefficient. The original draft was unavailable for this review. Sections 12–13 and 18 of the revised note provide the ingredients for the following completion.

Fix $0<t\le10^{-3}$, one bipartition, and $0.00486<c<2.99946$. For each parent of particle 1, give the central point and each of the $M=h^{-3+o(1)}$ children on a half-integer lattice the respective amplitudes

$$
\cos\theta,\qquad \frac{\sin\theta}{\sqrt M},\qquad 0\le\theta\le\pi/2
$$

multiplied by the same parent amplitude. Keep the other particles in the coarse family. The phases may be fixed. The separation $c_0\sqrt h L^3$ holds also between the center and the children.

If the covariances of the parent centers and child displacements are $\sigma_h^2 I,\tau_h^2 I$, respectively, multiply all centers of particle 1 by
$$
s_\theta=\sqrt{\frac{1-h/2}{\sigma_h^2+\sin^2\theta\,\tau_h^2}}
$$
Since $\sigma_h^2\to1$ and $\tau_h^2\to0$, we have $s_\theta\to1$ uniformly. The contraction constants on lines 285–287 are also uniform in $\theta$, and the fixed point depends continuously on $\theta$. Each particle retains mean zero and symmetrized covariance $I$ exactly, and the classical limit is the same for any $\theta(h)$.

At fixed $h$ the initial wave function is norm-continuous, and after evolution and partial trace the reduced state is trace-norm-continuous. By §5 the auxiliary harmonic oscillator energy is bounded uniformly in $\theta$ for each fixed $h,t$. [Winter's Lemma 15](https://arxiv.org/pdf/1507.07775#page=8) therefore gives continuity of the entropy. Since the two endpoints bracket $cL$ for every sufficiently small $h$, the intermediate value theorem gives a $\theta(h,t,A,c)$. This proves the result over a range that includes the open interval in the earlier account. We make no claim of a continuous choice in $h$ or a computable selection.

## 5. A further refinement of the short-time six-body bounds

The following additional calculation leaves the original constants valid. Let $T=10^{-3}$ and suppose all initial position and velocity components of all particles are independent standard Gaussians. The original union bound is

$$
6\Pr(|Z|>6)+15\frac{0.05^3}{6\sqrt\pi}
=0.0001767585474756\ldots,\qquad Z\sim N(0,I_3).
$$

We can enclose each pair's close-approach event around its straight-line motion without a separate velocity cutoff. Until the minimum distance first reaches $y>0$, each acceleration has magnitude at most $5/y^2$. The relative acceleration has magnitude at most $10/y^2$, so for initial relative position $q$ and velocity $v$ we have

$$
|q(s)-(q+sv)|\le 5T^2/y^2 .
$$

If every distance remains greater than $y$, the force stays bounded and the trajectory cannot terminate in finite time. Thus loss of a solution by $T$ requires the initial position difference of some pair to lie within distance $a=y+5T^2/y^2$ of the segment $-[0,T]v$. This includes the case of an initial distance at most $y$.

The vectors $q,v$ are independent and both have distribution $N(0,2I_3)$. For fixed $v$ the region has volume $4\pi a^3/3+\pi a^2 T|v|$. Using the density bound $(4\pi)^{-3/2}$ and $\mathbb E|v|=4/\sqrt\pi$, and choosing $y=(10T^2)^{1/3}$, gives

$$
e(t)\le 15\left(\frac{a^3}{6\sqrt\pi}+\frac{a^2 T}{2\pi}\right)
=0.00005009671595935\ldots <0.0000501 .
$$

The rounding can also be checked using rational numbers alone. Since $a=3y/2$, we have $a^3=0.00003375$ and $a^2<0.001045$. Even substituting $\pi>3.14159$ and $\sqrt\pi>1.77245$ keeps the right-hand side below $0.000050099$.

For all nontrivial partitions $3d\le27$, and the improvement at the end of §2 applies to the single finely structured particle. Thus for each fixed $0<t\le T$,

$$
\limsup R_{\rm coarse}\le0.0013527,\qquad
\liminf R_{\rm fine}\ge2.9998497 .
$$

The interpolation in §4 extends to this open interval as well. These bounds overestimate the possibility of a trajectory terminating. They provide no point estimates of the actual explosion probability or entanglement coefficient.

## 6. Reproducing the numbers and locating the supporting material

The supplied code passed all checks with Python 3.14.11, NumPy 2.5.5, and SciPy 1.18.1. The separate [independent check script](independent_checks.py) used complex-step differentiation of the fixed-step fourth-order Runge–Kutta flow, bypassing the variational equations. It computed the phase average as the sum of squared magnitudes of the Fourier coefficients of $GG^*G$. The [output of the independent run](independent-results.txt) was saved.

| Check | Rerun of supplied code | Independent calculation |
|---|---:|---:|
| Minimum singular value over 36 one-to-one blocks | $3.0855281\cdot10^{-6}$ | $3.085528057\cdot10^{-6}$ |
| 225 two-to-two blocks | $8.7835054\cdot10^{-8}$ | $8.783505408\cdot10^{-8}$ |
| 400 three-to-three blocks | $8.7797235\cdot10^{-8}$ | $8.779723543\cdot10^{-8}$ |
| Phase average for finite matrices | $0.54698549$ | $0.5469854933$ |

The 661 blocks refer to one initial configuration at time $0.125$. The short-time bound used $10^{-3}$. For the unmodified force the directional finite-difference error was approximately $1.23\cdot10^{-10}$ in the note and approximately $8.36\cdot10^{-11}$ in this environment. Both meet the test criterion. These numerical examples cannot establish almost-everywhere invertibility or the infinite-dimensional limit. We did not compute the quantum six-body time evolution directly.

The original Japanese PDF has 18 pages. Excluding headers and footers, the Japanese text on each page matched the corresponding one of the 18 sections of the Markdown file. Some formulas could not be extracted as text, so the checks of the proofs used the Markdown formulas as the reference. All PDF pages were also inspected at reduced scale.

### Minimal additions suggested for the manuscript

1. On line 95, relabel the smaller side of the partition as $A$ and specify that conditional terms with zero weight count as zero.
2. On line 121, specify that $1/12$ refers to the determinant of the $2\times2$ coefficient matrix. On line 181, explain that success uses an auxiliary variable on the probabilistic coupling.
3. On lines 283–305, specify that the lattice scaling factor is adjusted separately for each preparation and particle, and that the shared weights are label weights. On line 339, make the parentheses in the trace explicit.
4. When claiming exact equality for arbitrary $c$, include the interpolation in §4. Keep the time and partition fixed.
