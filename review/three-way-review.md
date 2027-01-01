# AI review of the synthesis on classifying entanglement growth coefficients

[日本語原稿](../ja/review/three-way-review.md) · [Guide to the arguments](README.md)

2 January 2027 · Claude, an AI model, reviewed the [synthesis](../ja/multiscale/three-way.md) on the closed-interval proposition and joint three-body large deviations, comparing it with excerpts from earlier drafts. This review predates the alternative proofs and the supplementary drafts on purity and nonresonance. **Read the [corrections and response](three-way-response.md) alongside this report.** Section 2 of the response corrects the sampling rate in A2, the proposed cost bound in §5 and the dependencies in §8 (lines 63, 161 and 244 of the original report). The first person below refers to Claude. Equation numbers are local to each manuscript and refer to the synthesis unless otherwise indicated. Expert peer review, formal verification and an assessment of priority remain outstanding.

**Conclusion. I found no gap that changes the conclusions of either A or B.** I could not construct a counterexample. Seven points need clarification, all without changing the claims. My assessment of the lower bound in asymmetric directions for B and of (20) assumes the exchange lemma and design construction in Addendum 2. The interval $[0,3]$ in A also assumes Theorem 1 of the addendum to Part VI.

## 1 Assessment of the claims

**A. The closed-interval proposition**

| Claim | Assessment | Basis |
|---|---|---|
| A1 | Holds as written | I rederived the rank, leakage $O(h)$, tail loss $O(hL)$ and the term $\sqrt{3h}$ in (3). |
| A2 | Holds with clarification | Equation (4) and uniform weak convergence along the path hold. State explicitly that the bound on the path increases to $2A$. |
| A3 | Holds with clarification | The set has at most one point exactly when $a\ge b$, and exactly one point when $a=b$. No example with a physical Hamiltonian is given. |
| Application to a Newtonian pair | Holds with clarification | I recalculated (5), $[0,s]$ and $3+6e$. Attainability assumes Theorem 1 of the addendum to Part VI. |

**B. The joint large deviation principle for three bodies**

| Claim | Assessment | Basis |
|---|---|---|
| B1 | Holds with clarification | Recalculation confirms (12)–(15). Bring the conditions added to the layout later in the draft into a single definition. |
| (16) | Holds as written | The error bound is independent of $Q$. Uniformity in (13) handles random $q$ and choices of $Y$ outside the family. |
| (17) and the closed-set upper bound | Hold as written | The argument uses the chain rule, convexity of $J(\sqrt u)$, the arithmetic–geometric mean inequality and linearity of $d$. There is no division by the event probability. |
| Open-set lower bound | Holds as written | This assessment assumes the design in Addendum 2. Under the tilted law, the coefficient and likelihood ratio converge jointly. |
| Full rate function | Holds with clarification | The upper bound is independent of the design. The lower bound in asymmetric directions depends on the exchange lemma. |
| Consequences | Hold with clarification | I rederived (18), (20), §11.2 and §4.2. The Fourier estimate for boxes in (19) remains unchecked. |

The three claims in B have different dependencies.

- **Convergence to the typical point** holds without using either the design or the exchange lemma.
- **The one-sided probability for one component** also follows without the exchange lemma. The lower bound can be taken along $(z,z,z)$ and requires only the identity table design $y=0$.
- **The vector large deviation principle** has an unconditional upper bound and a lower bound that assumes Addendum 2.

## 2 Rederiving A

### A1

- **Rank and leakage.** The eigenvalues of $M_h$ are $h(2n+3)$ with multiplicities $(n+1)(n+2)/2$. The number at or below $h^{-p_B-1}$ is $(1+o(1))h^{-3(p_B+2)}/48$. Markov’s inequality gives leakage $O_B(h)$.
- **Two types of projection.** The sum of the largest $D_h$ eigenvalues is at least as large as the value obtained with any rank-$D_h$ projection $\Pi$, namely $\operatorname{Tr}(\Pi\rho)$. Thus $r$ is bounded by the leakage of the oscillator projection. Cutting the tail in the spectrum of $\rho$ itself gives $r\sigma\le\rho$ and $\operatorname{Tr}(\sigma M_h)\le C_Bh^{-p_B}/r$. The sum of the largest eigenvalues is unique even in the presence of degeneracies.
- **Gibbs bound.** Taking $v=rh^{p_B}$ gives $S(\sigma)\le[C_B+3\ln(1/(2rh^{p_B+1}))]/\ln 2$. The loss is $rS(\sigma)=O_B(hL)$. Even for $r\ll h$, we have $r\log(1/r)\to0$. The loss is zero at $r=0$.
- **Continuity.** The ordered eigenvalues satisfy $\sum_j|\lambda_j-\lambda_j'|\le\|\rho-\rho'\|_1\le2\|\Psi-\Psi'\|$. The distribution obtained by retaining the largest $D_h$ eigenvalues and pooling the tail into one bin is norm-continuous in the input. For norm difference $\epsilon$ the entropy difference is at most $\epsilon\log_2(D_h+1)+1$, and $\log_2D_h=O(L)$. Even if the only available bound on the norm error is $o(1)$, the coefficient difference is $o(1)$.
- **(3).** Set $F=\mathbf 1_{B_R}W\psi$ and let $Z_k$ denote the six position and momentum components. Then $Z_k\phi=W^*(z_kF)+\int F(z)(Z_k-z_k)g_z\,d\lambda$. The sum of the squares of the norms of the first terms is at most $\int_{B_R}|z|^2d\nu$. The second term uses the synthesis operator with window $Z_kg_0$. Its norm is $\sqrt{h/2}$ and the bound across the six components is $\sqrt{3h}$. Compact support of $F$ removes any domain issue. All three inequalities remain valid even though $W^*\mathbf 1_{B_R}W$ is not a projection.
- **Order of limits.** First impose $\mu(\partial B_{R_j})=0$ when choosing $R_j\uparrow\infty$. Then take $h\le h_j$ and, on $(h_{j+1},h_j]$, use $R_j$. After renormalization the upper bound approaches $\int_{B_{R_j}}|z|^2d\mu/\mu(B_{R_j})^2$, which in the limit $j\to\infty$ gives $\int|z|^2d\mu<A$.
- **Distant mass.** At distance $\epsilon_h^{-1/2}$ a mass $\epsilon_h$ contributes 1 to the second moment. It eventually leaves the ball of fixed radius $R_j$ and is cut off, with a change in norm of at most $2\sqrt{\epsilon_h}$.

### A2

- **Sampling and nonemptiness.** Draw independent samples and slightly displace points at atoms, if any. We can make the errors in $d_{\rm BL}$ and the second moment at most $1/n$ using $n$ distinct points. A finite second moment suffices even for noncompact support. Since $\langle g_z,M_hg_z\rangle=|z|^2+3h$, the state $\chi_h$ satisfies the bound $A$, so the approximation set is nonempty.
- **(4).** Averaging over phases eliminates the cross terms and gives $n^{-1}\sum_\ell|\langle T^*\psi,g_\ell\rangle|^2\le\|G\|/n\le2/n$, where $G$ is the Gram matrix. The bound is uniform over all unit vectors $\psi$, so it applies even when the endpoints move with $h$.
- **A single auxiliary state.** For $\lfloor\sqrt n\rfloor$ tests including the constant 1 and for both endpoints, the expectations sum to $4/\sqrt n$. For each particle there is a choice of phases for which the sum is no greater than this value.
- **Uniform weak convergence.** Since $N_u^2=1+\sin 2u\,\mathrm{Re}\langle\psi^\pm,\chi\rangle+o(1)$, the denominator is at least $1-o(1)$. Each test integral has three terms with factors $\cos^2u$, $\sin^2u$ and $\sin2u$, and convergence is uniform in $u$. Uniform convergence in $d_{\rm BL}$ follows by contradiction. If the distance stayed at least $\epsilon$ along a sequence $(h_k,u_k)$, convergence for every test in the determining class would imply weak convergence, a contradiction.
- **Bound.** Since $\|M_h^{1/2}\psi_u\|\le(\cos u+\sin u)\sqrt A/N_u$, the bound along the path is $2A+o(1)$.
- **Diagonal selection.** For $\delta_j=1/j$, we can ensure that whenever $h<h_j$, both $l_h(1/j)<c+1/j$ and $u_h(1/j)>c-1/j$ hold, by choosing $h_j\downarrow0$ appropriately. The infimum and supremum need not be attained.
- **Intermediate values.** Let the endpoint values of the continuous approximation $f_h$ be $g^-,g^+$. If $g^-\le c\le g^+$, the intermediate value theorem gives a point where $f_h=c$. If $g^->c$ use the starting point, and if $g^+<c$ use the endpoint. The distance from $c$ is then $o(1)$. These three cases cover reversed endpoint order, $c=a,b$ and $a=b$.

### A3 and applications

- **Two kinds of uniqueness.** The set of ordinary limits is a singleton if and only if $a=b$. All families converge to the same value if and only if the outer endpoints $a_{\rm out}=\lim_\delta\liminf_hl_h$ and $b_{\rm out}=\lim_\delta\limsup_hu_h$ coincide. We always have $a_{\rm out}\le a$ and $b\le b_{\rm out}$.
- **Alternating model.** If the range is $[0,1]$ on even indices and $\{1/2\}$ on odd indices, then $a=b=1/2$, with outer endpoints $0$ and $1$. The limit is unique among families with limits, but some families fail to converge. If the ranges alternate between $[0,0.1]$ and $[0.9,1]$, then $a=0.9>b=0.1$ and the set of limits is empty.
- **Physical Hamiltonians.** These are abstract examples in which each $h$ can have its own $U_h$. The draft gives no example of a fixed Hamiltonian with different inner and outer endpoints. For a regular Newtonian pair we have $a=a_{\rm out}=0$ and $b=b_{\rm out}=3$.
- **(5).** The slope of each curve satisfies $3\le6$, with $f(0)=0$ and $\min_r\{r+(c-r)_+\}=c$. The proof directly constructs each value in $[0,3]$ and is independent of §§2–3.1.
- **$[0,s]$ and $[0,1]$.** The quantifiers agree by $f(\alpha_0)=\tfrac12(c-s)_+=0$ and by taking $\alpha=\alpha_0$ in the upper bound. With the curves fixed, a common layout realizes $[0,1]$. The restriction $s\le1$ comes from the term $h^{3a-1}$ in Duhamel’s formula.
- **Atoms and smoothing.** The upper bound uses only regularity of $\mu$, and the construction uses only nondegeneracy of the smoothed measure. Diagonal selection makes the two compatible.
- **(6).** Counting $(1-u)(3L+O(\log L))$ on success and $9uL+O(1)$ on failure gives $3+6u$. The success probability can be retained.

## 3 Rederiving B

### B1

- **(12).** Within a parent triple the $\ell^2$ norm is $u_\lambda$ and the $\ell^1$ norm is at most $D^{3/2}u_\lambda$, with $\sum_\lambda u_\lambda\le\sqrt{P_*}\prod_i|x_i|$. The remainder $O(h/n^3)$ inside the ball enters the norm of the sum once, while the decay outside the ball multiplies the $\ell^1$ norm. The bound remains linear even with concentration on a single parent or a single label.
- **Second moments.** For arbitrary coefficients the input has second moment $O(L^2)$. Since $\sqrt{K_s}\le C/h+O(L)$, the output still has second moment $O_t(h^{-2})$. The draft draws this distinction correctly.
- **(13).** Distinct input triples map to distinct triples of output symbols. The truncation and Gaussian approximation errors therefore add orthogonally, uniformly over all sequences with $\prod|x_i|=1$. Using $\lambda_j\le1/j$ and relative entropy with respect to the harmonic distribution gives $S_i=\sum_j\lambda_j\min(L,\log_2j)+o(L)$.
- **(15).** A displacement of output $i$ pulls back to the input displacement $(A_1z,A_2z,A_3z)$, where $A_b=-J_6F_{ib}^{\mathsf T}J_6$. Invertibility of all nine blocks reduces to the full-measure condition in §7.1 of Addendum 2.
- **Moments.** The bounds $\int|m|^2\le\|E\|^2\|E\|_{\rm HS}^2/D^2=4/D$, $\int\|H\|_{\rm HS}^2=D^2$ and $\sup\|H\|_{\rm HS}^2\le4D$ give $\mathbb E\int|R|^{2p}\le C_pD^{1-p}$. The loss from changing variables after Hölder’s inequality is $L^{1/p}L^{1-1/p}=L$.
- **Exponents.** We have $rLD^{-1+1/p}=Lh^{\delta-1/p-o(1)}$, and if $p>2/\delta$ then $3P_*(\cdot)^{1/4}\to0$. This bound contains no stage-dependent constants. The switching points need not be chosen anew for each $\delta$.
- **$r^{1/4}$.** Only $T_2$ requires purity. Since $b_{i,r}$ is 1-Lipschitz in norm, the error on returning to $T$ remains $e_h$.

### (16)

- **Filtration.** The filtration is given by $\mathcal F_{a,\ell}=\sigma(X_b\ (b<a),\ X_{a,1},\dots,X_{a,\ell-1})$.
- **Backward comparison.** Conditional on the past, the final coordinate has mean zero and takes values in $[-2,2]$. Convexity permits replacement by a two-point law on $\pm2$. The resulting function is convex in the previous coordinate, so the step can be repeated. This works even when later coordinates depend on earlier ones.
- **Constant.** Passing from signs to Gaussians gives $\sqrt{\pi/2}$. Separating real and imaginary parts contributes 2, passing to complex Gaussians contributes $\sqrt2$, and doubling the signs contributes 2. The total is $4\sqrt\pi$.
- **Three replacements.** We have $T_2(X)-T_2(m)=T_2(U_1,X_2,X_3)+T_2(m_1,U_2,X_3)+T_2(m_1,m_2,U_3)$, with the other inputs always satisfying $|x_b|\le1$. Since the supremum is inside the seminorm, the other inputs may depend on $U_a$.
- **Examples tested.**
  - For $X_2=\overline{X_1}$ we have $m_1=0$ and $q=0$, and the coefficients approach $\mathbf e$.
  - A single shared phase within each particle gives $|m_a|^2=(N-1)/N$ and $Y\approx X$.
  - If only one label is deterministic, $q=N^{-3}$ and the term vanishes.
- **Order of revelation.** The right-hand side may change with the order, but the formula holds for each order. This imposes a consistency condition on $C_h(Y)$.
- **Rare events.** Taking $\sup_Q$ gives an error at most $C\delta+\epsilon_h(\delta)$. This applies directly to the conditional law without any hidden division by the event probability.

### B3

- **Minimum $q$.** The vector $y=(x-(1-q)\mathbf e)/q$ is determined by $q$. The constraints $y_i\ge0$ require $q\ge1-x_i$, and the triangle inequalities require $q\ge1-(x_j+x_k-x_i)$. Since $d(x)\le\min_ix_i$, the minimum is $1-d(x)$.
- **Compactness.** The triangle inequalities hold exactly at finite $h$. Only the upper bound 1 is relaxed by $o(1)$. The sets $F\cap\mathcal P_\epsilon$ are nested and compact, and $\inf q_*$ converges to its value on $F\cap\mathcal P$. If the limiting intersection is empty, the sets are eventually empty.
- **(17).** Each conditional law costs at least $J(|m_{a,\ell}|)$. The argument uses convexity of $J(\sqrt u)$ within a particle, and convexity of $J$ and the arithmetic–geometric mean inequality across particles. Since $J\ge0$, a lower bound on $q$ holding only with high probability suffices.
- **$x=(1,3/4,1/2)$.** Here $d=1/4$, $q_*=3/4$ and $y=(1,2/3,1/3)$, with $d(y)=0$. The allocation of digit pairs gives $(12)$ a share of $2/3$ and $(13)$ a share of $1/3$. The rate is $J((3/4)^{1/6})=1.590981$.
- **Dependencies of the design.** It needs the exchange lemma to use the two automorphisms $(12)$ and $(13)$ simultaneously on the same field, the box truncation (21) for each table, and a digit allocation with rounding error $O(1/n)$.
- **Boundary.** We have $q_*=0$ only at $x=\mathbf e$. The rate is infinite on the faces where a triangle inequality is saturated. The probability of a neighborhood at finite $h$ can still be positive. The draft’s qualification is accurate.
- **One component.** The upper bound follows from $d\le x_3$. The lower bound follows from the open set $\{x_3<z\}$ and continuity. The limit is $-J((1-z)^{1/6})$.

## 4 Points to clarify, in decreasing order of importance

**1. The definition of the layout is spread over several sections.** Three-body synthesis, §§6.1, 7 and 10, and Addendum 2, §8.1.

- **Potential gap.** Section 5 says to fix the layout from Addendum 2, yet later sections add conditions. Section 6.1 delays the switches and requires $\log_2R_j=o(L)$. Section 7 requires $\max|\det A_b|^{-1}\le L$. The prime in §10 was already fixed as part of the layout in §6.2 of Addendum 2.
- **Recalculation.** Each stage has only finitely many additional conditions or full-measure conditions on the parent arrays. They are independent of the law, the target, $\delta$ and $\varepsilon$. A single layout can satisfy them all.
- **Effect.** The only issue is the ambiguity of “the same layout” in (11), (18) and (20).
- **Revision.** List all layout conditions together in §5. The conclusion is unchanged.

**2. The uniqueness statement omits $a>b$.** Three-body synthesis, §2.

- **Potential gap.** The statement “The value is unique if and only if $a=b$” omits the case $a>b$ in which no family realizes a limit.
- **Recalculation.** See the two models in A3 of §2 above.
- **Effect.** This leaves the interval proposition itself intact.
- **Revision.** Write “The set is a singleton if and only if $a=b$, and contains at most one point if and only if $a\ge b$.” Mention that no example involving a physical Hamiltonian has been given.

**3. The path bound increases from $A$ to $2A$.** Three-body synthesis, §3.1.

- **Potential gap.** The phrase “the second moments are also uniformly bounded” leaves the constant unspecified. Section 2.1 needs $D_h$ and the output assumption with $B'=2A+1$.
- **Revision.** Add a sentence each on the bound $2A$, uniformity by contradiction and the choice of $\chi$ for each particle. The conclusion is unchanged.

**4. Uniformity and order of limits in (13) and (16).** Three-body synthesis, §§6.2 and 8.

- **Potential gap.** The draft does not explicitly state that (13) is uniform over all complex sequences, that the error in (16) has the form $C\delta+\epsilon_h(\delta)$ or that the set used in §8.2 is $\mathcal P_\epsilon$.
- **Recalculation.** All three points follow as above. In addition, $q\ge q_0$ implies $|Y_{a,\ell}|\le q_0^{-1/2}$, so concentrated sequences can arise only for small $q$.
- **Revision.** Make all three points explicit.

**5. Assumptions for the claim covering all pure products.** Three-body synthesis, §5.1.

- **Potential gap.** The upper bound 1 uses uniform boundedness of the second moments of the input sequence, $f_{i,h}(1/3)\to0$ and $\mu(\Omega_t)=1$. The paragraph on the extension beyond Gaussian limits mentions only finiteness of the limiting second moment.
- **Effect.** The extension gives only the attainable region $\mathcal P$. Equation (11) concerns the layout designed for the standard Gaussian. State this distinction explicitly as well.

**6. The rank estimate after reversal.** Three-body synthesis, §10, (19).

- **Recalculation.** The additional term is $-2\ell((T_ay)^{\mathsf T}J_6\,T_aP^{-1}\sigma(y'))$. The block coupling particle 3 to particles 1 and 2 has rank at least $12m-6m'$, giving $24m-12m'$ in the two directions. I verified the argument to this point.
- **Unchecked step.** For the extended $\ell$, I did not verify the constant $36(m'-m)$ in the Fourier estimate for boxes.

**7. Relation between (6) and (8) of the addendum.** Three-body synthesis, §4.1.

- Citing (8) of the addendum directly gives $3+9e$. The sharper $3+6e$ follows by multiplying the success term by $(1-u)$, and the calculation is correct. A sentence pointing this out would make the comparison easier.

## 5 Calculations ruling out the strongest candidate counterexamples

**A. Could the class with a given weak limit split in two?** The states $\psi^\pm=(g_{z_1}\pm g_{z_2})/\sqrt2$ have the same weak limit. At $u=\pi/4$, direct interpolation gives $g_{z_1}$, so one atom disappears. A disconnected class might give a two-point set of limits. We can rule this out by taking points near $z_1,z_2$ and using $n$ of them to build $\chi$. The cross term is at most $2n^{-1/4}$ for each test. Along the path the Husimi measures take the form $\cos^2u\,\nu_\pm+\sin^2u\,\nu_\chi+O(n^{-1/4})$ and retain the weak limit.

**B. An asymmetric law cheaper than the sixth-root rate.** Draw the phases of particle 1 uniformly at zero cost. After observing the draw, design the phases of particles 2 and 3 to disentangle only the third particle. If this worked, the cost would be at most $2/3$. Equation (15) rules it out. Every displacement of output 3 induces a displacement $A_1z$ of input 1, with $A_1$ invertible. For $f_1$ with uniform phases, even after taking the supremum over the other two particles the expected purity is bounded by $C_pLD^{-1+1/p}$. The mass of the largest $h^{-1+\delta}$ terms vanishes. All three particles need a bias, with $q=\prod_a|m_a|^2$.

Cost comparisons also ruled out other candidates. These are costs per label for $q=1/2$.

| Law | Cost |
|---|---|
| Equal biases | 1.149943 |
| Different biases for each particle, minimum on the search grid | 1.150078 |
| Bias on 95% of the labels only | 1.212356 |
| Bias on 80% of the labels only | 2.271228 |

The chain rule gives the same lower bound for mixtures of sequential adaptation and design.

## 6 Consequences and dependencies

- **§4.2.** I checked the tree selection, the Markov bound and the calculation $r\cdot$ purity $=h^{\eta/2}$. They hold.
- **(18).** The upper bound uses an equally weighted direct sum over parent triples. The lower bound uses (16) with $q=p_h$. Only the zero design is needed, independently of the exchange lemma.
- **(20).** The upper bound uses a constant answer and the one-component estimate. The lower bound uses preservation of measure by $R$ and tilting. I verified $R^2=1$ and invariance of the correlations at all lags.
- **§11.2.** I recalculated the translated mass $e^{-\|z\|^2}/2$ and the estimate $25N_hm_h/\ln2=o(N_h)$.

Potential gaps would have the following consequences.

- **If (14) fails,** the arguments for the typical point, (16), the closed-set upper bound, the lower bound in (18), (20) and §11.2 all break down.
- **If the exchange lemma fails,** the arguments lost are those for the lower bound in asymmetric directions, the off-diagonal vertices of $\mathcal P$, §10 and the lower bound in (20). The upper bound, the diagonal directions and the one-component probabilities remain.
- **If §3.1 fails,** the interval structure and $[0,b]$ in (6) lose their justification. The direct constructions of $[0,3]$, $[0,s]$ and $[0,1]$ remain.

## 7 Earlier results and finite checks

**Earlier results I checked independently**

- Tail bounds and continuity in Part II, Lemma 5.
- The calculations in (5), (6) and (8) of the addendum to Part VI, and the combinatorics of phase averaging in (11).
- The weights in Part VI, §6.
- Addendum 2, (17), the rank in §6.3, the allocation in §8.2 and the similarity law and connectedness in §2.1.
- Specialization in Addendum 2, (15). Substitution by a character is a ring homomorphism on the group ring, so it commutes with polynomial evaluation.
- The line of argument in Part VII, §§3–5.

**Earlier results assumed in this review**

- The relative periodic orbit and nonresonance in §§3–4 of Addendum 2. I checked only the arithmetic giving $21/215$.
- The uniform propagation estimate (7) in the addendum to Part VI and the tree count (10) in §§4–5.
- The results of Saari and of Combescure and Robert, and the constant in the Fourier estimate for boxes.

**Items I did not check**

- The estimate for boxes after extension in (19).
- Eigenvalue multiplicities in §3 of Addendum 2.
- The PDF and figures.

I confirmed that earlier audit notes existed, but read only their opening passages. My assessment does not rely on them.

**Finite computations, separate from the analytic arguments**

- I ran the author’s `multiscale/three_way_checks.py` and every output line matched the reference.
- A separate implementation reproduced $J(2^{-1/6})=1.149942815$. Second differences of $J(\sqrt u)$ were positive on $[0,0.98]$.
- I found the minimum $q$ by scanning the inequalities. At 1,531 points in $\mathcal P$, the difference from $1-d(x)$ was at most $10^{-12}$.
- I tested the $4\sqrt\pi$ comparison on an adaptive martingale and obtained a ratio of $0.83$ against the bound $7.09$.
- I tested the structure of (16) in a three-party model over a finite field of prime order $p$. These checks concern a finite model only.
  - With uniform phases the mean coefficients ranged from $0.995$ at $p=31$ to $0.999$ at $p=101$.
  - Setting $X_2$ equal to $\overline{X_1}$ also gave values between $0.996$ and $0.999$.
  - Under the tilt, $C_1,C_2$ had mean values at $p=31$ of $0.997$. For $p\ge61$, the values were at least $0.998$ in all runs recording realized values, with 12 runs per case.
  - For $C_3$ and the realized $q$, the largest discrepancy from $(1-q)+h_2(q)/\log_2p$ was $0.034$ at the tested primes $p=61,101,151$, including cases with unequal biases. The finite-size term $h_2(q)/\log_2p$ still contributes $0.10$–$0.15$.
- In the same model, after drawing $X_1$ uniformly I minimized $S_3$ over all phases of particles 2 and 3.

| $p$ | Smallest $S_3/\log p$ found |
|---|---|
| 31 | 0.78–0.83 |
| 61 | 0.876–0.883 |
| 101 | 0.878–0.892 |

When $X_1$ is the design, the same optimization reaches $0.0000$. For $p=101$ I used 150 iterations and two starting points. Further optimization might lower the values.

The inverse of the matrix in the author’s $\mathbb F_7$ model has one zero entry, making it unsuitable for testing estimates of the form (14). In my own checks I used a matrix whose entries are all nonzero.

The separate implementation is [three_way_independent.py](three_way_independent.py), with its [reference output](three-way-independent-results.txt). Run the following command from the repository root. It takes a few minutes.

~~~text
python -B review/three_way_independent.py
~~~

## 8 Priorities for expert verification

- **A.** Check the attainability argument in §§5–6 of the addendum to Part VI. For all sufficiently small $h$ it derives $c=U_1$ from (10) and (11). In my assessment the numerical intervals $[0,3]$ and $[0,1]$ in (1) depend on this step alone. I read through it but did not rederive it. I was able to rederive the entire abstract interval proposition.
- **B.** Check (14) and (15) in §7 of the three-body synthesis. Assuming simultaneous invertibility of all nine blocks for all parent triples and the determinant lower bound, the purity estimate takes the supremum over the other two particles inside the expectation. It supports the typical point, (16) and the closed-set upper bound. For the lower bound, I would prioritize nonresonance of the relative periodic orbit in §§3–4 of Addendum 2.
