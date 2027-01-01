# Joint Clifford measurements, output rankings and parity oscillations

[日本語](HP-Next.md) · [All five notes and checks](../README.md) · [Offline HTML in Japanese](HP-Next.html)

Appendices in Japanese　[A](fixed/README.md) · [B](analytic/fixed.md) · [C](analytic/replacement.md) · [D](analytic/integers.md) · [E](binomial.md) · [F](adaptive/upper.md) · [G](adaptive/lower9.md) · [H](adaptive_rate.md)

**Cross-disciplinary notes 06 · The original angle with joint measurements on all copies · 2 January 2027**

**Outputs 2 and 3 also win with eleven copies in the fixed setting.** We give an explicit integer threshold sufficient for that ranking and replace the floating-point assumptions of the preceding paper with integer checks. With nine copies in the adaptive setting, the intervals for the optimal risks overlap. We cannot yet exclude intermediate ties or reversals. For each measurement class, the proposed ranking across all copy counts still lacks both a proof and a counterexample.

## 1 Scope of the results

| Setting | Known finite-copy rankings | New asymptotic results | Unresolved counts |
|:---|:---|:---|:---|
| Fixed | Output 1 for one copy, outputs 2 and 3 for 2–11 copies | Outputs 2 and 3 win for $q\ge 2^{100\,000\,000}$ | From 12 up to but excluding the sufficient threshold |
| Adaptive | Output 1 for 1–8 copies | The differences among the three risks are $O(q^{-0.78})$ | The sign of the difference for 9 or more copies |
| Unrestricted | A three-way tie for every count | The common risk is known through its third term | The ranking is settled |

The large threshold in the fixed setting is a sufficient condition guaranteed by the proof. It gives no estimate of the first win or of a possible reversal. It covers both even and odd counts.

### What the receiver obtains and how we measure error

We use the experiment of [HP-All](../HP-All/HP-All.en.md) with $\cos(2\tau)=4/5,\ 0<\tau<\pi/8$. Each run starts with the same pure input $\sqrt{1-p}|0\rangle+e^{i\phi}\sqrt p|1\rangle$ and fresh Bell pairs. The receiver gets output $j$ and the early radiation. Both $p$ and the unknown phase $\phi$ are common to all copies. We compare the worst-case expected absolute errors

$$
R_{j,\mathcal C}^{(q)}=\inf_{A\in\mathcal C}\sup_{p,\phi}
\mathbb E_{j,A}|\widehat p-p|.
$$

The smaller error wins. Write the input Bloch coordinates as $(x,y,z)$ with $z=1-2p$. After the flag decomposition, each run gives an independent rotation label (a flag) and a logical qubit rotated about the $Y$ axis. For output 1 the angles $0,+4\tau,-4\tau$ have probabilities $1/2,1/4,1/4$. For outputs 2 and 3 the two angles $\pm2\tau$ are equally likely. Symmetry gives the same risk for outputs 2 and 3 at every copy count.

In the fixed setting, we choose one Clifford circuit for all copies and measure at the end. In the adaptive setting we can read the flags first, choose operations based on measurement outcomes and use stabilizer ancillas. Both settings allow prior randomization, classical postprocessing and gates between any copies. Inputs used for preparation count toward the total, and failures count toward the loss.

## 2 Eleven copies with a fixed circuit and an explicit sufficient condition

### Finite-copy proof

$$
 R_{1,\mathrm{fix}}^{(11)}>0.116800,\qquad
 R_{2,\mathrm{fix}}^{(11)}=R_{3,\mathrm{fix}}^{(11)}
 \le\frac{5568868152311639189839103346049}{47683715820312500000000000000000}
 <0.116788.
$$

The gap therefore exceeds $0.000012$. For output 1 we considered 3,500,218 candidate fixed bases spanning all copies. We narrowed the list by applying a common lower bound, separating individually measurable qubits, restoring local $X,Z$ orientations and adjusting the prior weights, in that order. We checked the final 1,097 cases directly by Walsh transform. For output 2 we measured $Z$ on each copy, discarded the flags and verified the estimates for the resulting binomial experiment using rational arithmetic. See [Appendix A](fixed/README.md).

### Reexamining the asymptotic proof

The difficult steps were the Gaussian replacement needed to compare input directions simultaneously and the numerical verification of the matrix inequalities. We fixed the partition threshold and tracked the replacement error. For the matrices we used numerical solutions as candidates and tested conditions such as positive definiteness using integer residuals. This also eliminated the need to assume a particular accuracy for the largest eigenvalues. Of the candidate pairs, 122,394,775 passed a preliminary check and 305,153 passed a direct check.

For every integer satisfying $\log_2 q\ge10^8$, the proposed computer-assisted proof gives

$$
\begin{aligned}
\sqrt q\,R_{1,\mathrm{fix}}^{(q)}
&>\frac12\left[0.997535-387\left(\frac{50000}{\log_2 q}\right)^2\right]>0.498719,\\
\sqrt q\,R_{2,\mathrm{fix}}^{(q)}
&<0.498679.
\end{aligned}
$$

Thus parity oscillations cannot reverse the ranking in this range. The $1/(\log q)^2$ dependence bounds an error in the proof. The second term of the actual fixed-circuit optimum remains unknown. See [Appendix B](analytic/fixed.md) for the derivation, [Appendix C](analytic/replacement.md) for the replacement error and [Appendix D](analytic/integers.md) for the integer checks.

## 3 Which term changes sign with parity, and which survives in the worst-case risk?

Let the signs $B_i=\pm1$ be independent with common mean $z$, and write $\bar B$ for the sample mean. At the center $z=0$ the expected absolute error is

$$
 \mathbb E_0|\bar B|=
 \sqrt{\frac{2}{\pi q}}\left(1-\frac{(-1)^q}{4q}+O(q^{-2})\right).
$$

The correction is negative for even counts and positive for odd counts. For an even count, shifting the true mean to $z=1/q$ puts it halfway between two adjacent possible observations. After division by the local standard deviation, the corrections for both parities are positive and the coefficient tends to $+1/4$.

### The optimum in the binomial experiment

Arbitrary quantum operations can undo the flagged rotations. Averaging the common phase uniformly turns the input into a mixture of Dicke states indexed by a binomial count. The unrestricted minimax risk $r_q$ thus equals the minimax risk for estimating a binomial proportion under absolute loss. In [Appendix E](binomial.md) we derive

$$
\boxed{
r_q=\frac1{\sqrt{2\pi q}}
 \left(1-\frac1{\sqrt q}+\frac7{6q}+o(q^{-1})\right).
}
$$

The even and odd subsequences have identical coefficients through the third term. For the upper bound, we tune the shrinkage of the estimates toward the center and allow for the worst lattice correction. For the lower bound, we discretize a beta prior on a grid shifted by half a step so that for every observed count the continuous posterior mean lies halfway between adjacent prior points.

For outputs 2 and 3, measuring $Z$ separately and discarding the flags also gives an expansion of this form after optimizing the estimates, with the entire right-hand side divided by $4/5$. This gives an upper bound in the fixed setting. **Whether the optimal joint Clifford measurement on all copies gives the same second and third terms remains open.** Thus cancellation of parity effects in the binomial experiment cannot settle the full ranking.

## 4 Nine copies with adaptive measurements and the precision needed to settle the ranking

### Upper and lower bounds for nine copies

For output 1 with nine copies, we give priority to pairing weakly rotated branches with opposite flag signs. After measuring $ZZ$, read $Z$ for even parity and $XX$ for odd parity. The remaining weak branches all have the same sign, so we retain their common unknown phase in the calculation. We verified an upper bound for every $p,\phi$ using bivariate Bernstein coefficients. For outputs 2 and 3 we evaluated the lower bound separately for each breakdown of flag signs.

| Output for nine copies | Lower bound | Upper bound |
|:---|---:|---:|
| Output 1 | $>0.102640561$ | $<0.103643768$ |
| Outputs 2 and 3 | $>0.102824209$ | $<0.117704$ |

Thus even if outputs 2 and 3 take the lead at nine copies, their advantage must be **less than 0.000819559**. Let $k$ be the smaller of the positive and negative flag counts for output 2. For $k=0,1,2$ we use a dual lower bound over all stabilizer projectors. For $k=3,4$ we use a lower bound from the binomial experiment with the same prior.

**A necessary condition for a reversal.** Conditional on $k\le2$, the mean error under the prior of [Appendix G](adaptive/lower9.md) is bounded below by $(2L_0+18L_1+72L_2)/92>0.103662602$. The combined probability of $k=3,4$ is $420/512$. Hence a measurement that matches or beats output 1 must bring the conditional mean error for these latter cases below $0.103639643$ under the same prior. With $U$ denoting the rational upper bound from [Appendix F](adaptive/upper.md), this threshold is $(512U-2L_0-18L_1-72L_2)/420$ rounded upward. The final loss includes every flag outcome.

Even a small upper bound for output 1 leaves open the possibility that the unknown optimal measurement for output 2 performs better. See [Appendix F](adaptive/upper.md) for the upper bounds and [Appendix G](adaptive/lower9.md) for the lower bounds.

### An upper bound on the gap for adaptive measurements on all copies

We revisited the previous paper's compression measurement, auxiliary state preparation and bias correction near the poles. We added a measurement that removes shifts in the group means and a method for limiting the number of nonstabilizer states required for state preparation after compression. For every fixed $0<a<2/7$, [Appendix H](adaptive_rate.md) derives

$$
0<R_{j,\mathrm{ad}}^{(q)}-r_q=O_a(q^{-1/2-a})
$$

and, for example, $a=0.28$ gives $|R_{2,\mathrm{ad}}^{(q)}-R_{1,\mathrm{ad}}^{(q)}|=O(q^{-0.78})$. This improves the error guarantee from the previous range $a<2/11$. To determine the sign we still need closer lower and upper bounds on the excess risk of both outputs.

## 5 Scope of verification and reproduction

The proposed computer-assisted proof distinguishes integer and rational checks at finite copy counts from the analytic error bounds for large counts. The fixed-circuit result for eleven copies is independent of limiting arguments. External peer review and formal verification are pending.

The ZIP includes the appendices, verification code, numerical tables, run logs and the [previous paper](../HP-All/HP-All.en.md). See the instructions in [fixed](fixed/README.md) for eleven copies, [analytic](analytic/integers.md) for the four-direction checks and [adaptive](adaptive/lower9.md) for nine copies, including the [adaptive upper bounds](adaptive/upper.md). Use Python with assertions enabled. The script [binomial_check.py](binomial_check.py) uses Python, NumPy and SciPy to check the central identity and examine the numerical behavior of the half-step prior. The proof of the limiting coefficients is analytic and appears in [Appendix E](binomial.md).

The script [sanity.py](sanity.py) compares the pair measurement probabilities with an independent direct calculation, checks the logic for reversible readout on every truth table with four input bits and checks the first-moment correction in scalar examples. These are small-scale checks. The general rate argument is in [Appendix H](adaptive_rate.md).

The target is $p$ in this finite circuit. Assume the logarithmic entanglement growth coefficient $C_h$ for the Newtonian two-body phase code satisfies the uniform error bound $\sup_\psi|C_h-p|\le\epsilon_h$. Each optimal error then changes by at most $\epsilon_h$. The condition $2\epsilon_h<0.000012$ suffices to transfer the eleven-copy fixed-circuit result, and $\sqrt q\,\epsilon_h\to0$ suffices to transfer the large-copy fixed ranking in a joint limit. We draw no conclusions for general quantum gravitational systems.
