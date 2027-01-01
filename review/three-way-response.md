# Response to the review of the closed-interval proposition and three-body large deviations

[日本語原稿](../ja/review/three-way-response.md) · [Guide to the arguments](README.md)

2 January 2027. This research note responds to [Claude’s AI review](three-way-review.md). Equation numbers refer to the [synthesis](../ja/multiscale/three-way.md), and line numbers refer to the original report. For the finite-model values, see the archived review, which corrects rounding at $p=31$ and elsewhere, and the [verification output](three-way-independent-results.txt). The alternative proofs below were proposed after that review and were outside its scope.

**Assessment.** We found no reason to weaken the closed-interval proposition or (16). Three-body typicality and the upper bound for closed sets depend on separation, invertibility and uniform approximation estimates for the chosen layout. The current proof of the lower bound for open sets in all asymmetric directions still requires the simultaneous exchange lemma. The probabilities for a single component and (20) follow from the diagonal direction alone.

## 1. Seven points from the review and proposed revisions

| Point | Assessment and details |
|---|---|
| 1. One common layout | Accepted. At each stage, choose the parents and bases, the linear functional and its extension. Account for all required denominators and minors before choosing the prime and the box. Finally, choose the threshold for switching stages using the approximation accuracy, the number of product terms needed to approximate the Gaussian and the upper bound on reciprocal absolute determinants across all parent triples. Make the choice independent of the phase law, target and deviation threshold. |
| 2. Uniqueness | Clarify the terminology. The set of ordinary limits contains exactly one point if and only if $a=b$, at most one point if and only if $a\ge b$, and no points if and only if $a>b$. Convergence of all admissible families to a common value is equivalent to equality of the two outer endpoints. |
| 3. Interpolation path | Accepted. The squared normalization denominator is uniformly $1+o(1)$. The moment bound is $(\cos u+\sin u)^2 A/(1+o(1))\le 2A+o(1)$. Apply §2.1 with the fixed upper bound $B=2A+1$. |
| 4. Equations (13) and (16) | Accepted. Equation (13) is uniform after normalizing all input vectors. State (16) with the error bound below. In passing to closed sets, use the region defined by the triangle inequalities with only the upper bound on each component relaxed to $1+\eta$. |
| 5. All pure products | Accepted. The argument for the upper endpoint 1 assumes a uniform second-moment bound on the input sequences, regularity and $f_{i,h}(1/3)\to0$ for each particle. Finiteness of the second moments of the limiting measures alone does not give a uniform bound on the inputs. Specify the probability law for the chosen layout. |
| 6. The box after reversal | Section 3 recomputes the previously unchecked coefficient $36(m'-m)$. The same estimate applies to the alternative proof in §4. |
| 7. Mass on nonregular trajectories | Accepted. Multiply the logarithm of the number of candidates on success by the success probability before summing. This gives $3(1-u)+9u=3+6u$, improving on the bound $3+9u$ obtained by applying (8) of the addendum directly. |

**The error in (16).** Set $r=\lfloor h^{-1+\delta}\rfloor$. Denote the maximum error in (13) over all triples of normalized input vectors and all outputs by $\omega_h$, and the error in (12) by $e_h$. For $l\le r$ the three seminorms together with $2e_h$ bound the difference between the square roots of the masses in the leading eigenvalues. Both square roots are at most $1+o(1)$, so passing to the difference of squares introduces only a uniform constant. The remaining interval of integration has length $\delta$. Consequently,

$$
 \sup_Q\mathbb E_Q\|C_h(X)-(1-q)\mathbf e-qC_h(Y)\|_\infty
 \le 2\omega_h+C\left(\delta+e_h+\sum_{a=1}^3\mathbb E_g B_{a,r}(g)\right).
$$

With $\delta$ fixed, first take $h\downarrow0$ and then $\delta\downarrow0$. If $q=0$, then $T(m)=0$. If $q>0$, the identity $T(m)=\sqrt q\,T(Y)$ is exact, so there is no need to divide the error by $q$. The same bound applies under conditioning on rare events. The function $d$ used here is generally piecewise linear. The identity we need is $d((1-q)\mathbf e+qy)=1-q+qd(y)$.

## 2. Corrections to the review report

**Rate for empirical measures.** The assertion on line 63 that $n$ distinct points suffice to bring the bounded Lipschitz distance down to $1/n$ or less fails in general. Consider the uniform probability measure $\mu$ on the six-dimensional unit cube and any set of $n$ points denoted by $S$. Write $v_6$ for the volume of the unit ball and set $r=(2nv_6)^{-1/6}$. At least half the mass lies outside the union of the balls of radius $r$ centered at those points. For $f(z)=\frac12\min(r,\operatorname{dist}(z,S))$, the sum of the supremum norm and the Lipschitz constant is at most one. For every probability measure on $S$, denoted by $\nu$, we have

$$
 d_{\rm BL}(\mu,\nu)\ge \int f\,d(\mu-\nu)\ge r/4.
$$

The manuscript requires no rate. At each stage $j$ choose a sufficiently large $n_j\ge j$ to bring the errors in a metric for weak convergence and in the second moments within $1/j$, then choose $h_j$. Equation (4) directly controls the finitely many selected test functions. The weak distance is $o(1)$ uniformly along the path, since any sequence $(h_k,u_k)$ violating this would contradict convergence on a countable convergence-determining class.

**Cost.** The claim on line 161 that the cost is at most $2/3$ does not follow from the fraction of labels controlled. If we apply an independent exponential tilt to each label of two particles to obtain a mean of modulus $a$, the cost per label averaged over all labels is $2J(a)/3$, which diverges as $a\uparrow1$. A law specifying continuous phases deterministically can even be singular with respect to the uniform law. The proposed counterexample to (16) is still ruled out, since independent uniform phases for the first particle give $q=0$.

**Dependencies of the attainable range.** Line 244 needs to distinguish two constructions. The current proof of $[0,3]$ with variable information curves uses [Theorem 1 in the addendum to Part VI](../ja/multiscale/many-symmetric.md). Attainment of $[0,1]$ with the entire curves fixed, varying only phases on a single layout, uses (23)–(24) of [Part VI, §§5–6](../ja/multiscale/many.md). In the two-body case we allocate digits of ranks 0 and 6.

## 3. Recomputing the Fourier estimate for the box

In the notation of [Part VI, Addendum 2, §6.3](../ja/multiscale/gaussian-swap.md), the full output space for two digits has dimension $36m'$. Write the quadratic phase on the full space as a matrix across one cut and remove the local phases. If the cross block has rank $r_i$, the nonzero Schmidt probabilities are equally distributed over $p^{r_i}$ values. Indeed, two rows have nonzero inner product only when the difference of their indices lies in the left kernel of the cross matrix.

An invertible linear change of variables turns the mask selecting the box into a product of indicators of $36m$ intervals and $36(m'-m)$ singletons. The sum of absolute values of the normalized Fourier coefficients is $O(\log p)$ for an interval and one for a singleton. The change of variables permutes frequencies and hence preserves this sum. In the original coordinates, each character acts as a product of local unitaries. The change of variables itself need not preserve the cut.

Including the renormalization after masking, the factor by which either the operator norm or the nuclear norm can increase is bounded by
$$
 B=\left(p^{36m'}/M^{36m}\right)^{1/2}(C\log p)^{36m}.
$$
Consequently,
$$
 \begin{aligned}
 |S_i-r_i\log_2p|&\le 2\log_2 B\\
 &=36(m'-m)\log_2 M+36m'\log_2(p/M)+72m\log_2(C\log p).
 \end{aligned}
$$
At a fixed stage, taking $p\asymp_* M$ makes the last two terms $O_*(1+\log\log M)$. Extending $\ell$ may change the phase, but leaves the mask unchanged. Fix the required denominators and the minors that certify the ranks before selecting the prime.

## 4. An alternative proof of (20) using only the identity permutation

Line 184 correctly identifies the dependencies of the original proof. Here we use only $P=\mathrm{id}$ and $\sigma=\mathrm{id}$. The zero-coefficient design uses **the bilinear phase** in (19) of Addendum 2. This phase is nonconstant. Set $J=\operatorname{diag}(J_6,J_6,J_6)$, $y=Fx$ and $y'=Fx'$. Symplecticity alone gives

$$
 \ell(x^{\mathsf T}Jx')=\sum_{i=1}^3\ell(y_i^{\mathsf T}J_6y'_i).
$$

The original cross rank vanishes across all three cuts. By §3 and the choice of stage thresholds, the coefficient vector is $\mathbf 0$. For a single particle $a$ apply $Rf(k)=\overline{f(-k)}$ to all child indices. The phase is even under simultaneous sign reversal of both digits, so the exponent acquires the term $-2\ell((T_a y)^{\mathsf T}J_6 T_a y')$. Choose parents for which every block of $T=F^{-1}$ is invertible.

For any $i\ne k$, the maps $T_{ai},T_{ak}$ are injective from $V_j^6$ to $V_{j+1}^6$. Nondegeneracy of the bilinear form on the latter space implies that its rank between the two images is at least $6m-(6m'-6m)=12m-6m'$. Reversing the order of the digits gives a separate block, so the total cross rank is at least $24m-12m'$ and at most $12m'$. Dividing the estimate of §3 by $12m\log_2 M$ and taking $m'/m\to1$ gives $\mathbf e=(1,1,1)$ after reversal. In a deterministic product over digit pairs, we can vary the proportion of reversed pairs to obtain the entire diagonal $(z,z,z)$ with the same autocorrelation record.

Apply independent symmetric tilts of mean modulus $a_0$ around the zero-coefficient design. Now reverse all child indices of one particle at once. Reversal preserves the law of the noise. By (16) the two output vectors approach $(1-a_0^6)\mathbf e$ and $\mathbf e$, so their distance in the maximum norm approaches $a_0^6$. If $2\varepsilon<a_0^6<1$, then with high probability a single answer based on the common autocorrelation record cannot be accurate for both. The measure-preserving transformation and likelihood-ratio argument in §11.1 of the manuscript give the lower bound in (20) as $a_0^6\downarrow2\varepsilon$. For the matching upper bound, use a constant answer and the large-deviation upper bound for closed sets.

This alternative proof requires the finite-digit construction, (12)–(16) and the estimate for the box. The asymmetric family $(1,1,z)$ and the joint large-deviation lower bound in all directions still rely on the exchange lemma.

**Finite-model check.** Modulo 7, take $A=I-(2/3)\mathbf1\mathbf1^{\mathsf T}$. The diagonal entries are 5, the off-diagonal entries are 4 and $A^{\mathsf T}A=I$. Use $x=Ay$, amplitude $7^{-3/2}$ and phase $\exp(2\pi i(\pm x_1^2+x_2^2+x_3^2)/7)$. We computed the eigenvalues of each reduced state directly. After dividing the entropies by $\log_2 7$, the coefficients agreed with $(0,0,0)$ for the plus sign and $(1,1,1)$ for the minus sign to within a maximum error of $3\times10^{-16}$. The maximum difference in the autocorrelations, both periodic and with zero extension, was below $5\times10^{-16}$. Modulo 7 the inverse of the matrix $T$ in the original check has rows $(5,0,2),(5,2,0),(5,5,5)$, so the correct count of zero entries on line 233 is two. The conclusion that this example is unsuitable for a test requiring every entry to be nonzero is unchanged. These are finite-model calculations.

## 5. A proposed proof of the two-body range $[0,3]$ independent of the tree calculation

We establish attainment on the left of (1) in the synthesis and attainment of $[0,s]$ when just one scale is prescribed, without using (10)–(11) of the [addendum to Part VI](../ja/multiscale/many-symmetric.md), which the review flagged for further checking in §8, item A. The idea is to place a fine lattice on the first particle alone and make its index readable from either output. We use the propagation estimate (7) and the entropy estimate of §3.1 of that addendum. The upper bound for all admissible families continues to use regularity and (8) of the same addendum.

**Choosing parents.** Approximate each particle’s limiting measure, including its second moments, by finitely many equally weighted parents and fix a stage. Denote the parent counts by $n_1,n_2$. Arbitrarily small perturbations of the parents suffice to make all parent pairs regular, make the derivative of each one-particle output with respect to each one-particle input invertible and separate the output centers of distinct parent pairs on each side. The first two conditions follow from regularity of the two-body flow for Lebesgue almost every initial point and [Part VI, §3](../ja/multiscale/many.md). For the last, moving a parent that occurs in just one pair changes that output by a locally invertible map. It therefore suffices to avoid finitely many coincidence sets.

**Lattice.** Fix $0\le c\le3$. In a six-dimensional cube around each parent of the first particle, place a lattice containing the center. Take the side length to be $h^{1/2-c/6}/L$ and the spacing $\sqrt h\,L^3$. Even for $c=3$ the side length tends to zero. The number of lattice points per parent is $D_h=h^{-c+o(1)}$, with a single point when $c=0$. Give the second particle just one point per parent. For each particle normalize the equal-amplitude sum of the corresponding coherent states, then take their product. The lattice spacing makes the Gaussian overlaps of distinct inputs smaller than every power of the semiclassical parameter. Since the number of points grows at most polynomially, the weak limit and limiting second moments for each particle are those of the parent distribution at this stage.

**Output separation.** Within a parent pair, the map from the first particle’s input to each output has an inverse Lipschitz bound on a sufficiently small neighborhood. At a fixed stage, distinct parent pairs have a positive output separation. Hence for the $K_h=n_1n_2D_h$ branches, the balls of radius $\sqrt h\,L^2$ around the centers are disjoint on each output side. Evolve each branch under the true dynamics, apply the local isometry $W_1\otimes W_2$ and truncate to the product of the corresponding two balls. On a regular compact set containing all the centers at the fixed stage, the norm error for each branch in (7) of the addendum is $O_*(h^{7/2})$. The error in the sum is therefore $O_*(\sqrt{K_h}h^{7/2})=O_*(h^2)$. Starred constants may depend on the stage of the parent approximation.

**Lower bound.** The truncated state is a direct sum orthogonal on both sides. After normalization each reduced eigenvalue is at most the maximum branch weight $(1+o(1))/K_h$. Since the norm difference from the true state is $o(1)$, the mass in the largest $r$ eigenvalues of the true reduced state is at most $r(1+o(1))/K_h+o(1)$. For $0<\eta<c$ take $r=\lfloor h^{-c+\eta}\rfloor$. This bound then tends to zero. Each remaining eigenvalue is at most $1/r$, so $\liminf S_1/L\ge c-\eta$. Nonnegativity suffices when $c=0$.

**Upper bound.** Among cells of width $\sqrt h$ at the first particle’s output, $O(K_h L^{12})$ intersect the union of the balls above. The mass $u$ outside these cells tends to zero. The upper bound from Husimi measurement in §3.1 of the addendum and (6) there give
$$
 S_1\le\log_2 K_h+O(\log L)+9uL+O_*(1).
$$
Thus at each fixed stage $S_1/L\to c$.

**One scale and the choice of stage thresholds.** For $c\le s\le3$, consider input cells of width $h^{1/2-s/6}$. Each parent’s lattice lies in a box whose side length is at most the cell width. Even after enlarging the box by one cell width on either side, only a bounded number of cells per parent is needed. Summing the Gaussian tails of the individual packets and the integrals of the absolute values of input cross terms shows that the mass outside tends to zero for $s>0$. The input version of (6) in the addendum gives $f_{i,h}(1/2-s/6)\to0$ for both particles. If $s=0$ then $c=0$, and a ball of radius $\sqrt h\,L^2$ around each parent’s single point costs only $O(\log L)$. At each stage $j$, require the errors in the coefficient, the weak distance, the second moments and the prescribed scale to be at most $1/j$ by choosing a sufficiently small threshold $h_j$. Choose $h_{j+1}<h_j/2$. On $(h_{j+1},h_j]$ use stage $j$. This yields the ordinary limit.

In this construction the lattice depends on the target $c$. The common-layout result with both particles’ curves fixed to $f_*$, attainment for the particular curves in (5) of the synthesis and simultaneous attainment for general many-body systems require separate arguments.
