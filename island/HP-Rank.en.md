# Does the ranking of the outputs persist at the original angle?

**Cross-disciplinary notes 04 · Joint Clifford measurements and prediction error · 2 January 2027**

At $\cos(2\tau)=4/5$, **outputs 2 and 3 are preferable for 2–8 copies** under a fixed Clifford circuit that can act on all copies at once. **Output 1 is preferable for 1–7 copies** under adaptive Clifford operations. We have extended both comparisons by three copy counts. Whether the rankings persist for all larger counts remains open. We have neither a proof nor a counterexample for the general claim starting at 9 copies in the fixed case or 8 in the adaptive case.

<!--RANK-->

## 1 Comparing the same experiment

We use the six-qubit circuit from [HP-Joint](previous/HP-Joint.md). Each run starts with the same unknown pure state $\sqrt{1-p}|0\rangle+e^{i\phi}\sqrt p|1\rangle$ and fresh Bell pairs. In each of the $q$ runs the receiver gets output $j$ and the early radiation. **The phase $\phi$ is common to all runs.** We compare the minimax risks

$$
R_{j,\mathcal C}^{(q)}
=\inf_{A\in\mathcal C}\sup_{p,\phi}\mathbb E_{j,A}|\widehat p-p|.
$$

Smaller values are better. We allow prior randomization and classical postprocessing and count all branches, including failures. In the fixed setting, we choose a Clifford circuit in advance and measure everything at the end. In the adaptive setting, intermediate operations can depend on measurement outcomes, and stabilizer ancillas are available. Neither finite-copy comparison restricts gates between copies within its class.

The decomposition in §3 of the preceding paper gives classical bits carrying rotation information (flags) and a rotated logical qubit for each run. Write the input Bloch coordinates as $(x,y,z)$, with $z=1-2p$, and the output coordinates as $(x\cos\theta+z\sin\theta,y,z\cos\theta-x\sin\theta)$.

| Output | Distribution of $\theta$ | Absolute values of cosine and sine for nonzero rotations |
|:---|:---|:---|
| 1 | $0,+4\tau,-4\tau$ with probabilities $1/2,1/4,1/4$ | $(7/25,24/25)$ |
| 2 and 3 | $+2\tau,-2\tau$ each with probability $1/2$ | $(4/5,3/5)$ |

The flags are independent across copies and independent of the input. Outputs 2 and 3 coincide up to a permutation. For fixed measurements it suffices to measure a single maximal commuting Pauli group on the logical system, chosen independently of the flags, and then use all the flags together. In the adaptive setting we can read all flags first and reduce the procedure to a measurement tree that adds one independent generator at a time to a signed commuting group. A fair coin and Clifford conjugation can replace a measurement that anticommutes with a known stabilizer. The preceding paper proves these reductions. We compare the errors in estimating $p$, which corresponds to the coefficient of logarithmic entanglement growth for a Newtonian pair under the phase code of the previous work. The ranking by Bell fidelity is a separate question.

## 2 Rigorous finite-copy comparisons

**Theorem 1.** All the following inequalities hold at the original angle. Each row gives an upper bound from an explicit measurement and estimator for the better output and a lower bound covering every allowed measurement for the other output. We round all bounds outward. The guaranteed gap is a lower bound on the reduction in worst-case expected absolute error from choosing the better output.

| Setting | Copies | Output 1 | Outputs 2 and 3 | Better output | Guaranteed gap |
|:---|---:|---:|---:|:---:|---:|
|Fixed|6|$>0.149749$|$<0.147565$|**2 and 3**|$>0.002184$|
|Fixed|7|$>0.139900$|$<0.139180$|**2 and 3**|$>0.000720$|
|Fixed|8|$>0.132250$|$<0.132233$|**2 and 3**|$>0.000017$|
|Adaptive|5|$<0.132525$|$>0.133446$|**1**|$>0.000921$|
|Adaptive|6|$<0.122956$|$>0.123481$|**1**|$>0.000525$|
|Adaptive|7|$<0.115414$|$>0.115717$|**1**|$>0.000303$|

A shrinking guaranteed gap alone implies neither a monotone decrease in the actual difference between the optima nor a reversal at the next copy count.

### Why outputs 2 and 3 win with a fixed circuit

Measure logical $Z$ on each copy and discard the flags. The number of ones follows $\mathrm{Bin}(q,1/10+4p/5)$. For an estimate given as a function of the count, we bound the maximum error over the continuous interval from above using Bernstein coefficients.

For the output 1 lower bound we use a prior supported on $p=i/12$ and choose the common phase $\phi=\pm\pi/2$ with equal probabilities. Words containing an odd number of $Y$ factors vanish on averaging. Extending the real-matrix subgroup of a commuting group to a maximal real commuting group lets us simulate the original data. For eight copies in the fixed setting this extension and permutations of copies reduce the $163\,204\,759\,575$ logical bases to $73\,124$ representatives. We split the absolute loss of the posterior median into binary decisions at 12 thresholds. We used a Cauchy–Schwarz lower bound for 40,036 representatives and a Walsh transform for the remaining 33,088. See [Appendix A](fixed/README.md).

### Why output 1 wins with adaptive measurements

For zero rotation read $Z$. For nonzero rotation read $X$ with the appropriate sign. Averaging over the two rotation signs removes the transverse component. We then **count the two kinds of outcomes separately because they have different reliabilities**. Suppose $u$ rotations are zero, with $i$ ones among those copies and $j$ ones among the remaining copies. Writing $B_{n,k}(a)=\binom nk a^k(1-a)^{n-k}$ gives

$$
P_{uij}(p)=2^{-q}\binom qu B_{u,i}(p)B_{q-u,j}((1+48p)/50).
$$

For six copies, a search using the average reliability $49/50$ and only the total count gave a risk of about $0.123682$. Separate counts guarantee a risk below $0.122956$, enough to compare with our new lower bound. This procedure uses no gates between copies.

The estimates $a_{uij}$ in [flag_answers.json](flag_answers.json) are stored as integers scaled by $10^8$. The outer index runs through $u=0,\dots,q$. For each $u$ take $i=0,\dots,u$, and for each $i$ take $j=0,\dots,q-u$. The script [flag_upper.py](flag_upper.py) partitions the interval at all estimates and at $k/2000$, then converts $\sum P_{uij}(p)|p-a_{uij}|$ on each subinterval to the Bernstein basis of degree $q+1$. The basis functions are nonnegative and sum to one, so the largest coefficient bounds the risk over the entire continuous interval.

### A lower bound for outputs 2 and 3 with adaptive measurements

Refine the leaves down to pure stabilizer projectors $\Pi$. We enlarge the measurement class to all measurements satisfying $\sum_\ell \lambda_\ell\Pi_\ell=I,\ \lambda_\ell\ge0$. Under a uniform common phase and a finitely supported prior on $p$, for each flag pattern $f$ we verify

$$
 C_{f,b}=\mathbb E[|p-b|\rho_f],\qquad
 \operatorname{Tr}[(C_{f,b}-D_f)\Pi]\ge0
$$

for every pure stabilizer projector and every candidate posterior median $b$. Multiplying the inequalities by $\lambda_\ell$ and summing bounds the mean loss below by $\operatorname{Tr}D_f$. Averaging over the flags gives a lower bound for all adaptive procedures. See [Appendix B](adaptive/proof.md).

## 3 A strict gap for every finite copy count

**Theorem 2.** At the original angle, for every output $j$ and every finite $q\ge1$,

$$
r_q<R_{j,\mathrm{ad}}^{(q)}\le R_{j,\mathrm{fix}}^{(q)}.
$$

Here $r_q$ is the common optimal risk under unrestricted operations. This inequality quantifies the cost of restricting the operations. Comparing outputs 1 and 2 requires a separate inequality.

### An obstacle to distinguishing the endpoints

With arbitrary inverse rotations available, we can read the flags and recover the input. Averaging the common phase uniformly turns the input into a mixture of Dicke states indexed by the number $K$ of ones. Any measurement data can therefore be obtained by a classical stochastic transformation of $K\sim\mathrm{Bin}(q,p)$. Conversely, measuring the input in the $Z$ basis gives this count. Hence

$$
r_q=\min_{a_0,\ldots,a_q\in[0,1]}\max_{p\in[0,1]}
\sum_{k=0}^q B_{q,k}(p)|a_k-p|.
$$

Select a flag pattern of positive probability. For outputs 2 and 3 take the positive angle in every run, and for output 1 take $+4\tau$ in every run. The unnormalized one-qubit vectors for the endpoints $p=0,1$, in that order, are respectively

$$
 (3,1),\ (-1,3)\quad\text{or}\quad(4,3),\ (-3,4).
$$

In each pair the two vectors are **nonzero and proportional modulo 5**. The same holds for their $q$-fold tensor powers $u,v$. With the random choices fixed, the leaf projectors $E_\ell$ of an adaptive measurement tree have entries in $\mathbb Z[i,1/2]$ and sum to $I$. We can reduce these entries modulo 5 by sending the imaginary unit to $2$. If every leaf satisfied $E_\ell u=0$ or $E_\ell v=0$, then every $E_\ell u$ would vanish after reduction. This contradicts the fact that they sum to $u\ne0$. Thus **some leaf has positive probability at both endpoints**.

### Why confusing the endpoints increases optimal risk

Let $q\ge2$. Take a symmetric least favorable prior $\pi$ for the binomial experiment. Existence follows from reflection symmetry and the minimax theorem for a continuous convex-linear payoff on the compact convex set of estimates and the weakly compact convex set of priors. We may also take a symmetric minimax estimator, which is Bayes optimal for $\pi$. The prior $\pi$ concentrates on points where the risk of this estimator attains $r_q$. A prior supported at two distinct interior points shows $r_q>0$, and each $K$ has positive prior predictive probability.

Suppose the posterior median sets for $K=0,q$ intersect. By symmetry and convexity of the median sets, $1/2$ is a median for both. If $\pi$ had no mass at the center, the posterior given $K=0$ would put strictly too much weight on the left. Thus $\pi(\{1/2\})>0$. For $0<k<q$, reweighting the $K=0$ posterior by $(p/(1-p))^k$ puts strictly less than $1/2$ of the mass to the left of the center (zero mass stays zero). Reflection gives the corresponding statement on the right. Thus all intermediate estimates equal $1/2$.

Write $a_0=a,\ a_q=1-a$. At the endpoints $a\le r_q\le1/4$. Since the center is a worst-case point,

$$
 r_q=2^{-q}(1-2a)\le 2^{-q}.
$$

For $q=3,4$ the uniform prior on $p=0,1/5,\ldots,1$ gives respective Bayes risks $254/1875,\ 1106/9375$, contradicting this bound. For $q\ge5$ take the equally weighted prior on $p=(1\pm1/q)/2$. Coupling the two experiments with the same uniform random draw at each trial gives at least $(1-1/q)^q$ of common mass between the two count distributions. Hence $r_q\ge (1-1/q)^q/(2q)>2^{-q}$. The last comparison follows from the case $q=5$ and monotonicity of $(1-1/q)^q,\ 2^q/q$.

For $q=2$ the same six-point prior gives $r_2\ge21/125>1/6$. The equality at the center implies $a<r_2$. Since the medians for $K=0$ include $a,1/2$, the prior $\pi$ cannot put mass in $(a,1/2)$. For $p\le a$ the estimator $(a,1/2,1-a)$ has risk $a-2ap<r_2$. By symmetry the least favorable prior must then concentrate at the center, contradicting the positive Bayes risk. To obtain the six-point prior values, for each $k$ we evaluate $\min_b\sum_{i=0}^5 B_{q,k}(i/5)|i/5-b|/6$ over the six candidates and then sum.

The two endpoint posterior median sets are therefore disjoint. If both endpoint counts feed into the same leaf, its estimate must increase the Bayes loss for at least one of them. At fixed $q$ only finitely many refined deterministic trees are possible for each flag pattern, and the minimum over estimates is attained. Thus a positive gap persists even with randomization.

### One copy

After averaging the common phase we can simulate every Pauli readout using a binary experiment with reliability $4/5$ for outputs 2 and 3, or with reliabilities $1,24/25$ occurring equally often for output 1. Both experiments are attainable. For reliability $r$, take reflection-symmetric estimates $1/2\mp d_r$. The sum of the risks at $p=0,1/2$ is $1/2+\mathbb E[(1-r)d_r]$. We may take $d_r\ge0$, since if it is negative, bringing both estimates to $1/2$ cannot increase the expected loss for any $p$. Attaining $r_1=1/4$ requires $d_r=0$ on the weak branch. This rules out outputs 2 and 3. Even for output 1 we would need $d_1=1/2$ on the strong branch, which for $0<p<1/2$ gives risk $1/4+p/2-p^2>1/4$. This proves the assertion for all copy counts. □

## 4 Output 1 eventually wins with adaptive measurements on groups of up to five copies

**Theorem 3 (asymptotic analysis).** Reveal all flags at the outset. For each group choose at most five as yet unmeasured logical qubits and allow arbitrary adaptive Clifford measurements within that group. Only classical information passes between groups. Previous outcomes may determine the size, composition and measurement of the next group. Write $R_{j,\le5}^{(q)}$ for the resulting minimax risk. At the original angle,

$$
\begin{aligned}
\limsup_{q\to\infty}\sqrt q\,R_{1,\le5}^{(q)}
&\le \sqrt{1.002/(2\pi)},\\
\liminf_{q\to\infty}\sqrt q\,R_{2,\le5}^{(q)}
&\ge 1/\sqrt{2\pi\cdot0.995}.
\end{aligned}
$$

Since $1.002\cdot0.995<1$, there is strict separation for all sufficiently large $q$. Output 1 achieves its upper bound using groups of at most two copies. Thus the comparison also holds when both sides have the same maximum group size of two, three or four. The total number of copies $q$ **can be arbitrarily large**. The lower bound does not cover measurements on outputs 2 and 3 that can use six or more copies in a single group.

### Measuring output 1 in pairs

First consider estimating $z$. On the zero-rotation branch (the strong branch), measure $Z$. On a nonzero-rotation branch (a weak branch), undo a right angle of Bloch rotation in the direction indicated by the flag. This is a Clifford operation. The two remaining angles have cosine $c=24/25$ and sines $\pm s$, where $s=7/25$. Write

$$
v=s^2,\quad u=c^2,\quad r=z^2,\quad w=y^2,\quad h=u+vw,\quad d=h-r.
$$

Form weak pairs with one positive and one negative sign, in that order, and first measure $S=Z_1Z_2$. If the outcome is $+1$, measure $Z_1$, denote the result by $U$ and set $V=0$. If the outcome is $-1$, measure $X_1Y_2$, denote the result by $V$ and set $U=0$. Both observables commute with $S$. Since $S(X_1Y_2)=Y_1X_2$,

$$
\mathbb E U=cz,\qquad \mathbb E V=syz,\qquad
D=\mathbb E S=uz^2-vx^2=h+r-1 .
$$

We have $U^2=(1+S)/2,\ V^2=(1-S)/2,\ UV=0$. Choose coefficients near the true $z,y$ and define

$$
K(a,b)=cU+sbV-aS/2,\qquad
g(a,b)=a(u+vb^2)-a(u+vb^2+a^2-1)/2
$$

so that $\mathbb E_{a,b}K(a,b)=g(a,b)$. Vary the true state while holding the coefficients $a,b$ fixed. At $(a,b)$ the derivatives of the mean with respect to $z,y$ are $(u+vb^2-a^2,0)$. Using independent pilot estimates $a,b$, set

$$
\widehat z_{\mathrm{weak}}=a+
\frac{\overline{K(a,b)}-g(a,b)}{u+vb^2-a^2}
$$

to obtain a conditional bias of $O((z-a)^2+(y-b)^2)$ wherever the denominator stays bounded away from zero. The error in estimating the transverse component cancels to first order.

The asymptotic variance factor per weak qubit is $V_*/d^2$, where $V_*=2\operatorname{Var}K(z,y)$. The second moments above give

$$
\begin{aligned}
V_*-d^2={}&2v^2 w(1-w)-r^3/2+h r^2\\
&+r\{ -v^2(1-w)^2/2+v(1+w)-1/2\}.
\end{aligned}
$$

For $r\le0.08$, the bounds $h\le1$ and $0.08+2v<1/2$ give $V_*-d^2\le v^2/2$. The sample mean on the strong branch has variance factor $1-r$. Combining both estimates with equal weights, the limiting variance multiplied by the total copy count $q$ satisfies

$$
\frac12\left(1-r+\frac{V_*}{d^2}\right)
\le1-\frac r2+\frac{v^2}{4(u-r)^2}
\le1+\frac{v^2}{4u^2}<1.002 .
$$

The penultimate inequality uses monotonicity from $v^2<(u-0.08)^3$.

For $r\ge0.05$ we can simply measure $Z$ separately on each weak qubit and divide the mean of the signed outcomes by $c$. Equal counts of both orientations give zero bias. Combining this estimate and the strong-branch mean with equal weights gives an overall variance factor of at most $(1+1/u)/2-r<1$.

### Pilot estimates and uniformity

Use $q^{3/4}$ copies (rounded up) for pilot estimates of $y,z$. Measure $Y$ on half and use the readout of §2 with average reliability $49/50$ on the rest. Divide each mean by its reliability and clip to $[-1,1]$. The mean squared error is uniformly $O(q^{-3/4})$. Exponential bounds for sums of independent bounded variables give probability $o(q^{-1/2})$ of exceeding any fixed error tolerance. Choose pair measurements if $a^2\le0.065$ and individual measurements otherwise. The probability of using a procedure outside its region of validity is likewise negligible.

Read the remaining flags and retain equal numbers of positive and negative weak branches, discarding the excess. The proportions of strong branches and retained weak branches both converge to $1/2$. If either count falls below $q/4$, return a constant estimate. This event also has exponentially small probability. Clip the final estimate to $[0,1]$.

From any sequence of inputs take a subsequence along which $(x,y,z)$ converges. Conditional on the pilot results and flags, the centered sums obey the central limit theorem for triangular arrays of bounded terms along any sequence for which the coefficients approach their true values and the count ratios converge. Bounded second moments give convergence of the first absolute moments as well. If the variance goes to zero, the second moments alone suffice. For the upper bound we can fix the choice of procedure along each subsequence. The lower bounds on the counts uniformly bound the first absolute moment of the conditional centered sum scaled by $\sqrt q$, and the bias contributes $\sqrt q\,O(q^{-3/4})=o(1)$. Thus the bound also holds for the worst-case input. Finally, using $p=(1-z)/2$ and the first absolute moment of a centered normal variable gives the first inequality of the theorem.

### A lower bound for outputs 2 and 3

Restrict the difficult inputs to a single curve,

$$
(x,y,z)=\left(\tfrac{15}{17}\sqrt{1-z^2},\tfrac8{17}\sqrt{1-z^2},z\right).
$$

Fix all flags and the tree for a group, and let $P_\ell(z)$ denote the leaf probabilities. We took the limit of the Fisher information per qubit
$b^{-1}\sum_\ell (P_\ell')^2/P_\ell$ as $z\to0$ and maximized it for each group size $b$. Even when $P_\ell(0)=0$, expansion of the nonnegative analytic function gives a limiting contribution of $2P_\ell''(0)$ to the sum. An identically zero leaf contributes nothing.

| Group size $b$ | Upper bound per qubit over all flags and adaptive measurement trees |
|:--:|---:|
|1|0.889231|
|2|0.951502|
|3|0.946826|
|4|0.989055|
|5|0.994821|

Each group measurement is completed within that group. Reversing all signs is equivalent to reversing $z$ and reversing the output $Z$ coordinate. The latter preserves the class of trees by complex conjugation and conjugation by $X$. In maximizing, we rounded leaf contributions upward to multiples of $10^{-10}$ and maximized the sum over pairs of children reachable from the same signed commuting group. We checked every flag pattern and group through five qubits using [fisher_tree.py](fisher_tree.py). Through four qubits the results agreed with a separate recursion in [fisher.py](fisher.py). See [Appendix C](fisher_tree.md).

We turn this upper bound on information into a lower bound on absolute error, allowing biased estimators. Since the collection of trees is finite, we can choose a small positive point $z_*$ at which every nontrivial leaf has positive probability and every tree $A$ has information $I_A$ at most $b_A J$, where $J=0.995$. All flags and prior outcomes may inform the choice of measurement for each subsequent group.

Consider local inputs $z=z_*+t/\sqrt q,\ |t|\le H$. Construct a more informative experiment by supplementing the observation for group $A$ with a conditionally independent normal observation of variance one and mean $(z-z_*)\sqrt{b_AJ-I_A}$. Ignoring the extra information recovers the original procedure. Use all copies, formally assigning measurements even to discarded qubits. At the reference point the derivative $S_A$ of the log likelihood for each group then has conditional mean zero and conditional variance $b_AJ$ given the past. The sum of conditional variances always equals $qJ$.

$$
\log L_q(t)
=t\,q^{-1/2}\sum_A S_A-\tfrac12 t^2J+o_P(1),\qquad
q^{-1/2}\sum_A S_A\ \Longrightarrow\ N(0,J).
$$

Indeed, the nonzero probabilities of the finitely many trees have a common positive lower bound in a neighborhood, and the log likelihood for the added normal observation is quadratic. The sum of the third-order remainders is therefore uniformly $O_H(q^{-1/2})$. The sum of the second derivatives centered by their conditional means has variance $O(q)$. The scores have uniformly bounded conditional fourth moments, so we can append zeros after termination and apply the martingale central limit theorem. This gives convergence in distribution of the likelihood process in the uniform topology on compact intervals.

Use the uniform prior on $[-H,H]$ and clip the estimate of $t$ to the same interval. For a likelihood function $L$, the functional $\min_a\int|a-t|L(t)\,dt/(2H)$ is nonnegative and continuous, so the lower limit of its expectation is at least the Bayes risk of the limiting experiment $t+N(0,1/J)$. Retain only observations in $[-H+M,H-M]$ and restrict the integral over the true value to points within distance $M$ of the observation. The observation is a median of the symmetrically truncated normal distribution. This gives the lower bound $(1-M/H)\mathbb E[|G|1_{|G|\le M}]$ with $G\sim N(0,1/J)$. Let $H$ and then $M$ tend to infinity and convert back to the scale of $p$ to obtain the second inequality in Theorem 3. The same prior works for every sequence of procedures. □

## 5 What remains open with joint measurements on all copies?

**Fixed circuits.** In the previous paper, for a partition chosen in advance with maximum group size restricted to $o(q)$, the limiting optimal error multiplied by $\sqrt q$ was approximately $0.54329$ for output 1 and $0.49868$ for outputs 2 and 3. The small quantity used in that proof fails to vanish when the group size is $q$.

For a single fixed measurement acting on all copies, we investigated how to compare two orthogonal input directions on the same probability space near the $+Y$ axis for output 1. The proposed analysis in [Appendix D](analytic/theorem.md) and [Appendix E](analytic/coupling.md) gives

$$
\liminf_{q\to\infty}\sqrt q R_{1,\mathrm{fix}}^{(q)}>0.490758,
\qquad
\limsup_{q\to\infty}\sqrt q R_{2,\mathrm{fix}}^{(q)}
\le\frac{1}{0.8\sqrt{2\pi}}<0.498678.
$$

The first is a lower bound and the second an upper bound, so **the ranges still overlap**. These estimates leave the ranking at the original angle undecided. The appendices also give an example of separation at other angles. We checked the constants in the matrix inequalities using rational arithmetic. Gaussian replacement and the limiting arguments remain at the level of hand proofs.

**Adaptive circuits.** The upper bound for output 1 in Theorem 3 remains valid when all copies can be used together. Extending the lower bound for outputs 2 and 3 requires controlling the additional measurements that become available with six or more copies. Different sizes have different optimal trees. There is no guarantee that the Fisher information in the table is monotone in the group size. For neither setting have we found an induction that extends the finite checks to all subsequent copy counts.

**Implications for the continuum.** Theorems 1–3 concern $p$ in the finite circuit. Assume the phase code for the Newtonian pair and the uniform approximation of Part VIII. If the coefficient $C_h$ satisfies $\sup_\psi|C_h-p|\le\epsilon_h$, each optimal risk changes by at most $\epsilon_h$. For instance, $2\epsilon_h<0.000017$ suffices to transfer the ranking for eight copies with a fixed circuit. When $q$ and $h$ vary together, $\sqrt q\,\epsilon_h\to0$ suffices to use the gap in Theorem 3. We have not extended the conclusions to arbitrary gravitational wave packets or to a general theory of black holes.

## 6 Checks and organization of the manuscripts

Extract the ZIP and run the following commands with Python and NumPy from the **island** directory. Keep Python assertions enabled. The fixed-circuit checks additionally require C++20 and AVX2 support. [Appendix A](fixed/README.md) gives build instructions.

~~~text
python -B flag_upper.py
python -B adaptive/verify.py 5 6 7
python -B identities.py
python -B fisher.py
python -B fisher_tree.py 1 2 3 4 5
cd analytic
python -B spectral.py
~~~

The files [results.txt](results.txt) and [fixed/results.txt](fixed/results.txt) contain the diagnostic outputs. The two previous papers, [HP-Newton](previous/HP-Newton.md) and [HP-Joint](previous/HP-Joint.md), specify the comparison settings. Each appendix can be read independently. [A](fixed/README.md) and [B](adaptive/proof.md) give the finite-copy proofs, [C](fisher_tree.md) explains the Fisher information calculation in Theorem 3, and [D](analytic/theorem.md) and [E](analytic/coupling.md) present the proposed asymptotic lower bound for a fixed measurement on all copies. Theorem 1 is independent of the asymptotic analysis. External peer review and formal verification are pending.
