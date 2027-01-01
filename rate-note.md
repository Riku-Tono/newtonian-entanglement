# Supplementary calculation. Does the Gaussian classical limit alone determine the coefficient of logarithmic divergence?

January 1, 2027. This note develops an independent argument to accompany the [literature review](literature.md). The proposition below goes beyond the results stated in the original papers cited here. It has yet to undergo external peer review, and priority remains unverified.

## Claim and limitations

Consider six labeled particles of equal mass in three dimensions, in the laboratory frame, with Newtonian attraction and no short-distance correction. Choose units in which $G=1$ and each mass is $1$. The same argument applies under the convention that the total mass equals $1$ if we adjust the force constant or the unit of time. We take $h$ to be dimensionless and use logarithms to base $2$.

$$
N=6,\quad P=-ih\nabla_x,\quad H_h=\tfrac12|P|^2-\sum_{i<k}|x_i-x_k|^{-1},\qquad
U_h(t)=\exp(-it H_h/h).
$$

The initial state is a pure product across particles. Assume that the initial Husimi distribution of positions and velocities converges weakly to the product $\mu$ of independent standard Gaussians and that the second moments converge as well. Write $\rho_A$ for the reduced density matrix of the particle subset $A$ and set $S_A=-\operatorname{Tr}\rho_A\log_2\rho_A$.

**Proposition (proposed).** There exists $t_0>0$ such that, for any one fixed $0<t\le t_0$, we can choose two initial families F and S satisfying the conditions above. For every nontrivial bipartition of the particles, with $\ell_h=\log_2(1/h)$, we have

$$
0<\liminf_{h\to0}\frac{S_A^{\rm S}}{\ell_h}
\le \limsup_{h\to0}\frac{S_A^{\rm S}}{\ell_h}
< \liminf_{h\to0}\frac{S_A^{\rm F}}{\ell_h}
\le \limsup_{h\to0}\frac{S_A^{\rm F}}{\ell_h}<\infty .
$$

Both families exhibit divergence of logarithmic order. Alternating the two families on successive intervals of $h$ gives a single family with the same Gaussian classical limit for which $S_A/\ell_h$ fails to converge. The argument leaves open whether the coefficient has a limit for either family and whether a uniform logarithmic lower bound holds.

The idea is to ask how finely we can distinguish the positions of the wave packets. Even if six well-separated particles attract one another for only a short time, moving the initial position of one particle slightly changes the final positions of the others. If each packet is narrower than these shifts, observers on both sides can identify the same combination of packets. The measurements used for this purpose become finer as $h$ decreases.

## 1 Product states with different numbers of wave packets

Set $h_n=2^{-n}$. For $h_n/2<h\le h_n$ and a fixed $0<b\le1/8$, let

$$
M=\lfloor h_n^{-b/N}\rfloor,\qquad D=M^N,\qquad \log_2D=b\ell_h+O(1)
$$

For each particle $i$, independently draw an infinite sequence of independent standard Gaussian phase-space points $z_{i,k}=(x_{i,k},p_{i,k})\in\mathbb R^6$ and use the first $M$ points. Let $g^h_z$ be a normalized coherent wave packet with variance $h/2$ in each position and momentum coordinate. For a multi-index $s=(s_1,\ldots,s_N)$, set

$$
z_s=(z_{1,s_1},\ldots,z_{N,s_N}),\qquad
\phi_s(0)=\bigotimes_i g^h_{z_{i,s_i}},\qquad
\Psi_h(0)=\frac{1}{C_h\sqrt D}\sum_s\phi_s(0).
$$

Here $C_h$ is the normalization constant. Since every combination appears, the sum factors as a tensor product of single-particle sums. We choose a sample once to establish existence. The resulting state is pure, with no mixing of samples to form a density matrix.

Set $r=h_n^{1/3}$. The upper bound on the Gaussian density gives a probability of $O(N M^2 r)$ that some particle has two distinct sample points whose first initial position coordinates are within $r$ of each other. This bound is summable over $n$, so almost surely the points are separated for all sufficiently large $n$. Hence the inner product of distinct branches is $O(\exp(-c r^2/h))$ and $C_h=1+o(1)$. By unitarity, writing $\phi_s(t)=U_h(t)\phi_s(0)$ and $\Psi_h(t)=U_h(t)\Psi_h(0)$, we have uniformly

$$
|\langle\phi_s(t),\Psi_h(t)\rangle|=(1+o(1))D^{-1/2}. \tag{1}
$$

By the strong law of large numbers, each particle's empirical measure converges weakly and its second moments converge. The same holds for the product empirical measure. The diagonal contribution to the initial Husimi distribution is this product measure convolved with a Gaussian of covariance $hI$ and multiplied by the normalization factor. For the off-diagonal terms, integrating the product of the square roots of two Gaussian densities gives a bound of $\exp(-|z_s-z_{s'}|^2/(8h))$ per pair of branches. Weighting by a second moment introduces at most a factor quadratic in the centers. Bounded sample second moments imply that all center norms are $O(\sqrt M)$. Since the number of branches grows at most polynomially, the total contribution of the off-diagonal terms vanishes. This gives the desired initial limit. See also [Paper V, §1.2](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L287-L300).

## 2 Concentration of wave packets along regular trajectories

Let $K$ be a compact set of classical initial points whose trajectories have neither collisions nor blowups from time $0$ to $t$, and let $\Phi_t$ denote the classical flow. For $z_s\in K$ and $w_s=\Phi_t z_s$, the Husimi distribution of an individual packet satisfies

$$
\nu_h[\phi_s(t)]\{u:|u-w_s|\ge a\}\le C_{K,t} h/a^2\qquad (0<a\le1) \tag{2}
$$

We make no assumptions about trajectories starting outside $K$.

Indeed, $\Phi_t K$ is a compact subset of the open set of points from which one can flow backward regularly for time $t$. For each $w\in\Phi_t K$, choose by translation a smooth function $f_w$ supported in a ball of fixed radius inside this open set, with $0\le f_w\le1$, $f_w(w)=1$, and $1-f_w(u)\ge c\min(1,|u-w|^2)$. All derivatives of every order are uniformly bounded on a common compact set containing the supports.

Using the first term of (2.9) in [Paper V, Lemma 2.2 and Proposition 2.3](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L714-L965) and the $O(h)$ difference between Weyl and anti-Wick quantization, we obtain at fixed $t$

$$
U_h(t)^*\operatorname{AW}_h(f_w)U_h(t)
=\operatorname{AW}_h(f_w\circ\Phi_t)+O_{K,t}(h)
$$

in operator norm. Extend the composition by zero outside the domain of the flow. For $w=w_s$, taking the expectation in the initial packet averages a function with value $1$ and zero gradient at $z_s$ against a Gaussian of variance $h$, giving $1-O(h)$. This proves (2). The argument applies Egorov's theorem to smooth functions of fixed support size and avoids direct application to indicators of shrinking windows.

## 3 A common logarithmic lower bound

For sufficiently small $t$ and all $i,k$, we can arrange that

$$
\left|\frac{\partial (\Phi_t z)_{x_{i1}}}{\partial x_{k1}}\right|\ge c_t>0
$$

on a small closed box $B=\prod_i B_i$ independent of $t$. For example, center the box at the configuration with initial positions $x_i=i e_1$ on the first axis and zero velocities. When $i\ne k$, the derivative of the first acceleration component with respect to $x_{k1}$ at the center is $-2/|i-k|^3$. The corresponding derivative of the position is $-t^2/|i-k|^3+O(t^3)$, and for $i=k$ it is $1+O(t^2)$. By a uniform short-time expansion of the smooth flow and continuity, each derivative has constant sign throughout this box and its absolute value satisfies the displayed lower bound. All trajectories in the box are regular for a short time. Set $p=\mu(B)>0$. We allow $c_t$ to decrease as $t\downarrow0$.

Now fix a single $t>0$. For two distinct labels $s,s'$ and a particle $i$, the probability that both labels lie in the box and that the first coordinates of this particle's final positions are within $r$ of each other is $O_t(r)$ per pair and particle. Indeed, choose $k$ such that $s_k\ne s'_k$ and condition on everything except the first position coordinate of $z_{k,s_k}$. The output for $s'$ is fixed, while the output for $s$ is monotone on the box with absolute slope at least $c_t$. The remaining variable has bounded density. Summing over all pairs and particles gives

$$
O_t(ND^2 r)=O_t(h_n^{1/3-2b})=O_t(h_n^{1/12}).
$$

Thus almost surely, for all sufficiently large $n$, the $L=(p+o(1))D$ labels in the box are separated by more than $r$ in the first final position coordinate of each particle. The estimate of $L$ uses the fact that the boundary has measure zero.

Choose one particle on each side of the bipartition. On each side, if the first position coordinate in the local Husimi measurement lies within radius $r/3$ of the value predicted for label $s$ on that side's particle, output $s$. If it falls in none of these windows, output a separate symbol. The windows on each side are disjoint. Let $E_s$ be the POVM element for the event that both observers output $s$. For an individual packet, (2) bounds the failure probability by $O_t(h/r^2)=O_t(h_n^{1/3})$. Since $0\le E_s\le1$,

$$
|\langle\phi_s(t),\Psi_h(t)\rangle|
\le\sqrt{\langle\Psi_h(t),E_s\Psi_h(t)\rangle}
 +\sqrt{\langle\phi_s(t),(1-E_s)\phi_s(t)\rangle}.
$$

The second term is $O_t(h_n^{1/6})=o(D^{-1/2})$. Thus (1) implies that in the **full state** each matching outcome has probability at least $1/(4D)$. This argument places no restriction on the sign of interference from branches outside the box.

Extract from the joint output distribution a uniform diagonal component of weight $L/(4D)$. The binary variable identifying the mixture component has entropy at most one bit. By the chain rule for mutual information and the data processing inequality for local measurements,

$$
2S_A\ge I(Y_i;Y_l)\ge\frac{L}{4D}\log_2 L-1,\qquad
\liminf_{h\to0}\frac{S_A}{\ell_h}\ge\frac{pb}{8}. \tag{3}
$$

The information estimate uses the same principle as [Paper V, §12.5](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6510-L6552). Here both the measurement resolution and the decoding rule depend on $h$. The bound concerns these measurements and leaves the original fixed-width position readout untreated.

## 4 An upper bound from the total energy

Since the state is pure, we may take $A$ to be the smaller side of the bipartition. Let $m=3\min(|A|,N-|A|)\le9$ be its number of coordinates. The initial expectation $\langle |P|^2+|x|^2\rangle$ is uniformly bounded. The three-dimensional Hardy inequality and Cauchy–Schwarz, or [Paper V, Lemma 2.1](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L560-L601), give the following bound for the position-dependent potential $V$.

$$
\langle |V|\rangle_t\le C h^{-1}\|P\Psi_h(t)\| .
$$

By energy conservation and the uniform upper bound on the initial energy, $u=\|P\Psi_h(t)\|$ satisfies $u^2/2\le C+C h^{-1}u$, so $u=O(h^{-1})$. Integrating the equation of motion for the position gives $\|x\Psi_h(t)\|\le\|x\Psi_h(0)\|+\int_0^t\|P\Psi_h(s)\|\,ds=O_t(h^{-1})$. One can use the integral formula in the [proof of Paper V, Lemma 2.4](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L966-L1030). For each $h$ the initial state is a finite sum of Gaussians, and in three dimensions $1/|x_i-x_k|$ is locally square integrable in the directions normal to the collision set.

The expectation of the auxiliary oscillator $G_A=|P_A|^2+|x_A|^2$ is $O_t(h^{-2})$. At inverse temperature $h^2$, the partition function and the Gibbs entropy bound are

$$
Z=\operatorname{Tr} e^{-h^2G_A}=(2\sinh h^3)^{-m},\qquad
S_A\le\log_2 Z+\frac{h^2}{\ln 2}\operatorname{Tr}(\rho_A G_A)
\le 3m\ell_h+O_t(1). \tag{4}
$$

This step requires no packet separation. A sufficient condition for the upper bound is uniform boundedness of the initial second moments, which weak convergence alone does not imply. For the Gibbs principle see [Winter (2016), pp. 7–10](https://arxiv.org/pdf/1507.07775#page=7).

## 5 Improving the upper bound for few branches

Fix $\eta>0$ and choose a compact set $K$ away from the collision set with boundary of $\mu$-measure zero and $\mu(K)>1-\eta$. For example, take a large closed ball and require all initial pairwise distances to exceed or equal a small positive constant. For this $K$, take the upper time limit $t_0$ sufficiently small that all trajectories from $K$ are regular on $[0,t_0]$. Fix the box $B$ of §3 first and shrink only $t_0$.

For each branch with $z_s\in K$, let $B_s$ be the ball in the phase space of side $A$ centered at $w_{s,A}$ with radius $\sqrt h D$, and define

$$
T_s=\operatorname{AW}_{h,A}(\mathbf1_{B_s}),\qquad
Q_s=\mathbf1_{[1/2,1]}(T_s)
$$

The coherent-state resolution of the identity gives $0\le T_s\le1$ and $\operatorname{Tr} T_s=\operatorname{vol}(B_s)/(2\pi h)^m=D^{2m}/(2^m m!)$. Thus $\operatorname{rank}Q_s\le2\operatorname{Tr}T_s$ and $1-Q_s\le2(1-T_s)$. The Husimi distribution of the subsystem is a marginal of that of the full system, so (2) and $\sqrt h D\to0$ give

$$
\|((1-Q_s)\otimes I)\phi_s(t)\|=O_{K,t}(1/D).
$$

Let $Q$ be the orthogonal projection onto the span of the ranges of $Q_s$ for all branches in $K$. Its rank satisfies $R\le C_m D^{1+2m}$. By the triangle inequality, the contribution from branches in $K$ to the normalized sum has norm at most $O_{K,t}(D^{-1/2})$ outside the range of $Q$. The sum over branches outside $K$ alone has norm at most $\sqrt{1-\mu(K)}+o(1)$ by the initial exponential overlap bound, unitarity, and convergence of the empirical measures. Hence $\operatorname{Tr}((1-Q)\rho_A)\le\eta+o(1)$.

Order the eigenvalues of $\rho_A$ decreasingly. Let $\tau$ be the operator formed by the spectral tail after removing the leading $R$ eigenvalues and set $q=\operatorname{Tr}\tau$. The sum of the leading $R$ eigenvalues is the largest mass on a projection of rank $R$, so $q\le\eta+o(1)$. We have $0\le\tau\le\rho_A$. Split the spectrum into these two groups and apply the Gibbs estimate from (4) to the normalized tail $\tau/q$. With $H_2$ denoting the binary entropy, this gives

$$
\begin{aligned}
S_A &\le H_2(q)+(1-q)\log_2 R+q\log_2 Z+
\frac{h^2}{\ln 2}\operatorname{Tr}(\tau G_A),\\
\limsup_{h\to0}\frac{S_A}{\ell_h}
&\le (1+2m)b+3m\eta . \tag{5}
\end{aligned}
$$

When $q=0$ the tail terms vanish. We need no energy bound for the wave function projected by $Q$. We use the bound $\operatorname{Tr}(\tau G_A)\le\operatorname{Tr}(\rho_A G_A)$ on the spectral tail.

## 6 Separating the two ranges

Choose the constants in the following order.

1. Fix the box in §3, obtaining $p=\mu(B)>0$.
2. Set $b_{\rm F}=1/8$ and $b_{\rm S}=\eta=p/10^4$, and choose $K$ and $t_0$ as in §5.
3. Fix one time $0<t\le t_0$. The sampling conditions hold with probability one for both families, so fix such a realization. The separation holds for all particles simultaneously, so any bipartition is allowed.

By (3)–(5) and $m\le9$,

$$
\frac{p^2}{80000}
\le\liminf\frac{S_A^{\rm S}}{\ell_h}
\le\limsup\frac{S_A^{\rm S}}{\ell_h}
\le\frac{46p}{10^4}
<\frac{p}{64}
\le\liminf\frac{S_A^{\rm F}}{\ell_h}
\le\limsup\frac{S_A^{\rm F}}{\ell_h}\le3m .
$$

Thus, for example, taking F on the intervals with even $n$ and S on those with odd indices gives the nonconvergence example in the proposition. The initial distributions and second moments have the same limits along both subsequences.

**Open questions.** This construction leaves open the precise coefficient for a given initial family, nonconvergence at an arbitrary fixed positive time, the divergence rate of mutual information measured at fixed resolution, and the existence of a computable threshold. The argument makes no use of the frequency of classical finite-time blowups. The logarithmic divergence in this example therefore provides no evidence of gravitational singularities or uncomputability.
