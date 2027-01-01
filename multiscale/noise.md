# Multiscale laws for entanglement divergence III. Initial phase errors in the Newtonian two-body problem

Revised manuscript, January 1, 2027. This work builds on the common lattice of Part II. Expert peer review, formal verification, and an assessment of priority remain outstanding. The [Japanese manuscript](../ja/multiscale/noise.md) takes precedence if the two versions differ.

## 1 When phase errors change the coefficient and when they change the entropy in bits

We add independent mean-zero Gaussian phase errors to the initial wave packets, with the same standard deviation $\sigma$ radians for both particles. For fixed $\sigma$, the coefficient of logarithmic divergence of entanglement changes according to

$$
\boxed{\quad c\ \longmapsto\ 1-(1-c)e^{-2\sigma^2}.\quad} \tag{12}
$$

For example, at $\sigma=0.5$, the coefficients $0,\ 1/2,\ 1$ become $0.393469,\ 0.696735,\ 1$, respectively. The smaller the original coefficient, the larger the effect. For any fixed positive noise level, the interval attainable by choosing phases has a positive lower endpoint.

Let $L=\log_2(1/h)$. Whenever $\sigma(h)\to0$, the coefficient is preserved. At $\sigma=a/\sqrt L$, the **entropy increment itself** approaches $2a^2(1-c)$ bits. For $c=0,\ a=1/2$, the limit is half a bit. We give no threshold on $h$ that guarantees a prescribed accuracy.

### 1.1 Which phases carry errors?

We use the same two particles in three dimensions as in [Part II](phase.md), §§1 and 8. Fix a single time $t>0$ and set both masses and the gravitational constant to 1. The evolution is

$$
U_h(t)=e^{-itH_h/h},\qquad
H_h=-\tfrac{h^2}{2}(\Delta_1+\Delta_2)-|x_1-x_2|^{-1}.
$$

We retain the centers, equal label weights, and observation time of Part II. We prepare the two particles in a product state. For each particle $i=1,2$, we normalize the sum

$$
N_i^{-1/2}\sum_{\ell=1}^{N_i}
 \exp\!\big(i\theta_{i\ell}+i\sigma(h)\xi_{i\ell}\big)\,g^h_{z_{i\ell}},
\qquad \xi_{i\ell}\ \text{i.i.d.}\ \mathcal N(0,1).
$$

We choose the phases $\theta_{i\ell}$ before observing the noise. Each parent and child together specify one label. All pairs with the same label for particle 1 use the same error for that particle, regardless of the label of particle 2. For preparation P, we perturb the Weyl phases of Part II, §4.2. Every realization preserves the initial product structure and the standard Gaussian classical limit. The total variation distance between the initial Husimi measures for any two choices of phases remains $O(h^\infty)$.

Write $S,\widetilde S$ for the von Neumann entropies in bits of the reduced state of particle 1 at time $t$ without and with noise, respectively. We compute the entropy for each pure-state realization before taking statistics. Discarding the realization and computing the entropy of the resulting mixture gives a different quantity.

### 1.2 Theorem

**Theorem 1.** We can choose the points at which the stages change in Part II, §7 as described in §2 below. On this single lattice, for any phases chosen in advance and any noise levels $\sigma(h)\ge0$, we have

$$
\begin{gathered}
q=e^{-2\sigma(h)^2},\qquad w=1-q,\qquad
\log_2 K=L+o(L),\\
\mathbb E\left|\widetilde S-S-w(L-S)\right|
\ \le\ w\,o(L)+H_2(w)+C_t L\sqrt{w/K}+O(h^\infty).
\end{gathered} \tag{13}
$$

Here $K$ is the number of children per parent and $H_2$ is the binary entropy. We may take $o(L)$ to be a nonnegative bound independent of the phase design and noise level. The bound on the expectation holds uniformly over designs. It gives no simultaneous guarantee for all designs in a single realization.

**Consequences for the coefficient.** Equation (13) gives the following limit whether or not the noiseless coefficient converges.

$$
\mathbb E\left|\widetilde S/L-(w+qS/L)\right|\longrightarrow0.
$$

Thus, if $S/L\to c$, then $\widetilde S/L-[1-(1-c)q]\to0$ in mean absolute error. The quantity $q$ itself need not converge.

**Attainable set.** Fix a finite $\sigma\ge0$. Let $\mathcal A_t(\sigma)$ be the set of constants to which $\widetilde S/L$ can converge in probability as we vary the phase design chosen in advance on the same lattice. If the limit is $c_*$, the preceding display implies that the deterministic quantity $w+qS/L$ also converges to $c_*$. Since $q>0$, we have $S/L\to(c_*-w)/q$. Nonnegativity and the uniform upper bound over phases in Part II imply $c_*\in[w,1]$. Conversely, for every $c_*$ in this interval, Part II, §8 lets us choose the noiseless coefficient $(c_*-w)/q$. Hence $\mathcal A_t(\sigma)=[1-q,1]$. Requiring convergence in mean absolute error gives the same set.

- For $\sigma=h^\alpha,\ \alpha>0$, we have $\mathbb E|\widetilde S-S|\to0$ for **every positive exponent**. Indeed, $w\le2h^{2\alpha}$ and $H_2(w)=O_\alpha(h^{2\alpha}L)$.
- At $\alpha=0$ we have $\sigma=1$, and the coefficient is $1-(1-c)e^{-2}$. For $\alpha<0$, the coefficient approaches 1.
- For $c<1$, the coefficient is preserved if and only if $\sigma(h)\to0$. For $c=1$, every noise level preserves the coefficient.

**Consequences in bits.** Suppose $S/L\to c$ and $\sigma\to0$. Both of the following limits hold in mean absolute error.

$$
\begin{aligned}
\sigma^2 L\to b\in[0,\infty)
&\quad\Longrightarrow\quad \widetilde S-S\longrightarrow 2b(1-c),\\
\sigma^2 L\to\infty
&\quad\Longrightarrow\quad
\frac{\widetilde S-S}{2\sigma^2 L}\longrightarrow 1-c .
\end{aligned} \tag{14}
$$

Indeed, $w=2\sigma^2+O(\sigma^4)$. In the first case the right side of (13) tends to zero, and in the second it tends to zero after division by $wL$. Thus for $c<1$, the scale $L^{-1/2}$ marks the onset of a persistent change measured in bits. For $c=1$, the second line of (14) leaves open whether the absolute difference vanishes. Section 5.3 identifies the quantities that affect the convergence rate.

## 2 Estimates from the common lattice

For the lattice and propagation we use only the estimates at each fixed stage of Part II. We do not need the higher-order wave packet expansion of Part I. We write $\|\cdot\|_2$ for the Hilbert space norm of a wave function, or equivalently the Hilbert–Schmidt norm when we identify a two-particle vector with a kernel. Let $s_j(X)$ denote the singular values in decreasing order.

Let $\phi_i,\psi_j$ denote the input packets with the chosen phases included. Define the output kernel **before normalization** by

$$
T(u,v)=\frac1{\sqrt{N_1N_2}}\sum_{i,j}u_i v_j\,U_h(t)(\phi_i\otimes\psi_j),
\qquad F=T(\mathbf1,\mathbf1)
$$

We use four properties of a single lattice.

1. We have $N_i=n_i K$ and $\log_2 K/L\to1$. By Part II, §§3.1 and 7, each particle's input Gram matrix is $I+O(h^\infty)$ in operator norm. Thus for any phases of modulus one the squared output norm is $1+O(h^\infty)$.
2. For $A_h=|-ih\nabla_1|^2+|x_1|^2$, we have $\operatorname{Tr}(A_h TT^*)\le C_t h^{-2}$ for all phases of modulus one. This is the energy estimate of Part II, Lemma 5.
3. Let $W$ be the one-particle isometry of Part II, §5.1. In $(W\otimes W)T$, replace each evolved packet by its truncated kernel $B_{ij}$, including the chosen phases. Write $G$ for the resulting bilinear sum. Then $\|B_{ij}\|_2\le1$ and $\|(W\otimes W)T-G\|_2\le\varepsilon_h=o(1)$ for all phases of modulus one. With either input label fixed, different values of the other label give kernels with pairwise disjoint supports on each output side.
4. In the original space of particle 1, a common projection $\Pi_h$ works for all phases of modulus one, with $\log_2\operatorname{rank}\Pi_h\le L+o(L)$ and $\|(1-\Pi_h)T\|_2^2\le\tau_h=o(1)$.

### 2.1 Separation of supports, propagation error, and a common projection

**Separation in property 3.** Fix stage $j$ and let $R_h=\sqrt h\,L^2$ be the truncation radius. Hold one input label fixed and vary the label of the other particle $k$. For different parent pairs, Part II, Lemma 1(2) gives positive separation between the parent images on both output sides, while the child displacements are $O_j(h^{a_j})$. For the same parent pair $\pi$, a difference $\Delta u_k$ between children in physical coordinates gives the following separation of the linearized images on each output side $\ell=1,2$.

$$
\left|[D\Phi_t(Z_\pi)]_{\ell k}\Delta u_k\right|
 \ge s_j c_j h^{1/2-\kappa_j}>4R_h .
$$

Here $s_j>0$ is the minimum of the smallest singular values over the four blocks and the finitely many parent pairs, and $c_j,\kappa_j>0$ are the constants in Part II, Lemma 3. The separation holds on both sides for all sufficiently small $h$. We need neither separation when both inputs change simultaneously nor the change in scale used in Part II, §9.

**Approximation in property 3.** In a neighborhood of each parent trajectory, Part II, Lemma 7 bounds the cubic remainder after summing over the children. Only the sum over parent pairs introduces the factor $\sqrt{n_1n_2}$. Outside this neighborhood we factor out half the Gaussian decay and use the bound $C_jh^{-3/2}$ on the relative position density together with $\int_{|r|\le1}|r|^{-2}dr=4\pi$. For the tails in position space and the truncation error at the final time, we can apply the triangle inequality branch by branch. Thus, writing $N=N_1N_2$, we can use the phase-independent error bound

$$
\begin{aligned}
\varepsilon_h={}&C_j t\sqrt{n_1n_2}\,h^{3a_j-1}\\
 &+C_j\sqrt N\left[
 \tfrac th(1+h^{-3/4})e^{-c_j/h^{1-2a_j}}+e^{-c_jL^4}\right]
\end{aligned}
$$

The constants may depend on the stage. Since $1/3<a_j<1/2$ and $N$ grows at most polynomially in $1/h$ at each fixed stage, every term tends to zero.

**Property 4.** Let $E$ be the union of the truncation balls on the side of particle 1. Set $B_E=W^*\mathbf1_E W$ and $\Pi_h=\mathbf1_{[1/2,1]}(B_E)$. The support of $G$ and the inequality $1-\Pi_h\le2(1-B_E)$ give

$$
\begin{aligned}
\|(1-\Pi_h)T\|_2^2
 &\le 2\operatorname{Tr}[(1-B_E)TT^*]\\
 &=2\|(\mathbf1_{E^c}\otimes I)((W\otimes W)T-G)\|_2^2
 \le 2\varepsilon_h^2 .
\end{aligned}
$$

We may therefore take $\tau_h=2\varepsilon_h^2$. The projection and the bound $\operatorname{rank}\Pi_h\le2\operatorname{Tr}B_E$ are common to all choices of phases of modulus one.

### 2.2 A common choice of stages for Parts II and III

Take $\eta_j\downarrow0$ with $a_j=1/3+\eta_j,\ b_j=1/6-2\eta_j$ at stage $j$. Write $k_h=\log_2K,\ d_h=\log_2\operatorname{rank}\Pi_h$. At a fixed stage, $k_h/L\to6b_j$, and Part II, §5.1 gives $\limsup d_h/L\le6(1/2-a_j)$. When choosing $h_j$, impose both the conditions of Part II, Lemma 11 and the following bounds.

$$
\left|k_h/L-(1-12\eta_j)\right|\le\eta_j^2,\quad
d_h/L\le1-6\eta_j+\eta_j^2,\quad \varepsilon_h\le\eta_j .
$$

At a fixed stage, we impose all these conditions, including the separation in property 3, throughout $0<h\le h_j$. We can make the threshold smaller while preserving all the conditions of Part II. Require $h_{j+1}<h_j/2$ and use the interval $(h_{j+1},h_j]$ for stage $j$. The family chosen once in this way realizes the attainable set $[0,1]$ of Part II and satisfies the four properties above. The choice is independent of the phase design and the noise level.

## 3 Separating the mean and the fluctuation

Write $X_i,Y_j$ for the phase multipliers and $\mu=e^{-\sigma^2/2}$ for their common mean. Set $m=\mu^2$, so $q=m^2$. The case $w=0$ is immediate, so assume $w>0$. The standardized variables $u_i=(X_i-\mu)/\sqrt{1-\mu^2}$ and $v_j=(Y_j-\mu)/\sqrt{1-\mu^2}$ have mean zero and unit second absolute moment. Since $\mathbb E X_i^2=\mu^4$, we have $\mathbb E|X_i-\mu|^4=(1-\mu^2)^2(1+2\mu^2)$. Thus the standardized fourth absolute moments are at most 3 for both particles.

$$
\begin{aligned}
B=T(X,Y)&=mF+\sqrt w\,R,\\
R&=\frac{T(u,Y)+\mu T(\mathbf1,v)}{\sqrt{1+\mu^2}}\\
 &=\frac{\mu T(u,\mathbf1)+\mu T(\mathbf1,v)
       +\sqrt{1-\mu^2}\,T(u,v)}{\sqrt{1+\mu^2}}.
\end{aligned} \tag{15}
$$

The fluctuation $R$ has mean zero. This decomposition separates the amplitudes. The next sections estimate their contributions to the entropy.

### 3.1 Covariance and norm

The last three terms in (15) are pairwise uncorrelated, and their squared coefficients sum to 1. When computing the second moments of each term, we can replace $u,v$ by independent multipliers uniform on the unit circle. We use only $\mathbb E u_i=0$, $\mathbb E u_i\overline{u_k}=\delta_{ik}$, the corresponding identities on the other side, and independence between particles. This observation applies to any bilinear map in place of $T$. In particular, for $\rho_R=\mathbb E RR^*$, §2 gives

$$
\operatorname{Tr}\rho_R=1+O(h^\infty),\qquad
\operatorname{Tr}(A_h\rho_R)\le C_t h^{-2},\qquad
\operatorname{Tr}[(1-\Pi_h)\rho_R]\le\tau_h .
$$

The covariance of the two-particle fluctuation vector satisfies

$$
\big\|\mathbb E |R\rangle\langle R|\big\|_{\rm op}\le C/K .
\tag{16}
$$

Indeed, before evolution, at least one factor in the covariance of each term is the equal-weight mixture of $N_i$ packets. By the Gram estimate its operator norm is at most $(1+O(h^\infty))/N_i$. The other factor has bounded operator norm. Unitary evolution preserves this bound.

We also have $\mathbb E|\|R\|_2^2-1|=O(K^{-1/2})+O(h^\infty)$. Replacing the input Gram matrices by the identity costs $O(h^\infty)$ in expectation. Each squared norm and inner product of the terms then factors into one quantity per particle. For particle 1 this is $1$, the sample mean of $u_i$, the sample mean of $|u_i|^2$, or the conjugate of one of these quantities. The same description holds for particle 2. The fourth moment bound gives a root mean square error of $O(N_i^{-1/2})$ for each sample mean. Independence between particles gives the claim.

### 3.2 The fluctuation cannot concentrate in a few leading singular values

Set $M_r(Z)=\sum_{j\le r}s_j(Z)^2=\sup_{\operatorname{rank}P\le r}\|PZ\|_2^2$, taking the supremum over orthogonal projections. For any fixed $0<\delta<1$ and $C_0>0$, we have

$$
r=\lfloor h^{-1+\delta}\rfloor
\quad\Longrightarrow\quad
\mathbb E M_{\lceil C_0r\rceil}(R)=o(1).
\tag{17}
$$

**Proof.** Replace $T$ by $G$ in (15) to obtain $R_G$. Applying §3.1 to the error map gives $\mathbb E\|R-R_G\|_2^2\le\varepsilon_h^2$, where we also apply the local isometries to $R$. This estimate avoids division by $w$ even at small noise levels.

Use the second line of (15). Condition on $Y$ and write $G(u,Y)=\sum_i u_i D_i$. For fixed $i$, the kernels $B_{ij}$ form a direct sum on both sides. Thus with $N=N_1 N_2$ we have

$$
D_i=N^{-1/2}\sum_j Y_j B_{ij},\qquad
\|D_i\|_{\rm op}\le N^{-1/2},\quad
\|D_i\|_2\le N_1^{-1/2}.
$$

In the expansion of $\|Z\|_4^4=\operatorname{Tr}[(ZZ^*)^2]$ for this sum, a term has zero expectation if any index $i$ occurs exactly once. At most $3N_1^2$ index tuples remain, including pairings of terms with the same sign. Applying the operator norm to two factors and the Hilbert–Schmidt norm to the other two bounds each trace in absolute value by $1/(NN_1)$. The fourth moment bound on the multipliers then bounds the expectation by $C/N_2$. The same argument gives $C/N_1$ for $G(\mathbf1,v)$. Consequently,

$$
\mathbb E\|R_G\|_4^4\le C/K,\qquad
\mathbb E M_k(R)\le 2\varepsilon_h^2+2\sqrt{Ck/K}.
$$

The second bound uses the triangle inequality after projection and $M_k(R_G)\le\sqrt{k}\|R_G\|_4^2$. Since $r/K\to0$, this proves (17). □

## 4 Upper bound on the mean entropy

For a positive operator $P$ and a kernel $Z$, write $\mathcal H(P)=-\operatorname{Tr}P\log_2P$ and $\mathcal S(Z)=\mathcal H(ZZ^*)$, allowing traces other than 1. For $p=\|Z\|_2^2>0$ we have $\mathcal S(Z)=p\mathcal S(Z/\sqrt p)-p\log_2 p$. By §2 and Part II, Lemma 5, the entropy after normalization is $O_t(L)$. Therefore $\mathcal S(F)=S+O(h^\infty)$ and $\mathcal S(B)=\widetilde S+O(h^\infty)$.

First, $\mathcal H(\rho_R)\le L+o(L)$. To see this, divide $\rho_R$ by its trace and let $D$ be the rank of the common projection from §2. The mass $p$ outside the largest $D$ eigenvalues is $o(1)$. The normalized spectral tail has energy at most $C_t h^{-2}/p$. As in Part II, Lemma 5, use $u=ph^2$ in the oscillator partition function $(2\sinh(uh))^{-3}$. The full tail contribution is at most $9pL+4p\log_2(1/p)+O_t(p)$. The leading eigenvalues contribute at most $\log_2 D+O(1)$, which proves the claim. If $p=0$, the tail contribution is zero.

Next, $\mathbb E R=0$ implies $\mathbb E BB^*=qFF^*+w\rho_R$. Thus

$$
\begin{aligned}
\mathbb E\mathcal S(B)
 &\le \mathcal H(qFF^*+w\rho_R)\\
 &\le q\mathcal S(F)+w\mathcal H(\rho_R)+H_2(w)+O(h^\infty),\\
\mathbb E\,[\widetilde S-qS-wL]
 &\le w\,o(L)+H_2(w)+O(h^\infty).
\end{aligned} \tag{18}
$$

The first inequality follows from concavity. Both inequalities admit direct proofs in infinite dimensions. The diagonal entries of a positive operator are averages of its eigenvalues with weights given by squared basis overlaps. Their entropy is therefore at least the entropy of the eigenvalues. Choose an eigenbasis of the mean operator and apply concavity to each diagonal entry to get the first inequality. For the second, form the row operator $C=(\sqrt q\,F,\sqrt w\,\rho_R^{1/2})$. The operators $CC^*$ and $C^*C$ share their nonzero eigenvalues. For the latter, retain only the diagonal entries in the union of the eigenbases of the diagonal blocks. This gives the upper bound $\mathcal H(qFF^*)+\mathcal H(w\rho_R)$. Expanding the two terms and using that the original operators each have trace $1+O(h^\infty)$ gives (18). To justify interchanging sums, add a constant multiple of $x$ to $-x\log_2 x$ to make it nonnegative over the bounded spectral range.

## 5 A lower bound for each realization and the error in bits

A bound on the mean leaves room for cancellation between large positive and negative deviations across realizations. We control the negative part of $\widetilde S-qS-wL$ by using the large quadratic increment of entropy away from the few large singular values.

### 5.1 Size of the linear term

Pass from kernels to self-adjoint operators. The operator $A$ below is distinct from the oscillator $A_h$ in §2.

$$
\mathcal D(Z)=\begin{pmatrix}0&Z\\ Z^*&0\end{pmatrix},\quad
A=\mathcal D(mF),\quad C=\mathcal D(B),\quad
C-A=\sqrt w\,\mathcal D(R).
$$

Set $f(x)=-x^2\log_2 x^2$ and $f(0)=f'(0)=0$. The nonzero eigenvalues of $\mathcal D(Z)$ are $\pm s_j(Z)$, so $\mathcal S(Z)=\frac12\operatorname{Tr}f(\mathcal D(Z))$. Define the linear term by

$$
J=\tfrac12\operatorname{Tr}[f'(A)(C-A)]
$$

Then $\mathbb E J=0$ and $\mathbb E|J|\le C_t L\sqrt{w/K}$.

Indeed, for $\lambda_j=s_j(F)^2$ we have $\sum_j j^{1/3}\lambda_j\le C_t h^{-3}$. The $j$th energy of the three-dimensional oscillator is at least $c h j^{1/3}$. The mass in the projection onto the first $j$ oscillator states in increasing energy order is at most the sum of the largest $j$ eigenvalues. Multiply each energy increment by the corresponding tail mass, sum, and apply the energy bound of §2. Hence for $u\ge0$,

$$
\sum_{\lambda_j<2^{-u}}\lambda_j
\le 2^{-u/2}+C_t h^{-3}2^{-u/6}.
$$

Here we split the sum at $j\le2^{u/2}$. Combine this estimate with the total mass bound, multiply by $2u$, and integrate, splitting the integral at $24L$, for example. This gives $\sum_j\lambda_j(\log_2\lambda_j)^2=O_t(L^2)$. Eigenvalues $\lambda_j>1$ contribute a bounded amount. Since $m|\log m|$ is bounded, $\|f'(A)\|_2\le C_t L$. The term $J$ is $\sqrt w$ times a real-linear functional of $R$ with norm at most $C_t L$. Equation (16) and Cauchy–Schwarz give the claim.

### 5.2 The quadratic term from pairs of small eigenvalues

Write $(x_i,e_i)$ for the eigenpairs of $C$ and $(y_j,d_j)$ for those of $A$, including bases of the null spaces. For $|x|,|y|\le2$,

$$
D_f(x,y)=f(x)-f(y)-f'(y)(x-y)
\ge -C_1(x-y)^2.
$$

When $|x|,|y|\le r^{-1/2}$, the lower bound improves to $(\log_2 r-C_1)(x-y)^2$. Indeed, $f''(z)=-2\log_2 z^2-6/\ln 2$ has a locally integrable singularity at zero, and $f'$ is locally absolutely continuous. By §2 all eigenvalues lie in $[-2,2]$ for sufficiently small $h$. We have

$$
\begin{aligned}
\mathcal S(B)-\mathcal S(mF)-J
 &=\tfrac12\sum_{i,j}|\langle e_i,d_j\rangle|^2D_f(x_i,y_j),\\
(x_i-y_j)\langle e_i,d_j\rangle
 &=\sqrt w\,\langle e_i,\mathcal D(R)d_j\rangle .
\end{aligned} \tag{19}
$$

The first line follows by expanding the traces in both bases. The entropy terms converge absolutely, and absolute convergence of the linear term follows from $\|f'(A)\|_2\|C-A\|_2<\infty$.

For real $r\ge1$, retain pairs for which both absolute values are at most $r^{-1/2}$. Let $U_r$ be half the sum of $|\langle e_i,\mathcal D(R)d_j\rangle|^2$ over the excluded pairs. The numbers of excluded rows and columns are each at most $(2+O(h^\infty))r$, since $\|C\|_2^2=2\|B\|_2^2$ and $\|A\|_2^2=2q\|F\|_2^2$. The coarser bound $\lceil8r\rceil$ suffices below. Project separately onto the excluded rows and the excluded columns. Since each singular value occurs twice in the self-adjoint dilation, we obtain

$$
U_r\le M_{\lceil8r\rceil}(\mathcal D(R))
\le2M_{\lceil8r\rceil}(R).
$$

This bound holds for each realization in arbitrary bases. The projections need not be independent of $R$. Hence

$$
\mathcal S(B)-\mathcal S(mF)
\ge J+w\left[(\log_2 r)(\|R\|_2^2-U_r)-C_1\|R\|_2^2\right].
\tag{20}
$$

The factor $1/2$ from passing to self-adjoint operators cancels the factor of 2 in $\|\mathcal D(R)\|_2^2=2\|R\|_2^2$.

### 5.3 Error at a finite stage and comparison of the bounds

**Integrating the leading spectral mass over scales.** Let $k_h=\log_2K$. Choosing a single $r$ in (20) leaves a gap between $\log_2 r$ and $L$. We return to (19) and choose a threshold separately for each pair of eigenvalues. With $u=\max(|x|,|y|)$ we have

$$
D_f(x,y)\ge
\left[\int_0^{k_h}\mathbf1_{\{u\le2^{-s/2}\}}\,ds-C_1\right](x-y)^2 .
$$

Let $a$ be the value of the integral. If $a>0$, then $u\le2^{-a/2}$, so we can take $r=2^a$ in the scalar lower bound of §5.2. If $a=0$, use the lower bound on the whole spectral interval. Substituting into (19) and interchanging the sum and integral of the nonnegative terms yields a lower bound of the form (20) with $(\log_2r)(\|R\|_2^2-U_r)$ replaced by

$$
k_h\|R\|_2^2-\int_0^{k_h}U_{2^s}\,ds .
$$

The final estimate in §3.2 and $\lceil8\cdot2^s\rceil\le9\cdot2^s$ give

$$
\mathbb E\int_0^{k_h}U_{2^s}\,ds
\le 4k_h\varepsilon_h^2+
\frac{C}{\sqrt K}\int_0^{k_h}2^{s/2}\,ds
\le4k_h\varepsilon_h^2+C'.
$$

**Estimates at a finite stage.** Write $D=\widetilde S-qS-wL$, $D_-=\max(0,-D)$, and $x_+=\max(x,0)$. Retain $d_h$ and $\tau_h$ in the upper bound of §4. In the lower bound, use $\mathcal S(mF)\ge q\mathcal S(F)$ and §5.1. This gives

$$
\begin{aligned}
\mathbb E D
 &\le w[d_h-L+9\tau_h L+C_t]+H_2(w)+O(h^\infty),\\
\mathbb E D_-
 &\le C_t L\sqrt{w/K}
 +w[(L-k_h)_++4k_h\varepsilon_h^2+C_t]+O(h^\infty).
\end{aligned} \tag{20a}
$$

In the upper bound, the tail term $p\log_2(1/p)$ is bounded, and the normalization error $O(h^\infty)$ remains of the same order after multiplication by $L$. In the lower bound we used $k_h\mathbb E|\|R\|_2^2-1|=O(1)$ from §3.1. Combining $\mathbb E|D|=\mathbb E D+2\mathbb E D_-$ with §2.2 gives, at stage $j=j(h)$,

$$
\mathbb E|D|\le H_2(w)+C_t L\sqrt{w/K}
+w[24\eta_j L+C_t\eta_j^2L+C_t]+O(h^\infty).
\tag{20b}
$$

Indeed, $d_h\le L$, $L-k_h\le(12\eta_j+\eta_j^2)L$, and $\tau_h=2\varepsilon_h^2\le2\eta_j^2$. This proves (13) uniformly in the phase design and noise level. □

**Accuracy of the change in bits.** The mean absolute error in the first line of (14) satisfies

$$
\mathbb E|\widetilde S-S-2b(1-c)|
\le \mathbb E|D|+wL|S/L-c|+(1-c)|wL-2b|
$$

If $wL\to2b<\infty$, then $H_2(w)=O((\log L)/L)$. We do not specify how quickly $j(h)$ increases or how rapidly the noiseless coefficient and noise scaling approach their limits. The limit therefore gives no accuracy guarantee at a prescribed $h$. The term involving $\eta_j$ in (20b) enters the upper bound obtained by this proof. We have established no positive lower bound on the actual error.

## 6 The role of the assumptions

**Different noise levels on the two particles.** For particle-specific standard deviations $\sigma_1,\sigma_2$, the value of $q$ in (13) is $\exp[-(\sigma_1^2+\sigma_2^2)]$. For noise on just one particle, this gives $e^{-\sigma^2}$. Write $\mu_i$ for the mean of the multipliers on each particle and set $s_i^2=1-|\mu_i|^2$. The last three coefficients in (15) become $s_1\mu_2,\ \mu_1s_2,\ s_1s_2$ divided by $\sqrt w$, and their squared moduli sum to 1. The two coefficients in the second line become $s_1,\mu_1s_2$ divided by $\sqrt w$. Omit terms with zero variance. If $w=0$, each particle acquires only a global phase.

**Non-Gaussian multipliers.** For independent complex multipliers of modulus one with a common mean within each particle, set $m=\mu_1\mu_2,\ q=|m|^2$. In §5.1 use $|m|\cdot|\log |m||$, with value zero at $m=0$. Identical distributions within a particle are unnecessary. Let $B_h$ be the maximum fourth absolute moment of the standardized multipliers among those with positive variance. The proof above applies directly when $B_h=O(1)$. In fact, (13) remains valid when $B_h=o(K)$.

Indeed, for terms with two distinct pairs of indices in §3.2, the expectation of the product of multipliers has modulus at most 1. Only the $N_1$ terms with all four indices equal require the bound $B_h$. Consequently,

$$
\mathbb E\|G(u,Y)\|_4^4
 \le 3/N_2+B_h/(N_1N_2).
$$

The same argument applies to the other particle, so $\mathbb E\|R_G\|_4^4=O(1/K)$ still holds for $B_h=o(K)$. In §3.1 the standard deviation of the sample mean of the squared moduli is now bounded by $\sqrt{(B_h-1)/N_i}$. Hence $\mathbb E|\|R\|_2^2-1|=o(1)$. Adding $w\,o(L)$ to the bound on the negative part in (20a) gives (13). For a uniform result over a family of distributions, require a common rate of decay in $B_h/K\to0$.

**Small correlated errors.** A shift common to all labels is absorbed into the global phase and has zero effect at any strength. For vanishing errors, there is a useful sufficient condition even without independence. For each particle, average the mean squared deviation of the phase multiplier from 1 over its labels. If the square root of this average is at most $\sigma$ for each particle, then

$$
\mathbb E|\widetilde S-S|\le C_t L\sigma .
$$

The Gram estimate and the uniform Lipschitz bound for normalization give an expected norm difference of $O(\sigma)$ between the normalized output kernels. The $\ell^2$ distance between their singular value sequences is bounded by the norm of the kernel difference. To see this, apply the singular value trace inequality to the cross term in the squared distance in finite rank and pass to the limit. For $0\le x\le1$ the right side of $|f'(x)|\le Cx(1+|\ln x|)$ is increasing. Use this bound at both endpoints, the mean value theorem, Cauchy–Schwarz, and the second logarithmic moment from §5.1 to conclude. Thus $\sigma=o(1)$ preserves the coefficient, and for $\sigma=h^\alpha,\ \alpha>0$ the difference in bits also vanishes. Independence matters in the fixed-noise formula (12).

**Scope.** Equation (13) concerns the common lattice of Part II chosen for one observation time. Noise during evolution, compensation after observing a realization, arbitrary center configurations, and six-body systems lie outside this result. Whether the noiseless entropy of a design with $c=0$ stays bounded remains open. Equation (14) determines the difference from that design.

## 7 Independent checks with finite matrices

The [code](noise_checks.py) and [reference output](noise-results.txt) are available. Run `python -B multiscale/noise_checks.py` from the project root. The random seed is 20270101, with 32 trials per setting. At a given size we reuse the same random draws when comparing phase designs and noise levels. We use fresh draws for the changes in bits.

Working modulo an odd integer $n=m_0^2$, map a uniform input by $(x,y)\mapsto(x+y,x-y)$. Multiply particle 1 by $\exp(2\pi i x^2/d)$ with $d=1,m_0,n$. Without noise, two rows separated by $2p$ have nonzero inner product only if $d\mid p$. Rows congruent modulo $d$ coincide, and the others are orthogonal. Thus there are $d$ nonzero eigenvalues, all equal to $1/d$, and $S=\log_2 d$. Holding either input fixed gives a one-to-one map from the other input to each output side. The properties in §2 hold with $K=n,\ L=\log_2 n$ and zero errors, with the dimension $n$ supplying the tail bound in place of the energy estimate.

**Exact mean purity.** Add independent Gaussian errors to both particles and write $\rho$ for the reduced output density matrix. Then

$$
\begin{aligned}
D_n&=(2n-1)/n^2,\qquad
R_{n,d}=\frac{2}{n^2}\sum_{p=1}^{n-1}\cos(4\pi p^2/d),\\
\mathbb E\operatorname{Tr}\rho^2
 &=D_n+(1/d-D_n)e^{-4\sigma^2}
   +R_{n,d}(e^{-6\sigma^2}-e^{-4\sigma^2}).
\end{aligned} \tag{21}
$$

Let $2p,2r$ be the row and column differences of a rectangle in the purity expansion. The terms with $p=0$ or $r=0$ contribute $D_n$. For the other terms, choose the orientation so the deterministic phase factor is $e^{4\pi i pr/d}$. For each particle, the sum of squares of the signed label coefficients is typically 4. Only when $p=\pm r$ do two terms of the same sign coincide and raise the sum to 6. Taking the Gaussian average for both particles and using the noiseless purity $1/d$ gives (21). We checked the formula independently modulo 9 by enumerating the signed coefficients of all $9^4$ rectangles.

**Finite-size differences.** For $n=225$, the first pair of result columns reports $\widetilde S/\log_2 n$ at $\sigma=0.5$. The second pair reports $\widetilde S-S$ in bits at $\sigma=0.5/\sqrt{\log_2 n}$. Each sample entry gives the sample mean and sample standard deviation.

| Noiseless coefficient | Sample ratio | Eq. (12) | Sample change in bits | Eq. (14) |
|---:|---:|---:|---:|---:|
| 0 | 0.4749 ± 0.0150 | 0.3935 | 0.7722 ± 0.0379 | 0.5000 |
| 1/2 | 0.7608 ± 0.0082 | 0.6967 | 0.4983 ± 0.0236 | 0.2500 |
| 1 | 0.9434 ± 0.0032 | 1.0000 | −0.0823 ± 0.0061 | 0.0000 |

For example, at $d=1,\sigma=0.5$ the sample mean purity is 0.3712424 and the exact value is 0.3722049. For entropy, the differences from the limiting values exceed the sample standard deviations. For the intermediate coefficient the changes in bits at $n=25,81,225$ are 0.4652, 0.4991, and 0.4983, respectively, and do not even approach the limit monotonically. These sizes provide no numerical confirmation of convergence. The conclusions for the continuous Newtonian system rest on the analysis in §§2–5.

### 7.1 Comparing population and sample means at finite size

Write $\Delta S=\widetilde S-S$ and $\overline P=\mathbb E\operatorname{Tr}\rho^2$. For each realization, $\widetilde S\ge-\log_2\operatorname{Tr}\rho^2$. Applying convexity of $-\log_2$ then gives a lower bound on the population mean. Within any given output column, distinct rows correspond to distinct input labels for both particles. Thus, writing $\rho_0$ for the noiseless reduced state, we obtain $\mathbb E\rho=q\rho_0+wI/n$. Its eigenvalues are $q/d+w/n$ with multiplicity $d$ and $w/n$ with multiplicity $n-d$. Combining this with concavity of entropy and writing $p=w(1-d/n)$, we get

$$
\begin{aligned}
-\log_2(d\overline P)&\le\mathbb E\Delta S\le U,\qquad U=\mathcal H(\mathbb E\rho)-\log_2 d,\\
U&=H_2(p)+p\log_2((n-d)/d)\quad(d<n),\qquad U=0\quad(d=n).
\end{aligned} \tag{21a}
$$

The lower bound uses (21). For $w>0$ we examine the gap between the upper bound and the population mean divided by the noise weight, $\chi/w=(U-\mathbb E\Delta S)/w$. Let $\overline{\Delta S}$ and $s_\Delta$ be the sample mean and sample standard deviation over $M$ trials. The estimate is $(U-\overline{\Delta S})/w$, and its estimated standard error is $s_\Delta/(w\sqrt M)$.

**Modulus 225, $\sigma=0.5/\sqrt{\log_2 225}$, 32 trials.** We use the same sample as for the change in bits in the preceding table. The lower and upper bounds are analytical bounds on the population mean. Only the last column reports an estimate with its standard error.

| $d$ | Lower bound | Sample mean | Upper bound | Estimate of $\chi/w$ |
|---:|---:|---:|---:|---:|
| 1 | 0.1837 | 0.7722 | 0.8160 | 0.706 ± 0.108 |
| 15 | 0.1586 | 0.4983 | 0.5391 | 0.659 ± 0.067 |
| 225 | −0.1542 | −0.0823 | 0.0000 | 1.328 ± 0.017 |

For the intermediate coefficient, $H_2(p)$ alone is 0.3189 bits. Terms that vanish in the limit can still be substantial at this size. Across all 36 settings the estimates ranged from 0.659 to 1.342. An [independent calculation during review](review-results-III.txt) with different noise levels and random draws (48 trials per setting) gave a range of 0.528 to 1.345. Both ranges describe observed estimates. Equation (21a) gives no confidence interval for the sample mean.

## 8 Prescribing the increase above the noiseless entropy

A [separate note on a finite cyclic model](../log/verification/phase_noise.md) treats errors on just one particle. When the noiseless entropy vanishes, it tunes the mean to any prescribed nonnegative sublogarithmic function. The noise weight called $q$ there is $w$ here. For the continuous system we can prescribe the increase above the noiseless value.

**Corollary.** Fix a noiseless phase design on the lattice of Theorem 1, with $S/L\to c<1$. For any $0\le f(h)=o(L)$ one can choose a common standard deviation $\sigma_h\to0$ for both particles before observing the realization, so that

$$
\mathbb E\left|\widetilde S_{\sigma_h}-S-f(h)\right|\longrightarrow0
\tag{22}
$$

Examples include $f=\log_2 L$ and $f=\sqrt L$. Only the distribution of the added errors changes. The centers, weights and designed phases stay fixed.

**Matching the mean.** Write $D_h(s)=\mathbb E\widetilde S_s-S$. At fixed $h$, continuity and the uniform entropy bound of Part II, Lemma 5, imply continuity of $D_h$, with $D_h(0)=0$. For any fixed $0<\epsilon\le1$, (13) gives

$$
D_h(\epsilon)/L\longrightarrow (1-c)(1-e^{-2\epsilon^2})>0 .
$$

For sufficiently small $h$ there is a root of $D_h(s)=f(h)$ in $[0,1]$. Its least root $\sigma_h$ eventually lies below every fixed $\epsilon$ and therefore tends to zero. We choose a root at each $h$, so neither monotonicity in the noise level nor continuity of $f$ is required.

**Fluctuations across realizations.** Write $x$ for the real vector of all standard Gaussian variables and $g_s(x)$ for the resulting entropy. The bound $|e^{isx_j}-e^{isy_j}|\le s|x_j-y_j|$, equal weights, the Gram estimate and normalization bound the norm of the difference between output kernels by $Cs\|x-y\|/\sqrt K$. The singular-value argument in §6 yields the first inequality below.

$$
\operatorname{Lip}(g_s)\le C_t Ls/\sqrt K,\qquad
\mathbb E|g_s-\mathbb E g_s|\le(\pi/2)\operatorname{Lip}(g_s).
$$

To prove the second, take independent standard Gaussian vectors $X,Y$ and put $Z_u=X\cos u+Y\sin u$. For each $u$, $Z_u$ and its derivative $\dot Z_u$ are independent standard Gaussians. For smooth $g$,

$$
\mathbb E|g(X)-\mathbb E g(X)|
\le\mathbb E|g(X)-g(Y)|
\le\int_0^{\pi/2}\mathbb E|\nabla g(Z_u)\cdot\dot Z_u|\,du
\le\tfrac\pi2\operatorname{Lip}(g).
$$

The last inequality uses the conditional second moment given $Z_u$. For general Lipschitz functions, smooth in finite dimension at each $h$ without increasing the Lipschitz constant and take the limit. Since $L/\sqrt K\to0$, we obtain (22). □

**Accuracy and scope.** If $\liminf f>0$, then $\sigma_h^2\sim f(h)/(2(1-c)L)$. Indeed, (13) and $\sigma_h\to0$ give $f=wL(1-c+o(1))+o(1)$, and the final $o(1)$ is negligible relative to $f$. For errors on only one particle, omit the factor 2 in the denominator. For diverging $f$, choosing the leading term alone guarantees vanishing relative error. Equation (22) uses mean matching to obtain vanishing absolute error. Even when $c=0$, the total entropy agrees with $S+f(h)$ up to vanishing mean absolute error. We make no assumption that the unknown baseline $S$ is negligible.

### References

- [Part II. Varying the divergence coefficient by phase alone in the Newtonian two-body problem](phase.md), §§3–5, 7–8. We use the input separation, energy estimates, truncated kernels, projections, and choice of stages.
- [Part I](law.md), §2.1. Section 5.1 uses its method for estimating the spectral tail from the oscillator energy.
- J. Watrous, [The Theory of Quantum Information, Chapter 5](https://cs.uwaterloo.ca/~watrous/TQI/TQI.5.pdf#page=20), Theorem 5.23, on concavity of entropy in finite dimensions. Section 4 proves the required inequalities directly.
- A. Winter, [Tight uniform continuity bounds for quantum entropies](https://arxiv.org/pdf/1507.07775#page=8), Lemma 15, on continuity under an energy constraint. The two-sided bound on the entropy increment in bits here uses (19).
