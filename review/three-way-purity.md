# Three-body purity bounds uniform over the other two inputs

[日本語原稿](../ja/review/three-way-purity.md) · [Japanese PDF](../ja/output/pdf/three-way-purity.pdf) · [Reproduction checks](three_way_proof_checks.py)

2 January 2027. This note supplements and strengthens the arguments in §§5–8 of the [synthesis](../ja/multiscale/three-way.md). It can be read independently of the [nonresonance supplement](three-way-nonresonance.md).

**Result.** Equation (15) of the synthesis is an exact identity for the quadratic evolution of a single triple of parents. The supremum in (14) can be taken after observing the Gaussian vector. Section 3 checks the original proof with a fixed moment order. We further show that on a layout where the parent triples can be distinguished, the following bound holds for every integer $r\ge1$.

$$
 \boxed{\displaystyle
 \mathbb E B_{a,r}(g)
 \ \le\ \left(\frac{C r\,\Delta_h\ln(eD)}{N_h}\right)^{1/4}+2\tau_h .}
 \tag{P1}
$$

Here $D$ is the number of children per parent and $N_h=n_0D$ is the total number of labels per particle. The factor $\Delta_h$ accounts for the Jacobian of backward propagation, and $\tau_h$ is the norm error from truncating the Gaussian. The constant $C$ is absolute. This removes the factor $P_*=n_0^3$ that counted the parent triples in the original bound. If $\Delta_h\le L=\log_2(1/h)$, the right-hand side tends to zero for $r=o(N_h/L^2)$. In particular, for $r=\lfloor h^{-1+\delta}\rfloor$ with fixed $0<\delta<1$ it is $O(h^{\delta/4-o(1)})$.

## 1. Assumptions and quantifiers

Consider three distinguishable particles of equal mass in three dimensions, with $G=m_i=1$ and a pure product initial state. Fix the observation time $t>0$ in advance. We use the layout in [Part VI, Addendum 2](../ja/multiscale/gaussian-swap.md), §§7–8. For each $h$, a single layout serves for all phases, probability laws, bipartitions and targets.

- At each finite stage choose $n_0$ parents per particle. For every parent triple $\lambda$ the classical trajectory is regular, and the output of any one particle distinguishes the triple. Write $F_\lambda=d\Phi_t(Z_\lambda)$. Require the following maximum to be finite over all triples.
  $$
    A_{\lambda bi}=(F_\lambda^{-1})_{bi}
      =-J_6(F_\lambda)_{ib}^{\mathsf T}J_6,\qquad
    \Delta_h=\max\{1,\max_{\lambda,b,i}|\det A_{\lambda bi}|^{-1}\}
  $$
  Here $J_6=\left(\begin{smallmatrix}0&I_3\\-I_3&0\end{smallmatrix}\right)$. Note the order of input $b$ and output $i$.
- Use the separation and displacement conventions of Addendum 2, (22)–(25). For each parent of a given particle, the synthesis map $E:\mathbb C^D\to L^2(\mathbb R^3)$ has unit-norm columns and satisfies $\|E\|_{\rm op}\le2$. This follows because the inner products of distinct columns have absolute value at most $e^{-L^6/4}$ and $N_h=h^{-1+o(1)}$. At the output, distinct local symbols are also separated by at least $\sqrt h L^3$.
- Add $\Delta_h\le L$ to the conditions for switching stages in Addendum 2, §8.1. We can arrange for the truncation error in §5 to satisfy $\tau_h\le h^2$ and for the error in (12) of the synthesis to satisfy $e_h\le L^{-2}$. With the constants of each stage fixed, the truncation error decays faster than every power and $e_h=O_*(L^{-3})$. In §6 we also bound the oscillator energy of the rescaled parent Gaussian by $L$. In each case it suffices to delay the start of the stage. We may first impose the exchange conditions needed for the lower bound and select the primes at the same finite stage.

**Simultaneous invertibility of all nine blocks.** For distinct initial positions, integrate the variational equations over a short time $u$. For $i\ne b$, put $K=(I_3-3ee^{\mathsf T})/|q_i-q_b|^3$ with $e=(q_i-q_b)/|q_i-q_b|$. The leading terms of the four blocks of the cross derivative, in row order, are $u^2K/2,u^3K/6,uK,u^2K/2$. Each remainder is one order higher. Using $(q,up)$ at both input and output gives

$$
 u^2\begin{pmatrix}1/2&1/6\\1&1/2\end{pmatrix}\otimes K+O(u^3).
$$

The two-by-two matrix has determinant $1/12$ and the eigenvalues of $K$ are in the ratio $1:1:-2$. The self derivative in the original coordinates is $I_6+O(u)$. Conjugating each block according to the scaling law therefore gives an example with nonzero determinants at the prescribed time as well. [Section 6 of the nonresonance supplement](three-way-nonresonance.md) establishes connectedness of the regular domain and real analyticity. Excluding finitely many zero sets gives invertibility for all nine blocks. Moving a parent that occurs in only one of two triples changes only that triple’s output, with invertible derivative. We can thus exclude coincidences of one-particle outputs at the same time. This argument also covers triples that share parents and requires no independence between triples.

**Seminorm.** Set $|x|=\|x\|_2/\sqrt{N_h}$. Weight each label by $x_\ell/\sqrt{N_h}$. Before normalization, denote the output of the true evolution by $T(x)$ and the sum of the quadratic evolutions over parent triples by $T_2(x)$. Across the cut separating particle $i$ from the other two, let the singular values of $Z$ be $s_j$ in decreasing order. Define

$$
 b_{i,r}(Z)=\Big(\sum_{j\le r}s_j^2\Big)^{1/2},\qquad
 \mathcal P_i(Z)=\operatorname{Tr}\rho_i(Z)^2=\sum_j s_j^4,\qquad
 \rho_i(Z)=\operatorname{Tr}_{\ne i}|Z\rangle\langle Z|.
$$

The quantity $b_{i,r}$ is the supremum of the norm after a one-particle projection of rank at most $r$, so it is 1-Lipschitz. Cauchy–Schwarz gives $b_{i,r}^4\le r\mathcal P_i$. Equation (14) of the synthesis reads

$$
 B_{a,r}(u)=\max_i\sup_{|x_b|,|x_c|\le1}
 b_{i,r}(T_2(x))\big|_{x_a=u},\qquad \{a,b,c\}=\{1,2,3\}.
$$

This is measurable as the maximum of a continuous function over a compact set in finite dimensions. Throughout, $g$ is a vector of independent standard complex Gaussian variables with density $\pi^{-1}e^{-|z|^2}$.

## 2. The identity in (15) and its normalization

Set $D_h(q,p)f(x)=e^{ip\cdot(x-q/2)/h}f(x-q)$, $\chi_f(z)=\langle f,D_h(z)f\rangle$ and $d\lambda_h(z)=(2\pi h)^{-3}dq\,dp$. For any trace-class operator $S$ we have

$$
 \int|\operatorname{Tr}(S D_h(z))|^2d\lambda_h(z)=\|S\|_{\rm HS}^2.
 \tag{P2}
$$

For a smooth finite-rank kernel, the trace is the Fourier transform of $S(v-q/2,v+q/2)$ in $v$. Apply Plancherel in $p$. The change of the two remaining variables has unit Jacobian. For the general case, combine uniform convergence under trace-norm approximation with convergence in $L^2$ by (P2). In particular, $\int|\chi_f|^2=\|f\|^4$ and $\|\chi_f\|_\infty\le\|f\|^2$.

Let $U_\lambda$ be the quadratic propagator for one parent triple and denote the embedding into output $i$ by $\iota_i$. Translations of the parents contribute a factor of modulus one. [Weyl covariance for homogeneous quadratic propagation (Combescure–Robert, (4.32), (5.51))](https://arxiv.org/pdf/math-ph/0509027#page=12) gives

$$
 U_\lambda^* D_h(\iota_i z)U_\lambda
   =e^{i\omega_\lambda(z)}\bigotimes_{b=1}^3D_h(A_{\lambda bi}z).
$$

Indeed, forward propagation sends the displacement $w$ to $F_\lambda w$, so backward propagation uses $w=F_\lambda^{-1}\iota_i z$. Set $Z=U_\lambda(\bigotimes_b f_b)$ and apply (P2) to $\rho_i(Z)$ to obtain

$$
 \boxed{\mathcal P_i(Z)=\int\prod_{b=1}^3|\chi_{f_b}(A_{\lambda bi}z)|^2\,d\lambda_h(z).}
 \tag{P3}
$$

Scaling any one input by a scalar multiplies both sides by the fourth power of its modulus. So far the blocks need not be invertible. Equation (P3) does not apply directly to a sum with interference between parent triples or to the true nonquadratic evolution.

## 3. Checking the fixed-order argument in the synthesis

For particle $a$ and parent $\alpha$, set $f_a=E g_\alpha/\sqrt D$. Here $g_\alpha$ is the restriction of $g$ to the $D$ components belonging to this parent. We restore the overall weight $n_0^{-1/2}$ of the parent later. At each displacement write

$$
 H=E^*D_h(z)E,\quad
 m=\operatorname{Tr}H/D,\quad R=(g_\alpha^*Hg_\alpha-\operatorname{Tr}H)/D,\quad
 \chi_{f_a}=m+R .
$$

The quantities $H,m,R$ depend only on the input parent $\alpha$. All integrals below use $d\lambda_h$. Applying (P2) to $EE^*/D$ and to the rank-one operators formed from each pair of columns gives

$$
 \int|m|^2\le4/D,\qquad \int\|H\|_{\rm HS}^2=D^2,\qquad
 \sup_z\|H\|_{\rm HS}^2\le4D,\quad \sup_z\|H\|_{\rm op}\le4.
 \tag{P4}
$$

The last two bounds follow from $\|E\|_{\rm HS}^2=D,\ \|E\|_{\rm op}\le2$. Take the real and imaginary parts of $H$ in the operator sense, namely $(H+H^*)/2,(H-H^*)/(2i)$. Diagonalizing each gives a centered quadratic form with the same law as $\sum_j \lambda_j(|g_j|^2-1)$. In the expansion of its moment of order $2p$, any index appearing only once gives zero on averaging. For each remaining block of size $l\ge2$ use $\sum|\lambda_j|^l\le(\sum|\lambda_j|^2)^{l/2}$. Thus for a fixed integer $p\ge2$ we obtain

$$
 \mathbb E\int |R|^{2p}
 \le C_pD^{-2p}(4D)^{p-1}D^2
 \le C'_pD^{1-p}.
$$

Take the other two inputs with $\|f_b\|,\|f_c\|\le2$ and put $w(z)=|\chi_{f_b}(A_bz)\chi_{f_c}(A_cz)|^2$, suppressing the indices $\lambda,i$. Then $\|w\|_\infty\le256$ and $\int w\le256|\det A_b|^{-1}$. Bound the contribution of $m$ using $\|w\|_\infty$. For the remaining term, each realization satisfies

$$
 \int |R(A_a z)|^2w(z)\,d\lambda_h(z)
 \le |\det A_a|^{-1/p}
       \Big(\int |R|^{2p}\Big)^{1/p}\,
       \|w\|_\infty^{1/p}\|w\|_1^{1-1/p}.
$$

The combined determinant factor is at most $\Delta_h$. Replace the norms of $w$ on the right by their uniform bounds. Then take the supremum, take expectation and apply Jensen’s inequality, in that order. The expected supremum of the purity is at most $C_p\Delta_h D^{-1+1/p}$. This argument never interchanges $\sup\mathbb E$ and $\mathbb E\sup$.

For either of the other inputs, the $\ell^2$ norm of the coefficient vector within each parent is at most one after including the normalization factor. Even summing over parent triples by the triangle inequality therefore gives

$$
 \mathbb E B_{a,r}(g)\le3P_*(C_p r\Delta_h D^{-1+1/p})^{1/4}.
$$

We have $P_*,\Delta_h\le L$ and $D=h^{-1+o(1)}$. For each fixed $\delta$ choose $p>2/\delta$. The expression in parentheses is then $O_p(Lh^{\delta-1/p-o(1)})$, proving the claim in the synthesis. If $p$ grows, we can no longer treat $C_p$ as constant.

## 4. Reducing the loss to a single logarithm

We now prove (P1). The exponential moment of the centered quadratic form gives a bound integrable over all displacements without having to vary the order of the moment.

Take $X=\operatorname{Re}R$ or $\operatorname{Im}R$. Denote the eigenvalues of the corresponding Hermitian matrix by $\lambda_j$. For $|s|\le D/8$ we have $|s\lambda_j/D|\le1/2$. Since $|g_j|^2$ is exponentially distributed with mean one,

$$
 \ln\mathbb E e^{sX}
  =\sum_j[-s\lambda_j/D-\ln(1-s\lambda_j/D)]
  \le s^2\|H\|_{\rm HS}^2/D^2 .
$$

Applying this to both signs and using $e^v-1\le ve^v$ and (P4) gives

$$
 \mathbb E\int(\cosh(sX)-1)\le s^2 e^{4s^2/D}.
 \tag{P5}
$$

The space has infinite measure, so subtracting one before integration is essential. Set $s=\sqrt{D\ln(eD)}/8$ and $u=32\sqrt{\ln(eD)/D}$. We have $\ln(eD)\le D$ and $su=4\ln(eD)$. Whenever $|x|\ge u$, we have $x^2\le C s^{-2}e^{-su/2}(\cosh(sx)-1)$. Hence

$$
 \mathbb E\int X^2\mathbf1_{\{|X|\ge u\}}
 \le C e^{-su/2+4s^2/D}\le C/D .
$$

Let $V_\alpha(z)$ be the sum of the integrands on the left for the real and imaginary parts. For each realization, $|R|^2\le2u^2+V_\alpha$. Bound the constant term using $\int w$. For $|m|^2,V_\alpha$ use $\|w\|_\infty$ and the change of variables given by $A_a$. This yields

$$
 \begin{aligned}
 \mathcal P_i(Z_{\alpha\beta\gamma})&\le
 K_\alpha:=C\Delta_h\left(D^{-1}+u^2+\int V_\alpha\right),\\
 \mathbb E K_\alpha&\le C\Delta_h\ln(eD)/D .
 \end{aligned}\tag{P6}
$$

Here $Z_{\alpha\beta\gamma}$ is the output for a single parent triple when particle $a$ has input $E g_\alpha/\sqrt D$ and the other two particles have arbitrary inputs of norm at most two. **The same $K_\alpha$ works simultaneously for all choices of the other two functions, all parent indices $\beta,\gamma$ and all outputs $i$.** The other two inputs may use information from every parent in $g$.

## 5. Removing the number of parent triples from the bound

For the other two inputs, put $p_\beta=\|x_{b,\beta}\|_2/\sqrt{N_h}$ and $q_\gamma=\|x_{c,\gamma}\|_2/\sqrt{N_h}$ for the weights of the individual parents. Then $\sum p_\beta^2,\sum q_\gamma^2\le1$. Omit terms with zero weight and normalize the remaining coefficient vectors to unit norm within each parent. After synthesis each has norm at most two. Once we absorb the global phase into the output in (P6), the coefficient multiplying that output is

$$
 w_{\alpha\beta\gamma}=n_0^{-1/2}p_\beta q_\gamma.
$$

The parent indices are in the order $a,b,c$. Introduce an auxiliary register on each particle recording the parent triple $\lambda$. Before truncation, form the following tagged version of the quadratic output.

$$
 \widehat T_2(x)=\sum_{\lambda=(\alpha,\beta,\gamma)}
    w_\lambda |\lambda\rangle^{\otimes3}\otimes Z_\lambda
$$

This direct sum is an auxiliary construction for the proof. For general $x$, use the same definition with $g_\alpha$ replaced by $x_{a,\alpha}$. We make no assumption that adding tags preserves the purity of the original sum.

**Comparison with the direct sum.** Apply the local Husimi isometries to each branch of Addendum 2, (25). Before displacement, truncate the common Gaussian to a ball of radius $\sqrt h L^2$ in each particle’s variables and renormalize it. The norm difference for one branch is at most $C_*e^{-c_*L^4}$. The sum of absolute coefficients over all branches is at most $N_h^{3/2}\prod_i|x_i|$. Thus with or without the tags, the truncation error is at most $\tau_h\prod_i|x_i|$, where we may take $\tau_h=C_*N_h^{3/2}e^{-c_*L^4}$.

After truncation the supports of distinct parent triples are disjoint for each particle. The map that appends the corresponding tag on each support is a local isometry. The two truncated states therefore have identical singular values across each cut. Removing both truncations and using the Lipschitz property of $b_{i,r}$ gives

$$
 \big|b_{i,r}(T_2(x))-b_{i,r}(\widehat T_2(x))\big|
 \le2\tau_h\prod_i|x_i| .
 \tag{P7}
$$

**Where purities add.** In the untruncated direct sum with tags, the tags on the other side of the cut eliminate cross terms under the partial trace. The tags on particle $i$ make the reduced operator block diagonal. Thus

$$
 \begin{aligned}
 \mathcal P_i(\widehat T_2)
 &=\sum_\lambda |w_\lambda|^4\mathcal P_i(Z_\lambda)\\
 &\le n_0^{-2}\sum_\alpha K_\alpha
    \Big(\sum_\beta p_\beta^4\Big)\Big(\sum_\gamma q_\gamma^4\Big)
 \le n_0^{-2}\sum_\alpha K_\alpha .
 \end{aligned}
$$

By (P7), for each realization we obtain
$$
 B_{a,r}(g)\le
 \left(r n_0^{-2}\sum_\alpha K_\alpha\right)^{1/4}+2\tau_h|g|.
$$
Using $\mathbb E|g|^2=1$ together with (P6) and Jensen’s inequality gives (P1). This requires neither probabilistic independence between parent triples nor a spread of the other inputs over multiple parents. The last inequality still holds when each of the other two inputs concentrates its entire mass on a single parent. There is no factor $r^{1/4}$ multiplying the truncation error.

**One-particle purity of the full three-body state.** The same comparison works for $\mathcal P_i^{1/4}$. This is the Schatten 4-norm of the operator obtained by matricizing the state across cut $i$. The triangle inequality and $\|Z\|_{S_4}\le\|Z\|_{S_2}=\|Z\|$ imply that it is 1-Lipschitz. Thus for $x_a=g$ the unnormalized quadratic output satisfies
$$
 \boxed{\displaystyle
 \mathbb E\max_i\sup_{|x_b|,|x_c|\le1}\mathcal P_i(T_2(x))
 \le C\frac{\Delta_h\ln(eD)}{N_h}+C\tau_h^4.}
 \tag{P7a}
$$
Indeed, the fourth root of the purity is at most $(n_0^{-2}\sum_\alpha K_\alpha)^{1/4}+2\tau_h|g|$, and $\mathbb E|g|^4=1+1/N_h$. For the true output $T$, equation (12) of the synthesis, checked in the next section, lets us add $Ce_h^4$ to the right-hand side. However, $e_h^4$ can exceed $1/N_h$. For the mass in the largest Schmidt coefficients, we return to the true evolution after applying (P1).

## 6. True evolution and the error up to (16)

This section checks the scope of (12)–(13) in the synthesis. We need uniformity over arbitrary complex vectors with $|x_i|=1$.

**Propagation.** The input Gram matrix for each particle is $I+O(h^\infty)$. Denote the $\ell^2$ norm of the product coefficients for each parent triple by $u_\lambda$. Then $\sum u_\lambda^2=\prod_i|x_i|^2$. The $\ell^1$ norm for one triple is at most $D^{3/2}u_\lambda$. Near the parent trajectory in Addendum 2, §7.2, the Taylor remainder on the position ball of radius $O_*(h^{1/3}/n)$ is $O_*(h/n^3)$. Summing the state within the triple first gives norm $O(u_\lambda)$ by unitarity of quadratic propagation. Outside the ball we can use Gaussian decay branch by branch. Since $|x_i-x_j|^{-2}$ is locally integrable in three dimensions, the exponential absorbs the polynomial losses at each fixed stage even in the presence of the singular terms. Duhamel’s formula introduces one division by $h$. Using $\sum u_\lambda\le\sqrt{P_*}\prod|x_i|$ gives
$$
 \|(T-T_2)(x)\|\le e_h\prod|x_i|,\quad
 e_h\le C_*\sqrt{P_*}
 \big(n^{-3}+h^{-1}D^{3/2}e^{-c_*h^{-1/3}/n^2}\big).
$$
At a fixed stage $n$ is proportional to $L$. The remainder inside the ball incurs no loss from the number of branches.

**Approximating the entropy.** In rescaled coordinates $x/\sqrt h$, we chose the common Gaussian of each parent triple so that the expectation of the one-particle oscillator $-\Delta+|x|^2$ is at most $L$ for each particle and triple. Projecting each particle onto energies at most $L^3$ loses a total mass of at most $3/L^2$ over the three particles. Each local dimension is $O(L^9)$. After applying the local Husimi maps, truncating and renormalizing, the norm error for one triple remains $O(1/L)$. These operations cannot increase the local ranks. A given local symbol always uses the same displacement, and distinct input triples differ in at least one output symbol. Hence the approximation errors of the branches after truncation also add orthogonally. The bounds on the number of one-particle symbols in Addendum 2, (22) and (30), give an approximation to the true normalized state at distance $O(1/L)$, with rank across each cut bounded by

$$
 R_*\le C P_*\,2^{(1-\eta)L} L^9
$$

Here $\eta$ is the positive loss at each stage of Addendum 2.

Let $\lambda_j$ be the eigenvalues of the true reduced state. Beyond rank $R_*$ the mass $v$ is $O(L^{-2})$. The parent norms are $\le L$. Together with input separation and Gaussian overlaps, this gives an $O(L^2)$ bound on initial second moments for arbitrary coefficient vectors. By Hardy’s inequality and conservation of energy, the root-mean-square momentum $B$ satisfies $B^2/2-CB/h\le O(L^2)$. Integration in time gives a bound of $O_t(h^{-1})$ for position as well. The same Gibbs estimate as in Addendum 2, (28), therefore bounds the conditional entropy of the tail by $9L+3\log_2(1/v)+O_t(1)$. When $v=0$ the contribution is zero. For the leading eigenvalues, use $\lambda_j\le1/j$ and relative entropy with respect to the distribution obtained by normalizing the weights $1/j$. Since $\log_2\sum_{j\le R_*}1/j=O(\log L)$ and $[\log_2 R_*-L]_+=O(\log L)$, we obtain

$$
 C_{i,h}(x)=1-\int_0^1 b_{i,\lfloor h^{-s}\rfloor}(T(x))^2\,ds
     +O_t(\ln L/L).
 \tag{P8}
$$

Indeed, after normalization one minus the integral equals $\sum_j\lambda_j\min(1,\log_2 j/L)$. The error due to normalization is $O(h^\infty)$. This quantitative estimate uses the slow switching of §1. The choice of precision $1/j$ in the synthesis also gives the required $o(1)$.

**Passing to arbitrary laws.** Under $Q$ reveal the unit-modulus phase vectors $X$ one particle at a time, and let $m_{a,\ell}$ be the conditional mean of each component just before it is revealed. Set $U_a=X_a-m_a$ and $q=\prod_a|m_a|^2$. For $q>0$ put $Y_a=m_a/|m_a|$. For $q=0$ choose any vectors satisfying $|Y_a|=1$.

The real and imaginary parts of $U_a$ are each martingale differences in $[-2,2]$. Bound a convex function by the chord joining its values at the endpoints of the interval. Taking conditional expectations from the last component backward gives a comparison with twice a vector of independent symmetric signs. Each replacement preserves convexity in the remaining variables. Holding the signs fixed and applying Jensen’s inequality to absolute values of standard real Gaussians gives the factor $\sqrt{\pi/2}$. Averaging over independent imaginary parts to pass from standard real to standard complex Gaussians gives a further factor $\sqrt2$. Applying the triangle inequality to the two components yields

$$
 \mathbb E_Q B_{a,r}(U_a)\le4\sqrt\pi\,\mathbb E B_{a,r}(g).
$$

By trilinearity, replace $X_a$ by $m_a$ one vector at a time. The other two vectors have normalized norms at most one. Thus the values of $b_{i,r}$ for the two true outputs differ by at most $\sum_a B_{a,r}(U_a)+2e_h$. Both true outputs have uniformly bounded norm, so the same estimate up to a constant holds for the difference of squares. The identity $T(m)=\sqrt q\,T(Y)$ holds even when $q=0$.

Put $a_h=\Delta_h\ln(eD)/N_h$. For each $s$ apply (P1) with $r=\lfloor h^{-s}\rfloor$. The difference of squares also has a constant upper bound.
$$
 \int_0^1\min\{1,(a_hh^{-s})^{1/4}\}\,ds
 \le\frac{4+\ln_+(a_h/h)}{\ln(1/h)},\qquad
 \ln_+v=\max\{0,\ln v\}.
$$
On the interval where $a_hh^{-s}\le1$ we integrated the exponential, and on the remaining interval we used its length. Combining this with (P8) yields

$$
 \boxed{\displaystyle
 \sup_Q\mathbb E_Q\|C_h(X)-(1-q)\mathbf e-qC_h(Y)\|_\infty
 \le C_t\frac{\ln L+\ln_+(1/(hN_h))}{L}=o(1).}
 \tag{P9}
$$

Here $\mathbf e=(1,1,1)$. The last equality follows from $N_h=h^{-1+o(1)}$. Since we have not fixed the rate of loss in $hN_h$, we do not claim a uniform bound of $O(\ln L/L)$. A law conditioned on a rare event may be chosen as $Q$ from the outset. Equation (P9) quantifies (16) of the synthesis without using the exchange lemma.

## 7. Tests with weaker assumptions

For a single input $a$ and cut $i$, the proof only requires invertibility of $A_a$ and of at least one of the other two blocks. No uniform conclusion holds in the singular case. The following linear symplectic models have one parent per particle, separated inputs and $a=i=1$.

1. If $F=I_{18}$ then $A_a=I_6$, but both other blocks vanish. Choosing one unit-norm packet for each of the other two particles gives a product output.
2. Let $F=O\otimes I_6$, where the rows of $O$ are $(0,1,1)/\sqrt2,\ (1,0,0),\ (0,-1,1)/\sqrt2$. Both other blocks are invertible, but $A_a=0$. Give each of the other two particles a single Gaussian of the same width. Orthogonal mixing of the two preserves the Gaussian product form, and input 1 passes directly to output 2.

In both cases $b_{1,1}=\|Eg/\sqrt D\|\to1$ holds in mean as well. Indeed, the input Gram matrix is $I+o(1)$ and $\|g\|_2^2/D\to1$. These examples rule out an extension to arbitrary symplectic matrices. They fall outside the full-measure set of Newtonian layouts at the prescribed time. We make no claim that every individual singular block poses an obstruction.

The [verification code](three_way_proof_checks.py) and [output](three-way-proof-results.txt) accompany this note. On each spatial axis we mix the three particle positions by $y=Bx$ and the momenta by $B^{-\mathsf T}$. In the tensor product over the three axes, one of the other particles uses conjugate coefficients and the other selects the single packet with the largest coefficient in modulus. We computed the reduced state directly from the unnormalized wave function using 36-point Gauss–Hermite quadrature in each variable. Over nine cases the maximum discrepancy between the resulting purity and the displacement integral (P3) was below $2.14\times10^{-14}$. Substituting forward for backward propagation gave a maximum discrepancy of about $0.705$. In a finite Weyl system we checked the integral in (P5) against the moment-generating function of the exponential distribution. We also checked the sum of fourth powers for the direct sum in 24 cases. Reproduction requires Python, NumPy and SymPy.

Equations (P3)–(P9) address the supremum inside the expectation and the limit $h\downarrow0$ analytically, separately from the finite computations. Expert peer review and formal verification are pending.
