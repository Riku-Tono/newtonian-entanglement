# Multiscale laws for entanglement divergence II. Varying the divergence coefficient by phase alone in the Newtonian two-body problem

Revised manuscript, January 1, 2027

## 1 Main theorem and two configurations

Consider two initial states with the same wave packet centers and weights for each particle. How much can the subsequent entanglement change if we vary only the phase of each packet? We construct an example in which the coefficient of logarithmic divergence of entanglement ranges from 0 to 1 even though the difference between the initial Husimi probability measures vanishes faster than any positive power of $h$.

**Setting.** Consider two distinguishable particles in three dimensions. Both masses and the gravitational constant are equal to 1. We take $0<h<1$ to be dimensionless and use base 2 for logarithms and entropies. Write $L=\log_2(1/h)$. On $L^2(\mathbb R^3)\otimes L^2(\mathbb R^3)$, define

$$
H_h=-\frac{h^2}{2}(\Delta_1+\Delta_2)-\frac{1}{|x_1-x_2|},
\qquad U_h(t)=e^{-itH_h/h}.
$$

We retain the Newtonian potential at all distances. The initial state is a normalized pure product $\Psi_h=\psi_{1,h}\otimes\psi_{2,h}$. Let $\rho_1$ be the reduced density operator of $U_h(t)\Psi_h$ on particle 1, and set $S_1(h,t)=-\operatorname{Tr}\rho_1\log_2\rho_1$.

For a single particle with $z=(q,p)\in\mathbb R^6$, let

$$
g_z^h(x)=(\pi h)^{-3/4}e^{-|x-q|^2/(2h)+ip\cdot(x-q)/h},
\qquad d\nu_h(z)=(2\pi h)^{-3}dz .
$$

Set $Q_\psi(z)=|\langle g_z^h,\psi\rangle|^2$ and call $Q_\psi d\nu_h$ the Husimi probability measure. Partition the initial Husimi measurement space for particle $i$ into half-open cubes of side $h^\alpha$. Let $X_i^\alpha$ denote the index of the measured cell and write $f_{i,h}(\alpha)=H(X_i^\alpha)/L$, where $H$ is the Shannon entropy and $0\le\alpha\le1/2$. Whenever the limit exists, write $f_i(\alpha)=\lim_{h\downarrow0} f_{i,h}(\alpha)$.

**Main theorem (attaining the entire interval by phase alone).** Fix any one time $t>0$. For this $t$ we can choose, once and for all, a family of finite sets of centers $z_{i,\ell}(h)$ with equal label weights $1/N_i(h)$ for each particle. For each particle set

$$
\widetilde\psi_{i,h}=N_i^{-1/2}\sum_{\ell=1}^{N_i}\epsilon_{i,\ell}\,g^h_{z_{i,\ell}},
\qquad \psi_{i,h}=\widetilde\psi_{i,h}/\|\widetilde\psi_{i,h}\|,
\qquad |\epsilon_{i,\ell}|=1
$$

Then the following three conclusions hold simultaneously.

1. For every choice of phases, the initial joint Husimi probability measure converges weakly to the standard Gaussian on $\mathbb R^{12}$, and its second moments converge as well. The total variation distance between the initial measures for any two choices of phases is $O(h^\infty)$.
2. For both particles, $f_{i,h}(\alpha)\to6(\alpha-1/3)_+$. Convergence is uniform in the scale and the phases. Here $x_+=\max(x,0)$.
3. With the same centers and weights, the set of attainable values of $\lim_{h\downarrow0} S_1(h,t)/L$ is **$[0,1]$**. For each $c\in[0,1]$, we vary only the phases of the individual particles as functions of $h,c$. Each phase depends only on its own particle's label.

### 1.1 Outline of the proof and comparison theorem

Here $O(h^\infty)$ means $O(h^A)$ for every $A>0$. The fixed weights are the squared moduli of the amplitudes before normalization. The normalization factors and Husimi probability measures may differ at finite $h$.

For each particle, we construct the centers from finitely many “parents” approximating a Gaussian distribution, with many “children” placed very close to each parent. For each pair of parents we follow one classical trajectory and use the quadratic evolution around it to approximate the entire sum over children at once. The order of summation is essential for controlling the error from the cubic remainder.

- **Preparation P.** Align the phases of the Weyl displacements from each parent. After quadratic evolution, decompose the sum into a small number of products of local operators to bound the Schmidt rank.
- **Preparation R.** Choose phases independently for each label of each particle. Average a fourth-degree expression to show that a small number of Schmidt coefficients cannot carry appreciable mass.
- **Preparation D.** In the comparison theorem only, slightly enlarge the child displacements of particle 2. This makes the output labels distinguishable on either side.

**Comparison theorem (a different profile).** Under the same assumptions, there also exists a configuration with the common profile

$$
f_1(\alpha)=f_2(\alpha)=6\min\{(\alpha-1/3)_+,1/12\}. \tag{8}
$$

In this case there is a single lattice on which P gives coefficient 0 and R gives $1/2$. The attainable set on that lattice is $[0,1/2]$. In D, multiplying the child displacements of particle 2 by $\beta_h\to1$ gives coefficient 1 for every choice of phases. If we also allow interpolation of the scale factor, we can realize every value in $[0,1]$ while preserving this profile.

**Relation between the proofs.** Sections 2–7 establish the common lemmas, and §8 completes the main theorem. Only §9 uses the additional condition for D that separates all labels on each output side. Equations (8)–(11) retain their numbering from the first draft. Both proofs are independent of the propagation estimates and entropy formulas in the earlier manuscript and Part I.

Throughout, we fix a stage before taking $h\downarrow0$. We denote constants within a stage by $C_*,c_*>0$ and errors by $O_*(\cdot)$. These may vary from line to line. Section 7 ensures uniformity across stages.

## 2 Choosing the parent trajectories and the integer lattice

### 2.1 Making all four derivative blocks invertible for every parent pair

Let the classical flow $\Phi_s$ be the solution map for $\dot q_i=p_i,\ \dot p_i=F_i(q)=-\nabla_{q_i}V(q)$, with $V(q)=-1/|q_1-q_2|$. We call a trajectory regular if it has neither a collision nor a finite-time blowup over the time interval in question.

**Lemma 1.** For each particle choose $n_i$ distinct candidate parents of equal weight. Denote the full collection by $x$, a pair of parents by $\pi$, and its initial point by $x_\pi$. By perturbing the candidates arbitrarily little and choosing an auxiliary time $\tau$ arbitrarily close to $t$, we can find an open box of values $(x,\tau)$ satisfying both conditions below.

1. Every parent pair is regular from $0$ to $\tau$. All four $6\times6$ particle blocks of the derivative $S_\pi=D\Phi_\tau(x_\pi)$ of the classical flow $\Phi_\tau$ are invertible.
2. Distinct parent pairs have distinct final centers even when we observe only particle 1 or only particle 2.

**Proof.** For the relative position $r=q_1-q_2$ and velocity $v=p_1-p_2$, the quantities $\ell=r\times v$ and $E=|v|^2/2-2/|r|$ are conserved. When $\ell\ne0$, the inequality

$$
E\ge \frac{|\ell|^2}{2|r|^2}-\frac{2}{|r|}
$$

rules out collisions and bounds the speed. The center of mass moves freely, so the trajectory is regular for all time. The condition $\ell\ne0$ for all finitely many parent pairs simultaneously is open and dense.

Let $\Omega$ be the open set where all pairs are regular between $0$ and $\tau$. We include $\tau=0$ and small negative times, with no restriction on angular momentum. The set $\Omega$ is connected because we can first shrink $\tau$ to 0 and then move the initial points while avoiding finitely many collision planes of codimension 3. The flow and its derivative with respect to the initial data are real analytic on this set.

At time 0 the diagonal blocks are identity matrices. For the off-diagonal blocks set $u=r/|r|$ and $B=|r|^{-3}(I-3uu^\top)$. Successive integration of the variational equations $\delta\dot q=\delta p,\ \delta\dot p=DF(q)\delta q$ gives

$$
\begin{pmatrix}
\tau^2 B/2+O(\tau^3)&\tau^3 B/6+O(\tau^4)\\
\tau B+O(\tau^2)&\tau^2 B/2+O(\tau^3)
\end{pmatrix}.
$$

The matrix $B$ is invertible, and the leading term of the determinant is $\tau^{12}(\det B)^2/12^3$. Thus none of these determinants vanishes identically. The difference of the outputs on either side for two distinct parent pairs cannot vanish identically either. Differentiating with respect to the variables of a parent present in just one pair gives one of the blocks above, up to sign. Avoiding finitely many analytic zero sets yields an open box in the desired neighborhood. □

### 2.2 Spaces whose dimension grows little under multiplication by derivative entries

Fix $0<\eta<1/24$. Collect the entries of all $S_\pi$ into $\Theta$. The monomials of total degree at most $n$ in these entries, viewed **as functions**, span a rational vector space $V_n$. Write $d_n=\dim_{\mathbb Q} V_n$. Include the constant 1. Since there are finitely many entries at each stage, $d_n$ is bounded above by a polynomial. Thus we can arrange that

$$
m=d_n,\qquad m'=d_{n+1}<(1+\eta)m
$$

for arbitrarily large $n$. Otherwise $d_n$ would grow exponentially. Extend a rational basis $v_1=1,\ldots,v_m$ of $V_n$ to a basis $v_1,\ldots,v_{m'}$ of $V_{n+1}$. Multiplication by any derivative entry sends $V_n$ into $V_{n+1}$. The monomial construction draws on [real interference alignment by Motahari et al.](https://arxiv.org/abs/1001.3403).

**Lemma 2 (choice of point).** There is a point in the open box of Lemma 1 at which the values of the list $w=(v_1,\ldots,v_m)$ of length $s=m$ satisfy

$$
|k\cdot w|\ge c_*\,\|k\|_\infty^{-(s-1+\eta)}
\qquad (0\ne k\in\mathbb Z^s). \tag{9}
$$

For the comparison theorem we can introduce an independent variable $1<\beta<1+\eta$ and simultaneously impose (9) on the list $(v_1,\ldots,v_{m'},\beta v_1,\ldots,\beta v_{m'})$ of length $s=2m'$.

**Proof.** We first pass from rational to real linear independence of functions. Take a point with $\tau=0$, all parent positions at distinct integer points on the first coordinate axis, and all velocities zero. Each distance is a positive integer, and the force and all its spatial derivatives have rational values. Differentiating the equations of motion shows that all Taylor coefficients of $S_\pi$ in time and the initial variables are rational as well.

Thus the real linear relations among finitely many monomials form the kernel of a matrix of rational Taylor coefficients. Since the number of columns is finite, finitely many rows span its row space. The real kernel is therefore the real span of the rational kernel. Analytic continuation on $\Omega$ shows that the basis functions are linearly independent over the reals on every open box. For the extended list it suffices to separate the constant and linear terms in $\beta$.

### 2.3 Applying a metric theorem and returning to the prescribed time

We use the following consequence of [Kleinbock–Margulis, Theorem A](https://arxiv.org/pdf/math/9810036#page=3). For almost every $y\in\mathbb R^d$ on a real analytic nondegenerate submanifold and every $\eta>0$, the inequality

$$
|p+q\cdot y|<\|q\|_\infty^{-(d+\eta)},
\qquad p\in\mathbb Z,\quad 0\ne q\in\mathbb Z^d
$$

has only finitely many solutions. This is ordinary extremality, which follows from the strong extremality in that theorem. The exponent is $d(1+\eta/d)$.

Consider each map obtained by removing the leading 1 from a list. The set where each map has maximal rank is open and dense. We can restrict to a small open box where all the maps we need have constant rank. By the constant rank theorem we can locally treat the image as an embedded analytic submanifold. No open part of it lies in an affine hyperplane, since this would contradict the real linear independence proved above. Analyticity therefore implies that at each point the derivatives up to some finite order span the ambient space, giving nondegeneracy. Local product coordinates and Fubini's theorem show that the preimage of any null set on the image is also null.

Set $d=s-1$ and $k=(p,q)$. Also exclude the countably many zero sets where a nontrivial integer relation holds exactly. Absorb the finitely many exceptions into the constant and use $\|q\|_\infty\le\|k\|_\infty$ to obtain (9). The cases $q=0$ and $s=1$ are immediate. We can choose the same point for all the finitely many lists required. □

**Time rescaling.** After choosing the point, fix $\tau$ and apply the map

$$
\lambda=(t/\tau)^{2/3},\qquad C(q,p)=(\lambda q,\lambda^{-1/2}p)
$$

to each particle. We also write $C$ for its direct sum over both particles. Substituting $q'(s)=\lambda q(s/\lambda^{3/2})$ into Newton's equations and differentiating with respect to the initial point gives

$$
\Phi_t(Cx_\pi)=C\Phi_\tau(x_\pi),\qquad
D\Phi_t(Cx_\pi)C=C S_\pi .
$$

The physical parent pair is $Z_\pi=Cx_\pi$. Apply the same $C$ to the child displacements. We can compute the linearized output using $S_\pi$ and rescale afterward. We use $C$ only for the coordinates of the centers. The quantum state itself requires no such transformation. Taking $\tau\to t$ as the stages progress gives $C\to I$.

## 3 Common initial distribution and information at all scales

### 3.1 Lattice spacing and approximate orthogonality uniform in the phases

At a fixed stage assume

$$
1/3<a<1/2,\qquad b>0,\qquad
\kappa=1/2-a-b(1+\eta/m)>0
$$

Let $M$ be the positive odd integer nearest to $h^{-b/m}$. At each parent define the displacement set in one coordinate by

$$
\mathcal C_h=\left\{\frac{h^a}{M}\sum_{\ell=1}^m k_\ell v_\ell
\ \middle|\ k_\ell\in\mathbb Z,\ |k_\ell|\le(M-1)/2\right\}
$$

Around each parent $z$ of each particle add displacements $u\in C\mathcal C_h^6$. In §9 we replace $u$ by $\xi u$ for particle 2 only, allowing $1\le\xi\le\beta$. On the common lattice we always take $\xi=1$.

**Lemma 3.** Each parent has $K=M^{6m}$ children, particle $i$ has $N_i=n_iK$ labels in total, and there are $N=N_1N_2$ label pairs. The width in each coordinate is $O_*(h^a)$, and distinct single-particle centers are separated by at least $c_*h^{1/2-\kappa}$.

**Proof.** Differences between coefficients are integers of magnitude at most $M$. By (9) the spacing between distinct values in a given coordinate is at least

$$
c_* h^a M^{-(m+\eta)}\ge c_*' h^{a+b(1+\eta/m)}
$$

Fixed coordinate scale factors can be absorbed into the constant in the lower bound. Distinct parents are a positive distance apart at a fixed stage, and the width of each cluster of children tends to zero. Thus all spacings are at least $\sqrt h L^3$ for sufficiently small $h$. □

Gaussian integration gives

$$
|\langle g_z^h,g_w^h\rangle|=e^{-|z-w|^2/(4h)},\qquad
\int|\langle g_y^h,g_z^h\rangle\langle g_w^h,g_y^h\rangle|\,d\nu_h(y)
=e^{-|z-w|^2/(8h)} .
$$

Since the number of labels is at most polynomial in $1/h$, even the sum of all cross terms is $O_*(h^\infty)$. For each particle $\|\widetilde\psi_{i,h}\|^2=1+O_*(h^\infty)$. In total variation the Husimi probability measure is within $O_*(h^\infty)$ of the distribution obtained by choosing a center uniformly and adding independent $\mathcal N(0,hI_6)$ noise. The same conclusion holds for the integral of the absolute difference weighted by a polynomial of degree at most two, again by Gaussian integration. All bounds are uniform in the phases.

### 3.2 Upper and lower bounds from cell probabilities

**Lemma 4.** At a fixed stage, uniformly in all phases and scales,

$$
\left|f_{i,h}(\alpha)-6\min\{b,(\alpha-a)_+\}\right|
\le 6b\eta/m+o_*(1).
$$

Moreover, the initial Wehrl entropy $W_i=-\int Q_{\psi_{i,h}}\log_2 Q_{\psi_{i,h}}\,d\nu_h$ satisfies $W_i/L=6b+o_*(1)$.

**Proof.** Fix a parent and first consider a single coordinate of the center before adding noise. The number of occupied cells is at most the smaller of $M^m$ and $C_*(1+h^{a-\alpha})$. By the spacing in Lemma 3, a cell of width $h^\alpha$ contains at most $1+C_* h^{\alpha-a} M^{m+\eta}$ points. Thus

$$
p_{\max}\le\min\{1,M^{-m}+C_*h^{\alpha-a}M^\eta\}.
$$

Let $D$ be the number of occupied cells. Using $-\log_2 p_{\max}\le H\le\log_2 D$ and $m\log_2 M=bL+O_*(1)$, we find that the entropy in one coordinate can fall below the target by at most $\eta\log_2 M+O_*(1)$ and exceed it by at most $O_*(1)$. The six coordinates are independent conditional on the parent. Removing the conditioning changes the entropy by at most $\log_2 n_i$.

The standard deviation of the noise is at most the cell width, so the difference between the cell indices before and after adding noise has bounded second moment. Adding independent noise uniform on the unit cube to an integer vector gives a differential entropy equal to the original discrete entropy. Since the Gaussian maximizes entropy at fixed covariance, the entropy of the index difference is $O(1)$.

Next, couple the cell indices of the actual measurement and of the mixture so that they disagree with probability $u=O_*(h^\infty)$. Either index $X$ satisfies $\mathbb E|X|^2\le C_*h^{-1}$. Applying the same noise argument on the disagreement event $F$ gives

$$
uH(X\mid F)\le 3u\log_2\!\left(C_*/(uh)\right)=o_*(1).
$$

On agreement, each index determines the other, so the absolute difference of the entropies is bounded by this term plus the binary entropy. This also covers countably many cells.

Finally, at most one center is within distance $\sqrt h L^3/2$ of any measurement point. The inner product formula in §3.1 gives $\sup Q_{\psi_{i,h}}\le(1+o_*(1))/N_i$. On the other hand, each cell of width $\sqrt h$ has $\nu_h$-volume $(2\pi)^{-3}$. By Jensen's inequality,

$$
\log_2 N_i-o_*(1)\le W_i\le H(X_i^{1/2})+\log_2((2\pi)^{-3}).
$$

Here we use $H(X_i^{1/2})\le\log_2 N_i+O_*(1)$, obtained from the entropy of the center label before adding noise and the preceding estimates for the noise and cross terms. □

## 4 Lemmas on exact evolution and entropy

### 4.1 Energy of the exact state and the tail of the Schmidt coefficients

**Lemma 5.** Consider the states in this paper with uniformly bounded initial $\langle |x|^2+|\widehat P|^2\rangle$. Write $\widehat P=-ih\nabla$ and $x=(x_1,x_2)$. Let $\lambda_j$ denote the eigenvalues of the reduced density operator of the exact output in decreasing order, and set $p_r=\sum_{j>r}\lambda_j$. For every integer $r\ge1$,

$$
(1-\textstyle\sum_{j\le r}\lambda_j)\log_2(r+1)
\ \le\ S_1\ \le\ \log_2 r+9p_rL+O_t(1).
$$

If a vector of rank at most $r$ approximates the state with norm error $\varepsilon$, then $p_r\le\varepsilon^2$. For fixed $h$, if the initial state is norm-continuous in the phases or scale factor, then $S_1$ is continuous as well.

**Proof.** The three-dimensional Hardy inequality in relative coordinates gives $\|V\psi\|\le C\|\widehat P\psi\|/h$ for $V(x)=-|x_1-x_2|^{-1}$. At fixed $h$, the relative bound of $V$ with respect to the kinetic energy is zero, so the Kato–Rellich theorem gives $D(H_h)=H^2(\mathbb R^6)$. The initial energy is bounded above. By energy conservation, $M_s=\|\widehat P U_h(s)\Psi_h\|$ satisfies $M_s^2/2\le C+CM_s/h$. Thus $M_s=O(h^{-1})$. The growth rate of the root mean square position is at most $M_s$. Indeed, take bounded smooth truncations of $|x|$ with gradient of norm at most 1, differentiate the expectation of their squares, apply Cauchy–Schwarz, and pass to the limit. Hence

$$
A_h=|\widehat P_1|^2+|x_1|^2,\qquad
\operatorname{Tr}(\rho_1 A_h)\le C_t h^{-2}.
$$

For $p=p_r>0$, the normalized spectral tail $\sigma$ satisfies $p\sigma\le\rho_1$. The oscillator partition function is $Z(u)=(2\sinh(uh))^{-3}$. The Gibbs variational inequality with $u=ph^2$ gives

$$
S(\sigma)\le\frac{u\,\operatorname{Tr}(\sigma A_h)+\ln Z(u)}{\ln 2}
\le 9L+3\log_2(1/p)+O_t(1).
$$

Here we used nonnegativity of relative entropy with respect to the Gibbs state $e^{-u A_h}/Z(u)$ and the bound $2\sinh(uh)\ge2ph^3$. Split the spectrum into its leading part and its tail. The upper bound follows because the binary entropy is at most 1 and $p\log_2(1/p)$ is bounded. The case $p=0$ is immediate. The lower bound follows from $\lambda_j\le1/(r+1)$ for $j>r$.

### 4.2 Approximation, continuity, and the local phases of preparation P

**Proof of Lemma 5 (continued).** Write the approximating vector of rank at most $r$ as a sum of product vectors and let $\Pi$ project onto the span of the left factors. Then $\operatorname{Tr}(\Pi\rho_1)\le\sum_{j\le r}\lambda_j$. Hence $p_r$ is at most the squared approximation error. The approximating vector need only have the stated rank and error. No normalization or energy bound is required.

For fixed $h$, project onto the lowest $r$ oscillator eigenstates. This bounds $p_r$ by $C_t h^{-2}$ divided by the oscillator energy at index $r+1$, so the tail mass tends uniformly to zero. Its contribution to the entropy is $p_r S(\sigma)+p_r\log_2(1/p_r)$, which vanishes uniformly. Norm continuity of the state gives trace-norm continuity of the reduction. Each eigenvalue is continuous, so $S_1$ is continuous too. This also follows from [Winter, Lemma 15](https://arxiv.org/pdf/1507.07775#page=8). □

**Phase convention.** Write $g=g_0^h$ for the Gaussian at the origin and define the Weyl displacement by

$$
(D_h(q,p)f)(x)=e^{ip\cdot(x-q/2)/h} f(x-q)
$$

For several particles the same symbol denotes the tensor product of the individual displacements. With $z=(q_z,p_z)$ and $u=(q_u,p_u)$, the coordinate representation gives

$$
\begin{aligned}
D_h(z)D_h(u)&=e^{i(p_z\cdot q_u-p_u\cdot q_z)/(2h)}D_h(z+u),\\
D_h(z)D_h(u)g&=\exp\!\left[\frac{i}{2h}
(p_z\cdot q_z+2p_z\cdot q_u+p_u\cdot q_u)\right]g_{z+u}^h .
\end{aligned}
$$

**Preparation P** chooses the phase on the right-hand side for each particle. In other words, we sum $D_h(z)D_h(u)g$ with equal positive amplitudes. This choice depends only on the physical parent and child of that particle. In general it differs from setting every coefficient of $g^h_{z+u}$ in §1 to 1. Every preparation can be written by multiplying the terms in this convention by additional particle-specific phases. The law of independent uniform phases is invariant under this change of convention.

Even for small child displacements, the term $p_u\cdot q_u/(2h)$ in the phase exponent can be of order $h^{2a-1}$. Since $a<1/2$, replacing this phase factor by 1 is unjustified.

### 4.3 The moving frame of a parent pair and the exact formula for quadratic evolution

**Lemma 6.** Fix a parent pair $\pi$ and write $Z=Z_\pi$, $\Phi_s Z=(Q_s,P_s)$, and $F_s=D\Phi_s(Z)$. Let $U_2(s,0)$ denote the propagator obtained by replacing $V$ at each time by its quadratic Taylor polynomial $V_2(s,x)$ about $Q_s$. For the two-particle child displacement $U$ and the Gaussian $g$ at the origin,

$$
U_2(t,0)D_h(Z)D_h(U)g
=e^{i\theta_\pi(h)}D_h(\Phi_t Z)D_h(F_t U)\,G_{\pi,h}. \tag{10}
$$

The phase $\theta_\pi(h)$ and the centered Gaussian $G_{\pi,h}$ are common to all children of the parent pair.

**Proof.** Set $D_s=D_h(Q_s,P_s)$. Differentiation gives

$$
-ihD_s^{-1}\dot D_s
=\dot P_s\cdot x-\dot Q_s\cdot\widehat P
+\tfrac12(\dot P_s\cdot Q_s-P_s\cdot\dot Q_s).
$$

Use $D_s^{-1}xD_s=x+Q_s$ and $D_s^{-1}\widehat P D_s=\widehat P+P_s$. For a solution $\psi_2$ of the quadratic equation, pass to $\phi=D_s^{-1}\psi_2$. The equations $\dot Q_s=P_s,\ \dot P_s=-\nabla V(Q_s)$ cancel the linear terms, giving

$$
ih\partial_s\phi=\left(\tfrac12|\widehat P|^2+
\tfrac12 x^\top V''(Q_s)x+c(s)\right)\phi,\qquad
c(s)=V(Q_s)-\tfrac12\nabla V(Q_s)\cdot Q_s .
$$

Indeed, the constant term is $|P_s|^2/2+V(Q_s)+(\dot P_s\cdot Q_s-P_s\cdot\dot Q_s)/2$, so the kinetic energy cancels. We may therefore take $\theta_\pi(h)=-h^{-1}\int_0^t c(s)\,ds$. Denote the remaining homogeneous quadratic evolution by $\mathcal M_s$. Its classical matrix is the fundamental matrix $F_s$ of the variational equation along the parent trajectory.

The homogeneous quadratic propagator satisfies $\mathcal M_sD_h(U)\mathcal M_s^*=D_h(F_sU)$, and $\mathcal M_sg$ is a centered Gaussian. Here we apply [Combescure–Robert, Theorem 4.1, (4.31)–(4.32)](https://arxiv.org/pdf/math-ph/0509027#page=8) to the homogeneous part. Taking $G_{\pi,h}=\mathcal M_t g$ gives (10). Keeping $D_h(\Phi_t Z)$ and $D_h(F_tU)$ in this order introduces no additional interparticle phase depending on the children.

The norm-preserving rescaling $x=\sqrt h\,y$ removes $h$ from the homogeneous equation. The Gaussian width matrix is continuous in $s$, and its real decay rate has a positive lower bound over $0\le s\le t$. Hence the width is uniformly $O_*(\sqrt h)$. □

### 4.4 A Duhamel estimate after summing over children

**Lemma 7.** Let $J=K^2$ be the number of child pairs for a given parent pair. For any subset $I$ and any coefficients with $|\omega_k|=1$, we have

$$
\chi_I=J^{-1/2}\sum_{k\in I}\omega_kD_h(Z)D_h(U_k)g,\qquad
\|(U_h(t)-U_2(t,0))\chi_I\|
\le C_*t\,h^{3a-1}+O_*(h^\infty).
$$

We retain the original factor $J^{-1/2}$. This estimate is uniform in the phases and the subset.

**Proof.** By the separation in §3.1, $\|\chi_I\|^2=|I|/J+O_*(h^\infty)$. The quadratic evolution is unitary at each time, so we can apply this bound once to the whole sum. The quadratic evolution of $\chi_I$ is a finite sum of Schwartz functions, belongs to the domain of the exact Hamiltonian $H_h$, and is smooth in time. Differentiating $U_h(t-s)U_2(s,0)\chi_I$ yields

$$
\|(U_h(t)-U_2(t,0))\chi_I\|
\le h^{-1}\int_0^t\|(V-V_2(s))U_2(s,0)\chi_I\|\,ds .
$$

**Inside the ball.** By (10) at each time, all position centers are within $A_*h^a$ of $Q_s$. Take a ball of radius $(A_*+1)h^a$. The parent trajectory stays a positive distance from the collision set, so for sufficiently small $h$ the third derivatives are uniformly bounded inside the ball. The Taylor remainder is bounded by $C_*h^{3a}$. Thus the norm in the integrand restricted to the ball is at most $C_*h^{3a}\|\chi_I\|$.

**Outside the ball.** The distance to every center is at least $h^a$. Factoring out half the decay of each Gaussian gives $e^{-c_*/h^{1-2a}}$. To estimate the remaining integral, observe that $|V_2|^2$ is a polynomial, while $|V|^2=|x_1-x_2|^{-2}$ is integrable inside the unit ball in relative coordinates and bounded outside it. Inside that unit ball the bound $C_*h^{-3/2}$ on the Gaussian density in relative coordinates suffices. The sum of the absolute values of all coefficients is at most $\sqrt J=K$, so the contribution from outside the original ball, even with the factor $h^{-1}$, is $O_*(h^\infty)$. □

**Sum over parent pairs.** In the full state the sum for each parent pair carries the additional factor $(n_1n_2)^{-1/2}$. By the triangle inequality the norm of the difference between the exact output and the sum of the expressions in (10), including the overall normalization error, is at most

$$
C_* t\sqrt{n_1n_2}\,h^{3a-1}+O_*(h^\infty)
$$

Since the number of parents is fixed within a stage, this is $o_*(1)$. In the main theorem, summing the errors inside the ball one child pair at a time would give $Kh^{3a-1}\asymp_* h^{-1+15\eta}$, a bound that fails to tend to zero.

## 5 Upper bound at a fixed stage and lower bound for preparation R

### 5.1 Truncating the Gaussians and bounding all choices of phases

**Lemma 8.** On the common lattice at a fixed stage, uniformly in all phases,

$$
\frac{S_1}{L}\le
\min\{6b\,m'/m,\ 6(1/2-a)\}+o_*(1).
$$

For any allowed scale factor, the upper bound holds with $6b\,m'/m$ replaced by $12b$.

**Proof.** The map $W\psi(z)=\langle g_z^h,\psi\rangle$ is an isometry into $L^2(d\nu_h)$. This follows by applying Plancherel's identity in momentum and integrating the remaining position Gaussian. The map $W\otimes W$ preserves Schmidt coefficients. Call the two sides A and B, and identify the output vector with a Hilbert–Schmidt kernel mapping the conjugate space of B into A. Denote the exact output kernel by $F$.

Each single-particle label includes the parent. For a label pair $a'=(i,j)$, write the output center in (10) as $(x_{a'},y_{a'})=\Phi_t Z_\pi+F_t U_{a'}$. Here $x_{a'},y_{a'}$ are points in the six-dimensional phase spaces of the respective sides. Apply $W\otimes W$ to (10), truncate on each side to the ball of radius $R_h=\sqrt h L^2$ around its center, and denote the resulting kernel by $B_{ij}$. Include the common phase in the kernel. In rescaled coordinates the relevant inner products are between fixed Gaussians, so the truncation error in norm is at most $C_* e^{-c_*L^4}$ per term. Thus $\|B_{ij}\|_{\rm HS}\le1$, and together with Lemma 7 we obtain

$$
G=N^{-1/2}\sum_{i,j}\epsilon_i\zeta_j B_{ij},\qquad
\|F-G\|_{\rm HS}\le C_*h^{3a-1}+O_*(h^\infty)=o_*(1).
$$

Here $\epsilon_i,\zeta_j$ are the local phases relative to P. The Gaussian tails absorb the factor $\sqrt N$ from truncation. We can keep the linearized images as the centers.

Let $E$ be the union of the balls on side A. The probability that the measurement on side A of the exact state falls outside $E$ is $o_*(1)$. On the original one-particle space set

$$
B_E=W^*\mathbf 1_E W,\qquad
\Pi_E=\mathbf 1_{[1/2,1]}(B_E)
$$

Since $B_E=\int_E |g_z^h\rangle\langle g_z^h|\,d\nu_h(z)$, we have

$$
\operatorname{rank}\Pi_E\le2\operatorname{Tr} B_E=2\nu_h(E),
\qquad 1-\Pi_E\le 2(1-B_E).
$$

Hence the tail at this rank is $o_*(1)$. This spectral projection gives the finite-rank property.

All balls lie within $C_* h^a$ of the finitely many parent images, so $\nu_h(E)\le C_* h^{-6(1/2-a)}$. Each ball has volume $O(L^{12})$, and there are at most $N$ balls. The common lattice gives an additional bound. For each parent pair, subtract the parent image. After removing $C$ and $h^a/M$, each coordinate of the linearized displacement is a rational combination of basis elements of $V_{n+1}$. The common denominator is fixed within a stage and each numerator is $O_*(M)$, so there are at most $C_*M^{6m'}$ distinct centers on side A. The three volume estimates and Lemma 5 give the result. □

### 5.2 Fourth moment for independent phases on the two particles

**Lemma 9.** On the common lattice, let $\epsilon_i,\zeta_j$ be mutually independent random variables uniform on the unit circle. For sufficiently small $h$ at a fixed stage,

$$
\mathbb E\operatorname{Tr}[(GG^*)^2]\le 2/K+2/N.
$$

Consequently, for every $\gamma>0$, $\Pr\{S_1/L<6b-\gamma\}\to0$. At a fixed stage the limiting parent distribution may be discrete.

**Proof.** Denote the four label pairs by $a',b',c',f'$. The absolute value of $\operatorname{Tr}(B_{a'}B_{b'}^*B_{c'}B_{f'}^*)$ is at most 1. For a nonzero trace we must have

$$
y_{a'}\sim y_{b'},\qquad x_{b'}\sim x_{c'},\qquad
y_{c'}\sim y_{f'},\qquad x_{f'}\sim x_{a'}
$$

where $\sim$ denotes distance at most $2R_h$. By the separation of the parent images in Lemma 1 and the child width $O_*(h^a)$, all four pairs have the same parent pair. The smallest singular value of each block is positive at a fixed stage. Thus when we fix one input, the linearized images of distinct children of the other input are separated by more than $4R_h$ on either output side.

Set $a'=(i,j),\ c'=(k,l)$. The phase average vanishes unless, for each particle, the multiset of labels with positive exponents equals the multiset with negative exponents. Choosing one of two matchings for each particle gives four cases.

1. $b'=a',\ f'=c'$. We need $x_{a'}\sim x_{c'}$. Fixing $a'$ and choosing $k$ leaves at most one possible $l$, giving at most $NK$ combinations.
2. $b'=c',\ f'=a'$. We need $y_{a'}\sim y_{c'}$, again giving at most $NK$ combinations.
3. $b'=(i,l),\ f'=(k,j)$. Block 22 on side B forces $l=j$, and block 11 on side A forces $k=i$. There are at most $N$ combinations.
4. $b'=(k,j),\ f'=(i,l)$. Block 21 forces $k=i$, and block 12 forces $l=j$. There are at most $N$ combinations.

Sum the absolute values, allowing overcounting, and divide by $N^2$. Since $K/N\le1/K$, we obtain the stated upper bound. Counting by distances between ball centers avoids any issue at cell boundaries.

**Passing to the exact output.** Let $\Pi_r$ project onto the leading $r$ left singular vectors of $F$. Cauchy–Schwarz for the Hilbert–Schmidt inner product gives

$$
\left(\sum_{j\le r}\lambda_j\right)^{1/2}
\le\|F-G\|_{\rm HS}+
\left(r\,\operatorname{Tr}[(GG^*)^2]\right)^{1/4}.
$$

Indeed, apply it to $\|\Pi_r G\|_{\rm HS}^2=\operatorname{Tr}(\Pi_r GG^*)$. With $0<\delta<\min(\gamma,6b)$ and $r=\lfloor K h^\delta\rfloor$, the expectation of the quantity in parentheses is $O(h^\delta)$. Markov's inequality shows that the leading spectral mass tends to zero in probability. The lower bound of Lemma 5 and $\log_2(r+1)/L\to6b-\delta$ yield the conclusion. □

## 6 Low-rank approximation for preparation P

### 6.1 Separating the integer coordinates and choosing interior boxes

**Lemma 10.** For P on the common lattice at a fixed stage,

$$
\limsup_{h\downarrow0}\frac{S_1}{L}
\le 12b(m'/m-1).
$$

**Proof.** Fix one parent pair. Let $k\in\mathbb Z^{12m}$ be the integer coordinates of the children of the two particles. Remove $h^a/M$ and $C$ from the linearized image and expand each output coordinate in the basis of $V_{n+1}$. The coefficient maps on A and B are rational matrices $A_*,B_*$ of size $6m'\times12m$. These expansions are identities of functions, formed before evaluating them at the selected point.

Stacking the two maps vertically gives an injection over the rationals. Indeed, if both outputs vanish as functions, invertibility of the flow derivative $S_\pi$ forces each input coordinate to vanish. Rational independence of $v_1,\ldots,v_m$ then yields $k=0$. Hence $\ker B_*$ and $\ker A_*$ have trivial intersection.

Concatenate rational bases of these two kernels in that order, extend to a basis of the full space, and clear the denominators in each column. Denote the resulting integer matrix by $P_*$. The number of added columns is

$$
r=12m-\dim\ker B_*-\dim\ker A_*
=\operatorname{rank}A_*+\operatorname{rank}B_*-12m
\le12(m'-m).
$$

The sublattice $P_*\mathbb Z^{12m}$ has index $|\det P_*|$, fixed within the stage. With a representative $d$ for each coset, write

$$
k=d+P_*(p,q,w),\qquad w\in\mathbb Z^r
$$

The image on side A depends only on $(p,w)$, and the image on side B only on $(q,w)$.

**Restriction to interior boxes.** Transform the original integer box $[-M/2,M/2)^{12m}$ to the new coordinates and divide all coordinates by $M$. The resulting region is a translate of $P_*^{-1}[-1/2,1/2)^{12m}$ by $O_*(1/M)$. Its boundary has zero volume. Hence for every fixed $\delta>0$ we can cover a relative volume of at least $1-\delta$ by finitely many disjoint half-open product boxes whose closures lie in the interior. For sufficiently large $M$ they remain interior boxes after translation. The number of lattice points in each box divided by $M^{12m}$ converges to its volume. Summing over cosets, the omitted fraction is at most $\delta+o_*(1)$. Approximate orthogonality of the inputs and unitarity of the quadratic propagator bound the norm of the discarded sum by $O(\sqrt\delta)+o_*(1)$.

### 6.2 Products of displacements, the Hermite residual, and the final inequality

Fix one interior box and $w$. Denote the physical linearized displacements by $u_A(p,w),u_B(q,w)$. In P remove the leading common phase and parent displacement on the right-hand side of (10). Up to the normalization constant, the sum is then exactly

$$
\left(\sum_p D_{h,A}(u_A(p,w))\right)
\otimes
\left(\sum_q D_{h,B}(u_B(q,w))\right)\,G_{\pi,h}
$$

We have used only the tensor product factorization of a single displacement over the two particles. We keep the displacement associated with $w$ inside each local factor, so no phase from composing displacements is lost. There are $O_*(M^r)$ values of $w$. A product of local operators cannot increase Schmidt rank.

**Error in the Gaussian approximation.** In rescaled coordinates $G_{\pi,h}$ is fixed. Project it onto finitely many Hermite product basis vectors so that the residual $R$ has norm at most $\delta$. The required rank depends only on the stage and $\delta$. Multiplying the operator norms of the two sums above gives insufficient control of the error. Instead, for each parent pair we estimate the sum of the residuals jointly over all retained labels in every coset and interior box.

The function $R$ is a fixed Schwartz function, and $\langle R,D_1(v)R\rangle$ decreases rapidly in $v$. This follows from rapid decay in the position shift and integration by parts for the momentum variable. By invertibility of $F_t$ and Lemma 3, the linearized images of distinct labels in the **full phase space** are separated by at least $c_*h^{-\kappa}$ in units of $\sqrt h$. Every displaced residual has the same norm. Thus for every $B>0$, the squared norm of the residual sum multiplied by $J^{-1/2}$ is bounded above by

$$
\delta^2+C_{*,\delta,B}\,J h^{B\kappa}
$$

Since $J$ grows at most polynomially, the cross terms can be made small to arbitrary order. We used only separation in the full space.

The numbers of parent pairs, cosets, and interior boxes are independent of $h$. Summing and applying Lemma 7 again gives an approximation to the exact state with rank and squared error satisfying

$$
R_h^{\rm app}\le C_{*,\delta}M^{12(m'-m)},\qquad
\varepsilon_h^2\le C_*\delta+o_{*,\delta}(1)
$$

Applying Lemma 5 to the **exact state** yields

$$
\frac{S_1^{\rm P}}{L}\le 12b(m'/m-1)+9\varepsilon_h^2+o_{*,\delta}(1).
$$

Keep the stage fixed, first take $h\downarrow0$ and then $\delta\downarrow0$, and Lemma 10 follows. □

## 7 Switching stages and interpolating phases

**Lemma 11 (attainable set on the common lattice).** Assume that the parameters at stage $j$ satisfy $\eta_j\downarrow0$, $a_j\to a_0$, $b_j\to b_0>0$, and the inequalities in §3.1. We can choose a single family of centers and weights for which the following hold simultaneously.

$$
\begin{aligned}
f_{i,h}(\alpha)&\longrightarrow6\min\{b_0,(\alpha-a_0)_+\},\\
S_1^{\rm P}/L&\longrightarrow0,\qquad
S_1^{\rm R}/L\xrightarrow{\Pr}6b_0,\qquad
\limsup_{h\downarrow0}\sup_{\rm phases}S_1/L\le6b_0 .
\end{aligned}
$$

The attainable set with these same centers and weights is $[0,6b_0]$.

**Proof.** Choose equal-weight empirical distributions of the parents at successive stages so that for each particle they converge weakly to the standard Gaussian with convergence of second moments. For example, truncate to a large box, partition it into small cells, approximate their masses by rational numbers, and place the corresponding numbers of points in each cell. At each stage choose the perturbations of the points and $|\tau-t|$ small enough to preserve this convergence after the perturbation of Lemma 1 and the rescaling by $C$.

**Order of choices.** Fix in turn the exponents, the candidate parents and open box, the degree $n$, the point in (9), and the rescaling $C$. Next impose $9C_*\delta_j<1/j$ in the approximation of Lemma 10, and fix the integer basis, interior boxes, and Hermite projection. These approximation choices leave the centers and weights unchanged. Finally choose $h_j$ so that the following conditions hold for every $0<h\le h_j$.

1. We have $n_1n_2\le L$, the largest parent norm is at most $L$, the largest child displacement is at most $1/j$, the input spacing is at least $\sqrt h L^3$, and $K\le 2h^{-6b_j}$.
2. The remaining errors in Lemmas 4, 8, and 10 and the error in $W_i/L$ are each at most $1/j$. The probability that R fails to satisfy $S_1/L\ge6b_j-1/j$ is less than $1/(j+1)$.
3. For the comparison theorem only, also impose the additional separation in §9 and the estimates for D to the same precision.

The limits at a fixed stage allow these choices. Take $h_{j+1}<h_j/2$ and assign stage $j$ to $(h_{j+1},h_j]$. This gives a family for all sufficiently small $h$, with switching points independent of the desired coefficient $c$.

In particular, at each stage we make the terms involving $h^{3a_j-1}$ small after accounting for their constants. When $a_j$ approaches $1/3$, positivity of the exponent at each stage alone would be insufficient to infer that the error vanishes along the diagonal sequence.

### 7.1 Uniformity after the diagonal choice and intermediate values

Since $b_j<1/2$, the conditions above bound the number of labels by a polynomial in $1/h$ independent of the stage. The integrals of the absolute values of the cross terms in §3.1, even with second-moment weights, are bounded by a polynomial of this kind times $e^{-L^6/8}$. Thus the $O(h^\infty)$ estimate remains uniform in all phases after the diagonal choice. The mixture for each particle is obtained by adding to each parent a child displacement tending uniformly to zero and Gaussian noise of variance $h$. This preserves both convergence to the standard Gaussian and convergence of second moments. The product structure gives the claim for the joint distribution. Gaussian integration shows that the Husimi measurement adds $h/2$ to the second moment of each position and momentum coordinate, so the initial condition in Lemma 5 holds as well.

The error $6b_j\eta_j/m$ in Lemma 4 vanishes. By Lemmas 8–10 and $1\le m'/m<1+\eta_j$, the upper bound for P tends to zero, while both the probabilistic lower bound for R and the upper bound for all phases tend to $6b_0$. In particular, for each sufficiently small $h$ we can select one successful realization of R. Convergence in probability suffices for this separate choice at each $h$.

**Interpolating phases.** Denote all the centers chosen so far by $\mathcal Z_h$ and all the label weights by $w_h$. The quantifiers of the desired existence statement occur in the order

$$
\forall\,t>0\quad\exists\,(\mathcal Z_h,w_h)_h\quad
\forall\,c\in[0,6b_0]\quad\exists\,(\epsilon_{1,h,c},\epsilon_{2,h,c})_h
$$

where the final two entries are the lists of phases for the respective particles.

For each $h$ and each coefficient of each particle, choose an argument $\vartheta_{i,\ell}$ of the phase difference from P to the selected R. Multiply the P coefficient by $e^{is\vartheta_{i,\ell}}$ as $0\le s\le1$ varies. By §3.1 the norms before normalization stay uniformly away from zero and the initial second moments are uniformly bounded. Thus Lemma 5 makes $S_1$ a continuous function of $s$ for fixed $h$.

For any fixed $0<c<6b_0$, for all sufficiently small $h\le h_0(c)$,

$$
S_1^{\rm P}(h,t)<cL<S_1^{\rm R}(h,t).
$$

By the intermediate value theorem we can arrange $S_1=cL$ for each $h$. Here $h_0(c)$ may depend on the coefficient. The limits for P and the chosen R give the two endpoints. The upper bound and nonnegativity exclude all other values. □

## 8 Proof of the main theorem

At each stage take $a=1/3+\eta,\ b=1/6-2\eta$. Use a common lattice for both particles. In Lemma 2 we use **only (9) for the list of length $m$**. We need no separation of all labels on either output side.

**Checking the exponents.** The exponent governing the minimum input spacing and the error in approximating the exact evolution satisfy

$$
a+b(1+\eta/m)=\tfrac12-\eta(1-b/m)\le\tfrac12-5\eta/6,
\qquad h^{3a-1}=h^{3\eta}.
$$

Thus at each fixed stage the input spacing is much greater than $\sqrt h L^3$ and the error in Lemma 7 vanishes. Lemma 8 directly gives the upper bound $6(1/2-a)=1-6\eta$ for all phases. The lower bound of Lemma 9 is $6b=1-12\eta\le1-6\eta$. The upper bound for preparation P is $12b(m'/m-1)<2\eta$.

Take $a_0=1/3,\ b_0=1/6$ in Lemma 11. For $0\le\alpha\le1/2$ we have $(\alpha-1/3)_+\le1/6$. Let $\mathcal A_t$ denote the set of all existing limits of $S_1(h,t)/L$ obtained by choosing phases for each particle on this common lattice. We conclude that

$$
\boxed{\begin{aligned}
f_1(\alpha)=f_2(\alpha)&=6(\alpha-1/3)_+,\\
\mathcal A_t&=[0,1].
\end{aligned}} \tag{11}
$$

The initial Wehrl coefficients are also 1 for both particles. The centers and weights remain those chosen once in Lemma 11. This proves the main theorem. □

**Consequences and scope.** For example, at the two endpoints on this lattice the initial Husimi probability measures have total variation distance $O(h^\infty)$, yet

$$
S_1^{\rm R}(h,t)-S_1^{\rm P}(h,t)=L+o(L)
$$

Here we have chosen a successful realization of R. The initial information profiles over all scales alone therefore fail to determine the leading term of the subsequent entanglement uniquely.

Taking P at odd stages and the chosen R at even stages gives convergent initial profiles over all scales while $S_1/L$ has lower limit 0 and upper limit 1. A zero coefficient implies only $S_1=o(L)$. The upper bound in Lemma 7 ceases to vanish at $a=1/3$. This leaves open whether alignment is possible at that boundary.

**Generalization.** Let $1/3\le a_0<1/2,\ 0<b_0\le1/2-a_0$. Starting with sufficiently small $\eta>0$, take $a=a_0+\eta,\ b=b_0-2\eta$, so $a+b(1+\eta/m)<1/2$. By Lemma 11, for the common profile $6\min\{b_0,(\alpha-a_0)_+\}$ there is one lattice whose attainable set is $[0,6b_0]$. Other configurations with the same profile may have a different supremum.

## 9 Proof of the comparison theorem

Now take $a=1/3+\eta,\ b=1/12-\eta$. In Lemma 2 impose (9) on both lists. Lemma 11 applies to P and R on the common lattice. The profile is (8), both particles have initial Wehrl coefficient $1/2$, and the set attainable by phases alone is $[0,1/2]$.

**Output separation in preparation D.** Multiply only the child displacements of particle 2 by $\beta$. Fix a parent pair. After removing $C$ and $h^a/M$, write the input difference between two distinct label pairs as $(u,\beta v)$. On each side, the linearized output difference takes the form $Au+\beta Bv$ for the corresponding two invertible blocks $A,B$. At least one coordinate is nonzero as a function. Indeed, if every coordinate vanished identically, separating the coefficient of the independent variable $\beta$ from the constant term would give $Bv=Au=0$. Invertibility and independence of the basis would then force the original integer difference to be zero, contradicting distinctness.

This coordinate is a rational combination of the list of length $2m'$. After clearing the common denominator the integer coefficients are $O_*(M)$. Thus (9) bounds the physical output separation from below by $c_*h^a M^{-(2m'+\eta)}$ on each side. The exponent satisfies

$$
a+b(2m'+\eta)/m\le a+2b+3b\eta
=\tfrac12-\eta(1-3b)<\tfrac12 .
$$

For different parent pairs use Lemma 1. Hence on each side the truncation balls of radius $R_h$ in §5.1 are pairwise disjoint over all label pairs. For the exponents in the main theorem we have $a+2b=2/3-3\eta>1/2$, so this separation argument is unavailable.

**Lower bound for all phases.** Since the supports are disjoint on both sides, the only surviving terms in the fourth-degree expression of §5.2 have all four label pairs equal. Without averaging over phases we obtain

$$
\operatorname{Tr}[(GG^*)^2]\le N^{-1}
$$

Take $0<\delta<12b$ and $r=\lfloor Nh^\delta\rfloor$. By the projection estimate of Lemma 9, the leading spectral mass of the exact state tends uniformly to zero. Using $\log_2 N/L\to12b$ and Lemma 5 and taking $\delta\downarrow0$ gives a lower limit of at least $12b$ for the coefficient. This matches the upper bound of Lemma 8. Including this in the choice of stages in §7 gives coefficient 1 for D.

**Interpolating the scale factor.** For each $h$ vary the scale factor of particle 2 from 1 to $\beta$. For instance, applying the P convention to the physical displacements at each scale factor gives a norm-continuous family. Lemmas 3–5 apply uniformly in the scale factor, so we obtain every intermediate value while preserving the profile (8). The upper bound $12b$ of Lemma 8 holds for all scale factors, so the attainable set for this family is $[0,1]$. □

Both theorems are existence results for a single positive time chosen in advance. A construction common to all times, an effective estimate of the $h$ required in an experiment, and the analogous result for six bodies remain outside the scope of this paper.

## Appendix. External theorems and their roles

**Choice of lattice parameters (§2.3).** D. Kleinbock and G. Margulis, [Flows on homogeneous spaces and Diophantine approximation on manifolds](https://arxiv.org/pdf/math/9810036#page=3), Annals of Mathematics 148 (1998), Theorem A, arXiv:math/9810036.

We used the consequence that almost every point on a real analytic nondegenerate submanifold is extremal. We proved real linear independence of the basis functions, the restriction to an embedding, and the rescaling from the auxiliary time here.

**Homogeneous quadratic propagation (§4.3).** M. Combescure and D. Robert, [Quadratic Quantum Hamiltonians revisited](https://arxiv.org/pdf/math-ph/0509027#page=8), Theorem 4.1, (4.31)–(4.32), arXiv:math-ph/0509027.

We used propagation of centered Gaussians and covariance of Weyl displacements. Section 4.3 computes the scalar term arising in the moving frame of the parent pair. Section 4.4 bounds the error relative to the exact Newtonian evolution.

**Continuity of entropy (§4.2).** A. Winter, [Tight uniform continuity bounds for quantum entropies: conditional entropy, relative entropy distance and energy constraints](https://arxiv.org/pdf/1507.07775#page=8), Lemma 15, arXiv:1507.07775.

This gives continuity under an oscillator energy constraint. In Lemma 5 we derived the continuity needed here for fixed $h$ directly from the spectral tail.

**Background to the construction (§2.2).** A. S. Motahari, S. Oveis-Gharan, M. A. Maddah-Ali and A. K. Khandani, [Real Interference Alignment](https://arxiv.org/abs/1001.3403), arXiv:1001.3403.

We drew on the idea of using sets of monomials to limit dimensional growth under linear mixing. The construction uses no theorems about communication channels.
