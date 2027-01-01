# How initial conditions determine the coefficient of logarithmic entanglement divergence

**Two- and six-body systems under Newtonian gravity | Checks and counterexamples | January 1, 2027**

Can entanglement grow at different rates when the classical distributions of particle positions and momenta are the same? We examine what the initial information content can predict and give counterexamples to stronger predictions.

## Result 1. Reading off the two-body coefficient from the initial state

We use dimensionless $h$ and write $L=\log_2(1/h)$. Consider a Husimi measurement that jointly measures each particle’s position and momentum with finite resolution. Let $X_i$ index the phase-space cell of side $\sqrt{h}$ containing the outcome, and let $H(X_i)$ be the Shannon entropy of this index. All logarithms are to base 2.

Assume a standard Gaussian classical limit in three spatial dimensions, a pure product initial state and uniformly bounded initial second moments. If the information content of particle 2 satisfies $H(X_2)=o(L)$, then for any fixed $t>0$ we obtain

$$ S_1(h,t)=H(X_1)+o(L)=W_h(\rho_1(0))+o(L). $$

Here $W_h$ is the initial Wehrl entropy. No decomposition into individual wave packets is required. Convergence of the initial $H(X_1)/L$ is equivalent to convergence of $S_1/L$ after evolution.

## Result 2. Accounting for the domain of existence of classical six-body solutions

In the example from the earlier draft, only one particle carries fine-scale information. Fix $0<t\leq 10^{-3}$ and set all masses and the gravitational constant to one. For every bipartition we can sharpen the earlier numerical bounds to

$$ \limsup_{h\to0}S_{\rm coarse}/L\leq0.00486,\qquad \liminf_{h\to0}S_{\rm fine}/L\geq2.99946. $$

## Result 3. Matching the information content of the two particles still allows different coefficients

Match the wave packet counts and probability weights for each particle across the two preparations, with $H(X_i)/L\to1.5$ for both particles. Placing the fine grids at different scales gives coefficient 3. Placing them at the same scale gives a limsup of at most 1.5, and suitable phases attain 1.5. Both preparations can use the same sequence of phases.

> This proposed proof independently reconstructs the argument and has yet to undergo peer review. The explicit constructions of the earlier draft can be retained. A full classification, accuracy at finite $h$ and priority remain open.

---

# Assumptions and main estimate

## 1. Particle bipartitions and time evolution

Consider $N=2,6$ distinguishable particles of equal mass in three dimensions. The configuration space has dimension $D=3N$. Let $Q_i$ denote the position operator and set $P_i=-ih\nabla_i$. We use the standard self-adjoint realization.

$$ \widehat H_h=\frac{1}{2}\sum_i P_i^2-\sum_{i<j} |Q_i-Q_j|^{-1},\qquad U_h(t)=\exp(-it\widehat H_h/h). $$

Fix a bipartition $A|B$ with both parts nonempty, and write $k=\min(|A|,|B|)$ and $d=3k$. For a pure state the reduced entropy $S_A=-\mathrm{Tr}(\rho_A\log_2\rho_A)$ is the same on both sides. Assume the sum of the initial second moments of $Q,P$ is uniformly bounded in $h$. In particular, a pure product initial state has zero entanglement at the outset.

Assume the initial joint Husimi probability measure $\mu_h$ of all the particles converges weakly to an absolutely continuous probability measure $\mu$. In the earlier example all components are independent standard Gaussians. Let $\Phi_t$ be the classical flow and $\Omega_t$ the set of initial points for which a finite, collision-free solution exists through time $t$.

$$ e(t)=1-\mu(\Omega_t),\qquad X=(X_1,\ldots,X_N),\qquad L=\log_2(1/h). $$

## 2. Interpreting the main estimate

Let $J$ be a set of particles with $|J|\leq k$. If the initial cell entropy of the remaining particles satisfies $H(X_{J^c})=o(L)$, then for each fixed $t>0$ we have

$$ -d e(t)\leq\liminf_{h\to0}\frac{S_A-H(X_J)}{L}\leq\limsup_{h\to0}\frac{S_A-H(X_J)}{L}\leq3d e(t). $$

When $e(t)=0$, the error is $o(L)$. A single information source works for every bipartition. In the six-body system one can handle up to two source particles simultaneously for a two-versus-four split and up to three for a three-versus-three split. The information associated with $J$ is the entropy of the joint distribution, which for a product initial state is the sum of the individual particle entropies.

Section 9 treats information distributed over several scales and shows that $J$ can vary with the scale. The estimate above requires none of the earlier restrictions on equal weights, lattice geometry or phases.

> The probability $e(t)$ refers to the classical initial distribution. Quantum evolution is unitary for all time. We retain the quantum amplitudes associated with initial points whose classical solutions cease to exist.

---

# Tools for comparing information content

## 3. Coarse-grained Husimi probabilities and Wehrl entropy

In configuration dimension $m$ we use the standard coherent states $g_z$. The overall phase is arbitrary.

$$ g_{q,p}(x)=(\pi h)^{-m/4}\exp[-|x-q|^2/(2h)+ip\cdot(x-q)/h],\qquad d\nu=(2\pi h)^{-m}dz. $$

With $Q_\rho(z)=\langle g_z,\rho g_z\rangle$, the measure $Q_\rho d\nu$ is a probability measure and $\int |g_z\rangle\langle g_z|d\nu=I$. Use cubes of side $r$ between $\sqrt{h}$ and $2\sqrt{h}$, inclusive. Write $C$ for a cell, $X$ for the cell index and $p_C$ for its probability, and set $v=\nu(C)$.

$$ W_h(\rho)=-\int Q_\rho\log_2 Q_\rho\,d\nu,\qquad S(\rho)\leq W_h(\rho)\leq H(X)+\log_2 v. $$

The left inequality follows from the spectral decomposition and concavity, and the right one from Jensen’s inequality on each cell. The gap on the right is bounded by a constant depending only on dimension. Indeed, inserting the resolution of the identity into $\rho^{1/2}g_z$ and using coherent-state overlaps and Cauchy–Schwarz gives

$$ Q_\rho(z)\leq 2^m\int\exp(-|z-w|^2/(4h))Q_\rho(w)\,d\nu(w). $$

Set $a_C=v\sup_C Q_\rho$. Summing cellwise upper bounds for the Gaussian on the right gives $\sum_C a_C\leq C_m$. Hence the gap is bounded above by $\sum_C p_C\log_2(a_C/p_C)\leq\log_2 C_m$. Translating the lattice origin or changing the cell width within this range leaves the coefficient unchanged.

## 4. Bounding entanglement from both sides using local measurements

Let $Y=(Y_A,Y_B)$ be the cell indices after evolution. Section 3 and Holevo’s theorem give

$$ I(Y_A;Y_B)\leq S_A\leq\min(H(Y_A),H(Y_B))+O_D(1). $$

Using the full quantum mutual information in the lower bound would cost a factor of two. Instead, a measurement on one side induces an ensemble on the other, whose accessible information is bounded by the entropy of its average state.

In infinite dimensions, retain the leading terms in the Schmidt decomposition, renormalize and apply the theorem to measurements with finitely many outcomes on each side. As the number of retained terms increases, the probabilities converge in total variation and the entropy of the normalized truncation converges to the original entropy. Finally, refine the finite partitions of the outcomes to recover the countable measurements.

---

# Tails in infinite dimensions and derivatives of the classical flow

## 5. How much entropy can a rare event carry?

Write $M^2=\sum_i\langle P_i^2\rangle$. The three-dimensional Hardy inequality in relative coordinates and Cauchy–Schwarz give $|\langle V\rangle|\leq C M/h$. The initial energy is bounded above, so energy conservation yields $M^2/2\leq C+C M/h$. Thus $M=O(h^{-1})$. The growth rate of the root mean square position is also at most $M$. For the unbounded position operator, use bounded truncations and pass to the limit by approximation in the form domain.

A Husimi measurement adds $h/2$ to the second moment of each component. The output cell index $Y_A$ on the smaller side satisfies $\mathbb{E}|Y_A|^2=O_t(h^{-3})$. At the input, in configuration dimension $m$, we have $\mathbb{E}|X|^2=O(h^{-1})$. For any event $F$ of probability $u$,

$$ uH(Y_A\mid F)\leq3duL+O_t(1),\qquad uH(X\mid F)\leq muL+O(1). $$

Indeed, adding independent noise uniformly distributed on the unit cube to a lattice index gives a differential entropy equal to the original discrete entropy. The conditional second moment is at most $1/u$ times the unconditional value. Use the maximum entropy property of the Gaussian and the fact that $u\log_2(1/u)=O(1)$. Thus an exceptional set of mass $o(1)$ carries $o(L)$ information.

## 6. Which particle variations can each output detect?

Choose two sets $J,R$ of equal cardinality from the input and output labels, respectively. We aim to show that $\partial z_R(t)/\partial z_J(0)$ is invertible almost everywhere on $\Omega_t$. First take one label on each side. The derivative with respect to the same particle is the identity at time zero. For the derivative from particle 1 to a different particle $j$, set $B=\partial F_j/\partial q_1$. The expansion is

$$ J_j(t)=\left(\begin{array}{cc}t^2B/2+O(t^3)&t^3B/6+O(t^4)\\ tB+O(t^2)&t^2B/2+O(t^3)\end{array}\right). $$

Here $F_j$ is the acceleration of particle $j$. With $r=|q_1-q_j|$ and $u=(q_1-q_j)/r$, the matrix $B=r^{-3}(I-3uu^T)$ is invertible. The expansion follows by successively integrating the variational equations for $\dot q=p,\,\dot p=F(q)$.

$$ \det J_j(t)=t^{12}(\det B)^2/12^3+O(t^{13}). $$

This is a short-time expansion at each initial point. It gives no uniform positive lower bound over all initial points at arbitrary times.

---

# Handling degenerate trajectories

## 6 (continued). Reading out several particles simultaneously

The derivative block for the shared labels $J\cap R$ is $I+O(t)$. Eliminate it by taking a Schur complement. The remaining output labels $R\setminus J$ and input labels $J\setminus R$ are disjoint. In the matrix above, divide the top rows by $t^2$, the bottom rows by $t$ and the momentum input columns by a further factor of $t$. The correction through the shared labels then has order $O(t)$. Indeed, the output block from the shared labels stays bounded after row rescaling, and the input block into the shared labels is $O(t)$ after column rescaling.

The remaining limit has the same form as above, with $B$ now the block matrix of force derivatives for all remaining input-output pairs. The limiting scalar coefficient matrix has determinant $1/12$. To see that $B$ is invertible almost everywhere, pair the inputs and outputs one to one. Set the distance within each pair to $\delta$ while keeping different pairs at least one unit apart. Then $\delta^3 B$ approaches an invertible block diagonal matrix. The collision-free configuration space in three dimensions is connected, and the determinant is a real analytic function that does not vanish identically. Its zero set therefore has measure zero.

At each initial point the determinant is real analytic in time on the interval of existence. Outside an exceptional set of initial points, its zeros are isolated by the short-time expansion. To pass to a fixed positive time we use the scaling law

$$ D_a(q,p)=(a q,a^{-1/2}p),\qquad \Phi_t(D_a z)=D_a\Phi_{t/a^{3/2}}(z). $$

The scaling maps on both sides of the derivative are invertible. For almost every $z$, consider the range $1<a<2$. The set of values of $a$ for which the trajectory starting at $D_a z$ exists through time $t$ and has a degenerate derivative at that time has measure zero. Fubini’s theorem and invertibility of $D_a$ imply that the degeneracy set at the fixed time also has measure zero. There are only finitely many label combinations, so all these exceptional sets can be excluded at once.

## Counterexample. A direction of vanishing first variation after one circular orbit

For two particles take initial positions $(\pm1,0,0)$ and corresponding velocities $(0,\pm1/2,0)$. The period is $4\pi$. Vary only the height of particle 1. The variation of the relative height is harmonic with angular frequency $1/2$, while the variation of the center-of-mass height is constant. After one period all first variations of the position and momentum of particle 2 vanish.

> Thus the claim of invertibility on every trajectory is false. The proof needs almost-everywhere invertibility at each fixed time. The argument does not apply to a singular initial distribution concentrated on circular orbits.

---

# Connecting quantum probabilities to classical trajectories

## 7. Localization in a collision-free region

Fix $t>0$ and choose a compact set $K$ in $\Omega_t$ on which all the derivatives considered above are invertible. A finite union of closed boxes with $\mu$-null boundary suffices, and its mass can be made arbitrarily close to $1-e(t)$. The family of trajectories stays a positive distance from the collision set throughout the time interval.

The joint transform $Wf(z)=\langle g_z,f\rangle$ for all particles is an isometry into $L^2(d\nu)$. Set $R_h=\sqrt{h} L^2$. We use the following uniform norm estimate.

$$ \sup_{z\in K}\|1_{|w-\Phi_t(z)|>R_h}WU_h(t)g_z(w)\|_2=O_K(h^{(D+1)/2}). $$

We outline the proof. Along a classical trajectory $(Q(s),P(s))$, define the action by $\dot{\mathcal{S}}=|P|^2/2-V(Q)$ with $\mathcal{S}(0)=0$, and set $y=(x-Q(s))/\sqrt{h}$. Use the approximation

$$ h^{-D/4}\exp(i[\mathcal{S}+P\cdot(x-Q)]/h)\sum_{\ell=0}^{D}h^{\ell/2}f_\ell(s,y). $$

Write $V_r=D^rV(Q)[y,\ldots,y]/r!$. Take a normalized Gaussian as the initial value for $f_0$ and zero initial data for the other terms. Solve

$$ i\partial_s f_\ell=(-\Delta_y/2+V_2)f_\ell+\sum_{r=1}^{\ell}V_{r+2}f_{\ell-r}. $$

Quadratic propagation takes Gaussians to Gaussians and acts linearly on coordinates and derivatives by conjugation. Each term is thus a polynomial times a Gaussian, with a uniformly positive decay rate on the compact set over the fixed time interval. Multiply by a smooth cutoff equal to one within a small radius of the position trajectory and zero beyond a larger radius. Choose even the larger radius smaller than the distance to the collision set.

The terms from derivatives of the cutoff and the initial error are exponentially small. Expanding the potential through order $D+2$ gives a residual of norm $O_K(h^{(D+3)/2})$ in the original equation. Duhamel’s formula costs one factor of $h$ in the denominator. Applying $W$ to the packet with the cutoff removed gives a polynomial times a Gaussian in phase space as well. Outside radius $R_h$ it is small to every order.

> For the discrete grid in the earlier draft, an error of $O(h^2)$ per packet sufficed. For arbitrary inputs the next step costs a factor of $h^{-D/2}$. We compensate by expanding through order $D$.

---

# Comparing probabilities while preserving phase information

## 8. Coupling cell probabilities

Actually measuring the initial phase-space coordinates would generally alter the superposition. Here we construct a joint distribution to compare the separately computed initial and final probabilities. We make no assumption of continuous measurement.

Take as input vertices the cells that intersect $K$, with probabilities given by the initial Husimi mass of their intersections with $K$. Draw an edge to an output cell whenever some point of that cell lies within distance $R_h$ of the classical image of the corresponding input intersection. For each $h$ there are only finitely many such vertices and neighbors.

For any subset of input vertices let $F$ denote the union of their regions and $T$ the union of the adjacent output regions. The operator $V=WU_h(t)W^*$ is a contraction. Integrating the square of the preceding column norm estimate over $F$ and bounding the operator norm by the Hilbert–Schmidt norm gives

$$ \|1_{T^c}V1_F\|_{\rm op}\leq \nu(K)^{1/2}O_K(h^{(D+1)/2})=O_K(\sqrt{h}). $$

Split $W\psi$ into its parts inside and outside $F$ and apply the triangle inequality. Writing $p$ for the input probability and $q$ for the output probability gives

$$ \sqrt{q(T^c)}\leq\sqrt{1-p(F)}+O_K(\sqrt{h}),\qquad q(T)\geq p(F)-O_K(\sqrt{h}). $$

The error is uniform over all subsets. Build a network with source-to-input capacities equal to the input masses, capacity 2 on each edge between inputs and outputs, and output-to-sink capacities equal to the output masses. By the max-flow min-cut theorem, the matched mass is at least $\mu_h(K)-O_K(\sqrt{h})$. Indeed, the minimum cut capacity is the total input mass minus the largest deficit in neighboring output mass.

Couple the residual masses arbitrarily, recovering the conditional distributions within each cell if necessary. Call the event corresponding to the mass routed along the edges $E$ and write $p_h=\Pr(E)$ and $u_h=1-p_h$. Then

$$ p_h\longrightarrow\mu(K),\qquad H(Y\mid E)\leq H(X\mid E)+O_K(\log_2 L). $$

From now on, $H(\,\cdot\mid E)$ denotes entropy conditioned on the success event. The last inequality follows because the classical flow is locally Lipschitz near $K$ and each input cell can reach at most polynomially many output cells in $L$. On success, the actual matched output point also lies within $O_K(R_h)$ of the classical image of the input point. Constants in $O_K$ may depend on the fixed set. We assume no uniformity as it approaches the collision set.

---

# At which scales does information appear?

## 9. Counting information separately at several scales

Use finitely many grid scales, from side length 1 down to $2^{-\lfloor L/2\rfloor}$. The integers $0=n_0<\cdots<n_m=\lfloor L/2\rfloor$ may depend on $h$. Keep the number of stages $m$ fixed and write $X^{(j)}$ for the cell indices of the nested grid of side $2^{-n_j}$ at each stage. The final width lies between $\sqrt{h}$ and $2\sqrt{h}$, leaving the coefficient unchanged.

At each stage select at most $k$ particles to form a set $J_j$. We sum the new information contributed at each stage by the particles left out at that stage.

$$ B_h=\sum_{j=1}^{m}H(X^{(j)}_{J_j^c}\mid X^{(j-1)}),\qquad X=X^{(m)}. $$

**Readout condition.** If $B_h=o(L)$, then on the success event, where the classical solution exists, the final cells on either side determine the initial cell information up to the leading logarithmic term. We now estimate the error.

In $A$ choose a set $R$ of $|J_j|$ labels. By Section 6, finitely many local inverses of $z\mapsto((\Phi_t z)_R,z_{J_j^c})$ suffice to cover $K$, and each can be taken Lipschitz. The same holds on side $B$.

Given the output cell and the input cells of the unselected particles at that stage, each local inverse locates the original point to within $O_K(2^{-n_j}+R_h)$. The number of candidates at each stage is at most polynomial in $L$. Only finitely many initial coarse cells meet $K$. By the chain rule, for either $C=A,B$,

$$ H(X\mid Y_C,E)\leq B_E+O_K(\log_2 L). $$

Here $B_E$ denotes $B_h$ with each term conditioned on success. Writing $B_F$ for the corresponding quantity on failure, we have $p_h B_E+u_h B_F\leq B_h$ since conditioning reduces entropy on average. Combining this with Section 8 gives

$$ I(Y_A;Y_B\mid E)\geq H(X\mid E)-2B_E-O_K(\log_2 L). $$

> With a single stage, a fixed choice of $J$ and $H(X_{J^c})=o(L)$, we recover the condition of Section 2. Several stages allow the roles to switch, with particle 1 supplying the coarse information and particle 2 the fine information, for example.

---

# Completing the proof of the main estimate

## 10. Combining success and failure

Abbreviate $p=p_h$ and $u=u_h$, and let $F$ be the failure event. Revealing the single bit that indicates success or failure can increase the mutual information by at most one bit. Combining Sections 4, 5, 8 and 9 gives

$$ pH(X\mid E)-2pB_E-O_K(\log_2 L)\leq S_A\leq pH(X\mid E)+3duL+O_K(\log_2 L). $$

The upper bound uses the output entropy on the smaller side. For inputs on the failure event, the new coordinates of the selected particles at each stage require at most $6k(n_j-n_{j-1})$ bits. The second moment bound gives a uniform entropy bound for the initial grid of side 1. Thus

$$ uH(X\mid F)\leq u d L+u B_F+O(1). $$

The difference between $H(X)$ and $pH(X\mid E)+uH(X\mid F)$ is at most one bit. Substitution, together with the estimates for the conditional quantities $B_E,B_F$, yields

$$ H(X)-2B_h-duL-O_K(\log_2 L)\leq S_A\leq H(X)+3duL+O_K(\log_2 L). $$

First take $h\to0$ and then let the mass of $K$ approach $1-e(t)$. Under the single-stage condition we have $H(X)-H(X_J)=o(L)$, giving the main estimate of Section 2. This does not require the constants depending on $K$ to be uniform.

## 11. The two-body result and a general upper bound

For two particles with nonzero relative angular momentum, the positive centrifugal term in the energy grows as the inverse square of the separation, dominating the negative gravitational term, which scales as the inverse separation. The separation stays away from zero, and bounded velocities preclude escape to infinity in finite time. Zero relative angular momentum occurs on a null set under any absolutely continuous distribution. Hence $e(t)=0$ at every fixed positive time.

In general, when $e(t)=0$, the successful outputs lie in a bounded region containing at most $O_K(h^{-d})$ cells on the smaller side, so $\limsup S_A/L\leq d$. For a product initial state assume the individual ratios $H(X_i)/L$ converge to $a_i$, ordered from largest to smallest. Selecting the top $k$ in a single stage gives

$$ \max(0,2\sum_{i\leq k}a_i-\sum_i a_i)\leq\liminf S_A/L\leq\limsup S_A/L\leq\min(d,\sum_i a_i). $$

For two particles the lower bound is $|a_1-a_2|$. If exactly one coefficient is positive, the bounds coincide. Sections 14 and 15 illustrate what happens when both are positive.

---

# Six-body estimates and preparation of initial states

## 12. Bounding the probability of losing a classical solution at short times

Suppose all standard Gaussian velocities have norm at most 6 and all initial separations are at least $0.05$. Until the minimum separation reaches $0.025$, each acceleration has magnitude at most $5/0.025^2=8000$. For $t\leq10^{-3}$ the displacement of each particle is bounded by $6t+4000t^2\leq0.010$. The minimum separation therefore cannot fall below $0.030$, and the solution exists throughout this interval.

Write $Z\sim N(0,I_3)$ for a velocity and bound the probability of a close pair by multiplying the upper bound on the density of the position difference by the volume of a ball. The union bound gives

$$ e(t)\leq6\Pr(|Z|>6)+15\frac{0.05^3}{6\sqrt{\pi}}<0.00018. $$

Here $\Pr(|Z|>6)=\mathrm{erfc}(6/\sqrt{2})+6\sqrt{2/\pi}\exp(-18)$. Before rounding, the bound is approximately $0.00017675855$. For the coarse family, Section 10 gives $3d e(t)\leq0.00486$. The lower bound for the fine family uses the uniformity described next.

## 13. A common wave packet construction

For each particle set $m=\lceil L\rceil$ and assign weights proportional to the standard Gaussian density on the grid $m^{-1}\mathbb{Z}^6\cap[-m,m]^6$. Call each point a parent. For selected particles only, replace each parent by a small grid of diameter $o(1/m)$. Require a minimum spacing of $c\sqrt{h}L^3$. At each point multiply $g_z$ by the square root of its weight and an arbitrary unit complex number. Normalize the sum for each particle and take the product across particles.

The absolute value of the overlap is $\exp(-|z-z'|^2/(4h))$. The integral of the absolute value of a cross term in the Husimi density is likewise bounded by $C\exp(-c'|z-z'|^2/h)$. If the point count grows at most polynomially in $1/h$, all the cross terms together contribute $O(h^\infty)$. Thus the initial probability distribution agrees to every order in total variation with the distribution obtained by drawing parent and child labels and adding Gaussian noise of width $O(\sqrt{h})$.

For one particle place $M=h^{-b+o(1)}$ equally weighted packets at each parent. For example, use an even number $2\lfloor h^{-b/6}/(2L^6)\rfloor$ of points per side, arranged at half-integer multiples of the spacing $\sqrt{h}L^3$, with $0<b\leq3$. Each parent of a coarse particle remains a single point. Couple the construction of Section 8 to the initial Gaussian noise model by conditioning on the common initial point. Include the total variation error in the exceptional set. The success event agrees with the event that the original parent configuration belongs to $K$ up to a probability of $o(1)$, because the boundary has measure zero and the small displacements shrink uniformly.

The parent information is $O(\log_2 L)$, and the child label can be read from the cell index with error probability $o(1)$. In the reverse direction, the noise has bounded entropy in cell units. Controlling the exceptional set by Section 5 gives $pH(X\mid E)/L\to\mu(K)b$. The first estimate of Section 10 yields the lower bound $(1-e(t))b$, which for $b=3$ is at least $2.99946$.

---

# Counterexample 1. The packet count does not determine the coefficient

## Varying weights and spacing

Place one packet at the center of each parent and $M=h^{-3+o(1)}$ packets around it. Give the center probability $1-a$ and each surrounding packet probability $a/M$. Fix $0<a<1$ and keep the other particles coarse. The spacing of neighboring packets satisfies Section 13.

$$ H(X_1)=H_2(a)+a\log_2 M+o(L),\qquad S_1/L\longrightarrow3a\quad(N=2). $$

Here $H_2$ is binary entropy. For example, retaining probability $2/3$ at the center gives coefficient 1, while retaining $1/3$ gives coefficient 2. The same number of packets gives different coefficients. For six particles the success contribution in Section 10 is $(1-e(t))3a$ and failure adds at most $3d e(t)$.

Conversely, even with equal weights, if all children cluster within radius $o(\sqrt{h})$ and their phases align at the parent, the normalized sum of each group approaches the parent packet. For example, keep the positions fixed and vary only the momenta by at most $h^2$. The norm difference for each term is $O(h^{3/2})$. Since the number of parents grows at most polynomially in $L$, the overall error also vanishes. Section 5 and a coupling based on total variation then give a two-body example with coefficient zero.

## Matching second moments at finite $h$

In the symmetric grid examples, first rescale all centers for each particle by a common factor so that the covariance of the centers is $(1-h/2)I$. Each packet has its own covariance $(h/2)I$. Then transform each center by $z\mapsto a+(I+D')z$, where $a$ is a vector and $D'$ a real symmetric matrix. The quantum mean and symmetrized covariance of the normalized state are

$$ (a,(1-h/2)(I+D')^2+(h/2)I)+O_{C^1}(h^\infty). $$

In the separated examples, differentiating the cross terms costs at most polynomial factors. The derivative of the leading term at the origin is uniformly invertible. Fixed-point iteration using the inverse of the linearization at the origin is a uniform contraction in a sufficiently small fixed ball. Thus for any phases, a correction of size $O(h^\infty)$ sets the mean to zero and the covariance to $I$ exactly.

> The examples agree in quantum means, symmetrized covariances and classical limits. Their full Husimi densities need not coincide at finite $h$. The norm difference introduced by the small corrections remains $O(h^\infty)$ after unitary evolution.

---

# Counterexample 2. Identical probability weights and different coefficients

## 14. Adding fine structure to both particles

At every parent use the same six-dimensional grid pattern for each particle. Arrange the points symmetrically about the center on a half-integer grid and divide the parent weight equally. Choose the point count per coordinate and the total count per parent for each particle as follows.

$$ n=2\lfloor h^{-1/4}/(2L^6)\rfloor,\qquad M=n^6=h^{-3/2+o(1)}. $$

**Preparation A.** Give particle 1 grid spacing $h^{1/4}L^3$ and particle 2 spacing $\sqrt{h}L^3$.

**Preparation B.** Give both grids spacing $\sqrt{h}L^3$.

Both preparations have $H(X_i)/L\to1.5$ for each particle and $H(X)/L\to3$ jointly. Passing from the parent and child labels to the cell index adds only $O(1)$ from Gaussian noise. In the reverse direction, errors in distinguishing neighboring centers contribute only $o(L)$. The weight distributions, counts, classical limits, means and covariances agree.

## Preparation A has coefficient 3

For the intermediate cell width in Section 9 use the power of two nearest to $h^{1/4}$. The diameter within one parent for particle 2 is $O(h^{1/4}L^{-3})$, so at this stage the information from particle 2, including its parent label, is only $O(\log_2 L)$. For particle 1 the intermediate grid alone identifies the child. Further refinement adds only the contribution of Gaussian noise.

Thus choosing $J_1=\{1\}$ at the coarse stage and $J_2=\{2\}$ at the fine stage gives $B_h=o(L)$. Section 10 with $e=0$ yields $S_1/L\to3$. The conclusion holds for every sequence of phases.

## Preparation B has limsup at most 1.5

For each particle the points within a parent lie in a ball of radius $O(h^{1/4}L^{-3})$. The classical flow is locally Lipschitz near $K$. Even accounting for the coupling of Section 8 and the initial Gaussian noise, the output on either side for a given parent pair lies with probability $1-o(1)$ in a phase-space ball of radius $O_K(h^{1/4})$. Here we restrict to the part matched to $K$.

At most $O_K((h^{1/4}/\sqrt{h})^6)=O_K(h^{-3/2})$ cells intersect that six-dimensional region. The number of parents is polynomial in $L$. Controlling the unmatched part by Section 5 and enlarging $K$ gives $\limsup S_1/L\leq1.5$ for all phases. We show next that this bound is attainable.

---

# Lower bound for Counterexample 2. Choosing the phases

## 15. Attaining coefficient 1.5 in preparation B

First fix $t$ and a compact set $K$ satisfying the regularity conditions above. Keep only the terms with parent pairs in $K$ and regard the evolved wave function as an integral kernel between the two particles. Let $i$ range over all labels of particle 1 and $j$ over those of particle 2, and write $a_i,b_j$ for the square roots of their respective weights. We leave the retained part $G$ below unnormalized. The initial normalization factor for the full state differs from one by $O(h^\infty)$.

$$ G=\sum_i a_i\epsilon_i B_i,\qquad B_i=\sum_{j:\,{\rm parent}(i,j)\in K} b_j U_h(t)(g_i\otimes g_j). $$

The Hilbert–Schmidt norms of $B_i$ are uniformly bounded by initial orthogonality and unitarity. Moreover,

$$ \max_i\|B_i\|_{\rm op}\leq h^{3/4-o(1)}. $$

For the phase selection step, use the grid with the covariance of the centers corrected using only diagonal terms. Indeed, fix $i$ and a parent of particle 2. The derivatives in Section 6 are invertible on both output sides. As the small grid shrinks in diameter, the variation of the derivatives can be made arbitrarily small. Integration along line segments then gives a separation of at least $c_K\sqrt{h} L^3$ between the final centers on each side. Apply the local isometry $W$ on both sides and use Section 7 to restrict each branch to a ball of radius $\sqrt{h} L^2$.

Distinct branches of the same parent have mutually orthogonal row spaces and mutually orthogonal column spaces. Thus the largest block norm bounds the operator norm, giving $O(M^{-1/2})$. The parent count is polynomial in $L$ and the total truncation error is $O_K(h^{7/2})h^{-3/4+o(1)}$. This proves the estimate.

Choose independent phases $\epsilon_i$ uniformly on the unit circle. For any integer $m\geq2$,

$$ \mathbb{E}\,\mathrm{Tr}(GG^*)^m\leq m!\,\max_i\|B_i\|_{\rm HS}^2\,\max_i\|B_i\|_{\rm op}^{2m-2}. $$

In the expansion, only terms with matching multisets of indices for phases and conjugate phases survive. Bound each trace by using Hilbert–Schmidt norms for two factors and operator norms for the rest. There are at most $m!$ permutations, and $\sum_i a_i^2=1$.

Hence for any small fixed $\xi>0$, choosing a sufficiently large fixed $m$ gives $\|G\|_{\rm op}\leq h^{3/4-\xi}$ with high probability. We will transfer this estimate to the final Schmidt coefficients.

---

# Must the phases be chosen anew for each time?

## An existence proof with phases independent of time

By the Markov bound in Section 15, the failure probability at a fixed time is $O_m(h^{2m\xi-3/2-o(1)})$. The following argument gives one choice of phases that works for every fixed positive time.

Consider a countable collection of pairs consisting of a compact set $K$ of regular parent configurations and a time interval $I$. Use finite unions of closed boxes with rational endpoints in space and closed intervals with positive rational endpoints in time. Include all pairs for which every trajectory from $K$ exists through the right endpoint and the required derivatives are invertible throughout the interval. For every $t>0$, among the pairs satisfying $t\in I$ we can take $K$ of mass arbitrarily close to one. This follows from openness, compactness and Section 6.

For each pair use a uniform time grid with spacing at most $h^4$. The corresponding regular initial packets satisfy $\|\widehat H_h(g_i\otimes g_j)\|_2=O_K(1)$. Indeed, the initial centers stay away from collisions, and in the Gaussian tails the singularity $|r|^{-2}$ is locally integrable in three dimensions. The sum of the absolute values of the coefficients is at most of order $h^{-3/2+o(1)}$, so

$$ \|\partial_t G\|_{\rm HS}\leq h^{-5/2-o(1)},\qquad h^4\|\partial_t G\|_{\rm HS}=o(h^{3/4}). $$

Choose $2m\xi>11/2$ and apply the union bound over all time grid points. The failure probability tends to zero, and the estimate above absorbs the interpolation error. Enumerate the triples $(K,I,\xi)$ for $\xi=1/n$ and choose phases that succeed simultaneously for a finite initial segment of the list. Let the segment length grow sufficiently slowly as $h\to0$. This diagonal argument proves existence but gives no efficient algorithm for finding the phases.

## Passing to the Schmidt coefficients

The norm of the difference between the exact wave function and $G$ is at most $\sqrt{1-\mu(K)}+o(1)$. Write $\lambda_\ell$ for the eigenvalues of the reduced state in decreasing order. Projecting on one side onto the leading $r=\lfloor h^{-3/2+\eta}\rfloor$ eigenvectors gives

$$ \left(\sum_{\ell\leq r}\lambda_\ell\right)^{1/2}\leq\sqrt{r}\,\|G\|_{\rm op}+\sqrt{1-\mu(K)}+o(1). $$

If $2\xi<\eta$, the first term tends to zero. The remaining eigenvalues are each at most $1/r$ and have total weight at least $\mu(K)-o(1)$. Hence the liminf is at least $\mu(K)(1.5-\eta)$. Enlarge $K$ and let $\eta$ tend to zero. This matches the upper bound of Section 14. The small correction for exact moment matching described in Counterexample 1 (page 11 of the original) can be applied after the phases have been chosen.

---

# What changes from two to six particles?

## 16. A six-body counterexample and fixed short-range regularization

Add four coarse particles to the two particles of Section 14 and take a one-versus-five bipartition. Preparation A meets the condition of Section 9 and $H(X)/L\to3$. In preparation B the output cell count on the one-particle side obeys the same upper bound as in Section 14, since the four coarse particles increase the number of parent configurations by only a polynomial factor in $L$. For $0<t\leq 10^{-3}$,

$$ \liminf S_A^{({\rm A})}/L\geq3-3e(t)\geq2.99946,\qquad \limsup S_A^{({\rm B})}/L\leq1.5+9e(t)\leq1.50162. $$

These estimates are independent of the specified phases. The two-body counterexample therefore extends to six particles with the same standard Gaussian classical limit.

Consider the short-range regularization $V_\varepsilon=-\sum_{i<j}(|Q_i-Q_j|^2+\varepsilon^2)^{-1/2}$. For fixed $\varepsilon>0$ the accelerations are bounded, so all trajectories exist globally and the flow is real analytic. One can also show that at any fixed positive time none of the determinants in Section 6 vanishes identically. The scaling law becomes

$$ \Phi_t^\varepsilon(D_a z)=D_a\Phi_{t/a^{3/2}}^{\varepsilon/a}(z). $$

Choose a fixed configuration for which the leading matrix in Section 6 is invertible and let $a\to\infty$. In a collision-free neighborhood of that configuration, the short-time expansion on the right is uniform down to zero regularization length. Its leading term converges to the Newtonian one. Thus there is a point of invertibility, and real analyticity makes the degeneracy set null. We may take $e=0$ in Section 10.

**Caution about interchanging limits.** For any $\varepsilon(h)\to0$, the flows and the required derivatives of finite order converge uniformly on a compact set $K$ of regular Newtonian trajectories. The constants of Section 7 and the estimates for the local inverses in Section 9 can be made uniform. The absolute value of the gravitational term in Section 5 is bounded by its Newtonian counterpart. Thus the error in Section 10 can use the Newtonian value of $e(t)$.

For two particles this value is zero, so under the conditions of Section 2 the same leading term persists for any vanishing regularization length. For six particles we cannot generally set $e(t)=0$. The result at fixed regularization length alone does not justify interchanging the two limits freely.

---

# Pitfalls at zero coefficient and short times

## 17. Divergence with coefficient zero

In the two-body setting of Section 13 give the children of particle 1 equal weights within each parent and use $M=2^{\sqrt{L}+o(1)}$ packets per parent, rounding the point counts for the six-dimensional grid. Particle 2 has only parents. Since $H(X_1)=\sqrt{L}+o(\sqrt{L})$, the logarithmic coefficient is zero.

On the other hand, fix a regular compact set $K$ and use the first inequality of Section 10. We have $pH(X\mid E)\geq(\mu(K)-o(1))\log_2 M$. The child label is independent of the parent, the success event differs from parent membership in $K$ by a probability of only $o(1)$, and the finest cells allow decoding with error probability $o(1)$. For the finite set of children, the entropy error is bounded by the binary entropy of the error probability plus the error probability times $\log_2 M$.

Both the information from the unselected particle 2 and the transport error are $O_K(\log_2 L)$, so choosing $\mu(K)>0$ yields $S_A\to\infty$. A zero coefficient does not imply boundedness.

## 18. Fixed times and joint limits must be distinguished

A product initial state has $S_A=0$ at time zero. For each fixed $h$, strong continuity and the energy estimate of Section 5 imply that the entropy tends to zero as time approaches zero. Indeed, the mean harmonic oscillator excitation number is uniformly bounded on bounded time intervals at fixed $h$. Any finite set of leading eigenvalues varies continuously, and a Gibbs bound makes the contribution of the tail uniformly small.

Thus even for a two-body family with coefficient 3 at every fixed positive time, taking $0<t_h<h$ sufficiently small gives $S_A(h,t_h)<1$ and hence coefficient zero. The fixed-time conclusion cannot be applied to every short-time path.

## Correction to the earlier draft

The local Hermite basis used in the earlier upper bound must match the momentum as well as the position and width. In $d$ dimensions with center $(q,p)$, use

$$ h^{-d/4}e^{ip\cdot(x-q)/h}\varphi_n((x-q)/\sqrt{h}). $$

Omitting the momentum can lead to excitation numbers of order $1/h$ even for a momentum of order one. Here we derived the upper bound independently using the Husimi measurement inequality.

---

# Numerical checks

## 19. Checks independent of the analytical arguments

The accompanying Python code uses NumPy and SciPy and specifies the input coordinates explicitly. The ODE integrator is DOP853, with absolute tolerance $2\times10^{-15}$ and relative tolerance $5\times10^{-14}$. The computations use ordinary floating-point arithmetic and are subject to rounding errors.

**Short-time exponent.** For a noncircular two-body orbit, the determinant in Section 6 divided by its leading term at $t=10^{-2},10^{-3},10^{-4}$ gave $1.0206271,\ 1.0020353,\ 1.0002033$, respectively. For the circular orbit, the return error after one period was about $4.1\times10^{-14}$ and the smallest singular value of the cross derivative was about $5.7\times10^{-15}$. The analytical example in Section 6 also confirms this degeneracy.

**Six-body derivatives.** For one configuration at time $0.125$, we checked 36 one-to-one, 225 two-to-two and 400 three-to-three choices of input and output labels. The smallest singular values in the three groups were approximately $3.09\times10^{-6},\,8.78\times10^{-8},\,8.78\times10^{-8}$, respectively. The largest absolute componentwise difference between the solution of the variational equations and a centered finite difference in one direction was about $1.23\times10^{-10}$. We checked the same numbers of blocks at fixed regularization length $0.15$. Testing one configuration cannot establish almost-everywhere invertibility.

**Phase average.** We checked the trace expansion in Section 15 with three small matrices and all 64 assignments of fourth roots of unity as phases. For $m=3$ the left side was approximately $0.547$ and the upper bound approximately $3.437$. This checks consistency for finite matrices.

## A warning about discarding phases

As a separate finite model, consider the permutation induced by $(a,b)\mapsto(a+b,a-b)$ modulo 17. Uniform initial amplitudes give a product output with zero entropy. Multiply the first particle’s amplitudes by $\exp(2\pi i\,a^2/17)$. Since the inverse map gives $a=(x+y)/2$, removing local phases leaves an output matrix proportional to the normalized Fourier matrix. The entropy is therefore $\log_2 17\approx4.08746$ bits. Both the input and output label probabilities are uniform.

> This finite model illustrates the danger of assuming that classical label probabilities alone always determine quantum entropy. It gives no counterexample for a gravitational system. The numerical checks do not include a direct solution of the six-body quantum Schrödinger equation.

---

# Prior work and scope

## Original sources and standard results used here

- [OpenAI, Newtonian explosions and superlinear escape in the semiclassical limit](https://github.com/openai/math/tree/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026) (2026), Section 12.5, Theorem 12.3 and Corollary 12.4. The divergence argument also uses classical trajectories that exist for all time. The manuscript states that it gives no rate of divergence.
- [M. J. W. Hall et al., Maximum observable correlation for a bipartite quantum system](https://arxiv.org/abs/quant-ph/0609076) (2006), Eq. (4). The mutual information of local measurement outcomes is bounded by the reduced entropy on each side.
- [S. Floerchinger, T. Haas, H. Müller-Groeling, Wehrl entropy, entropic uncertainty relations and entanglement](https://arxiv.org/abs/2103.07229) (2021). The Husimi representation and Wehrl mutual information. Related to Sections 3 and 4.
- [M. Berra et al., Gabor Frames of Gaussian Beams for the Schrödinger equation](https://arxiv.org/abs/1501.04949) (2015). Higher-order approximations with Gaussian wave packets. Here we restrict to tubes around trajectories away from singularities and specify the cutoff explicitly.
- [J. Cotler, F. Hernández, An Egorov Theorem for Wasserstein Distances](https://arxiv.org/abs/2509.07185) (2025), Theorem 1.1. Transport estimates for Husimi probabilities under smooth admissible Hamiltonians. We do not assume direct applicability to the singular Newtonian potential.
- [M. X. Goemans, Lecture notes on flows and cuts](https://math.mit.edu/~goemans/18453S17/flowscuts.pdf) (2017). The max-flow min-cut theorem on finite networks, used for the probability coupling in Section 8.
- [A. Winter, Tight uniform continuity bounds for quantum entropies](https://arxiv.org/abs/1507.07775) (2016), Lemma 15. Continuity under an energy constraint, supplementing Section 18.

## Limits of the claims

This derivation relies neither on the original paper’s noncomputability result nor on the construction of six-body noncollision singularities. Sections 2, 9 and 10 specify when an exact leading term is available. A gap remains between the bounds in the general case where several particles carry fine information at the same scale or where classical solutions cease to exist on a set of positive mass.

> Two issues remain open within the scope of this note. How do phases contribute at scales where information overlaps? How much quantum entropy comes from the part for which classical solutions cease to exist? The literature review warrants no claim of priority or of a theorem verified by independent third parties.
