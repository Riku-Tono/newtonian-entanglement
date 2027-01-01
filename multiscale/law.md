# Multiscale laws for entanglement divergence I. Upper bounds and typical phases

1 January 2027. Research draft. We assume the local propagation results of the [earlier note, §§3–10](../log/verification/entropy-audit.md#L59-L231) and prove the new steps below. External peer review, formal verification, and an assessment of priority are pending.

**Main conclusions.** Tracking information across scales determines the largest possible entanglement coefficient. The actual coefficient depends on how the images of the points under the classical flow overlap on each side of the partition and how the phases align. We distinguish three cases.

1. When only the entropies at each scale are prescribed, the upper bound $U$ is attainable in the two-body problem (§§1, 5).
2. Suppose the exceptional mass for the classical flow is $e=0$ and the centers and weights of separated wave packets are also prescribed. Randomizing the phases independently for each particle attains the bound $F_h$ in the sense of convergence in probability (§§2–4).
3. For other phase choices, the coefficient can fall below $F_h$. Section 6 gives a general procedure that retains the phases. [Part II](phase.md) constructs an example in which the coefficient varies even with the centers and weights fixed.

## 1. Setting and upper bound from scale-dependent data

Consider $N=2,6$ distinguishable particles of unit mass in three dimensions with Newtonian attraction and $G=1$. Take $h$ dimensionless and set $L=\log_2(1/h)$, $P=-ih\nabla$, and $D=3N$. The Hamiltonian is
$$
\widehat H_h=|P|^2/2-\sum_{i<j}|Q_i-Q_j|^{-1}.
$$
The initial state is a pure product, $\langle |Q|^2+|P|^2\rangle_0=O(1)$, and the initial Husimi probability measure $\mu_h$ converges weakly to an absolutely continuous probability measure $\mu$. Fix $t>0$ first. Let $A|B$ be a nontrivial particle bipartition and $d=3\min(|A|,|B|)$. Write $S_A$ for the von Neumann entropy of the reduced state after evolution, in bits. Let $\Omega_t$ be the set of initial points for which the classical flow $\Phi_t$ is regular through time $t$, and set $e=1-\mu(\Omega_t)$. In the two-body problem, collisions and finite-time blowup are excluded outside the null set of zero relative angular momentum, so $e=0$. For the six-body problem we do not assume $e=0$.

For particle $i$, partition the outcomes of the initial Husimi measurement into six-dimensional cubes of side $h^\alpha$ and denote the cell index by $X_i^\alpha$. Superscripts denote scales throughout.
$$
f_{i,h}(\alpha)=H(X_i^\alpha)/L,\qquad 0\le\alpha\le 1/2.
$$
Changing to a grid whose spacing differs by at most a factor of two incurs an error of $O(1/L)$. Comparison on nested grids and the initial second-moment bound imply that any limit $f_i$ is nondecreasing, satisfies $f_i(0)=0$, and has Lipschitz constant at most 6. Pointwise convergence implies uniform convergence.

**Proposition 1.** If the limits exist, then
$$
\limsup_{h\to0} S_A/L\ \le\ U+3de,\qquad
U=\min_{0\le\alpha\le1/2}
\left\{\sum_i f_i(\alpha)+d(1-2\alpha)\right\}. \tag{1}
$$
In addition, $\limsup S_A/L\le3d$ holds unconditionally. When $e=0$, equation (1) adds the information already distinguishable at each scale to the logarithm of the number of cells remaining on the smaller side and takes the tightest constraint.

**Proof.** Use the probabilistic coupling of §§7–8 of the earlier note. For any regular compact set $K\subset\Omega_t$ with $\mu$-null boundary, on a set of mass $\mu(K)+o(1)$ the final cell lies within $O_K(\sqrt h L^2)$ of the classical image of the initial point. Given a single coarse initial cell, local Lipschitz continuity bounds the number of candidate final $\sqrt h$ cells on the smaller side by $C_K(h^\alpha/\sqrt h+L^2)^{2d}$. If the coarse grid does not align with the input grid at the last step of the coupling, recover the conditional distribution within each cell. For failure probability $u$, the weighted output entropy on failure is bounded by $3duL+O_t(1)$ (§5 of the earlier note). Add one bit for the success indicator, use $S_A\le H(Y_{\rm small})+O(1)$ and the product structure of the initial state, and let $h\to0$ first, then $\mu(K)\uparrow1-e$. The scale $\alpha$ was arbitrary. □

### 1.1. Lower bound and a sufficient condition for uniqueness

Let $k=\min(|A|,|B|)$. At each scale where the derivatives exist, arrange the values $f_i'(\alpha)$ in decreasing order as $g_1(\alpha),\ldots,g_N(\alpha)$. Lipschitz continuity ensures this is possible almost everywhere. We use
$$
V_k=\int_0^{1/2}\left(2\sum_{i=1}^k g_i(\alpha)-\sum_{i=1}^N g_i(\alpha)\right)d\alpha,\qquad
\max(0,V_k-de)\le\liminf S_A/L . \tag{1a}
$$
We take the positive part **after** integration. Optimality of this lower bound for all profiles remains open.

Indeed, on each interval of a fixed finite partition, choose the $k$ particles with the largest increments $\Delta f_i$. In §9 of the earlier note, take the nested widths to be the dyadic widths closest to $h^\alpha$ at the respective endpoints. By the initial product structure, the conditional entropy of the remaining particles equals the sum of their individual entropy increments from the preceding stage. Thus, dividing [line 229 of the earlier note](../log/verification/entropy-audit.md#L219-L231) by $L$ gives a lower bound obtained by taking twice the sum of the largest $k$ increments minus the total increment on each interval, summing over intervals, and subtracting $de$. After $h\to0$, refine the dyadic partition. The interval averages of the derivatives converge to the respective $f'_i$ in $L^1$. The sum of the largest $k$ components is 1-Lipschitz in the vector $\ell^1$ distance, which yields (1a).

In particular, for two particles $e=0$ and
$$
\boxed{\quad\operatorname{Var}_{[0,1/2]}(f_1-f_2)
\le \liminf S_1/L\le\limsup S_1/L
\le \min_\alpha\{f_1(\alpha)+f_2(\alpha)+3-6\alpha\}\quad}.
$$
Here $\operatorname{Var}$ denotes total variation. If the endpoints coincide, they determine the coefficient for all phases. For example, if the scales at which the two particles gain information are disjoint up to a null set, i.e., $f'_1 f'_2=0$ almost everywhere, both endpoints equal $f_1(1/2)+f_2(1/2)$. This includes the single-particle formula and preparation A in the earlier note. The particle that gains information may switch infinitely often as the scale varies.

## 2. Law for fixed centers and weights

Using standard coherent wave packets $g_z^h$, prepare each particle by normalizing $\sum_i\sqrt{p_i}\,\epsilon_i g^h_{z_i}$. Here $i$ labels packets of a single particle, with a separate list for each particle. Assume $\sum p_i=1$ and $|\epsilon_i|=1$. Within each list the separation is $\ge c\sqrt h L^3$, the total number of packets and the largest center norm grow at most polynomially in $1/h$, and the weighted second moments are uniformly bounded. Write $a$ for a tuple of all particle labels, $w_a$ for its product weight, and $z_a$ for its joint center. By approximate orthogonality the squared norm of any partial sum equals the sum of its weights plus $O(h^\infty)$, uniformly in the phases. The empirical probability measure of the centers has the same weak limit $\mu$.

For the tuples with $z_a\in\Omega_t$ only, locate $\Phi_t(z_a)$ in cells $x_a,y_a$ of width $\sqrt h$ on the two sides. Define the marginal weights without renormalizing them,
$$
p_x^A=\sum_{a:x_a=x}w_a,\qquad p_y^B=\sum_{a:y_a=y}w_a.
$$
The following finite sum is the candidate coefficient. Omit zero weights.
$$
s_a=\min\left\{d,\frac{-\log_2 p^A_{x_a}}{L},\frac{-\log_2 p^B_{y_a}}{L}\right\},
\qquad F_h=\sum_{z_a\in\Omega_t}w_a s_a . \tag{2}
$$

**Proposition 2.** For all phases, $S_A/L\le F_h+3de+o(1)$. Moreover, if the phases of all labels of each particle are independent and uniform on the unit circle, then for any $\eta>0$,
$$
\Pr\{S_A/L<F_h-de-\eta\}\longrightarrow0 . \tag{3}
$$
Thus when $e=0$, $S_A/L-F_h\to0$ in probability. Also for $e=0$, with centers and weights fixed at each $h$, we have $\sup_{\rm phases} S_A/L=F_h+o(1)$. This requires no convergence of $F_h$ itself. One can choose phases simultaneously for finitely many times and partitions. To preserve the product state, we refrain from assigning independent phases to joint tuples $a$.

Equation (2) takes the smaller surprisal for each label tuple and averages at the end. Averaging the surprisals on each side first and then taking the smaller marginal entropy generally gives a looser upper bound.

### 2.1. Integrating the spectral tail to recover entropy

Let $\lambda_j$ be the eigenvalues of the exact reduced state in decreasing order and write $T_h(s)=\sum_{j>\lfloor h^{-s}\rfloor}\lambda_j$. The following estimate applies to arbitrary phases and also to general pure initial states.
$$
S_A/L=\int_0^{3d}T_h(s)\,ds+O_t(\log L/L). \tag{4}
$$
Indeed, the expectation of the oscillator $|P|^2+|Q|^2$ on the smaller side is $O_t(h^{-2})$. Its $j$th energy in ascending order is $\ge c_d h j^{1/d}$. Assigning the eigenvalues in decreasing order to the energies in ascending order minimizes the energy, giving $\sum j^{1/d}\lambda_j\le C_t h^{-3}$. Equivalently, sum over energy levels the fact that the weight projected onto a low-excitation subspace cannot exceed the corresponding sum of leading eigenvalues.

Using $\lambda_j\le1/j$ and nonnegativity of relative entropy with respect to the reference probability $c/[j(1+\log_2 j)^2]$, we obtain $0\le S_A-\sum\lambda_j\log_2 j\le O(1)+2\log_2(1+\sum\lambda_j\log_2 j)=O_t(\log L)$. Finally $\sum\lambda_j\log_2 j/L=\int_0^\infty T_h(s)ds$, and the integral over $s>3d$ is $O_t(1/L)$ by the preceding moment bound.

### 2.2. Preliminaries on compact sets

Choose $K$ in the regular set where the classical derivatives for all required pairs of particle blocks of equal size are invertible. After removing common labels, the proof in §6 of the earlier note using short-time expansion, scaling, and Fubini applies to arbitrary block sizes, beyond the 661 blocks checked numerically. Each partial map admits Lipschitz inverses on a finite cover by neighborhoods. We can take the boundary to be $\mu$-null and $\mu(K)$ arbitrarily close to $1-e$.

Write $F_K,s_{a,K}$ for (2) recomputed using only edges in $K$, with the marginal weights also restricted to $K$. Set $\delta_h=1-\sum_{z_a\in K}w_a\to 1-\mu(K)$. Bounding the change of logarithms when mass is added by $\log(1+x)\le x$ gives
$$
F_K-\frac{2\delta_h}{L\ln2}\le F_h\le F_K+d\delta_h. \tag{5}
$$
This avoids assuming convergence of the empirical mass on the entire open set $\Omega_t$.

Let $W$ be the isometry defined by standard coherent states and $R_h=\sqrt h L^2$. For an individual branch starting at $z_a\in K$, truncate its final image on both sides to balls of radius $R_h$ centered at the corresponding components of $\Phi_t(z_a)$. The norm error is $O_K(h^{(D+1)/2})$ (§7 of the earlier note). There are at most $O_K(h^{-D})$ separated points in $K$, so by Cauchy–Schwarz the truncation error for any partial sum is $O_K(\sqrt h)$. The local isometry $W_A\otimes W_B$ preserves the Schmidt coefficients.

## 3. Upper bound for arbitrary phases

Let $0<s<d$. Call an edge heavy if the marginal mass in $K$ exceeds $h^s$ on at least one side. First take the edges heavy on side A and handle the remaining heavy edges on side B. On each side there are at most $h^{-s}$ relevant cells. For the union $U$ of their $R_h$-neighborhoods, use
$$
B_U=W_C^*\mathbf1_U W_C,\qquad Q_U=\mathbf1_{[1/2,1]}(B_U)
$$
where $C$ denotes the side in question. We have $\operatorname{rank}Q_U\le2\operatorname{Tr}B_U\le C_D L^{4D}h^{-s}$ and $1-Q_U\le2(1-B_U)$. Thus we can approximate the heavy part with total rank $\le 2 C_D L^{4D} h^{-s}$ and error $O_K(\sqrt h)$. This projection is necessary because a support cutoff in phase space alone need not yield finite rank.

For any fixed $\gamma>0$, the squared error of best rank approximation satisfies
$$
T_h(s+\gamma)\le\delta_h+\sum_{a\in K:s_{a,K}\ge s}w_a+o_K(1).
$$
Here $a\in K$ abbreviates $z_a\in K$. We used unitarity of the exact evolution to bound the remaining weight. Moreover, all output from $K$ on the smaller side lies in a bounded region. The same projection gives $T_h(d+\gamma)\le\delta_h+o_K(1)$. Integration using (4) gives $S_A/L\le F_K+3d\delta_h+O(\gamma)+o_K(1)$. The upper bound follows from (5) and $\mu(K)\uparrow1-e$.


**Continuous distributions.** The same upper bound holds for any pure input upon replacing $w_a$ by the initial Husimi probability measure and the finite sum by an integral. Enlarge the heavy cells of the classical images from $K$ by $C_K R_h$ and set the projection threshold on both sides to $1/L$. Denote the projections by $Q_A,Q_B$. The squared approximation error beyond the sum of their ranks is bounded by
$$
\|[(1-Q_A)\otimes(1-Q_B)]\Psi(t)\|^2
\le (1-1/L)^{-2}\Pr(Y_A\notin U_A,\ Y_B\notin U_B)
$$
where $Y_C$ denotes the phase-space coordinates of the continuous Husimi measurement. Estimating the right-hand side by the coupling in §8 of the earlier note allows the same integration. The next result on typical phases assumes separated packets.

## 4. Lower bound for typical phases with dependent joint labels

For $0<s<d$, keep only edges satisfying $s_{a,K}\ge s$. On both sides each cell has remaining mass at most $h^s$. Truncate the transformed image of each branch to the two balls of §2.2 and regard it as an integral kernel $B_a$ between the two spaces. We have $\|B_a\|_{\rm HS}\le1$. Write the truncated sum as
$$
G=\sum_{a\ {\rm retained}}\sqrt{w_a}\left(\prod_{i=1}^N\epsilon_{i,a_i}\right)B_a
$$
The key estimate is
$$
\mathbb E\operatorname{Tr}[(GG^*)^2]\le C_K L^{C_D}h^s. \tag{6}
$$

Denote the four labels in the trace in order by $a,b,c,f$. A term survives phase averaging precisely when, for each particle, the two positive indices and the two negative indices agree as multisets. Thus for one of at most $2^N$ splittings of the particles into $S,T$, we can write
$$
a=(i,j),\quad b=(i,l),\quad c=(k,l),\quad f=(k,j)
$$
where $i,k$ label $S$ and $j,l$ label $T$. By the product structure the weight factor is $w_a w_c$. The trace has absolute value at most 1 and can be nonzero only if the final centers satisfy
$$
B_a^{\rm pos}\simeq B_b^{\rm pos},\quad
A_b^{\rm pos}\simeq A_c^{\rm pos},\quad
B_c^{\rm pos}\simeq B_f^{\rm pos},\quad
A_f^{\rm pos}\simeq A_a^{\rm pos}
$$
Here alone, $A^{\rm pos}, B^{\rm pos}$ denote phase-space points including both positions and momenta on the respective sides, and $\simeq$ means distance $\le2R_h$.

- If $|T|\le |B|$, fix $a$. The first proximity condition and knowledge of $i$ leave $O_K(L^{C_D})$ candidates for $l$. Indeed, use a regular local inverse on $|T|$ particles in $B$ and compare with the input separation. For each $l$, the second condition places the A side of $c$ in $O(L^{C_D})$ cells. The sum of $w_c$ is $O_K(L^{C_D}h^s)$.
- If $|T|>|B|$, then $|S|<|A|$. Count candidates for $k$ using the last condition and bound the sum of $w_c$ similarly using the third condition. An empty index set has one candidate.

Summing with weights $w_a$ gives (6). Assigning independent phases to joint labels would miss the rectangular cross terms included here.

Fix $\gamma>0$ and let $r=\lfloor h^{-s+\gamma}\rfloor$. Uniformly over all one-sided projections $P$ of rank at most $r$,
$$
\|P G\|_{\rm HS}^2\le\sqrt{r\,\operatorname{Tr}[(GG^*)^2]}=o_{\Pr}(1)
$$
Only now do we return to the untruncated sum, with a **norm** error of $O_K(\sqrt h)$. Adding the truncation error directly to the purity in (6) would spoil the estimate for large $s$. The squared norm of the discarded part is $1-\sum_{\rm retained}w_a+o(1)$, so using the projection onto the leading Schmidt vectors of the exact state gives
$$
T_h(s-\gamma)\ge\sum_{a\in K:s_{a,K}\ge s} w_a-o_{\Pr}(1)
\qquad(\gamma<s<d).
$$
Apply this simultaneously on a fixed finite mesh and use monotonicity to bound the integration error by the mesh size. By (4) and (5), taking $h\to0$, then sending the mesh size and $\gamma$ to zero, and finally taking $\mu(K)\uparrow1-e$ yields (3). □

## 5. A two-body construction attaining the bound from scale-dependent data

**Proposition 3.** Let $N=2$ and let the initial classical limit be a product of independent standard Gaussians. For any nondecreasing 6-Lipschitz functions $f_1,f_2$ satisfying $f_i(0)=0$, and for a single prescribed $t>0$, there exists a product of superpositions of separated wave packets such that $f_{i,h}\to f_i$ uniformly and $S_1/L\to U$. Hence (1) is the least universal upper bound when only these data are fixed. Equality may fail for particular arrangements.

**Construction with finitely many levels.** Fix $0=\alpha_0<\cdots<\alpha_m=1/2$. Give each particle finitely many equally weighted parent points. Choose them so that every pair of parents is regular, both single-particle derivatives to each output are invertible, and distinct parent pairs have distinct images on each output side. Sampling from an absolutely continuous distribution permits these choices. For the last condition, vary just one parent whose label differs and use the corresponding invertible derivative to avoid a null set. We will increase the number of parents later to approximate the standard Gaussian and its second moments.

Let the branching number for particle $i$ at level $j$ be $M_{ij}=\max(1,\lfloor h^{-b_{ij}}/L^{60}\rfloor)$ with $b_{ij}=f_i(\alpha_j)-f_i(\alpha_{j-1})$. At every node split the weight evenly among the same number of children. Set $r_j=h^{\alpha_j}$. For the child displacements, take a box of side $r_{j-1}/L^3$ and lay out a regular array of $\asymp_m(r_{j-1}/r_j)^6/L^{36}$ small boxes of side $r_j L^3$ separated by at least that width. Choose $M_{ij}$ of them uniformly without replacement, label them in random order, and sample a point independently and uniformly from the central half of each chosen box. The choices are independent across nodes and particles. Since $b_{ij}\le6(\alpha_j-\alpha_{j-1})$, there is sufficient room even after allowing for constants and the loss of $L^{36}$. Subsequent displacements are $O_m(r_j/L^3)$. Thus at each endpoint scale with $j\ge1$ we can decode the labels through that level with error probability $o(1)$. The remaining variation within a branch and the Husimi noise contribute $O_m(1)$ to cell uncertainty. At $j=0$ the uncertainty is $O_{\rm stage}(1)$ since each stage has finitely many parents. This gives the prescribed information at the endpoints.

**Collision probability of the images.** Draw two independent joint labels from the same tree according to the weights. On each side, compute the probability that they fall in the same output cell, averaging also over the tree. Distinct parent pairs contribute nothing for sufficiently small $h$. If the first differing level is $j$, the probability of agreement through the preceding levels is at most
$$
h^{\sum_i f_i(\alpha_{j-1})+o(1)} .
$$
Choose one particle whose labels differ. Given one of the two selected children, the conditional density of the other displacement is at most $C L^{18}r_{j-1}^{-6}$. Crucially, **do not condition on the small boxes outside the chosen pair**. Under uniform sampling without replacement, the marginal law of just two boxes agrees with the law of drawing two directly. Relative displacements at later nodes are independent. Near each parent, the inverse derivative from the chosen particle to the output side is bounded, so the conditional probability of landing in the same cell is at most
$$
C L^{18}(\sqrt h/r_{j-1})^6=C L^{18}h^{3-6\alpha_{j-1}} .
$$
The probability that the two labels agree through the final level is $O(h^{\sum_i f_i(1/2)+o(1)})$. Thus the expected sum of squared marginal cell weights on each side satisfies
$$
\mathbb E\sum_x(p^C_x)^2\le h^{U_m+o(1)},\qquad
U_m=\min_{0\le j\le m}\{\sum_i f_i(\alpha_j)+3-6\alpha_j\}.
$$

We can choose a tree satisfying this order bound on both sides. On each side the total mass of cells of weight greater than $h^{U_m-\eta}$ is $O(h^{\eta+o(1)})$. Therefore (2) is at least $U_m-o(1)$. Place all parents at this finite stage and their neighborhoods in one regular compact set and use §4 to obtain phases attaining this bound. At a fixed stage, finitely many parents give a discrete classical limit, but all labels lie in a regular $K$. Thus the proof of §1 applies at each endpoint and gives the matching upper bound.

Finally, increase the number of parents, refine the mesh, and take $h$ sufficiently small after fixing the constants at each stage. The discrepancy at any intermediate scale is controlled by the difference between neighboring endpoint values and $O(1/L)$. A diagonal choice, concatenating successive intervals of $h$ on which the estimates for each stage hold, gives a family defined along the full limit $h\downarrow0$. □

## 6. A general formula retaining phase information

Equation (2) alone need not give equality for every choice of phases. We give a procedure involving the action and the linearized flow that requires neither separation nor randomness. It still requires computing singular values of a matrix, so it does not reduce to a closed scalar formula.

Use the convention for $g_z$ on line 65 of the earlier note. For each $z\in K$, let $g^{(0)}_{z,t}$ denote the leading Gaussian solution obtained by truncating the potential to quadratic order about the trajectory. This is the $\ell=0$ term on lines 149–153 of the earlier note, including the classical action and momentum phase. From the initial wave function $\psi_h$ form
$$
B_{K,h}=\int_K \langle g_z,\psi_h\rangle\,g^{(0)}_{z,t}\frac{dz}{(2\pi h)^D}
$$
and regard it as a Hilbert–Schmidt kernel across the bipartition. Setting $E_r(B)=\inf_{\mathrm{rank}\,R\le r}\|B-R\|_{\rm HS}^2$ gives
$$
\left|S_A/L-\int_0^{3d} E_{\lfloor h^{-s}\rfloor}(B_{K,h})\,ds\right|
\le 6d\sqrt{1-\mu(K)}+o_K(1). \tag{7}
$$

Indeed, the adjoint of the isometry bounds the norm of the synthesis outside $K$ by $\sqrt{1-\mu_h(K)}$. Inside $K$, integrating the remainder of the order-$D$ expansion from the earlier note in Hilbert–Schmidt norm gives $O_K(\sqrt h)$. The synthesis operator for each correction $\ell=1,\ldots,D$ is $O_K(h^{\ell/2})$. After extracting the factor $h^{\ell/2}$, the Husimi kernel is bounded by $C_{K,M}(1+|w-\Phi_t z|/\sqrt h)^{-M}$ for every $M$, and the integrals in both $w$ and $z$ with respect to $d\nu$ are uniformly bounded. For the latter, use injectivity and volume preservation of the classical flow, then apply the Schur test. This controls the norm difference between $B_{K,h}$ and the exact state. The function $\sqrt{E_r}$ is 1-Lipschitz, and synthesis inside $K$ gives $\|B_{K,h}\|\le\|U_h(t) W^*\mathbf1_K W\psi_h\|+O_K(\sqrt h)\le1+O_K(\sqrt h)$. Integrating via (4) gives (7).

In the two-body problem, enlarging $K$ makes the error arbitrarily small. In the six-body case with $e>0$, the contribution of trajectories that cease to exist remains undetermined. Equation (7) removes the need to solve the full time evolution of the original singular Schrödinger equation directly. It offers no guarantee that the phase-sensitive integral or numerical rank calculation is fast.
