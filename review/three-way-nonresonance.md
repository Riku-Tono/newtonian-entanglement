# The three-body exchange lemma, its nonresonance condition and amplitudes where resonances persist

[日本語原稿](../ja/review/three-way-nonresonance.md) · [Japanese PDF](../ja/output/pdf/three-way-nonresonance.pdf) · [Reproduction checks](three_way_proof_checks.py)

2 January 2027 · Supplementary arguments and proposed refinements to [Part VI, Addendum 2](../ja/multiscale/gaussian-swap.md), §§2–5. The [synthesis](../ja/multiscale/three-way.md) uses the lemma to construct asymmetric outcomes. Equation numbering is independent of the [purity estimates](three-way-purity.md).

**Conclusion.** For equal masses in three dimensions, each fixed $t>0$ and any finite number of parents per particle, we can pass from a relative periodic orbit to simultaneous exchange across all parent triples. The condition for the required sign character is

$$
 \boxed{2\pi a+b\theta+c\phi+d\psi=0,\quad a,b,c,d\in\mathbb Z
 \quad\Longrightarrow\quad b+d\equiv0\pmod2.}
 \tag{N1}
$$

For all sufficiently small positive amplitudes outside an at most countable set, the four numbers $2\pi,\theta,\phi,\psi$ are linearly independent over the rationals and satisfy (N1). Yet **the amplitudes violating (N1) are also dense**. Section 5 gives a second proof that avoids resonances separately at each finite order, dispensing with the need for a single amplitude that works at every order. The main proof does not require the quantitative estimate in §7 or the result on observation times in §8.

## 1 Constructing a relative periodic orbit

Let $P$ exchange both the positions and the velocities of particles 1 and 2, and let $R_\theta$ denote rotation about the vertical axis. Write $D=R_\pi P$. In this note $D$ is an involution. Starting with $G=m_i=1$, divide both positions and velocities by $(5/4)^{1/3}$ and leave time unchanged. The new gravitational constant is $4/5$. This transformation commutes with rotation and exchange and preserves the eigenvalues of the variational map.

Denote the center of mass by $\boldsymbol c$ and set $\boldsymbol r=(q_1-q_2)/2$ and $\boldsymbol z=q_3-(q_1+q_2)/2$. After removing the center of mass and dividing the Lagrangian by two, we obtain the kinetic and potential energies

$$
 K=\tfrac12|\dot{\boldsymbol r}|^2+\tfrac16|\dot{\boldsymbol z}|^2,\quad
 V=-\frac1{5|\boldsymbol r|}-\frac25\left(
 \frac1{|\boldsymbol r-\boldsymbol z|}+\frac1{|\boldsymbol r+\boldsymbol z|}\right).
$$

The action of $D$ sends the coordinates to $(R_\pi\boldsymbol c,-R_\pi\boldsymbol r,R_\pi\boldsymbol z)$. Keep the center of mass at rest at the origin and take $\boldsymbol r=r(\cos\vartheta,\sin\vartheta,0)$ and $\boldsymbol z=(0,0,z)$. Then $D$ fixes the orbit pointwise. Fix the angular momentum at $r^2\dot\vartheta=1$ and set $\kappa=12/5,\ \nu=\sqrt\kappa$. The equations of motion are

$$
 \ddot r=r^{-3}-\frac1{5r^2}-\frac{4r}{5(r^2+z^2)^{3/2}},
 \qquad \ddot z=-\frac{\kappa z}{(r^2+z^2)^{3/2}} .
 \tag{N2}
$$

Take initial data $r=1+b,\ z=\varepsilon,\ \dot r=\dot z=\vartheta=0$. At a positive half-period $s$, impose $\dot r(s)=\dot z(s)/\varepsilon=0$. Reflection in the $z$ coordinate gives an even analytic extension of the quotient in the second equation to $\varepsilon=0$. At $(b,s,\varepsilon)=(0,\pi/\nu,0)$, the linear frequencies are $1,\nu$, so both expressions vanish. Their derivative with respect to $(b,s)$ is

$$
 \begin{pmatrix}-\sin(\pi/\nu)&0\\ *&\nu^2\end{pmatrix}.
$$

The determinant is nonzero. By the real analytic implicit function theorem and uniqueness, $b,s$ are even analytic functions. Time-reversal symmetry of $(r,z)$ gives the period $T=2s$. At small amplitudes, $r>1/2$ throughout one period and all pairwise distances have a positive lower bound. With $\theta=\int_0^T r^{-2}\,du$, the initial point $x_*=x_*(\varepsilon)$ satisfies

$$
 \Phi_T(x_*)=R_\theta x_*,\qquad
 G_*=R_{-\theta}\Phi_T,\quad G_*(x_*)=Dx_*=x_*,\quad G_*D=DG_* .
$$

Rotational symmetry keeps this orbit regular through any number of iterations. Hereafter $T_0=2\pi/\nu$. When taking $A=dG_*(x_*)$, **hold $T,\theta$ fixed**.

## 2 Algebraic multiplicities in all 18 dimensions

Set $Q_\omega(X)=X^2-2\cos(\omega)X+1$. In the table, CM denotes the center of mass and “relative” denotes relative motion. The characteristic polynomials in the two sign subspaces of $D$ are

$$
 \begin{array}{c|c|c|c}
 D &\mathrm{CM}&\mathrm{relative}&\dim\\ \hline
 +1 &(X-1)^2 &(X-1)^4Q_\phi&8\\
 -1 &Q_\theta^2 &Q_\theta Q_\psi(X-\Lambda)(X-\Lambda^{-1})&10 .
 \end{array}
 \tag{N3}
$$

Set $\phi(0)=T_0,\ \psi(0)=\beta T_0,\ \Lambda(0)=e^{\gamma T_0}$, with the positive square roots specified by
$$
 \beta^2=(2\sqrt{51}-1)/5,\qquad \gamma^2=(2\sqrt{51}+1)/5
$$
We have $\Lambda>1$. On the circular orbit, $Q_\theta=Q_\phi$. Below we specify the subspace in which each argument about simple roots applies.

**Center of mass.** Free motion followed by inverse rotation gives two eigenvalues equal to 1 for the vertical position and velocity, and two copies of each of $e^{\pm i\theta}$ in the horizontal directions. The map includes the shear of free motion. We make no diagonalizability assumption. The relative and center-of-mass spaces are symplectically orthogonal, as are the two sign subspaces of $D$ in the relative space. The latter follows because $D$ is a symplectic involution, so the form evaluated on vectors of opposite signs equals its own negative.

**Relative motion, positive sign.** The derivative is block triangular when the variables are ordered as angular momentum, $(r,\dot r,z,\dot z)$ at fixed angular momentum, and angle. The two end blocks each contribute an eigenvalue 1. The middle block comes from an autonomous Hamiltonian system with conjugate momenta $(\dot r,\dot z/3)$. On the circular orbit the radial pair $e^{\pm iT_0}$ is simple and nonreal in these four dimensions, and the remaining eigenvalues are 1. At nonzero amplitude the tangent to the orbit in time gives an eigenvalue 1. The characteristic polynomial of a symplectic matrix is reciprocal and the multiplicity of 1 is even, so both eigenvalues outside the radial pair equal 1. Simplicity and symmetry under conjugation and reciprocation keep the radial pair on the unit circle.

**Relative motion, negative sign.** On the circular orbit, the vertical variation of $\boldsymbol r$ has frequency 1. For the horizontal variation of $\boldsymbol z$, the derivative of the acceleration in the inertial frame is $-\kappa(I-3\boldsymbol r\boldsymbol r^{\mathsf T})$. In coordinates $(x,y)$ rotating at angular speed 1, we obtain
$$
 \ddot x-2\dot y=(1+2\kappa)x,\qquad
 \ddot y+2\dot x=(1-\kappa)y.
$$
Thus the characteristic exponents satisfy
$$
 (\xi^2-1-2\kappa)(\xi^2-1+\kappa)+4\xi^2
 =(\xi^2+\beta^2)(\xi^2-\gamma^2)=0.
$$
A fixed shear conjugates the description using rotating-frame velocities to the one using inversely rotated inertial velocities. The linear independence of $1,\nu,\beta$ in §4 implies that the six roots are distinct on the circular orbit.

Even at small amplitudes, an infinitesimal generator $X$ of rotations about a horizontal axis satisfies
$$
 A(Xx_*)=R_{-\theta}XR_\theta x_*.
$$
Both generators change sign under conjugation by $D$. On the circular orbit they vary the tilt and its velocity independently, so the corresponding directions remain independent nearby. This two-dimensional space retains exactly the factor $Q_\theta$. By simplicity and the real symplectic structure, the other four roots continue as a nonreal pair on the unit circle and a positive real reciprocal pair.

Analytic continuation of the simple roots and local logarithms give real analytic lifts of the angles from the initial values above. Reflection of the vertical coordinate conjugates the systems at amplitudes $\pm\varepsilon$ within each sign subspace. Hence $\theta,\phi,\psi,\Lambda$ are all even analytic functions.

## 3 Separating the two angles that coincide on the circular orbit

Set $\alpha=2\pi/T,\ \tau=\alpha u,\ C=\cos\tau$. Write $\langle\cdot\rangle$ for the average over one period in $\tau$. Analyticity and reflection symmetry give $z=\varepsilon C+O(\varepsilon^3)$ and $v=r-1=\varepsilon^2 U(\tau)+O(\varepsilon^4)$. The following expansions are uniform through the second derivative over one fixed period. From (N2) we obtain
$$
 \ddot v+v=3v^2+\tfrac\kappa2 z^2-2\kappa vz^2
    +O(|v|^3+v^2z^2+z^4).
$$
The homogeneous equation associated with $\kappa U''+U=(\kappa/2)C^2$ has no nonzero $2\pi$-periodic solution. This gives
$$
 U=\frac{\kappa}{4}\left(1+\frac{\cos2\tau}{1-4\kappa}\right),\qquad
 \frac{\theta}{T}=\langle r^{-2}\rangle
 =1-\frac{\kappa}{2}\varepsilon^2+O(\varepsilon^4).
 \tag{N4}
$$

Let $X,Y$ denote radial and vertical variations at fixed angular momentum. Differentiating the right-hand side of (N2) directly gives
$$
 \begin{aligned}
 \ddot X+X&=[\varepsilon^2(6U-2\kappa C^2)+O(\varepsilon^4)]X
              +[\varepsilon\kappa C+O(\varepsilon^3)]Y,\\
 \ddot Y+\kappa Y&=[3\varepsilon\kappa C+O(\varepsilon^3)]X+O(\varepsilon^2)Y .
 \end{aligned}
$$
The ratio of 3 between the coupling coefficients comes from the coefficient of the vertical kinetic energy. If we choose an eigenvector for the simple root $e^{i\phi}$ in the middle four-dimensional space as initial data, the solution returns after one period with that same multiplier. Set $f=\phi/T$. Then $P_X=e^{-ifu}X,\ P_Y=e^{-ifu}Y$ are periodic. On the circular orbit we can take $P_X=1$, so nearby we can impose the analytic normalization $\langle P_X\rangle=1$. Reflection symmetry and uniqueness of the normalization imply
$$
 P_X=1+O(\varepsilon^2),\quad
 P_Y=\varepsilon W+O(\varepsilon^3),\quad
 f=1+\delta\varepsilon^2+O(\varepsilon^4).
$$
The first-order vertical equation reads $[(i+\nu\partial_\tau)^2+\kappa]W=3\kappa C$. No integer $j$ satisfies $1+j\nu=\pm\nu$. Thus
$$
 W=W_+e^{i\tau}+W_-e^{-i\tau},\quad
 W_\pm=\frac{3\kappa/2}{-1\mp2\nu},\quad
 W_++W_-=\frac{3\kappa}{4\kappa-1}.
$$
Multiplying the left-hand side of the radial equation by $e^{-ifu}$ and averaging gives the exact identity
$\langle[(if+\alpha\partial_\tau)^2+1]P_X\rangle=1-f^2$
without a separate calculation of the change in period. Comparing the quadratic coefficients on both sides gives
$$
 -2\delta=6\langle U\rangle-2\kappa\langle C^2\rangle+
            \kappa\langle CW\rangle
 =\frac{\kappa}{2}+\frac{3\kappa^2}{2(4\kappa-1)}.
$$
Hence $\delta=-\kappa(7\kappa-1)/(4(4\kappa-1))=-237/215$. Since $-\kappa/2=-258/215$, we find
$$
 \boxed{\displaystyle
 \frac{\phi-\theta}{T}
 =\frac{\kappa(\kappa-1)}{4(4\kappa-1)}\varepsilon^2+O(\varepsilon^4)
 =\frac{21}{215}\varepsilon^2+O(\varepsilon^4).}
 \tag{N5}
$$
Converting back to angles multiplies the quadratic coefficient by $T_0$. This agrees with the calculation using the fourth-order Hamiltonian normal form in [§7.2 of the earlier audit](../ja/review/gaussian-swap-audit.md).

## 4 A necessary and sufficient sign condition and the exceptional amplitudes

Assign the generators of the multiplicative group $\Gamma=\langle e^{i\theta},e^{i\phi},e^{i\psi},\Lambda\rangle$ the signs $-1,+1,-1,-1$ in that order. The assignment extends to a character $\chi:\Gamma\to\{\pm1\}$ if and only if the product of the corresponding signs is positive whenever a product of powers of the generators equals 1. Taking absolute values forces the exponent of $\Lambda$ to vanish. The remaining condition is exactly (N1). The resulting sign for each eigenvalue agrees with (N3). This equivalence concerns the character of the multiplicative group. We make no claim that the condition is necessary for a field automorphism at an individual parent array.

**Avoiding all integer relations at a single amplitude.** The field $\mathbb Q(\nu)=\mathbb Q(\sqrt{15})$ does not contain $\sqrt{51}$. Indeed, squaring $\sqrt{51}=x+y\sqrt{15}$ for rational $x,y$ forces $xy=0$, and neither $51$ nor $51/15$ is a rational square. Consequently $\beta^2$ also lies outside this field, and $1,\nu,\beta$ are linearly independent over the rationals.

For $z=(a,b,c,d)\in\mathbb Z^4$, write $f_z=2\pi a+b\theta+c\phi+d\psi$. If this function vanishes identically, then
$$
 f_z(0)/T_0=a\nu+b+c+d\beta=0,
$$
so $a=d=0,\ b=-c$. Equation (N5) further gives $c=0$. Thus for each $z\ne0$ the zero set consists of isolated points, and the union of all these sets is at most countable. After removing this union from a small interval of positive amplitudes, we can fix a single amplitude in the remainder. This proves (14) of Addendum 2.

**Density of amplitudes where the character fails to exist.** Consider the function
$$
 g(\varepsilon)=(\phi-\theta)/(2\pi)
  =\frac{21}{215\nu}\varepsilon^2+O(\varepsilon^4)
$$
Analyticity makes it strictly increasing on a sufficiently small interval of positive amplitudes. Reduced fractions $p/q$ with odd denominators are dense, so their preimage is countable and dense. At these amplitudes $q\phi-q\theta=2\pi p$, and $b=-q$ is odd, violating (N1). The circular orbit itself corresponds to $q=1,\ p=0$. Thus the set of amplitudes admitting a character has full measure but contains no open interval. Measuring the frequency gap at a single floating-point amplitude cannot guarantee nonresonance to all orders.

## 5 Specialization at every Taylor order

**Generalized eigenspaces.** For a local displacement $w$, write $g_n(w)=G_*^n(x_*+w)-x_*$. On the space of complex Taylor polynomials truncated at degree $k$, let the maps $g_1,D$ act by pullback, with operators $U,V$ respectively. Since the constant displacement vanishes, $U^n$ is the pullback by $g_n$. We have $V^2=1,\ UV=VU$. In each sign subspace of $V$, filter by lowest degree and consider the quotient in degree $j$. It comes from the symmetric power of degree $j$ of the linear pullback. Triangularizing separately by sign gives diagonal entries formed from eigenvalues of $A$, with $j$ factors per product and signs given by the corresponding products of signs. For constants, both products equal 1.

Under (N1), even if the same eigenvalue $\omega$ occurs in different degrees, it cannot occur with the opposite sign. Thus on the entire generalized eigenspace of $U$ we have $V=\chi(\omega)I$. On that space $U=\omega I+N$ with $N$ nilpotent, so
$$
 U^n=\omega^n\sum_{j\ge0}\binom nj\omega^{-j}N^j .
$$

**Evaluation on sequences.** For distinct $\omega\in\Gamma$, the representation of a sequence as a finite sum $\sum_\omega a_\omega(n)\omega^n$ with complex polynomials $a_\omega$ is unique. Write $E$ for the forward shift. Choose one base to retain. For each other base $\omega'$, apply $(E-\omega')^{1+\deg a_{\omega'}}$. This eliminates all other terms and acts on the retained polynomial by a triangular transformation that keeps the leading coefficient nonzero. Thus all coefficients of the zero sequence vanish. It follows that
$$
 \mathcal L\left(\sum_\omega a_\omega(n)\omega^n\right)
 =\sum_\omega a_\omega(0)\chi(\omega)
$$
is well defined and is a ring homomorphism by multiplicativity of the character. Since $\binom0j=0$ for $j>0$,
$$
 \mathcal L(n)=0,\qquad \mathcal L(R_{n\theta})=R_\pi,\qquad
 \mathcal L(U^n)=V,\qquad \mathcal L(g_n(w))=Dw .
 \tag{N6}
$$
The last equality holds coefficient by coefficient at every order in the coordinate functions. We need neither convergence of the iterates nor a uniform radius of analyticity.

**Converse.** Condition (N1) is also necessary for the specialization principle in Addendum 2, (15), which quantifies over every polynomial $B$ with complex coefficients. For the degree-one pullback, take a genuine eigenvector for each eigenvalue in each sign subspace where it occurs. Reading the action of $U^n$ in the corresponding dual coordinate expresses $\omega^n$ as a linear combination of matrix entries. For negative exponents use reciprocal eigenvalues. If an integer relation has negative sign, the polynomial obtained by multiplying the corresponding linear combinations and subtracting 1 vanishes for every $n$. Substituting $V$ gives $-2$, a counterexample to the specialization principle.

**Alternative proof using only finite orders.** Fix $k$ and the degree of $B$. In the Jordan expansion above, only finitely many integer weights $(b,c,d,e)$ occur, with bases $e^{i(b\theta+c\phi+d\psi)}\Lambda^e$. The range of the weights is independent of amplitude. Indeed, in an entry of $U^n$, the $\ell^1$ norm of a weight is at most $k$. For a rotation it is at most 1, and for products the sum of the bounds suffices. A coincidence of bases requires equal exponents $e$ and an angular difference that is an integer multiple of $2\pi$. Since the angles are bounded, only finitely many integers need checking. For distinct weights, the expression that would have to vanish is either nonzero on the circular orbit or reduces to a nonzero integer multiple of the angle gap in (N5). Thus for each fixed order the distinct weights give distinct bases at all sufficiently small positive amplitudes.

Within this finite range we can substitute the sign $(-1)^{b+d+e}$ of each weight. The same conclusion follows solely from additivity of the weights when products are expanded and independence of exponential polynomials with distinct bases. This argument does not require a character on the entire group $\Gamma$. The next section shows how to bring conclusions obtained at different centers for different orders back to a single point.

## 6 Simultaneous exchange across all triples sharing parents

**Configuration space.** Fix the number of parents $n_i\ge1$ for each particle. From the array $Z=(z_{i,a})$, select a parent triple $\lambda$ by the projection $\pi_\lambda$. Denote the open set on which all triples are regular over $[0,t]$ by $\mathcal U_t$. [Saari’s global existence theorem](https://doi.org/10.1016/0022-0396(77)90100-0) covers three bodies in three dimensions. Applying Fubini’s theorem to each coordinate projection and taking a finite union of exceptional sets shows that $\mathcal U_t$ has full measure. Away from the collision sets the vector field is real analytic. Covering a fixed regular time interval by finitely many local flows and composing them gives real analytic dependence on the initial data.

The set $\mathcal U_0$ excludes only initial collisions. It is the complement of finitely many linear subspaces of codimension 3 and is path connected. Given two points in $\mathcal U_t$, first join them by a path in $\mathcal U_0$. Compactness of the path gives a common positive time of existence for all triples along it. Enlarge the path sufficiently by the similarity $S_R(q,p)=(Rq,R^{-1/2}p)$. The identity $\Phi_tS_R=S_R\Phi_{t/R^{3/2}}$ puts the enlarged path inside $\mathcal U_t$. The original endpoints are already regular, so varying the scale from 1 to $R$ joins each to its enlarged image.

**Changing the time.** Suppose a rational-coefficient polynomial $p$ in the matrix entries of all triples vanishes identically on $\mathcal U_t$, and set $d_p=\deg p$. Denote the matrix acting by $\operatorname{diag}((t/u)I_3,I_3)$ on each particle by $B(u)$ and define
$$
 H(u,M)=u^{d_p}p\big((B(u)M_\lambda B(u)^{-1})_\lambda\big).
$$
Differentiating the similarity and canceling a common scalar gives this conjugation. Each entry scales by one of $1,t/u,u/t$, so $H$ is a polynomial. Taking $R=(t/u)^{2/3}$ gives, for every $u>0$,
$$
 H\big(u,(F_u(\pi_\lambda Z))_\lambda\big)=0
 \qquad(Z\in\mathcal U_u),\quad F_u=d\Phi_u .
 \tag{N7}
$$

**Shared variables.** Express the orbit in the original units. Place all parents of each particle at $(x_*)_i$ and call the resulting array $Z_*$. Parents of the same particle may coincide. The displacements $W=(w_{i,a})$ are independent variables for the different parents. Substitute the same variable precisely where the same parent recurs. Set $u=t+nT$. First differentiate $\Phi_{u}=R_{n\theta}\Phi_t G_*^n$ in 18 variables, then substitute $w=\pi_\lambda W$. This gives
$$
 M_{\lambda,n}(W)=R_{n\theta}
 F_t(x_*+g_n(\pi_\lambda W))(\partial_w g_n)(\pi_\lambda W).
$$
For a coefficient of degree $l$ it suffices to retain $g_n$ through degree $k=l+1$. Since $g_n(0)=0$, composition, multiplication, differentiation and substitution of the projection yield polynomials in finitely many coefficients. The size of the neighborhood where (N7) holds may depend on $n$. Applying (N6) once to the coefficients gives
$$
 \begin{aligned}
 \mathcal L(M_{\lambda,n})
 &=R_\pi F_t(x_*+D\pi_\lambda W)D\\
 &=R_\pi D F_t(x_*+\pi_\lambda W)
 =P F_t(x_*+\pi_\lambda W).
 \end{aligned}
 \tag{N8}
$$
The second line uses $Dx_*=x_*$ and $F_t(Dx)D=DF_t(x)$. Here the right factor $D$ in the chain rule moves to the left. No map permuting all parents at once is involved. Mixed coefficients in a product are finite convolutions in the same variables, and the ring homomorphism preserves them.

The time variable in (N7) returns to $u=t$, and all Taylor coefficients of $t^{d_p}p((PF_t(\pi_\lambda Z))_\lambda)$ vanish at $Z_*$. For the finite-order argument in §5, observe that at each order $l$ the polynomial degree needed to compose $H$ with $M_{\lambda,n}$ is finite and independent of amplitude. The coefficients of order $l$ vanish for all sufficiently small positive $\varepsilon$ at the corresponding centers $Z_*(\varepsilon)$. **Keep $l$ fixed and let $\varepsilon\to0$ to obtain vanishing at the same regular point $Z_*(0)$.** Only then use the arbitrariness of $l$. This alternative proof assigns no sign character to the circular orbit itself.

**Passing to the field.** Since $t^{d_p}\ne0$, real analyticity and connectedness imply that the polynomial after exchange also vanishes identically on the entire domain. There are countably many polynomials with rational coefficients. For each that does not vanish identically, [Mityagin’s theorem on zero sets of real analytic functions](https://arxiv.org/abs/1512.07276) shows that the zero set has measure zero. At every array remaining after removal of all these sets, the actual algebraic relations coincide with the identities. Thus $F_\lambda\mapsto PF_\lambda$ is well defined on the generated ring. Applying it twice gives the identity, so it preserves nonzero denominators and induces an automorphism of the field of fractions. For the other transpositions, interchange the roles of the particles and intersect the finitely many full-measure sets. On generators we have $\sigma_P\sigma_Q(F_\lambda)=QP F_\lambda$. This proves (3) of Addendum 2 simultaneously for all parent triples. □

## 7 Supplement on the distance of integer linear forms from zero

The refinement in this section is unnecessary for (N8). Let $z=(a,b,c,d)\ne0$, $H=\|z\|_\infty$ and $s_z=f_z(0)/T_0$. The constants below are independent of the integer vector.

### 7.1 A uniform estimate for bounded height

The number $5s_z$ is an algebraic integer in the number field $\mathbb Q(\nu,\beta)$ of degree at most 8. Indeed, $(5\nu)^2=60$ and $5\beta$ is a root of $X^4+10X^2-5075$. If the number is nonzero, the absolute value of its field norm is at least 1 and the absolute values of all its other conjugates are $O(H)$. Hence $s_z\ne0$ implies $|s_z|\ge c H^{-7}$. Evenness and analyticity give $|f_z(\varepsilon)-f_z(0)|\le CH\varepsilon^2$. If $s_z=0$, then §4 gives $f_z=c(\phi-\theta)$, where the integer coefficient $c$ is nonzero. Thus there exist positive constants $c_0,c_1$ such that for every $H_0\ge1$,
$$
 0<\varepsilon\le c_0 H_0^{-4},\quad 1\le H\le H_0
 \quad\Longrightarrow\quad
 |f_z(\varepsilon)|\ge c_1\min(H_0^{-7},\varepsilon^2).
 \tag{N9}
$$
We have not evaluated the constants numerically. Removing the height restriction destroys uniformity on the right-hand side.

### 7.2 A polynomial lower bound for almost every fixed amplitude

For almost every $\varepsilon$ in a sufficiently small interval of positive amplitudes and every $\tau>11$, there exists $c(\varepsilon,\tau)>0$ such that
$$
 |2\pi a+b\theta+c\phi+d\psi|\ge c(\varepsilon,\tau)H^{-\tau}
 \qquad(0\ne z\in\mathbb Z^4).
 \tag{N10}
$$
We make no claim of optimality for the exponent 11.

**Length of a sublevel set.** Choose any basis of $V=\operatorname{span}_{\mathbb R}\{1,\theta,\phi,\psi\}$ and denote the norm of the coefficient vector by $\|\cdot\|_V$. The dimension $m$ satisfies $2\le m\le4$. The Wronskian of the basis does not vanish identically. Indeed, use elimination to obtain a basis with distinct orders of vanishing at the origin. The leading coefficient of the determinant is then the product of the leading coefficients of the basis functions times the Vandermonde product of the distinct orders. Thus, on a compact subinterval $J$ avoiding the zeros of the Wronskian, every function of unit norm has at each point some derivative of order 0 through $m-1$ whose absolute value is bounded below by a fixed positive constant. Derivatives through order 4 are uniformly bounded on the unit ball. We may therefore divide $J$ into a fixed number of short intervals so that, on each one, a single order $j$ retains half this lower bound throughout. The order may depend on the function and the short interval.

For $j\ge1$, suppose the set where $|v|<u$ has length $\ell>0$. With pairwise separation $\ge\ell/(2j+2)$, we can select $j+1$ points in that set. Even a greedy selection of up to $j$ points excludes a total length less than $\ell$. The mean value theorem for divided differences gives $|v^{(j)}|\le C_j u/\ell^j$ at some point. For $j=0$ the set is empty for small $u$. Restoring the scale yields
$$
 |\{\varepsilon\in J:|v(\varepsilon)|<u\}|
 \le C_J(u/\|v\|_V)^{1/3},\qquad 0\ne v\in V.
$$

**Counting integer vectors.** In the dyadic range $B\le H<2B$, set $A_z=\|f_z\|_V$. The value and the second derivative at the origin are both bounded in absolute value by $C A_z$. The number of vectors satisfying $A_z\le X,\ X\ge1$ is $O(B^2 X^2)$. Indeed, the pair $a,d$ has $O(B^2)$ possibilities. The restriction on $s_z$ gives $b+c$ at most $O(X)$ possibilities. In turn, the restriction on $f_z''(0)$ together with $(\phi-\theta)''(0)\ne0$ limits $c$ to $O(X)$ possibilities. A dyadic subdivision of $1\le A_z\le CB$ gives $\sum A_z^{-1/3}=O(B^{11/3})$.

For $A_z<1$ there are $O(B^2)$ vectors, and the multiplicity of any given $s_z$ is $O(1)$. Indeed, by linear independence of $1,\nu,\beta$, the value of $s_z$ determines $a,d,b+c$, and the second derivative restricts $c$ to a bounded number of possibilities. Applying §7.1 also to differences shows that the spacing of distinct values and the absolute values of nonzero terms are $\ge c_* B^{-7}$. Hence, when the distinct nonzero values are arranged by increasing absolute value, the term at position $j$ has absolute value $\ge c' j B^{-7}$. Since $A_z\ge c''|s_z|$, the contribution of this part is again $O(B^{7/3}\sum_{j\le CB^2}j^{-1/3})=O(B^{11/3})$. If $s_z=0$, the linear form is a nonzero integer multiple of $\phi-\theta$, so $A_z$ is bounded below by a positive constant.

Taking $u=B^{-\tau}$, the union has length $O_J(B^{(11-\tau)/3})$. The sum over dyadic $B$ is finite, so by Borel–Cantelli there are only finitely many violations almost everywhere. Once the zero sets from §4 are excluded, the finite exceptions can be absorbed into a positive constant. Cover the interval outside the zeros of the Wronskian by countably many such $J$ and take the intersection over $\tau=11+1/n$ to obtain (N10).

## 8 Supplement on the different quantifiers for amplitudes and observation times

The exceptions in §4 concern the amplitudes of the special orbits used in the proof. There is also a statement about the actual field generated by the matrix entries. **For almost every finite parent array, the positive observation times at which no simultaneous automorphism exists for a prescribed transposition form a countable dense set.**

First take an array regular for all time that satisfies the conclusion of §6 at every positive rational time. Such arrays have full measure. For each polynomial $p$ with rational coefficients, $p((F_t)_\lambda)$ is a real analytic function of time. If it vanishes identically, the exchanged expression vanishes at the rational times and hence identically. Otherwise the original expression has isolated zeros. Outside the countable union of these zero sets all relations are preserved, so the set of failure times is at most countable. The automorphism is chosen separately at each time.

Conversely, choose one triple and let $g(t)=(F_t)_{p_{1x},q_{1x}},\ k(t)=(F_t)_{p_{2x},q_{1x}}$. The conditions $g'(0)\ne0,\ g'(0)\ne k'(0)$ hold for almost every array. Indeed, place the three initial points at distinct positions on the $y$ axis. Differentiating the force gives $g'(0)<0<k'(0)$. Thus each condition comes from a nontrivial analytic function on the connected regular domain of initial configurations. Every open time interval contains a subinterval where $g'\ne0,\ g\ne k$. It contains a time at which $g(t)\in\mathbb Q$, so no automorphism fixing the rationals can send $g(t)$ to $k(t)$. The failure times are dense. The same argument applies to the other transpositions.

Thus “for each fixed time, for almost every array” cannot be strengthened to “for almost every array, for all times.” This leaves open the possibility of other phase designs.

## 9 Checks and dependencies

The [symbolic and numerical checks](three_way_proof_checks.py) and [output](three-way-proof-results.txt) cover the force derivatives, characteristic polynomials and coefficients in (N4)–(N5). For the circular orbit, we assembled the 18-dimensional co-rotating generator from the three pairwise forces and computed its characteristic polynomial exactly in each sign subspace. We also reran the [existing integration of the 18-dimensional variational equations](../multiscale/gaussian_swap_checks.py) at $\varepsilon=0.005$ and obtained $(\phi-\theta)/(T\varepsilon^2)=0.097666566$. The countable exclusion of isolated zeros, all orders in (N8) and the infinitely many integer relations in (N10) rely on analytic arguments.

The argument in this supplement ends with the simultaneous exchange lemma. The asymmetric open-set lower bound in the synthesis additionally uses the phase tables, box truncation and passage to the true evolution in Addendum 2, §§6–8. As the [earlier counterexample on mixed relations](../ja/review/gaussian-swap-audit.md) shows, genericity for each triple separately is insufficient. Expert peer review and formal verification are pending.
