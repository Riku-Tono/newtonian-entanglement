# How long does the ranking persist when all copies can be measured together?

[日本語](HP-All.md) · [All five notes and checks](../README.md) · [Offline HTML in Japanese](HP-All.html)

Appendices in Japanese　[A](fixed/README.md) · [B](fixed/ten.md) · [C](adaptive/proof8.md) · [D](analytic/large-fixed.md) · [E](analytic/coupling.md) · [F](compression.md) · [G](rate.md) · [H](adaptive/rigidity.md) · [I](adaptive/first.md)

**Cross-disciplinary notes 05 · Fixed and adaptive Clifford measurements and worst-case expected absolute error · 2 January 2027**

> This note records the results and assumptions of the original analysis. [HP-Next](../HP-Next/HP-Next.en.md) extends the fixed comparison to eleven copies, replaces the floating-point assumptions with integer checks and gives bounds for nine copies in the adaptive setting.

At the original angle, **outputs 2 and 3 still win with nine and ten copies under fixed Clifford measurements, and output 1 still wins with eight copies under adaptive Clifford measurements**. We also propose a computer-assisted proof that outputs 2 and 3 win for every sufficiently large copy count in the fixed setting. In the adaptive setting all three outputs have the same leading error term. We have neither established the strict rankings for all copy counts nor found a counterexample.

## 1 What has been established?

| Setting | Established finite-copy comparisons | As the number of copies increases | Remaining question |
|:---|:---|:---|:---|
| Fixed | Output 1 for one copy, outputs 2 and 3 for 2–10 copies | A proposed proof gives outputs 2 and 3 a strict advantage for all sufficiently large counts | Can a tie or reversal occur temporarily at 11 or more copies? |
| Adaptive | Output 1 for 1–8 copies | All three outputs have the same leading constant | Can the small difference change sign at 9 or more copies? |
| Unrestricted quantum operations | A tie at every copy count | The same experiment is attainable for each output | The ranking is settled |

The fixed-circuit asymptotic argument gives a finite $Q$ such that outputs 2 and 3 win for every $q\ge Q$. It does not establish $Q\le11$. An asymptotic tie in the adaptive case does not imply that a tie occurs at any finite count.

### Definition of the experiment

Take $\cos(2\tau)=4/5,\ 0<\tau<\pi/8$. As in [HP-Joint](../previous/HP-Joint.md) and [HP-Rank](../HP-Rank.en.md), each run starts with the same pure input $\sqrt{1-p}|0\rangle+e^{i\phi}\sqrt p|1\rangle$ and fresh Bell pairs. The receiver gets output $j$ and the early radiation. The unknown phase $\phi$ is common to all copies. We compare the minimax risks

$$
 R_{j,\mathcal C}^{(q)}
 =\inf_{A\in\mathcal C}\sup_{p,\phi}\mathbb E_{j,A}|\widehat p-p|.
$$

The smaller risk wins. We allow classical randomization before the experiment and classical postprocessing of all outcomes. Failures count toward the loss. A fixed Clifford circuit decomposes each received system into a rotation label (a flag) and one logical qubit. The flags are independent across runs and independent of the input. If the input has Bloch coordinates $(x,y,z)$ with $z=1-2p$, the logical qubit has coordinates $(x\cos\theta+z\sin\theta,y,z\cos\theta-x\sin\theta)$.

| Output | Flag angles and probabilities | $(\cos\theta,\lvert\sin\theta\rvert)$ for nonzero angles |
|:---|:---|:---|
| 1 | $0,+4\tau,-4\tau$ with probabilities $1/2,1/4,1/4$ | $(7/25,24/25)$ |
| 2 and 3 | $+2\tau,-2\tau$ each with probability $1/2$ | $(4/5,3/5)$ |

In the **fixed** setting, one Clifford circuit acts on all $q$ copies and measurement takes place at the end. It suffices to make all flags available and to measure a maximal commuting group of logical Pauli operators chosen independently of the flags. The **adaptive** setting permits stabilizer ancillas, intermediate measurements and changes to the circuit based on their outcomes. The receiver can read all the flags before choosing logical Pauli measurements. In both settings the only limit on how many copies can be processed jointly is $q$ itself. Outputs 2 and 3 have equal risk for every $q$.

## 2 New rigorous finite-copy comparisons

| Setting | $q$ | Risk for output 1 | Risk for outputs 2 and 3 | Guaranteed gap |
|:--|--:|--:|--:|--:|
| Fixed | 9 | $>0.126400$ | $<0.126334$ | $>0.000066$ |
| Fixed | 10 | $>0.121300$ | $<0.121251$ | $>0.000049$ |
| Adaptive | 8 | $<0.10912428$ | $>0.10923969$ | $>0.00011541$ |

The table rounds the bounds outward. For the better output we construct a measurement and estimator and use Bernstein coefficients on each subinterval of the continuous parameter $p$ to bound the maximum error from above. For the other output, a single prior gives a lower bound on the mean error that every allowed measurement must incur. Disjoint bounds settle the ranking without requiring the exact optima.

### Fixed circuits on nine and ten copies

For outputs 2 and 3, measuring logical $Z$ on each copy and discarding the flags gives a count of ones distributed as $\mathrm{Bin}(q,1/10+4p/5)$. For output 1 we used $p=i/12$ and a common phase of $\pm\pi/2$. Words containing an odd number of $Y$ factors vanish on averaging, allowing a reduction to maximal real commuting groups. A second-moment bound conditional on the measurement outcomes of pure $Y$ words reduced the number of representatives requiring a direct Walsh transform from 1,543,074 to 15,363 for nine copies.

For ten copies we used a lower bound valid under all local interchanges of $X,Z$, then restored the orientations for the groups that the bound failed to settle. We separated the qubits measured individually, examined the posterior distributions for the remaining qubits and checked the last 413 cases directly. See [Appendix A](fixed/README.md) and [Appendix B](fixed/ten.md).

### Adaptive measurements on eight copies

For output 1, read the flags and measure $Z$ directly on the zero-rotation branches. On the other branches a Clifford operation undoes a right angle of rotation, leaving a weak rotation with cosine $24/25$. Pair these branches without selecting by sign and first measure $ZZ$ parity. For even parity distinguish $00,11$. For odd parity with opposite rotation signs, also measure $XX$ to distinguish the Bell state $\Psi^+$. Writing $h=(1+48p)/50$, the probabilities of the four outcomes after averaging over the signs are

$$
 (1-h)^2,\quad h^2,\quad p(1-p),\quad 2h(1-h)-p(1-p).
$$

None depends on the unknown phase. In particular, splitting the odd outcome gives $p(1-p)$ directly. We used this term to adjust the estimates. For the lower bound on outputs 2 and 3 we enlarged the measurement class to include all adaptive trees spanning all eight copies. We assigned every flag sign pattern to the 73,124 representatives and checked the dual inequality for each projector. See [Appendix C](adaptive/proof8.md).

## 3 Only finitely many copy counts can violate the fixed-circuit ranking

**Proposed computer-assisted proof.** The coupling lemma and matrix checks in [Appendix D](analytic/large-fixed.md) and [Appendix E](analytic/coupling.md) give

$$
\liminf_{q\to\infty}\sqrt q\,R_{1,\mathrm{fix}}^{(q)}
>0.498758
>\frac{1}{(4/5)\sqrt{2\pi}}
\ge\limsup_{q\to\infty}\sqrt q\,R_{2,\mathrm{fix}}^{(q)} .
$$

The constant on the right is approximately $0.4986778505$. Thus for every sufficiently large $q$,

$$
R_{1,\mathrm{fix}}^{(q)}-R_{2,\mathrm{fix}}^{(q)}
> 0.00008014/\sqrt q .
$$

**Why compare four directions?** A fixed measurement must use the same basis as the input direction changes. Take a two-dimensional Gaussian prior near $+Y$. Rotating its local coordinates by $0,45,90,135$ degrees leaves the prior unchanged. On a common probability space for the four observations, the two amplitude averages, each taken over a pair of orthogonal directions, have a large inner product. This inner product constrains how small the absolute errors in all four directions can be simultaneously. There is no need to physically prepare the four inputs at once.

After deducting the cost of rounding continuous estimates to a grid, we checked a matrix inequality for four estimates. Symmetry and bounds on the two largest eigenvalues reduced the direct checks to 303,206 cases, all of which passed. The finite-copy comparisons use integers and rationals. Here the proof also relies on analytic limiting arguments and residual checks under explicit assumptions on rounding errors in double-precision matrix multiplication and related operations.

## 4 The three adaptive risks share a leading term

**Proposed theorem for adaptive measurements on all copies.** For every fixed $0<a<2/11$, all three outputs satisfy

$$
R_{j,\mathrm{ad}}^{(q)}
=\frac1{\sqrt{2\pi q}}+O_a(q^{-1/2-a}).
$$

Thus the ratio $R_{2,\mathrm{ad}}^{(q)}/R_{1,\mathrm{ad}}^{(q)}$ tends to one. For example, taking $a=1/6$ bounds the absolute difference by $O(q^{-2/3})$. This bound is consistent both with a strict advantage for output 1 at every finite count and with a reversal at some count.

### Why the leading terms coincide

1. Use some copies for a coarse estimate of the input direction. The main sample lies almost entirely in a subspace obtained by applying the known flag rotations to a small set of Dicke components near the pilot estimate. Here the rotations specify the subspace in a classical computation.
2. Compress using random commuting Pauli measurements. If the original subspace has dimension $d$ and the retained system has dimension $M$, decoding by polar decomposition gives an error of at most $d/M$ in total variation for the averaged output distribution.
3. For inputs away from the $Y$ poles, use a separate set of received copies to prepare high-accuracy nonstabilizer states and implement the required measurement on the small system. The total $q$ includes these copies. Near a $Y$ pole, pair opposite flags and use the $ZZ$ outcome to choose between measuring $Z$ and $XY$.
4. A vanishing fraction of the copies suffices for the auxiliary steps. The distribution of the final estimate approaches that of the ideal binomial sample proportion uniformly in the scaled mean absolute distance under an optimal coupling.

[Appendix F](compression.md) gives the qualitative proof and [Appendix G](rate.md) gives the error rate. There is no bound on the amount of classical computation or the circuit length. We make no claim of a practical circuit for small copy counts.

### A common leading term still leaves a gap to the unrestricted risk at every finite count

Arbitrary quantum operations can undo every flagged rotation. Averaging the common phase turns the input into a mixture of Dicke states indexed by a binomial count. Thus the binomial minimax risk $r_q$ is the optimal value for every output. For every finite $q$, however,

$$
r_q<R_{j,\mathrm{ad}}^{(q)}\le R_{j,\mathrm{fix}}^{(q)} .
$$

The first Pauli measurement mixes labels for different counts, which necessarily increases the minimax risk under absolute loss. [Appendix H](adaptive/rigidity.md) proves the strict gap. [Appendix I](adaptive/first.md) quantifies the unavoidable mixing and gives a finite-dimensional lower bound. The inequality compares measurement classes and leaves the ordering of outputs open.

## 5 Checks and scope

The ZIP includes the main text, appendices, numerical tables, verification code, run logs and material from [HP-Rank](../HP-Rank.en.md). Follow the procedures for Appendices A and B in the **fixed** directory and for Appendix C in **adaptive**. For Appendix D, run [make.py](analytic/make.py), [verify.py](analytic/verify.py) and [bounds.py](analytic/bounds.py) in that order from **analytic**. The checks for Appendices F and G cover the second moment of the compression, a projection using fifteen qubits and the bias of the pair measurement. From **HP-All**, run

~~~text
python -B compression_checks.py
~~~

This small check does not verify the asymptotic proof itself. The finite-copy comparisons are independent of the asymptotic arguments. External peer review and formal verification are pending.

The target is $p$ in the finite circuit. For the Newtonian two-body phase code, if the logarithmic entanglement growth coefficient $C_h$ satisfies the previous uniform approximation $\sup_\psi|C_h-p|\le\epsilon_h$, each optimal risk changes by at most $\epsilon_h$. The same ranking therefore carries over when $2\epsilon_h$ is smaller than the guaranteed finite-copy gap. For the fixed-circuit asymptotic comparison in a joint limit, $\sqrt q\,\epsilon_h\to0$ suffices. We make no claim of a universal ranking for general quantum gravitational systems.
