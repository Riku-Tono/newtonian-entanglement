# Part III. Assessment of Claude’s review comments and record of revisions

1 January 2027. We checked five comments from Claude on the earlier draft of Part III. Section numbers below refer to the [revised manuscript](noise.md).

**Conclusion.** For the common lattice of Part II, we found no reason to change the conclusions of (12)–(14) or (22). The main revision identifies what controls the error at a finite stage for the change in bits in (14). We cannot guarantee a prescribed accuracy at any particular $h$.

## Assessment of the five comments

| Comment | Assessment | Revision |
|---|---|---|
| 1. Rate of convergence | Accepted the main point and corrected the interpretation of the lower bound | In §5.3 we choose a threshold for each pair of eigenvalues and derive the one-sided estimates (20a) at a finite stage and the upper bound (20b) on the mean absolute error. |
| 2. Attainable set | Accepted | Section 1.2 defines the set as the constants attainable as limits in probability. At any fixed finite noise level, $q>0$, so convergence under noise implies convergence without noise. We prove both directions on the same lattice. |
| 3. Four properties of the common lattice | Accepted | Sections 2.1–2.2 explain the separation of supports on both output sides, the propagation error uniform in the phases, why $\tau_h=2\varepsilon_h^2$ bounds the mass outside the projection, and how to choose common stage thresholds. |
| 4. Fourth moments and constants | Accepted with corrections | Section 3 computes the fourth absolute central moment of the Gaussian phase multiplier exactly. Section 5.2 recounts the rows and columns removed. Section 6 corrects the estimate for the sample mean of squares needed for the extension to non-Gaussian noise. |
| 5. Comparisons in the finite model | Accepted and extended | Equation (21a) in §7.1 gives lower and upper bounds on the population mean. We report an estimated standard error for the sample estimate of $\chi/w$. |

## Direction of the error bound and endpoints of the noise range

Let $L=\log_2(1/h)$, $k_h=\log_2K$, and $D=\widetilde S-qS-wL$. For the previous single threshold $r=\lfloor h^{-1+\delta}\rfloor$ ($0<\delta<1$), the condition for $r/K\to0$ is $\delta L-(L-k_h)\to+\infty$. Positivity of the difference alone is insufficient. The scale $12\eta_j wL$ mentioned in the review arises when this method bounds the negative part from above. It gives no reason to conclude that the actual error is at least that large.

In the revision we integrate the logarithmic thresholds available to each pair in (19) from $0$ to $k_h$. The integral of the expected mass removed is at most $4k_h\varepsilon_h^2+O(1)$. We also use $\mathbb E|D|=\mathbb E D+2\mathbb E D_-$. The term $24\eta_jwL$ in (20b) is part of a conservative upper bound. We make no claim that its coefficient is optimal. When comparing with the limit in the first line of (14), we must retain both $wL|S/L-c|$ and $(1-c)|wL-2b|$.

There is also an exception to the claim in §2 of the review that $w\ll1/K$ implies $H_2(w)\ge wL$. We can choose the stage thresholds small enough that $g_h=L-k_h\to\infty$ and $g_h=o(L)$. Then $w=2^{-L+g_h/2}$ gives $wK=2^{-g_h/2}\to0$, yet $H_2(w)/w=L-g_h/2+O(1)<L$. For $0<w\le1/K$, the bound $H_2(w)\ge w\log_2(1/w)\ge wk_h$ always holds. The revised proof avoids the disputed comparison.

## Assumptions inherited from Part II

- **Input separation.** The rational matrix of Taylor coefficients in [Part II](phase.md), §§2.2–2.3, has finitely many columns, so finitely many rows determine its kernel. Linear independence over the rationals therefore implies linear independence over the reals, and analytic continuation carries this property to each open box. We verify nondegeneracy of the image in local coordinates of maximal rank and apply [Kleinbock–Margulis, Theorem A](https://arxiv.org/pdf/math/9810036#page=3). For $d>0$, combining $\prod_i\max(1,|q_i|)\le\|q\|_\infty^d$ with the exponent $\eta/d$ gives the exponent $d+\eta$ in (9). Local product coordinates allow us to pull back the exceptional set in the image. We can handle lists of length one directly.
- **Propagation and truncation.** We checked the covariance of displacements and the propagation of Gaussians needed for (10) in Part II, §§4.3–4.4, against [Combescure–Robert, (4.32)](https://arxiv.org/pdf/math-ph/0509027#page=8) and [(4.41)–(4.43) and Lemma 4.4](https://arxiv.org/pdf/math-ph/0509027#page=10). At a fixed stage we can choose common Gaussian decay constants because there are finitely many parent pairs and the time interval is compact. Outside the ball, $\int_{|r|\le1}|r|^{-2}\,dr=4\pi$ and the upper bound on the relative position density give a norm bound of $O_j(h^{-3/4})$ for the singular term. Inside the ball we sum over the children before multiplying by the remainder, so no factor of the square root of the total number of children appears here.
- **Common stage thresholds.** At a fixed stage, separation on both output sides with one input held fixed and the propagation error condition hold for every sufficiently small $h$. We choose the thresholds once by imposing these conditions together with those of Lemma 11 in Part II. We make no claim for arbitrary thresholds chosen in advance. The four properties imply (13). We still use Lemmas 9–11 of Part II to realize each coefficient in the interval and to establish the existence of designs suitable for (22).

## Non-Gaussian multipliers

If the multipliers for each particle share a common mean, the mean kernel is $mF$. For example, the uniform distributions on $\pm1$ and on $\pm i$ differ but both have mean zero. Independence suffices here without identical distributions.

Even when the maximum standardized fourth absolute moment $B_h$ is $o(K)$, the terms with all four indices equal contribute at most $B_h/(N_1N_2)$. The fluctuation of the sample mean of squares in §3.1 also changes, so we add $w\,o(L)$ to the bound on the negative part in (20a). For one-sided noise, $C/N_2$ bounds the fourth moment of the truncated kernel. The corresponding upper bound on the expected mass of the leading $k$ squared singular values is $2\varepsilon_h^2+O(\sqrt{k/N_2})$.

## Scope of the recalculations

- Rerunning the [review code](review_checks_III.py) reproduced all 82 lines of the [saved output](review-results-III.txt). Across all divisors of the moduli 9, 15, 21, 25, 27, 33, and 45, the largest discrepancy in (21) was $2.22\times10^{-16}$. In 45 cases, the largest discrepancy in (19) was $5.36\times10^{-15}$ and the smallest slack in (20) was about 0.025.
- We also checked the new integrated lower bound in §5.3 in 147 cases, combining every divisor of the moduli 9, 15, 25, 45, and 81 with $\sigma=10^{-4},0.01,0.1,0.5,1,2,6$. The random seed was 20270101. We evaluated the integral for each eigenvalue pair directly and compared the right-hand side from the spectral sum of the self-adjoint dilations with the left-hand side from the singular values. We found no violations at a tolerance of $10^{-10}$.
- The [revised check code](noise_checks.py) and [reference output](noise-results.txt) retain the original samples for all 36 settings. Estimates of $\chi/w$ ranged from 0.659 to 1.342 with 32 trials per setting. The review used different noise levels and random draws, giving a range of 0.528–1.345 with 48 trials per setting. Both ranges describe sample estimates.
- Running `python -B reproduce.py` from the project root passed all four checks. We ran the review code and the check of the integrated lower bound separately.

These numerical checks concern finite matrices. The limits in the continuous Newtonian system rely on analytical arguments. Peer review by human experts and formal verification are still pending.

[Run the 147 checks of the integrated lower bound in §5.3](integrated_bound.py)
