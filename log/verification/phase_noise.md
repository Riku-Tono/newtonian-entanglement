# How far can phase noise tune the mean entanglement?

1 January 2027 · Calculation note on a finite cyclic model

Starting with the finite map in the [README of Riku-Tono/newtonian-entanglement](https://github.com/Riku-Tono/newtonian-entanglement), we study independent phase errors on just one particle. We developed the proof and implementation below independently. The numerical calculations do not simulate time evolution under Newtonian gravity.

**Main result.** When the input phases are aligned, mean entanglement can diverge even as the standard deviation of the noise tends to zero. The quantity that determines the threshold is $\sigma^2\log_2 N$. We can prescribe any nonnegative sublogarithmic growth law for the mean while keeping its logarithmic coefficient at zero.

## 1 Setup

Let $N\ge3$ be odd and take all indices in $\mathbb Z/N\mathbb Z$. Apply the map $|x,y\rangle\mapsto|x+y,x-y\rangle$ to the input

$$
\frac{1}{\sqrt N}\sum_x e^{i\theta_x}|x\rangle
\ \otimes\ \frac{1}{\sqrt N}\sum_y |y\rangle
$$

with noise introduced by replacing only the phases of particle 1 by $\theta_x+\sigma\xi_x$. The $\xi_x$ are independent standard normal variables, and $\sigma$ is measured in radians. Each trial produces a pure state. We take the von Neumann entropy of its reduced state in bits and then average over trials. Taking the entropy after averaging over the noise would give a different quantity.

Since $2$ is invertible, the output coefficient matrix before adding noise is $M_{uv}=e^{i\theta_{(u+v)/2}}/N$. Doubling both indices and reversing the sign of the column index gives a circulant matrix. Hence the reduced state has eigenvalues

$$
p_k=\left|\frac1N\sum_x e^{i\theta_x-2\pi i kx/N}\right|^2 .
$$

Write $S_0=H(p)$ for the entropy before adding noise and $S_\sigma=H(p')$ for the entropy afterward.

## 2 Finite-size bounds

Set $L=\log_2 N$, $a=e^{-\sigma^2/2}$ and $q=1-a^2$, and let $u$ be the uniform distribution. For any choice of designed phases, $m=\mathbb E p'=(1-q)p+qu$ and

$$
0\le H(m)-\mathbb E S_\sigma\le 6q/\ln 2 .
$$

Thus, writing $h_2$ for binary entropy, we have

$$
-6q/\ln 2\le
\mathbb E S_\sigma-[(1-q)S_0+qL]
\le h_2(q).
$$

**Proof.** At each frequency, decompose the amplitude as $A_k+V_k$. Here $A_k$ is $a$ times the noiseless amplitude, and $V_k$ is the amplitude obtained by replacing the noise factor by $\eta_x=e^{i\sigma\xi_x}-a$. Independence gives $\mathbb E V_k=0$, $v=\mathbb E|V_k|^2=q/N$ and $m_k=|A_k|^2+v$.

We have $\mathbb E|\eta_x|^4=q^2(1+2a^2)\le3q^2$. In the fourth-moment expansion, $N$ terms have four identical indices and $3N(N-1)$ terms have two distinct pairs. Before normalization, the absolute values of their expectations are bounded by $3q^2$ and $q^2$, respectively. All remaining terms have zero mean, so $\mathbb E|V_k|^4\le3v^2$. It follows that

$$
\sqrt{\operatorname{Var}(p'_k)}
\le 2|A_k|\sqrt v+\sqrt2\,v\le\sqrt{6vm_k}.
$$

For $q>0$, the inequality $\ln t\le t-1$ gives

$$
H(m)-\mathbb E H(p')=\mathbb E D_{\rm bits}(p'\Vert m)
\le\frac{1}{\ln 2}\sum_k\frac{\operatorname{Var}(p'_k)}{m_k}
\le\frac{6q}{\ln 2}.
$$

The case $q=0$ is immediate. By considering the conditional entropy of the label that selects the mixture component, we see that $H(m)$ lies between $(1-q)S_0+qL$ and that same quantity plus $h_2(q)$. This proves the bounds.

## 3 Consequences

- If $S_0/L\to c$, then at fixed noise level $\mathbb E S_\sigma/L\to1-(1-c)e^{-\sigma^2}$. This formula holds in the limit only.
- If $\sigma\to0$, then $\mathbb E S_\sigma-S_0=q(L-S_0)+o(1)$. In particular, for $\sigma=N^{-\alpha}$ the difference in means vanishes for every $\alpha>0$.
- Suppose $S_0=0$ and $\sigma\to0$. The mean converges to $b$ bits if $\sigma^2 L\to b<\infty$ and diverges if $\sigma^2L\to\infty$. In both cases the logarithmic coefficient of the mean is zero.
- Again take $S_0=0$ and prescribe $0\le f(N)=o(L)$. For sufficiently large $N$, choose $\sigma=\sqrt{-\ln(1-f(N)/L)}$. Then $qL=f(N)$, so **$\mathbb E S_\sigma=f(N)+o(1)$**. The key is to solve for the noise level exactly, without a quadratic approximation.

## 4 Numerical checks

To recompute all 84 settings with Python and NumPy, run the following command from the project root. It writes a separate CSV file and leaves the saved results intact. The random seed is 20270101. We computed the noiseless baseline deterministically and used 256 independent draws for each noisy setting.

```sh
python -B log/verification/phase_noise.py > phase_noise-rerun.csv
```

We took $\theta_x=2\pi x^2/d\pmod{2\pi}$. The choices $d=1,\sqrt N,N$ are labeled flat, half and full, respectively. Periodicity with period $d$ restricts the Fourier support to multiples of $N/d$. For every nonzero shift $r$ within one period, the sum $\sum_x e^{4\pi i r x/d}$ in the autocorrelation vanishes. The $d$ modes therefore carry equal weights, giving $S_0=\log_2 d$. For six small odd dimensions, we also constructed the coefficient matrix directly and compared its squared singular values with the FFT results.

### Sample mean in bits for aligned input phases

| N | $N^{-1/4}$ | $L^{-1/2}$ | $L^{-1/4}$ |
| ---: | ---: | ---: | ---: |
| 81 | 1.067 | 1.405 | 2.769 |
| 729 | 0.549 | 1.355 | 3.318 |
| 6,561 | 0.243 | 1.303 | 3.762 |
| 59,049 | 0.101 | 1.264 | 4.149 |
| Theoretical limit | 0 | 1 | Diverges |

The column headings give $\sigma$. At the largest size, the standard errors from left to right are approximately 0.000034, 0.000372 and 0.001232 bits. Convergence to one bit is slow, and finite-size effects exceed the sampling error. The limits follow from the inequalities in §2.

In the CSV, the labels `power`, `log` and `slow` correspond to the three columns from left to right. The prefix `fixed` denotes a fixed standard deviation. The field `mean_over_log2N` gives the sample mean divided by $L$, and `leading_coefficient` gives $(1-q)\log_2(d)/L+q$. The fields `lower_mean_bits` and `upper_mean_bits` bound the population mean using $H(m)$ from §2. These theoretical bounds do not represent a statistical confidence interval.

## 5 A conditional bound for the continuum problem

There is no justification for simply replacing $N$ in the finite model by $1/h$. A separate argument gives stability under weak noise.

For the input $\psi=\sum_j b_jg_j$ of one particle before normalization, assume $\|g_j\|=1$, $\sum_j|b_j|^2=1$ and $\|\psi\|\ge b_*>0$. Let $\tilde\psi$ denote the result of multiplying each coefficient by an independent random phase factor as above. Even without orthogonality,

$$
\mathbb E\|\tilde\psi-a\psi\|^2=q
$$

because the cross terms with distinct indices vanish in expectation. After normalization, the distance is at most $2\|\tilde\psi-a\psi\|/(a b_*)$. Hold the other input fixed and apply the same unitary evolution and partial trace in both cases. The trace distance between the reduced states (half the trace norm of their difference) then satisfies $\varepsilon=O_{\mathbb P}(\sigma)$, where $O_{\mathbb P}$ denotes boundedness in probability after rescaling.

Assume further that at the observation time the two reduced states have a common upper bound $E=O_{\mathbb P}(h^{-K})$ on the expectation of the fixed three-dimensional harmonic oscillator $H=-\Delta+|x|^2$. Conservation of the gravitational system's total energy alone does not immediately imply this condition. The energy-constrained continuity bound in [Winter, Lemma 15](https://arxiv.org/pdf/1507.07775) and the $O(\log(2+E))$ bound on the oscillator's Gibbs entropy give

$$
|\Delta S|=O_{\mathbb P}\!\left(\sigma[1+\log(1/h)+\log(1/\sigma)]\right).
$$

Under these assumptions, if $\sigma(h)\to0$, the logarithmic coefficient is preserved in the sense of convergence in probability. For $\sigma=h^\alpha$ with $\alpha>0$, the difference itself converges to zero in probability. This argument makes no claim about means. At the time this note was written, we had yet to verify the required uniform lower bound and energy condition for the original wave-packet family of Part II. At that time, it also remained unproved whether one could realize sublogarithmic growth laws in the continuum problem.
