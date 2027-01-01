# Logarithmic entanglement growth under Newtonian gravity

[日本語](README_ja.md) · **English** · [Part II PDF](output/pdf/phase.pdf) · [Part III PDF](output/pdf/noise.pdf) · [Reproduction ZIP](releases/entanglement-repro-en.zip?raw=true) · [SHA-256](releases/SHA256SUMS.txt)

Two initially unentangled particles evolve under Newtonian attraction. Keep the position, momentum and weight of each initial wave packet fixed. **How much can the subsequent entanglement change if we vary only the phases?**

[Part II](multiscale/phase.md) constructs a family of wave packets for which **every logarithmic coefficient from 0 to 1** is attainable. All phase choices give the same standard Gaussian classical limit. [Part III](multiscale/noise.md) asks what happens when independent Gaussian errors perturb the phases. Some noise levels change the coefficient. Others leave it intact while adding a finite number of bits.

> Research draft dated 1 January 2027. Expert peer review, formal verification and priority assessment are pending. The code checks finite models and classical trajectories. The manuscripts treat the continuum limits analytically.

**Versions** · The v1.1.0 release includes Parts I–III. To cite this release, use the version-specific DOI shown on the badge below.

[**v1.1.0**](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.1.0) [![DOI 10.5281/zenodo.25858813](https://zenodo.org/badge/DOI/10.5281/zenodo.25858813.svg)](https://doi.org/10.5281/zenodo.25858813) · [DOI for all versions](https://doi.org/10.5281/zenodo.25857765)

## What stays fixed and what varies

Consider two distinguishable particles in three dimensions with unit masses and gravitational constant. We use the unmodified Newtonian potential and start in a pure product state. Write $h$ for the dimensionless Planck parameter and $S_1(h,t)$ for the von Neumann entropy in bits of the reduced state of particle 1 at time $t$. The coefficient of interest is

$$
c=\lim_{h\downarrow 0}\frac{S_1(h,t)}{\log_2(1/h)}.
$$

- **Fixed data.** First choose one time $t>0$. For this time, choose packet centers and equal label weights before normalization at each $h$. All targets share these data.
- **Variable data.** Choose the packet phases separately for each particle as functions of $h$ and the target $c$. The initial state remains a product.
- **Result.** Equation (11) in Part II, §8 gives $[0,1]$ as the exact set of attainable limits for this configuration. The initial Husimi measures for any two phase choices differ in total variation by $O(h^\infty)$. They may differ at finite $h$.

A zero coefficient gives only $S_1=o(\log_2(1/h))$. The entropy could still diverge. The construction may depend on the observation time. The draft leaves open whether the same conclusion holds for six particles and whether a divergence threshold is noncomputable.

## How sensitive is the design to phase noise?

In [Part III](multiscale/noise.md), we choose the phases before observing the errors. Each packet on each particle receives an independent, centered Gaussian phase error with standard deviation $\sigma$ radians. We compute the entropy of each pure realization before averaging. Write $L=\log_2(1/h)$. The following limits hold in mean absolute error.

- At fixed $\sigma$, coefficient $c$ becomes $1-(1-c)e^{-2\sigma^2}$. For example, $\sigma=0.5$ takes a coefficient of zero to approximately 0.393469.
- For $\sigma=h^\alpha$, the change in bits tends to zero for every $\alpha>0$.
- For $\sigma=a/\sqrt L$, the coefficient is unchanged and the increase tends to $2a^2(1-c)$ bits. At $c=0$ and $a=1/2$ this gives **half a bit**.

For $c<1$, §8 shows how to choose the noise level in advance so that the **increase above the noiseless entropy** matches any nonnegative $f(h)=o(L)$ with $o(1)$ bits of mean absolute error. The noiseless baseline remains in the total.

## Reproduce the numerical checks

In the working tree or the extracted ZIP, run the commands from the directory containing [reproduce.py](reproduce.py). The tested environment uses **Python 3.14.11, NumPy 2.5.5 and SciPy 1.18.1**. [requirements.txt](requirements.txt) pins the dependencies. After installation, all checks run offline without external data.

**Windows · PowerShell**

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py
```

**macOS · Linux**

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py
```

The final line `PASS  4/4` means that all four programs passed their internal checks and matched the reference reports within numerical tolerances. Keep assertions enabled by omitting `-O`. The archived v1.0.0 ZIP ends with `PASS  3/3`.

| Code | What to look for | Reference |
|---|---|---|
| [Phase noise](multiscale/noise_checks.py) (Part III) | Check mean purity on all $9^4$ rectangles modulo 9 and test entropy ratios for moduli 25, 81 and 225. Compare sample increases in bits with bounds on the mean. | [Report](multiscale/noise-results.txt) |
| [Finite models](multiscale/finite_checks.py) | Uniform input modulo 127 gives 0 bits with constant phases and 6.988685 bits with a quadratic phase on particle 1. | [Report](multiscale/finite-results.txt) |
| [Research note checks](log/verification/entropy_checks.py) | Short-time six-body bounds, variations of the classical flow, a circular orbit and a finite-matrix phase average. | [Report](log/verification/entropy-results.txt) |
| [Independent checks](review/independent_checks.py) | Complex-step differentiation of the classical flow and an independent calculation of the phase average, 0.5469854933. | [Report](review/independent-results.txt) |

**Reading the output** · The finite model uses the map $(x,y)\mapsto(x+y,x-y)$. The Part III check uses seed `20270101` and 32 draws for each of 36 settings. For example, the row with modulus 225, $d=1$ and $a=1/2$ gives a sample mean increase of **0.772241 bits**. The half-bit prediction is a limiting value. The difference is still visible at this size, and the analysis gives no threshold on $h$ for a prescribed accuracy.

### Additional checks for Part III

Run these separately from the four standard checks. Append each set of arguments to the path of the Python executable in the virtual environment above.

| Arguments | Calculation |
|---|---|
| `-B multiscale/review_checks_III.py` | [Independent checks](multiscale/review_checks_III.py) and [reference output](multiscale/review-results-III.txt). The sampling experiments use 48 draws per setting. |
| `-B multiscale/integrated_bound.py` | [Integrated lower bound in §5.3](multiscale/integrated_bound.py) for 147 cases. |
| `-B log/verification/phase_noise.py` | Print the [84 settings](log/verification/phase_noise.csv) of the [one-sided noise model](log/verification/phase_noise.md) as CSV. |

Compare the CSV fields numerically. Across all 84 settings, the largest absolute difference from the saved values in our rerun was $1.78\times10^{-15}$.

## Reading guide

| Question | Where to start |
|---|---|
| How do phase errors affect the coefficient and the change in bits? | [Part III](multiscale/noise.md) · [PDF](output/pdf/noise.pdf) · [Revision notes](multiscale/noise-revision.md). See §1 for the theorems, §5.3 for the error bound, §7 for finite models and §8 for prescribing the increment. |
| How can phase alone change the coefficient? | [Part II](multiscale/phase.md) · [PDF](output/pdf/phase.pdf) · [Overview and revisions](multiscale/README.md). Section 1 states both theorems. Section 8 proves the main result. Section 9 uses a different configuration for comparison. |
| What do information profiles across scales predict? | [Part I](multiscale/law.md) develops bounds and typical-phase estimates. It uses local propagation results from the earlier note. |
| Which hypotheses, counterexamples and short-time bounds apply to two and six particles? | [Earlier research note](log/verification/entropy-audit.md) · [PDF](log/verification/entropy-audit.pdf) · [Independent review and supplementary arguments](review/audit-review.md) |
| How does the six-body rate question relate to computability? | [Literature survey](literature.md) · [Supplementary calculation on the Gaussian classical limit](rate-note.md) |

This is an English translation of the Japanese drafts. The Japanese originals govern in case of ambiguity.
