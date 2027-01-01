# Logarithmic entanglement growth under Newtonian gravity

[**v1.0.0**](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.0.0) [![DOI 10.5281/zenodo.25857766](https://zenodo.org/badge/DOI/10.5281/zenodo.25857766.svg)](https://doi.org/10.5281/zenodo.25857766) · [DOI for all versions](https://doi.org/10.5281/zenodo.25857765)

**English** · [日本語](README_ja.md) · [Part II (PDF)](output/pdf/phase.pdf) · [Reproduction ZIP](releases/entanglement-repro-en.zip?raw=true) · [SHA-256](releases/SHA256SUMS.txt)

Two initially unentangled particles evolve under Newtonian attraction. Suppose we keep the position, momentum and weight of each initial wave packet fixed. **How much can we change the subsequent entanglement by varying only the phases?**

The [revised Part II](multiscale/phase.md) constructs a family of packet configurations for which **every logarithmic coefficient from 0 to 1** is attainable. All choices of phases give the same standard Gaussian classical limit.

> Research draft dated 1 January 2027. Expert peer review, formal verification and priority assessment are pending. The code reproduces selected calculations on finite models and classical trajectories.

## What stays fixed and what varies

Consider two distinguishable particles in three dimensions with unit masses and gravitational constant. We use the unmodified Newtonian potential and start in a pure product state. Write $h$ for the dimensionless Planck parameter and $S_1(h,t)$ for the von Neumann entropy in bits of the reduced state of particle 1 at time $t$. The coefficient of interest is

$$
c=\lim_{h\downarrow 0}\frac{S_1(h,t)}{\log_2(1/h)}.
$$

- **Fixed data.** First choose one time $t>0$. For this time, choose packet centers and equal label weights before normalization at each $h$. All targets share these data.
- **Variable data.** Choose the packet phases separately for each particle as functions of $h$ and the target $c$. The initial state remains a product.
- **Result.** Equation (11) in Part II, §8 gives $[0,1]$ as the exact set of attainable limits for this configuration. The initial Husimi measures for any two phase choices differ in total variation by $O(h^\infty)$. They may differ at finite $h$.

A zero coefficient gives only $S_1=o(\log_2(1/h))$. The entropy could still diverge. The construction may depend on the observation time. The draft leaves open whether the same conclusion holds for six particles and whether a divergence threshold is noncomputable.

## Reproduce the numerical checks

Extract the ZIP and run the commands in the directory containing [reproduce.py](reproduce.py). The tested environment uses **Python 3.14.11, NumPy 2.5.5 and SciPy 1.18.1**. [requirements.txt](requirements.txt) pins the dependencies. After installation, all checks run offline without external data.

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

The final line `PASS  3/3` means all three programs passed their internal assertions and matched the reference reports within numerical tolerances. Keep assertions enabled by omitting `-O`.

| Code | What to look for | Reference |
|---|---|---|
| [Finite models](multiscale/finite_checks.py) | Uniform input modulo 127 gives 0 bits with constant phases and 6.988685 bits with a quadratic phase on particle 1. | [Report](multiscale/finite-results.txt) |
| [Research note checks](log/verification/entropy_checks.py) | Short-time six-body bounds, variations of the classical flow, a circular orbit and a finite-matrix phase average. | [Report](log/verification/entropy-results.txt) |
| [Independent checks](review/independent_checks.py) | Complex-step differentiation of the classical flow and an independent calculation of the phase average, 0.5469854933. | [Report](review/independent-results.txt) |

The finite map $(x,y)\mapsto(x+y,x-y)$ isolates the effect of phases. Random phases use seed `20270101` and 32 draws per size. The entropies in bits in the table are distinct from the coefficient $c$ in the continuum problem. The programs do not simulate the full quantum Newtonian evolution or compute the limit $h\to0$.

## Reading guide

| Question | Where to start |
|---|---|
| How can phase alone change the coefficient? | [Part II](multiscale/phase.md) · [PDF](output/pdf/phase.pdf) · [Overview and revisions](multiscale/README.md). Section 1 states both theorems. Section 8 proves the main result. Section 9 uses a different configuration for comparison. |
| What do information profiles across scales predict? | [Part I](multiscale/law.md) develops bounds and typical-phase estimates. It uses local propagation results from the earlier note. |
| Which hypotheses, counterexamples and short-time bounds apply to two and six particles? | [Earlier research note](log/verification/entropy-audit.md) · [PDF](log/verification/entropy-audit.pdf) · [Independent review and supplementary arguments](review/audit-review.md) |
| How does the six-body rate question relate to computability? | [Literature survey](literature.md) · [Supplementary calculation on the Gaussian classical limit](rate-note.md) |

This is an English translation of the Japanese drafts. The Japanese originals govern in case of ambiguity.
