# Logarithmic entanglement growth under Newtonian gravity

[日本語](README_ja.md) · **English** · [Reproduction ZIP](releases/entanglement-repro-en.zip?raw=true) · [Run the checks](#reproduce-the-numerical-checks) · [SHA-256](releases/SHA256SUMS.txt) · [Guide to Parts I–XI](multiscale/README.md)

Two initially unentangled particles evolve under Newtonian attraction. Keep the position, momentum and weight of each initial wave packet fixed. **How much can the subsequent entanglement change if we vary only the phases?**

For any one positive time chosen in advance, [Part II](multiscale/phase.md) constructs a family of wave packets for which **every logarithmic coefficient from 0 to 1** is attainable. All phase choices give the same standard Gaussian classical limit. The subsequent papers ask how the answer changes with phase noise, observation time, the interaction and the number of particles.

**2 January 2027 update**　[Three-body supplements P and N](review/three-way-revisions.md) add arguments on the logarithmic factor and shared parents. In [HP-All](island/HP-All/HP-All.en.md) and [HP-Next](island/HP-Next/HP-Next.en.md), at $\cos(2\tau)=4/5$, outputs 2 and 3 give lower prediction error with fixed Clifford measurements on 2–11 copies. Output 1 wins with adaptive measurements on 1–8 copies. The adaptive bounds overlap at nine.

**[Walk the three trails](trails/README.md)**　Follow [blue for attainable values](trails/images/blue-en.png), [green for typical behavior](trails/images/green-en.png) or [red for prediction](trails/images/red-en.png). The paths meet at the [three-body observatory](review/README.md). A detour leads to the [information recovery model](island/README.md).

[![Quantum entanglement trail map with three paths from phase design to an observatory and a side trip to an island.](trails/images/overview-en.png)](trails/README.md)

> Research drafts awaiting expert review and formal verification. The checks cover finite models and classical calculations. The continuum arguments are in the manuscripts. Parts I–III are bilingual. The supplements, review, response and the main texts of HP-Rank, HP-All and HP-Next are also available in English. The technical appendices to the island notes are in Japanese. Parts IV–XI and the synthesis have English guides to the Japanese manuscripts.

## Choose a question

| Question | Manuscript | PDF |
|---|---|---|
| How much can position and momentum data at different resolutions predict? | [I. Information across scales](multiscale/law.md) | — |
| How far can phases alone move the coefficient? | [II. Two particles under gravity](multiscale/phase.md) | [Paper](output/pdf/phase.pdf) |
| When do vanishing phase errors leave half a bit behind? | [III. Gaussian noise](multiscale/noise.md) | [Paper](output/pdf/noise.pdf) |
| Can one preparation keep the coefficient at zero at every time? | [IV. Harmonic interaction](ja/multiscale/harmonic.md) · [Addendum 4](ja/multiscale/harmonic-return.md) | [Paper](ja/output/pdf/harmonic.pdf) · [Latest bound](ja/output/pdf/harmonic-return.pdf) |
| How do the type and direction of a force affect the upper limit? | [V. Rank of the classical flow](ja/multiscale/universality.md) | [Revision](ja/output/pdf/universality.pdf) |
| Can just one of three particles have a zero coefficient? | [VI. Many-body bipartitions](ja/multiscale/many.md) · [Addendum](ja/multiscale/many-symmetric.md) | [Both](ja/output/pdf/many.pdf) |
| How unlikely is a coefficient below one under random phases? | [VII. Typical phases and large deviations](ja/multiscale/typicality.md) · [Center errors](ja/multiscale/typicality-centers.md) | [Paper](ja/output/pdf/typicality.pdf) · [Addendum](ja/output/pdf/typicality-centers.pdf) |
| Which relative phases suffice for prediction? | [VIII. Phase information and prediction](ja/multiscale/information.md) | [Paper](ja/output/pdf/information.pdf) |
| What information suffices without a prescribed packet layout? | [IX. Prediction for general pure states](ja/multiscale/universal.md) | [Paper](ja/output/pdf/universal.pdf) |
| Can the classical flow predict entanglement near collisions? | [X. Predictions for states concentrating at collision](ja/multiscale/kepler.md) | [Paper](ja/output/pdf/kepler.pdf) |
| Do finitely many initial statistics suffice? | [XI. Limits of prediction from initial statistics](ja/multiscale/obstruction.md) | [Paper](ja/output/pdf/obstruction.pdf) |
| Can entropy diverge when the coefficient vanishes? | [VI, Addenda 2–5](ja/multiscale/gaussian-swap.md) · [Growth rates](ja/multiscale/gaussian-slow.md) | [Construction](ja/output/pdf/gaussian-swap.pdf) · [Divergence](ja/output/pdf/gaussian-divergence.pdf) |
| How do attainable and typical values relate to prediction? | [Synthesis](ja/multiscale/three-way.md) | [Paper](ja/output/pdf/three-way.pdf) |
| Can two partners choose their inputs after the draw? | [Purity estimate](review/three-way-purity.md) · [Review and response](review/three-way-response.md) | [P, Japanese](ja/output/pdf/three-way-purity.pdf) |
| At which amplitudes can the exchange condition fail? | [Nonresonance and exceptional amplitudes](review/three-way-nonresonance.md) | [N, Japanese](ja/output/pdf/three-way-nonresonance.pdf) |
| Does the best output for recovery also predict the coefficient best? | [HP-Newton to HP-Next](island/README.md) | [Latest note](island/HP-Next/HP-Next.en.md) |

<details>
<summary>Illustrated map of the original questions (Japanese)</summary>

![Illustrated map of the original questions (Japanese)](ja/picnic-map.png)

The green path became Part VII and the red path became Parts VIII–XI. The labels reflect the original research plan.

</details>

## Releases and citation

- [v1.7.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.7.0) Three-body revisions and prediction with up to eleven copies · [DOI 10.5281/zenodo.25884967](https://doi.org/10.5281/zenodo.25884967)
- [v1.6.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.6.0) Three-body proofs and information recovery
- [v1.5.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.5.0) Attainability, typicality and prediction · [DOI 10.5281/zenodo.25884450](https://doi.org/10.5281/zenodo.25884450)
- [v1.4.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.4.0) Three-body entanglement with a vanishing logarithmic coefficient · [DOI 10.5281/zenodo.25884434](https://doi.org/10.5281/zenodo.25884434)
- [v1.3.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.3.0) Typical phases and limits of prediction · [DOI 10.5281/zenodo.25884410](https://doi.org/10.5281/zenodo.25884410)
- [v1.2.1](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.2.1) Parts I–VI, revised Part V · [DOI 10.5281/zenodo.25864580](https://doi.org/10.5281/zenodo.25864580)

[DOI for all versions](https://doi.org/10.5281/zenodo.25857765) · [v1.2.0](https://doi.org/10.5281/zenodo.25863122) · [v1.1.0](https://doi.org/10.5281/zenodo.25858813)

## Attainability, typicality and prediction on one wave-packet layout

[Synthesis](ja/multiscale/three-way.md) · [PDF](ja/output/pdf/three-way.pdf) · [Figure](ja/multiscale/three-way-map.png) · [Finite checks](multiscale/three_way_checks.py) · [Reference output](multiscale/three-way-results.txt)

How much initial information do we fix? Sections 2–4 consider two particles in three dimensions under Newtonian gravity, starting from pure product states with uniformly bounded second moments. Assume that almost every classical trajectory is regular up to a positive time chosen in advance. The draft derives a range of $[0,3]$ for the logarithmic entanglement coefficient at fixed classical limits. Fixing both information curves to $6(\alpha-1/3)_+$ narrows it to $[0,1]$.

Sections 5–11 use a single layout for three equal masses with pure product inputs, standard Gaussian classical limits, the same information curves and equal packet counts across particles.

| Question | Result for this layout |
|---|---|
| What can we reach by choosing phases? | Every triple in the unit cube satisfying the triangle inequalities. |
| What happens under independent uniform phases? | The coefficients concentrate at $(1,1,1)$. The distinct triples $(1,1,1/2)$ and $(1/2,1/2,1/2)$ have the same large deviation rate. |
| What can phase autocorrelations predict? | Identical autocorrelations at every lag within each packet group can give $(1,1,z)$ for any $z$ from 0 to 1. |

The lower bound for asymmetric deviations uses the simultaneous exchange lemma in Part VI, Addendum 2. The exact two-body upper endpoint with positive mass on collision trajectories and the full asymmetric region for four or more particles remain open.

## Part VI, Addenda 2–5 · Can entropy diverge with a zero logarithmic coefficient?

Three distinguishable particles of equal mass start in a pure product state and evolve under Newtonian gravity. Fix a positive observation time in advance. Each initial distribution has a standard Gaussian classical limit and the information curve of Part II. Write $S_i$ for the entropy in bits of particle $i$ against the other two and $L=\log_2(1/h)$. Together, the draft arguments in Addenda 2 and 3 give a family with

$$
\frac{(S_1,S_2,S_3)}{L}\longrightarrow(1,1,0),\qquad S_3\longrightarrow\infty.
$$

| Question | Manuscript and result |
|---|---|
| Can only the third coefficient vanish? | [Addendum 2](ja/multiscale/gaussian-swap.md) ([PDF](ja/output/pdf/gaussian-swap.pdf)) constructs one arrangement of centers and weights for which varying only the phases achieves this. |
| Can the third entropy stay bounded? | [Addendum 3](ja/multiscale/gaussian-divergence.md) ([PDF](ja/output/pdf/gaussian-divergence.pdf)) derives divergence under the initial conditions above, independently of the construction in Addendum 2. |
| How slowly can it diverge? | In the integer-box construction covered by Theorem A of [Addendum 4](ja/multiscale/gaussian-slow.md) ([PDF with appendices](ja/output/pdf/gaussian-slow.pdf)), $S_3\le L/(\log_2 L)^{100}$ is attainable. The stronger bound $S_3\le\sqrt L$ is impossible in that class. |
| What if we prescribe only the growth of the third entropy? | [Addendum 5](ja/multiscale/gaussian-arith.md) ([PDF with appendices](ja/output/pdf/gaussian-arith.pdf)) and [Appendix D, §6 of Addendum 4](ja/multiscale/gaussian-slow-common.md) reduce arbitrarily slow divergence to the density of arrays satisfying algebraic conditions on initial points, endpoints and derivatives of the classical flow. |

Two notes examine [simultaneous exchange across all triples](ja/review/gaussian-swap-audit.md) ([PDF](ja/output/pdf/gaussian-swap-audit.pdf)) and [the passage from finite digits to three-body evolution](ja/review/gaussian-tail-audit.md) ([PDF](ja/output/pdf/gaussian-tail-audit.pdf)) in Addendum 2.

**Open questions.** The notes on [degree and height in approximation](ja/multiscale/gaussian-box-quant.md) and [algebraic independence along scattering trajectories](ja/multiscale/gaussian-box-scattering.md) leave density at a fixed time with unrestricted degree and height open. Whether general product inputs can combine $(1,1,0)$ with arbitrarily slow divergence also remains open.

## Parts VII–XI · Choosing, sampling and recording phases

On the common grid of Part II, independent uniform phases concentrate the coefficient at 1. [Part VII](ja/multiscale/typicality.md) studies the probability of rare departures. Its [addendum](ja/multiscale/typicality-centers.md) treats errors in positions and momenta.

In [Part VIII](ja/multiscale/information.md), identical phase autocorrelations for every lag of each particle can still yield the whole interval from 0 to 1. [Part IX](ja/multiscale/universal.md) asks which two-point coherences suffice at regular classical limits without prescribing a packet layout.

At collision, [Part X](ja/multiscale/kepler.md) constructs coefficients from 0 to 1/2 with the same classical limit. Maximality is open. [Part XI](ja/multiscale/obstruction.md) bounds prediction error for specified measurement classes. Section 8 distinguishes arbitrary nonlinear joint records designed for one time.

## What stays fixed and what varies in Part II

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

## Part IV. When do we look?

Connect two particles by a spring and prepare them once. [Theorem 1 of Part IV](ja/multiscale/harmonic.md) gives an example where **the same family has coefficient zero at every nonzero rational time**. The rationals have measure zero. Even for this family, a positive lower bound holds at almost every time.

The model has two equal masses in three dimensions and no external trap. The initial states are pure products with uniformly bounded second moments. For each particle, divide its initial Husimi distribution into cells of side $h^\alpha$. The information profile is the limiting entropy of the cell index divided by $L$.

| Profile of each particle | Common coefficient attainable at a prescribed countable set of nonzero times | Lower bound at almost every time for a fixed family |
|---|---|---|
| Part II profile $6(\alpha-1/3)_+$ | $[0,1]$ | $13/36$ |
| Maximal profile $6\alpha$ | $[0,3]$ | **$13/12$** |

The right column bounds the **dyadic lower limit** $\liminf_{n\to\infty} S_1(2^{-n},t)/n$ in [Addendum 4, §§1 and 8](ja/multiscale/harmonic-return.md). The same bounds apply wherever the ordinary limit exists, up to a null set of times. Sharpness, the lower limit over all real $h\downarrow0$, and the analogous question for gravity remain open.

**Addendum 4 revision (1 January 2027)** · Following an AI review by Claude, the [revised manuscript](ja/multiscale/harmonic-return.md) and [PDF](ja/output/pdf/harmonic-return.pdf) expand the proof. The bounds and equation numbers (1)–(26) are unchanged. Section 5.2 separates counting possible inputs at fixed output from estimating the fraction of time at a fixed input and output. Sections 6.1 and 8 show why the same constant in (25) works for every rescaled product. See the [revision notes and scope of the checks](multiscale/README.md).

The main Part IV PDF predates the addenda. Follow the improvements in order from the [original paper](ja/output/pdf/harmonic.pdf) through [Addendum 1](ja/output/pdf/harmonic-midpoint.pdf), [2](ja/output/pdf/harmonic-gram.pdf), [3](ja/output/pdf/harmonic-endpoint.pdf) and [revised Addendum 4](ja/output/pdf/harmonic-return.pdf).

## Parts V and VI. Direction of the force and number of particles

**What if the spring acts along just one axis?** [Part V](ja/multiscale/universality.md) derives the upper endpoint from the derivative of the classical flow, assuming the standard Gaussian classical limit, the Part II profile and the regularity and moment conditions in §1. For a spring along one axis the endpoint is $2/3$ after half a period of relative motion and $1/3$ after a full period. Identical springs along all three axes give 1 at both times. For nonzero Newtonian, Coulomb, isotropic harmonic and Yukawa interactions, each fixed $t\ne0$ admits a configuration realizing $[0,1]$ by phase alone.

**What if the particles simply exchange their data?** Section 15 of the [revised Part V](ja/multiscale/universality.md) constructs an equal-mass example in which the particles exchange their free-flight data up to constant position shifts. On a set of positive Gaussian measure, the cross block is invertible but the self block vanishes, so this set contributes zero to the upper endpoint. For unequal masses, §13 shows that the rank of the cross block suffices.

**Can three particles realize $(1,1,0)$?** [Part VI](ja/multiscale/many.md) records the coefficient for each particle against the other two. Fix a positive time and concentrate the initial data at a suitable classical configuration of three well-separated particles at rest on a line. Under the coarse-scale condition $(H_s)$ with $0<s\le1$, varying phases on one configuration realizes exactly the triples in $[0,s]^3$ satisfying the triangle inequalities. These include $(1,1,0)$ when $s=1$. Addendum 2 treats the standard Gaussian classical limit. For general particle counts the [addendum](ja/multiscale/many-symmetric.md) studies simultaneous upper endpoints and permutation-symmetric coefficients under regularity and derivative assumptions.

## Reproduce the numerical checks

In the working tree or the extracted ZIP, run the commands from the directory containing [reproduce.py](reproduce.py). The tested environment uses **Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0 and mpmath 1.3.0**. [requirements.txt](requirements.txt) pins the dependencies. After installation, all checks run offline without external data.

**Windows · PowerShell**

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py
```

If `py -3.14` cannot find Python, replace it in the first line with `& "full path to the Python 3.14 executable"`.

**macOS · Linux**

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py
```

The final line `PASS  28/28` means that all 28 checks passed their internal checks and matched the reference reports within numerical tolerances. Keep assertions enabled by omitting `-O`. The archived ZIPs end with `PASS  4/4` for v1.1.0 and `PASS  3/3` for v1.0.0.

**Optional checks**　Run the same Python executable with `-B island/quick_check.py` for [14 short information recovery checks](island/README.md). The larger enumerations, C++20 checks and [separate implementation for the synthesis](review/README.md) have their own instructions.

Two columns in Part IV allow for roundoff amplified by division by small quantities. Different linear algebra libraries can produce different integer witnesses for the rank tests. Each certificate must give a residual bound below 1.

| Code | What to look for | Reference |
|---|---|---|
| [VII](multiscale/typicality_checks.py) | Phase deviations and the finite Weyl model | [Report](multiscale/typicality-results.txt) |
| [VIII](multiscale/information_checks.py) | Relative phases and autocorrelations | [Report](multiscale/information-results.txt) |
| [IX](multiscale/universal_checks.py) | Reconstruction and predictive width | [Report](multiscale/universal-results.txt) |
| [X](multiscale/kepler_checks.py) | Kepler orbits and rotation integrals | [Report](multiscale/kepler-results.txt) |
| [XI](multiscale/obstruction_checks.py) | Reduced states and limits on statistics | [Report](multiscale/obstruction-results.txt) |
| [VI.2](multiscale/gaussian_swap_checks.py) | Three-body phase construction | [Report](multiscale/gaussian-swap-results.txt) |
| [VI.2a](review/gaussian_swap_audit.py) | Simultaneous exchange and derivatives | [Report](review/gaussian-swap-audit-results.txt) |
| [VI.2b](review/gaussian_tail_audit.py) | Finite digits and entropy bounds | [Report](review/gaussian-tail-audit-results.txt) |
| [VI.3](multiscale/gaussian_divergence_checks.py) | Divergence of the third entropy | [Report](multiscale/gaussian-divergence-results.txt) |
| [VI.4](multiscale/gaussian_slow_checks.py) | Slow divergence in integer boxes | [Report](multiscale/gaussian-slow-results.txt) |
| [VI.4D](multiscale/gaussian_slow_rigidity.py) | Rank certificate for common bases | [Report](multiscale/gaussian-slow-rigidity-results.txt) |
| [VI.5](multiscale/gaussian_arith_rank.py) | Rank certificate for algebraic endpoints | [Report](multiscale/gaussian-arith-rank-results.txt) |
| [VI.5a](multiscale/gaussian_arith_checks.py) | Elimination identities | [Report](multiscale/gaussian-arith-check-results.txt) |
| [P §8](review/three_way_log_check.py) | Freely chosen weights, displacement integrals and harmonic sums | [Report](review/three-way-log-results.txt) |
| [N §9](review/three_way_rotation_check.py) | Exact ranks and minors from rotation equivariance | [Report](review/three-way-rotation-results.txt) |
| [Supplements P and N](review/three_way_proof_checks.py) | Purity integrals, finite Weyl systems, direct sums, characteristic polynomials and a frequency gap | [Report](review/three-way-proof-results.txt) |
| [Synthesis / 統合稿](multiscale/three_way_checks.py) | Three-body geometry and phase costs | [Report](multiscale/three-way-results.txt) |
| [Part IV](multiscale/harmonic_checks.py) | Two evaluations of Gaussian purity and an exhaustive phase sum in a finite model. | [Report](multiscale/harmonic-results.txt) |
| [Addendum 1](multiscale/harmonic_midpoint_checks.py) | Two-time displacements and secant errors. | [Report](multiscale/harmonic-midpoint-results.txt) |
| [Addendum 2](multiscale/harmonic_gram_checks.py) | Finite Weyl model, three-time correlations and singular values. | [Report](multiscale/harmonic-gram-results.txt) |
| [Addendum 3](multiscale/harmonic_endpoint_checks.py) | Gaussian averages on symmetric matrices and lattice point counts. | [Report](multiscale/harmonic-endpoint-results.txt) |
| [Addendum 4](multiscale/harmonic_return_checks.py) | Overlaps of Schmidt components and powers of $h$ used in the bound. | [Report](multiscale/harmonic-return-results.txt) |
| [Part V](multiscale/universality_checks.py) | Twelve classical flow examples, plus an additional rank drop for a one-axis spring and reflection at equal masses. | [Report](multiscale/universality-results.txt) |
| [Part VI](multiscale/many_checks.py) | Schmidt ranks $(25,25,1)$ for the finite analogue of $(1,1,0)$ and reconstruction of 34,481 feasible grid points. | [Report](multiscale/many-results.txt) |
| [Phase noise](multiscale/noise_checks.py) (Part III) | Check mean purity on all $9^4$ rectangles modulo 9 and test entropy ratios for moduli 25, 81 and 225. Compare sample increases in bits with bounds on the mean. | [Report](multiscale/noise-results.txt) |
| [Finite models](multiscale/finite_checks.py) | Uniform input modulo 127 gives 0 bits with constant phases and 6.988685 bits with a quadratic phase on particle 1. | [Report](multiscale/finite-results.txt) |
| [Research note checks](log/verification/entropy_checks.py) | Short-time six-body bounds, variations of the classical flow, a circular orbit and a finite-matrix phase average. | [Report](log/verification/entropy-results.txt) |
| [Independent checks](review/independent_checks.py) | Complex-step differentiation of the classical flow and an independent calculation of the phase average, 0.5469854933. | [Report](review/independent-results.txt) |

**Reading the output** · The finite model uses the map $(x,y)\mapsto(x+y,x-y)$. The Part III check uses seed `20270101` and 32 draws for each of 36 settings. For example, the row with modulus 225, $d=1$ and $a=1/2$ gives a sample mean increase of **0.772241 bits**. The half-bit prediction is a limiting value. The difference is still visible at this size, and the analysis gives no threshold on $h$ for a prescribed accuracy.

### Independent checks for Part IV, Addendum 4

Run `-B multiscale/review_checks_IV_4.py` with the Python executable from the virtual environment above, separately from the 28 standard checks. The final line should read `All assertions passed.` Both ZIPs include the [script](multiscale/review_checks_IV_4.py) and [reference output](multiscale/review-results-IV-4.txt).

The checks cover five Gaussian examples, eight states in a finite Weyl model modulo 13, and seven short-time geometry settings with 200 samples each. The uniform continuum estimate (13) and the lower bounds for almost every time rely on the analytical proof.

### Additional checks for Part III

Run these separately from the 28 standard checks. Append each set of arguments to the path of the Python executable in the virtual environment above.

| Arguments | Calculation |
|---|---|
| `-B multiscale/review_checks_III.py` | [Independent checks](multiscale/review_checks_III.py) and [reference output](multiscale/review-results-III.txt). The sampling experiments use 48 draws per setting. |
| `-B multiscale/integrated_bound.py` | [Integrated lower bound in §5.3](multiscale/integrated_bound.py) for 147 cases. |
| `-B log/verification/phase_noise.py` | Print the [84 settings](log/verification/phase_noise.csv) of the [one-sided noise model](log/verification/phase_noise.md) as CSV. |

Compare the CSV fields numerically. Across all 84 settings, the largest absolute difference from the saved values in our rerun was $1.78\times10^{-15}$.

## Further reading for Parts I–III

| Question | Where to start |
|---|---|
| How do phase errors affect the coefficient and the change in bits? | [Part III](multiscale/noise.md) · [PDF](output/pdf/noise.pdf) · [Revision notes](multiscale/noise-revision.md). See §1 for the theorems, §5.3 for the error bound, §7 for finite models and §8 for prescribing the increment. |
| How can phase alone change the coefficient? | [Part II](multiscale/phase.md) · [PDF](output/pdf/phase.pdf) · [Overview and revisions](multiscale/README.md). Section 1 states both theorems. Section 8 proves the main result. Section 9 uses a different configuration for comparison. |
| What do information profiles across scales predict? | [Part I](multiscale/law.md) develops bounds and typical-phase estimates. It uses local propagation results from the earlier note. |
| Which hypotheses, counterexamples and short-time bounds apply to two and six particles? | [Earlier research note](log/verification/entropy-audit.md) · [PDF](log/verification/entropy-audit.pdf) · [Independent review and supplementary arguments](review/audit-review.md) |
| How does the six-body rate question relate to computability? | [Literature survey](literature.md) · [Supplementary calculation on the Gaussian classical limit](rate-note.md) |

The Japanese originals govern in case of ambiguity.
