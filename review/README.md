# Two arguments behind the three-body synthesis

[日本語](../ja/review/README.md) · [Trail map](../trails/README.md) · [Synthesis](../ja/multiscale/three-way.md)

**[2 January 2027 revision](three-way-revisions.md)**　P §8 explains the logarithmic factor for freely chosen weights. N §9 constructs a mixed polynomial relation when two parents are shared.

On the same layout for three equal masses, independent uniform phases concentrate the coefficients near (1, 1, 1). Choosing the phases deliberately can produce (1, 1, 0). The two conclusions depend on different arguments.

| Question | Where to look | Scope |
|---|---|---|
| Can two partners optimize their inputs after seeing the random draw? | [Purity](three-way-purity.md) §§2–6 · [Japanese PDF](../ja/output/pdf/three-way-purity.pdf) | A displacement integral gives the purity for quadratic propagation on each parent triple. When each output identifies the triple, the bound loses its factor counting triples. Passing to the true evolution still requires uniform approximation on the layout. |
| How can one particle have a small coefficient while two have large ones? | [Exchange and nonresonance](three-way-nonresonance.md) §§3–6 · [Japanese PDF](../ja/output/pdf/three-way-nonresonance.pdf) | The quadratic coefficient in the frequency gap is 21/215. Among sufficiently small positive amplitudes, condition (N1) holds outside a countable set, yet failures are dense. The argument treats all parent triples simultaneously. |

Read the [Claude AI review](three-way-review.md) with the [response and corrections](three-way-response.md). The response gives a diagonal proof of (20) in §4 and a separate construction for a pair at fixed classical limits in §5. The lower bound for asymmetric deviations still needs the exchange lemma and the construction in [Part VI, Addendum 2](../ja/multiscale/gaussian-swap.md) §§6–8.

## Reading the checks

Run `python -B reproduce.py` in the project root for the [supplement checks](three_way_proof_checks.py) and [reference report](three-way-proof-results.txt). Two calculations of the purity agree to about 2.13 × 10⁻¹⁴ over nine tests. Reversing the propagation convention in a control produces an error of about 0.705. The characteristic polynomials at the circular orbit are checked symbolically.

The optional script below uses a separate implementation. From the root, append the script path to `python -B`. Rounding and local search values can vary by platform. Finite calculations do not establish a continuum limit or nonresonance at every order. Expert review of these drafts is pending.

- Synthesis · [review/three_way_independent.py](../review/three_way_independent.py) · [Report](../review/three-way-independent-results.txt)
