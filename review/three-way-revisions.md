# Revisions to the three-body supplements

[日本語](../ja/review/three-way-revisions.md) · [Guide](README.md) · [Synthesis](../ja/multiscale/three-way.md)

2 January 2027. This note follows six observations from a Claude AI review of [P on purity](three-way-purity.md) and [N on nonresonance](three-way-nonresonance.md). The synthesis is unchanged. The two arguments below were developed after the review and remain research drafts.

## Two additional arguments

**P §8 (P10–P12)**　If a set of measure at most one can be chosen after the draw, equally spaced packets give a lower bound involving the harmonic number $\mathcal H_{D/4}$. The discrete Fourier transform produces independent complex Gaussians, allowing selection of the largest term. The factor $\ln D$ is necessary in this relaxation. Its necessity for weights produced by two physical partners remains open. [Check](three_way_log_check.py) · [Report](three-way-log-results.txt)

**N §9 (N11–N16)**　For two triples sharing two parents, the draft constructs a nontrivial mixed polynomial relation of degree at most 18 between the variational matrices. Counting parameters alone cannot establish a polynomial identity. Rotation equivariance gives a linear system with a minor that can be nonzero for independent triples. A second argument in §9.4 rotates one configuration by 90 degrees. Rational arithmetic verifies the coefficient $1/4860$ in the single-triple rank increase from 10 to 11 and rank 18 for the independent pair in the limit. The minimum degree remains undetermined. [Check](three_way_rotation_check.py) · [Report](three-way-rotation-results.txt)

## Six review points

| Item | Location | Revision |
|---|---|---|
| 1 | P §§1, 5 | Specify the separation needed for all three particles to identify the parent triple. Explain separately why the partial trace kills cross terms and why the surviving blocks are orthogonal. |
| 2 | P §§1, 3, 6 | Relax the stage condition to $\ln\Delta_h=o(L)$ and track the effect on (P9). |
| 3 | N §9 | Derive a mixed relation from rotations. The simultaneous exchange still uses §6. |
| 4 | P §8 | Give an analytic lower bound for freely chosen weights. |
| 5 | N §§5–6 | Specify the range of weight differences at finite order and justify continuity of the Taylor coefficients as the amplitude tends to zero. |
| 6 | P §§3, 7 | Remove a factor of three by using uniform output bounds. Refine the moment condition and clarify when invertibility suffices. |

The asymmetric large-deviation lower bound still needs the phase tables, Fourier estimate (21) on boxes and transfer (29) to the true evolution in [Part VI, Addendum 2](../ja/multiscale/gaussian-swap.md), §§6–8. Those steps and the full joint large-deviation principle were outside this review. Expert review and formal verification are pending.

## Separate implementations

The top-level `python -B reproduce.py` includes both new checks above. Run the following four optional scripts separately with `python -B review/filename.py` from the root. These longer calculations can vary with numerical precision and search behavior. Section labels and conjectures in the reports describe the earlier AI review. For the argument establishing a mixed relation see N §9.

| Topic | Code | Report |
|---|---|---|
| Short-time variation, purity and direct sums | [three_way_proofs_independent_p.py](three_way_proofs_independent_p.py) | [P](three-way-proofs-independent-p-results.txt) |
| Weight selection and distributions | [three_way_proofs_independent_p2.py](three_way_proofs_independent_p2.py) | [P2](three-way-proofs-independent-p2-results.txt) |
| Periodic orbit and angles | [three_way_proofs_independent_n.py](three_way_proofs_independent_n.py) | [N](three-way-proofs-independent-n-results.txt) |
| Shared variables and numerical ranks | [three_way_proofs_independent_n2.py](three_way_proofs_independent_n2.py) | [N2](three-way-proofs-independent-n2-results.txt) |
