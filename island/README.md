# Which output best predicts entanglement?

**English** · [日本語](README_ja.md) · [Latest manuscript](HP-Next/HP-Next.en.md) · [Interactive parity example in Japanese](HP-Next/HP-Next.html) · [Trail map](../trails/README.md)

Suppose you can receive just one of three outputs of a six-qubit Hayden–Preskill model, together with all the early radiation. Which output would you choose? At $\cos(2\tau)=4/5$, outputs 2 and 3 give better Bell fidelity under fixed Clifford decoding (0.90 versus 0.82). Yet with **one preparation**, output 1 gives the smaller worst-case expected error when predicting a particular entanglement coefficient (about 0.270 versus 0.278).

## Why the answer changes

The same unknown logical qubit is prepared independently $q$ times, with a common phase and fresh Bell pairs. Choose the same output in every run. The target is $p$, the probability of measuring 1 on the input qubit in the computational basis. Minimize the worst-case expected absolute error over all allowed procedures, counting every branch. Outputs 2 and 3 are equivalent by symmetry.

Output 1 carries a flag that tells you how reliable each observation is. With one copy, a less reliable observation can be answered closer to the middle of the interval. With several copies, the ability to **read the flags before choosing the measurements** matters.

| Allowed operations at this angle | Best output | Open range |
|---|---|---|
| One fixed joint Clifford circuit followed by measurement | 1 at one copy, 2 and 3 at 2–11 copies and under the sufficient condition below | $12\le q<2^{100\,000\,000}$ |
| Adaptive Clifford operations with stabilizer ancillas | 1 at 1–8 copies | 9 or more |
| Arbitrary quantum operations | All three tie at every positive integer $q$ | — |

**When do the bounds settle the ranking?** Each entry bounds the optimal risk. Smaller errors are better.

| Method and copies | Output 1 | Outputs 2 and 3 | Best |
|---|---:|---:|---|
| [Fixed, 9](HP-All/fixed/results.txt) | > 0.126400 | < 0.126334 | 2 and 3 |
| [Fixed, 10](HP-All/fixed/results10.txt) | > 0.121300 | < 0.121251 | 2 and 3 |
| [Fixed, 11](HP-Next/fixed/results.txt) | > 0.116800 | < 0.116788 | 2 and 3 |
| [Adaptive, 8](HP-All/adaptive/results8.txt) | < 0.10912428 | > 0.10923969 | 1 |
| Adaptive, 9 · [lower](HP-Next/adaptive/check_avx2.txt) and [upper](HP-Next/adaptive/opp_results.txt) | 0.102640561–0.103643768 | 0.102824209–0.117704000 | Overlap |

The fixed gap at eleven exceeds 0.000012. At nine adaptive copies, any reversal in favor of outputs 2 and 3 would have a margin below 0.000819559.

The computer-assisted argument in [HP-Next §2](HP-Next/HP-Next.en.md) favors outputs 2 and 3 for fixed measurements at $q\ge 2^{100\,000\,000}$. This is a sufficient threshold. Intermediate ties or reversals remain possible. The adaptive gap estimate $O(q^{-0.78})$ leaves its sign open. The eventual adaptive ranking in *HP-Rank* §4 concerns groups of at most five copies with only classical information passed between groups.

[Parity oscillations](HP-Next/binomial.md) occur at a fixed central input. Optimizing over the worst input in the unrestricted binomial experiment gives identical coefficients for even and odd sequences through the third term. Parity effects with Clifford restrictions remain open.

## How this relates to Newtonian gravity

The same logical input specifies a phase code for a separate Newtonian two-body experiment at a fixed positive time. Write $C_h=S_1/\log_2(1/h)$. Under the uniform approximation in *HP-Newton* §3, which relies on the hypotheses and estimates in Part VIII, $\sup_\psi |C_h-p|\leq\epsilon_h\to0$. Each optimal risk then changes by at most $\epsilon_h$. A certified gap larger than $2\epsilon_h$ transfers the ordering. For the eleven-copy example, $2\epsilon_h<0.000012$ suffices.

This connection concerns the specified code and a finite circuit model. The drafts leave general gravitational states and physical black holes outside their scope. They await expert review and formal verification.

## Read in order

The last three main texts are available in English. The appendices and the offline HTML editions are in Japanese. After extraction, open the HTML files locally. The first two include interactive examples.

1. [HP-Newton](previous/HP-Newton.md) · [HTML](previous/newton/HP-Newton.html) — phase encoding, the six-qubit circuit, Bell fidelity and the first reversal.
2. [HP-Joint](previous/HP-Joint.md) · [HTML](previous/joint/HP-Joint.html) — joint Clifford measurements, choices between groups and unrestricted decoding.
3. [HP-Rank](HP-Rank.en.md) · [日本語](HP-Rank.md) · [HTML](HP-Rank.html) — extended finite comparisons and limits of extrapolation. This paper updates the open ranges in the earlier manuscripts.
4. [HP-All](HP-All/HP-All.en.md) · [日本語](HP-All/HP-All.md) · [HTML](HP-All/HP-All.html) — fixed measurements at nine and ten, adaptive at eight, and asymptotic estimates.
5. [HP-Next](HP-Next/HP-Next.en.md) · [日本語](HP-Next/HP-Next.md) · [HTML](HP-Next/HP-Next.html) — fixed measurements at eleven, parity effects and the unresolved adaptive comparison at nine.

The HP-Rank appendices cover [fixed measurements](fixed/README.md), [adaptive bounds](adaptive/proof.md), [Fisher information](fisher_tree.md), [asymptotic estimates](analytic/theorem.md) and [the coupling argument](analytic/coupling.md).

## Reproduce the checks

Start in the `island` directory with Python, NumPy and SciPy as listed in [the main requirements](../requirements.txt). Keep assertions enabled. The 14 quick checks run separately from the main study.

```text
python -B quick_check.py
```

This runs all four *HP-Newton* scripts, the endpoint and variance identities, adaptive upper bounds for 5–7 copies, the adaptive lower bound for 5 copies, Fisher trees for 1–3 copies and the spectral inequalities. Five more scripts test compression identities, binomial parity, pair probabilities and logic, adaptive upper bounds at nine, and the scalar bounds in the fixed asymptotic comparison. Expect the final line `PASS  14/14 island quick checks`. Each script checks its own assertions. These tests do not verify the continuum or asymptotic arguments.

For the **remaining Python calculations**, run these commands from the same directory. The larger basis and tree enumerations may take substantially more time and memory.

```text
python -B previous/joint/check.py
python -B adaptive/verify.py 6 7
python -B fisher.py
python -B fisher_tree.py 4 5
```

Compare the [HP-Joint transcript](previous/joint/results.txt) and [HP-Rank transcript](results.txt). To check **fixed circuits with 6–8 copies**, use an AVX2-capable CPU and a C++20 compiler. From `fixed`, build `cert.cpp` using the [Windows or Linux commands](fixed/README.md), then run `python -B check.py`. This generates local integer tables. The [reference output](fixed/results.txt) gives the bounds and representative counts. Timings vary.

## Integer checks for the two later notes

Use a disposable copy after extraction because these scripts create large tables. Paths below start at `island`. The finite enumerations require an AVX2-capable x64 CPU and C++20. In an x64 Visual Studio developer shell, change to the indicated directory and compile each source with `cl /nologo /std:c++20 /O2 /arch:AVX2 /EHsc NAME.cpp`. Then run the command in that same directory.

| Directory and method | Source | Command |
|---|---|---|
| [HP-All/fixed](HP-All/fixed/README.md) | fixed9.cpp | `python -B check9.py` |
| [HP-All/fixed](HP-All/fixed/ten.md) | fixed10.cpp | `python -B check10.py` |
| [HP-All/adaptive](HP-All/adaptive/proof8.md) | lower8.cpp | `python -B lower8.py ./lower8.exe` |
| [HP-Next/fixed](HP-Next/fixed/README.md) | fixed11.cpp | `python -B check11.py` |
| [HP-Next/adaptive](HP-Next/adaptive/lower9.md) | lower9.cpp | `python -B lower9.py ./lower9.exe` |

The adaptive lower bound at nine checks minority flag counts 0, 1 and 2 directly. It uses the common lower bound for counts 3 and 4. The ranking remains open. The [upper bounds](HP-Next/adaptive/upper.md) account for the unknown phase.

For the separate [large-copy integer check](HP-Next/analytic/integers.md), allow about 2 GB of temporary space. In `HP-Next/analytic`, create an empty directory named `WORK` and run the following commands, preferably with one BLAS thread. The last command also builds the verifier.

```text
python -B bounds.py
python -B prepare.py WORK
python -B launch.py WORK
```

Look for `PASSED` on the last line of the [integer report](HP-Next/analytic/integer.log). [HP-All](HP-All/analytic/large-fixed.md) preserves the earlier floating-point comparison.
