# Which output best predicts entanglement?

[HP-Rank in English](HP-Rank.en.md) · [Back to the trails](../trails/README.md)

**English** · [日本語](README_ja.md) · [Latest manuscript](HP-Rank.md) · [Offline edition with appendices](HP-Rank.html)

Suppose you can receive just one of three outputs of a six-qubit Hayden–Preskill model, together with all the early radiation. Which output would you choose? At $\cos(2\tau)=4/5$, outputs 2 and 3 give better Bell fidelity under fixed Clifford decoding (0.90 versus 0.82). Yet with **one preparation**, output 1 gives the smaller worst-case expected error when predicting a particular entanglement coefficient (about 0.270 versus 0.278).

## Why the answer changes

The same unknown logical qubit is prepared independently $q$ times, with a common phase and fresh Bell pairs. Choose the same output in every run. The target is $p$, the probability of measuring 1 on the input qubit in the computational basis. Minimize the worst-case expected absolute error over all allowed procedures, counting every branch. Outputs 2 and 3 are equivalent by symmetry.

Output 1 carries a flag that tells you how reliable each observation is. With one copy, a less reliable observation can be answered closer to the middle of the interval. With several copies, the ability to **read the flags before choosing the measurements** matters.

| Allowed operations at this angle | Best output | Open range |
|---|---|---|
| One fixed joint Clifford circuit, followed by measurement | 1 for a single copy, 2 and 3 for 2–8 copies | 9 or more |
| Adaptive Clifford operations with stabilizer ancillas | 1 for 1–7 copies | 8 or more |
| Arbitrary quantum operations | All three tie for every positive integer $q$ | — |

For example, with eight copies and a fixed circuit, the lower bound for output 1 exceeds 0.132250 and an explicit procedure for output 2 achieves less than 0.132233. These bounds separate the risks without determining both optima. The many-copy result in §4 of *HP-Rank* favors output 1 when adaptive measurements act on **at most five copies per group**, passing only classical data between groups. The unrestricted group-size question remains open for this measurement class.

## How this relates to Newtonian gravity

The same logical input specifies a phase code for a separate Newtonian two-body experiment at a fixed positive time. Write $C_h=S_1/\log_2(1/h)$. Under the uniform approximation in *HP-Newton* §3, which relies on the hypotheses and estimates in Part VIII, $\sup_\psi |C_h-p|\leq\epsilon_h\to0$. Each optimal risk then changes by at most $\epsilon_h$. A certified gap larger than $2\epsilon_h$ transfers the ordering. For the eight-copy example, $2\epsilon_h<0.000017$ suffices.

This connection concerns the specified code and a finite circuit model. The drafts leave general gravitational states and physical black holes outside their scope. They await expert review and formal verification.

## Read in order

The manuscripts are in Japanese. After extraction, open the HTML files locally. The first two include interactive examples.

1. [HP-Newton](previous/HP-Newton.md) · [HTML](previous/newton/HP-Newton.html) — phase encoding, the six-qubit circuit, Bell fidelity and the first reversal.
2. [HP-Joint](previous/HP-Joint.md) · [HTML](previous/joint/HP-Joint.html) — joint Clifford measurements, choices between groups and unrestricted decoding.
3. [HP-Rank](HP-Rank.md) · [HTML](HP-Rank.html) — extended finite comparisons and limits of extrapolation. This paper updates the open ranges in the earlier manuscripts.

The appendices cover [fixed measurements](fixed/README.md), [adaptive bounds](adaptive/proof.md), [Fisher information](fisher_tree.md), [asymptotic estimates](analytic/theorem.md) and [the coupling argument](analytic/coupling.md).

## Reproduce the checks

Start in the `island` directory with Python 3.13 and NumPy. Keep assertions enabled. The nine quick checks run separately from the main study.

```text
python -B quick_check.py
```

This runs all four *HP-Newton* scripts, the endpoint and variance identities, adaptive upper bounds for 5–7 copies, the adaptive lower bound for 5 copies, Fisher trees for 1–3 copies and the spectral inequalities. Expect the final line `PASS  9/9 island quick checks`. Each script checks its own assertions. These tests do not verify the continuum or asymptotic arguments.

For the **remaining Python calculations**, run these commands from the same directory. The larger basis and tree enumerations may take substantially more time and memory.

```text
python -B previous/joint/check.py
python -B adaptive/verify.py 6 7
python -B fisher.py
python -B fisher_tree.py 4 5
```

Compare the [HP-Joint transcript](previous/joint/results.txt) and [HP-Rank transcript](results.txt). To check **fixed circuits with 6–8 copies**, use an AVX2-capable CPU and a C++20 compiler. From `fixed`, build `cert.cpp` using the [Windows or Linux commands](fixed/README.md), then run `python -B check.py`. This generates local integer tables. The [reference output](fixed/results.txt) gives the bounds and representative counts. Timings vary.
