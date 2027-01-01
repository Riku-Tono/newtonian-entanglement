"""Finite checks of dimension growth and a quadratic-field model.

Run with python -B multiscale/gaussian_slow_checks.py.  Neither the model nor
the sample of polynomial spaces tests a limit for the Newtonian evolution.
"""
import os
from itertools import product
from math import gcd, prod
from random import Random

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def pivots(rows):
    """Exact Q-elimination on sparse integer rows, with lexicographic pivots."""
    basis = {}
    for row in rows:
        v = row.copy()
        while v:
            a = max(v)
            if a not in basis:
                basis[a] = v
                break
            w = basis[a]
            u = {k: w[a]*v.get(k, 0) - v[a]*w.get(k, 0) for k in v.keys() | w.keys()}
            g = gcd(*u.values()) or 1
            v = {k: b//g for k, b in u.items() if b}
    return set(basis)


def check_growth(rows, d):
    # For each coordinate compare the genuine Q-space with its leading terms.
    e = pivots(rows)
    m = len(e)
    union, expanded, projections = set(e), list(rows), []
    for i in range(d):
        def shift(a):
            return a[:i] + (a[i]+1,) + a[i+1:]
        p = len({a[:i]+a[i+1:] for a in e})
        projections.append(p)
        moved = [{shift(a): b for a, b in row.items()} for row in rows]
        one = pivots(rows + moved)
        support = e | {shift(a) for a in e}
        assert support <= one and len(support) >= m+p
        union.update(support)
        expanded.extend(moved)
    full = pivots(expanded)
    assert union <= full
    assert (len(full)-m)**d >= max(projections)**d >= prod(projections) >= m**(d-1)
    return m, len(full), len(full)-len(union)


def check_spaces():
    rng = Random(20270101)
    print("Exact Q-ranks: V -> V + sum_i x_i V.  48 random trials per d.")
    print(" d   cube [0,2]^d   sparse sets   mixed spaces   strict leading-set gains")
    for d in range(1, 6):
        cube = [{a: 1} for a in product(range(3), repeat=d)]
        m, expanded, extra = check_growth(cube, d)
        assert (m, expanded, extra) == (3**d, 3**d + d*3**(d-1), 0)
        gains = 0
        for _ in range(48):
            pool = sorted({tuple(rng.randrange(5) for _ in range(d))
                           for _ in range(rng.randrange(8, 30))})
            assert check_growth([{a: 1} for a in pool], d)[2] == 0
            rows = [{a: rng.choice((-3, -2, -1, 1, 2, 3))
                     for a in rng.sample(pool, rng.randint(1, min(5, len(pool))))}
                    for _ in range(rng.randint(2, 12))]
            rows.append({a: 2*b for a, b in rows[0].items()})  # deliberate dependence
            gains += check_growth(rows, d)[2] > 0
        print(f"{d:2d}   {m:4d} -> {expanded:4d}       48              48               {gains:2d}")


def rank(a):
    return len(pivots([{j: int(v) for j, v in enumerate(row) if v} for row in a]))


def check_field():
    # A real orthogonal 3x3 matrix cannot have its rows swapped by conjugation
    # (det = +/-1). Use q -> B H q, p -> B^(-T) H p, H = I - (2/3) 11^T.
    # B is 1 on the even subspace of P=(12), sqrt(2) on the odd subspace.
    eye = np.eye(3, dtype=int)
    swap = eye[[1, 0, 2]]
    h3 = 3*eye - 2*np.ones((3, 3), dtype=int)
    even, odd = (eye+swap) @ h3, (eye-swap) @ h3
    root = np.array([[0, 2], [1, 0]])  # sqrt(2) multiplication in (1,sqrt(2))
    # F12 is 12 times F. Index order: particle, (q,p), field coefficient.
    f12 = (2*np.kron(even, np.eye(4, dtype=int)) +
           np.kron(odd, np.kron(np.diag([2, 1]), root)))
    p = np.kron(swap, np.eye(4, dtype=int))
    sigma = np.kron(np.eye(6, dtype=int), np.diag([1, -1]))
    j = np.kron(eye, np.kron([[0, 1], [-1, 0]], np.diag([1, 2])))
    assert np.array_equal(sigma @ f12 @ sigma, p @ f12)
    assert np.array_equal(f12.T @ j @ f12, 144*j)
    assert np.array_equal(f12.T @ j @ p @ sigma @ f12, 144*j @ sigma)
    party = np.repeat(np.arange(3), 4)
    a, b = rank(f12[party == 2]), rank(f12[party != 2])
    assert (a, b) == (4, 8) and rank(f12) == 12

    def cross(form):
        z = np.zeros_like(form)
        sym = np.block([[z, form], [form.T, z]])
        labels = np.tile(party, 2)
        return [rank(sym[labels == i][:, labels != i]) for i in range(3)]

    assert cross(j @ sigma) == [0, 0, 0]
    assert cross(j @ p @ sigma) == [8, 8, 0]
    print("Exact Q(sqrt(2)) model, one spatial dimension. Conjugation and form checks pass.")
    print("Third cut: ranks 4 + 8 - 12 = 0. Two-digit phase cross-ranks (0,0,0) -> (8,8,0).")
    return h3


def gram_counts(m):
    # One scalar factor of H. Equal first two outputs require the input
    # difference d*(-2,-2,1), hence the third output changes by 9*d in 3H.
    size = 5*m-4
    counts = np.zeros((size, size), dtype=np.int64)
    for d in range((m-1)//2 + 1):
        steps = np.zeros(2*(m-2*d)-1, dtype=np.int64)
        steps[::2] = 1
        freq = np.convolve(np.convolve(steps, steps), np.ones(m-d, dtype=np.int64))
        i = np.arange(len(freq))
        counts[i, i+9*d] = counts[i+9*d, i] = freq
    return counts


def check_boxes(h3):
    # B acts only on particles 1,2. The swapped phase is local across 3|12.
    # Thus for two digits there are 2 digits x 2 quadratures x 2 field coefficients.
    print("Finite boxes for this model. Floating-point eigenvalue entropies in bits.")
    print("  M    scalar S3    paired S3 = 8*scalar")
    for m in (3, 5, 9, 17, 33, 65, 129):
        counts = gram_counts(m)
        if m <= 9:
            rows = {}
            for x in product(range(m), repeat=3):
                u, v, w = h3 @ x
                rows.setdefault((u, v), np.zeros(len(counts), dtype=int))[w+4*(m-1)] += 1
            mat = np.stack(list(rows.values()))
            assert np.array_equal(counts, mat.T @ mat)
        assert np.trace(counts) == m**3
        prob = np.linalg.eigvalsh(counts / m**3)
        assert min(prob) >= -1e-12 and abs(sum(prob)-1) < 1e-12
        prob = prob[prob > 0]
        s = -prob @ np.log2(prob)
        print(f"{m:3d}   {s:11.7f}       {8*s:11.7f}")


if __name__ == "__main__":
    check_spaces()
    check_boxes(check_field())
    print("PASS. Finite diagnostics only. No Newtonian dynamics or asymptotic claim tested.")
