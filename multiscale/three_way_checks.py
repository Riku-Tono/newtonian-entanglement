"""Finite geometry, tilt costs and a three-particle label model.

Run python -B multiscale/three_way_checks.py. No continuum limit is tested.
"""
import os
from itertools import product
from math import inf, log, log2, prod

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def geometry(m=40):
    """All coordinates, q and weights are integers in units of 1/m."""
    count = boundary = 0
    for x in product(range(m + 1), repeat=3):
        a, b, c = sorted(x)
        d = min(sum(x) - 2 * v for v in x)
        assert d == a + b - c
        # Check x = (1-q)1 + q*y directly, with y in the triangle polytope.
        feasible = []
        for q in range(m + 1):
            u, v, w = a - m + q, b - m + q, c - m + q
            if 0 <= u <= v <= w <= q and u + v >= w:
                feasible.append(q)
        if d < 0:
            assert not feasible
            continue
        count += 1
        boundary += d == 0
        q_star = m - d
        assert feasible == list(range(q_star, m + 1))
        # At q_star the direction is a mixture of 000, 101 and 011
        # in sorted coordinates. At the tip q_star=0 no direction is needed.
        w0, w13, w23 = m - c, a - d, b - d
        assert min(w0, w13, w23) >= 0 and w0 + w13 + w23 == q_star
        assert (d + w13, d + w23, d + w13 + w23) == (a, b, c)
    print(f"Grid 1/{m}: {(m+1)**3} points, {count} feasible, {boundary} with d=0")
    print("All feasible q on grid and boundary mixtures agree.")


def bessel(t):
    """Positive series for I0 and I1 on the small interval used below."""
    term = i0 = 1.
    i1 = t/2
    for k in range(1, 100):
        term *= (t/(2*k))**2
        i0 += term
        i1 += term * t/(2*k+2)
        if term < i0*1e-17:
            return i0, i1
    raise ArithmeticError("Bessel series did not converge")


def rate(a):
    if a == 1:
        return inf
    lo, hi = 0., 20.
    for _ in range(60):
        t = (lo+hi)/2
        i0, i1 = bessel(t)
        if i1/i0 < a:
            lo = t
        else:
            hi = t
    assert abs(i1/i0 - a) < 1e-13
    return t*a - log(i0)


def costs():
    print("x, d, q*, J(q*^(1/6)) in nats per label")
    for x in ((1, 1, .5), (.5, .5, .5), (1, .75, .75), (1, .5, .5)):
        d = sum(x) - 2 * max(x)
        q = 1 - d
        print(f"{x}  {d:.2f}  {q:.2f}  {rate(q**(1/6)):.9f}")
        assert q == (1 if x == (1, .5, .5) else .5)
    a = .5**(1/6)
    unequal = (a*a, a**.5, a**.5)
    higher = sum(map(rate, unequal)) / 3
    assert abs(prod(unequal)**2 - .5) < 1e-14 and higher > rate(a)
    print(f"q=0.5: equal {rate(a):.9f}, unequal {higher:.9f}")


P = 7
T = np.array([[1, 1, 1], [1, -2, 1], [-2, 1, 1]])


def reductions(coeff):
    """Input labels x=T y mod 7, with phase exp(2 pi i sum a_j x_j^2 / 7)."""
    x = T @ np.indices((P,)*3).reshape(3, -1) % P
    assert np.unique(x, axis=1).shape[1] == P**3
    phase = np.asarray(coeff) @ (x*x) % P
    psi = np.exp(2j*np.pi*phase/P).reshape((P,)*3) / P**1.5
    cuts = [np.moveaxis(psi, i, 0).reshape(P, -1) for i in range(3)]
    return [f @ f.conj().T for f in cuts]


def entropy(rho):
    p = np.linalg.eigvalsh(rho)
    assert min(p) > -1e-12 and abs(sum(p) - 1) < 1e-12
    p = p[p > 1e-13]
    return -p @ np.log2(p)


def reflection():
    k = np.arange(-(P//2), P//2 + 1)
    z = np.exp(2j*np.pi*k*k/P)
    w = z[::-1].conj()
    assert np.allclose(w, z.conj())
    assert np.allclose(np.correlate(z, z, "full"), np.correlate(w, w, "full"))
    for lag in range(P):
        assert abs(np.vdot(z, np.roll(z, lag)) - np.vdot(w, np.roll(w, lag))) < 1e-12
    for sign, target in [(1, [1, 1, 0]), (-1, [1, 1, 1])]:
        values = [entropy(r) / log2(P) for r in reductions((sign, 1, 1))]
        assert np.max(np.abs(np.array(values) - target)) < 1e-12
    print("F_7 reflection: same periodic and zero-extended correlations, 110 -> 111")


def parents():
    sizes, kept = (2, 3, 2), (1, 2, 1)
    p = prod(kept) / prod(sizes)
    blocks = {}
    for mask in product(range(2), repeat=3):
        blocks[mask] = reductions((3*mask[0], mask[1], mask[2]))
        for rho in blocks[mask]:
            assert abs(entropy(rho) / log2(P) - int(any(mask))) < 1e-12
    # Each bit belongs to a particle's parent and is shared across triples.
    groups = {}
    for bits in product(range(2), repeat=sum(sizes)):
        local = np.split(np.array(bits), np.cumsum(sizes)[:-1])
        record = tuple(tuple(row[:n]) for row, n in zip(local, kept))
        masks = list(product(*local))
        ent = []
        for i in range(3):
            rho = np.zeros((len(masks)*P,)*2, dtype=complex)
            for j, u in enumerate(masks):
                sl = slice(j*P, (j+1)*P)
                rho[sl, sl] = blocks[u][i] / len(masks)
            ent.append(entropy(rho))
        values = (np.array(ent) - log2(len(masks))) / log2(P)
        assert np.max(np.abs(values - sum(map(any, masks))/len(masks))) < 1e-12
        groups.setdefault(record, []).append(values)
    width = max(np.ptp(values, axis=0).max() for values in groups.values())
    assert abs(width - (1-p)) < 1e-12
    print(f"Parent flags: {prod(sizes)} triples, {2**sum(sizes)} assignments,"
          f" {len(groups)} records, p={p:.9f}, max width={width:.9f}")


if __name__ == "__main__":
    geometry()
    costs()
    reflection()
    parents()
    print("PASS (finite checks only)")
