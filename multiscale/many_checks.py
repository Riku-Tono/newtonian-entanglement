"""Three-body Newtonian tangent flow, finite labels, and symmetric cut profiles.

This checks finite formulas, not a semiclassical entropy limit.
"""
import os
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag


J2 = np.array([[0, 1], [-1, 0]])
J = np.kron(np.eye(3, dtype=int), J2)
L = np.diag([1, -1])


def pair(i):
    return slice(2*i, 2*i+2)


def tangent_flow(times):
    """G=1, x-axis solution from rest. Each 6x6 map uses q1,p1,q2,p2,q3,p3."""
    m = np.array([2., 3., 5.])
    q = np.array([-2., 0., 3.])

    def rhs(_, data):
        x, p = data[:3], data[3:6]
        maps = data[6:].reshape(2, 6, 6)
        dx = x[None, :]-x[:, None]
        kernel = np.outer(m, m)/(np.abs(dx)+np.eye(3))**3
        force = np.sum(kernel*dx, axis=1)
        # Derivatives of p' in the transverse and longitudinal directions.
        transverse = kernel-np.diag(kernel.sum(axis=1))
        generators = np.zeros_like(maps)
        generators[:, ::2, 1::2] = np.diag(1/m)
        generators[:, 1::2, ::2] = [-2*transverse, transverse]
        return np.r_[p/m, force, (generators @ maps).ravel()]

    init = np.r_[q, np.zeros(3), np.eye(6).ravel(), np.eye(6).ravel()]
    sol = solve_ivp(rhs, (0., times[-1]), init, t_eval=times,
                    method="DOP853", atol=1e-15, rtol=2e-13)
    assert sol.success and np.min(np.diff(sol.y[:3], axis=0)) > 1
    return sol.y[6:].T.reshape(-1, 2, 6, 6)


def check_flow():
    times = [.125, .25, .5]
    print("Collinear Newtonian flow, G=1, m=(2,3,5), x=(-2,0,3), p=0.")
    print("     t  isolated   min|det S_ai|   max leakage   min sv(edge)   rank(3D)")
    for t, axes in zip(times, tangent_flow(times)):
        for a in range(3):
            b, c = [i for i in range(3) if i != a]
            dets, edges, leaks = [], [], []
            for s in axes:
                assert np.max(np.abs(s.T @ J @ s-J)) < 1e-11
                blocks = np.hsplit(s[pair(a)], 3)
                dets.extend(np.abs(np.linalg.det(blocks)))
                forms = [J2 @ np.linalg.solve(x, L @ x) for x in blocks]
                h = block_diag(*forms)
                assert np.max(np.abs(h.T-h)) < 1e-10
                inv = np.linalg.inv(s)
                out = inv.T @ h @ inv
                leaks.extend(np.max(np.abs(out[pair(a), pair(i)])) for i in (b, c))
                edges.append(out[pair(b), pair(c)])
            # The two transverse axes have the same map.
            edge = block_diag(edges[0], edges[1], edges[1])
            sv = np.linalg.svd(edge, compute_uv=False)
            rank = np.linalg.matrix_rank(edge, tol=1e-8)
            assert min(dets) > 1e-10 and max(leaks) < 1e-10 and rank == 6
            print(f"{t:6.3f} {a+1:9} {min(dets):15.5e} {max(leaks):13.2e}"
                  f" {sv.min():14.5e} {rank:10}")


def inverse_mod(x, p):
    adj = -J2 @ x.T @ J2
    det = int((x @ adj)[0, 0])
    return (pow(det, -1, p)*adj) % p


def check_digit(p=5):
    """Toy symplectic permutation over the prime field, not the Newtonian flow."""
    # Two equal kicks p -> p + A q surrounding one drift q -> q + p.
    a = np.array([[-3, 1, 2], [1, -4, 3], [2, 3, -5]])
    eye = np.eye(6, dtype=int)
    kick, drift = eye.copy(), eye.copy()
    kick[1::2, ::2] = a
    drift[::2, 1::2] = np.eye(3, dtype=int)
    s = (kick @ drift @ kick) % p
    assert not np.any((s.T @ J @ s-J) % p)

    labels = np.indices((p,)*6).reshape(6, -1)
    output = (s @ labels) % p
    index = tuple(p*output[::2]+output[1::2])
    k = p*p
    assert np.unique(np.ravel_multi_index(index, (k,)*3)).size == k**3

    print(f"\nThree local alphabets of size K={k} over F_{p}^2. Same map and weights.")
    print("phase          Schmidt ranks       S_i / log2(K)")
    cases = [("constant", np.zeros_like(s), [1, 1, 1])]
    for i in range(3):
        blocks = np.hsplit(s[pair(i)], 3)
        forms = [J2 @ inverse_mod(x, p) @ L @ x for x in blocks]
        ranks = [k]*3
        ranks[i] = 1
        cases.append((f"isolate {i+1}", block_diag(*forms) % p, ranks))
    cases.append(("one chirp", np.diag([1, 1, 0, 0, 0, 0]), [k]*3))

    for name, h, expected in cases:
        assert not np.any((h-block_diag(*(h[pair(i), pair(i)] for i in range(3)))) % p)
        assert not np.any((h-h.T) % p)
        # The Hessian is block diagonal, so these input phases factor locally.
        phase = (pow(2, -1, p)*np.sum(labels*(h @ labels), axis=0)) % p
        state = np.empty((k, k, k), complex)
        state[index] = np.exp((2j*np.pi/p)*phase)/np.sqrt(k**3)
        ranks, ratios = [], []
        for i in range(3):
            coeff = np.moveaxis(state, i, 0).reshape(k, -1)
            prob = np.linalg.svd(coeff, compute_uv=False)**2
            prob = prob[prob > 1e-12]
            ranks.append(len(prob))
            assert np.allclose(prob, 1/expected[i], rtol=0, atol=1e-12)
            ratios.append(-prob @ np.log2(prob)/np.log2(k))
        assert ranks == expected
        print(f"{name:11} {str(ranks):>16}       " +
              " ".join(f"{abs(r):.6f}" for r in ratios))


def check_symmetric():
    # Quarter-integer slopes, all arithmetic in units of 1/4.
    count = 0
    for n in range(2, 11):
        d = n//2
        for asc in combinations_with_replacement(range(13), d):
            slopes = asc[::-1]
            increments = [b-a for a, b in zip((0,)+asc, asc)]
            for k in range(d+1):
                target = sum(slopes[:k])
                # Breakpoints of the piecewise-linear expression are on this grid.
                optimum = min(k*r + sum(max(x-r, 0) for x in slopes)
                              for r in range(13))
                layered = sum(min(k, j)*w for j, w in enumerate(increments[::-1], 1))
                assert optimum == target == layered
                count += 1
    print(f"\nN=2,...,10. Checked {count} symmetric cut values on the 1/4 grid.")


def check_mixed_minors():
    """Exact leading terms in (9), (27), without a numerical rank threshold."""
    f = np.array([[1, 1], [0, 1]], dtype=object)
    d = np.array([[3, 1], [6, 3]], dtype=object)*Fraction(1, 6)

    def det2(a):
        return a[0, 0]*a[1, 1]-a[0, 1]*a[1, 0]

    def inv2(a):
        return (-J2 @ a.T @ J2)*Fraction(1, det2(a))

    e = inv2(d) @ L @ d
    w = (d @ e - f @ e @ inv2(f) @ d) @ inv2(f)
    assert det2(d) == Fraction(1, 12)
    assert det2(w) == Fraction(-4, 3)
    x = [0, 1, 3, 6, 10, 15, 21]
    sites = set(range(len(x)))
    count = 0
    for k in range(1, len(x)//2+1):
        for rows in combinations(sorted(sites), k):
            for cols in combinations(sorted(sites-set(rows)), k):
                matrix = [[Fraction(1, abs(x[i]-x[j])**3) for j in cols] for i in rows]
                for i in range(k):
                    pivot = next(r for r in range(i, k) if matrix[r][i])
                    matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
                    for r in range(i+1, k):
                        ratio = matrix[r][i]/matrix[i][i]
                        for j in range(i, k):
                            matrix[r][j] -= ratio*matrix[i][j]
                count += 1
    print(f"N=7. Checked {count} disjoint ordered minors exactly. det(W0)={det2(w)}.")


def check_triangles(denom=40):
    """Compare inequalities and reconstruction (29) using integers only."""
    count = 0
    for a, b, c in product(range(denom+1), repeat=3):
        total = a+b+c
        # Weights are in units of 1 / (2*denom).
        star = 2*max(total-2*denom, 0)
        zero = 2*denom-total+star//2
        ab, ac, bc = (total-2*u-star//2 for u in (c, b, a))
        weights = zero, ab, ac, bc, star
        assert (min(weights) >= 0) == (2*max(a, b, c) <= total)
        assert sum(weights) == 2*denom
        assert (ab+ac+star, ab+bc+star, ac+bc+star) == (2*a, 2*b, 2*c)
        count += min(weights) >= 0
    print(f"N=3. Reconstructed {count} feasible triples out of {(denom+1)**3} grid points.")


if __name__ == "__main__":
    check_flow()
    check_digit()
    check_symmetric()
    check_mixed_minors()
    check_triangles()
    print("PASS. Finite checks only. No semiclassical entropy limit computed.")
