"""Reproduce finite checks for Part X. Only NumPy and the standard library."""
from fractions import Fraction as Q
from math import prod

import numpy as np

from kepler_orbit_checks import check_orbits
from kepler_rotation_checks import check_rotations


def check_fraction_basis():
    # W_l is the coefficient of y^l in the generating polynomial in (22).
    tests = 0
    for N in range(1, 9):
        d = [Q(j, N) for j in range(1, N+1)]
        e = [Q(1)] + [Q(0)] * N
        for q in d:
            for ell in range(N, 0, -1):
                e[ell] += (1+q)*e[ell-1]
        for ell in range(N+1):
            def numerator(b):
                return e[ell]*b**ell*(1-b)**(N-ell)

            # Coefficients of b/(1+d_j b) by multiplication at its pole.
            a = []
            for j, q in enumerate(d):
                pole = -1/q
                a.append(numerator(pole) /
                         (pole*prod(1+r*pole for i, r in enumerate(d) if i != j)))
            for i in range(11):
                b = Q(i, 10)
                w = numerator(b)/prod(1+r*b for r in d)
                expanded = int(ell == 0)+sum(v*b/(1+r*b) for r, v in zip(d, a))
                assert expanded == w and 0 <= w <= 1
                tests += 1
    print(f"Simple fractions: {tests} exact identities at rational arguments.")


def grid(N):
    d = np.arange(1, N+1)/N
    target = np.arange(N+1)/N
    lo, hi = np.zeros(N+1), np.ones(N+1)
    for _ in range(55):
        mid = (lo+hi)/2
        b = mid[:, None]
        left = ((1+d)*b/(1+d*b)).mean(axis=1) < target
        lo, hi = np.where(left, mid, lo), np.where(left, hi, mid)
    nodes = (lo+hi)/2
    nodes[0], nodes[-1] = 0, 1
    return nodes, d


def weights(b, d):
    w = np.zeros((len(b), len(d)+1))
    w[:, 0] = 1
    for j, r in enumerate(d, start=1):
        p = (1+r)*b[:, None]/(1+r*b[:, None])
        w[:, 1:j+1] = (1-p)*w[:, 1:j+1]+p*w[:, :j]
        w[:, 0] *= 1-p[:, 0]
    np.testing.assert_allclose(w.sum(axis=1), 1., atol=2e-13, rtol=0)
    assert np.all(w >= 0)
    return w


def check_phases():
    print("Static weights. tau = t/h^3 = 1, cutoff = 1/2.")
    print("  N     max grid phase error    upper bound")
    b = np.linspace(0, 1, 101)
    energy = lambda v: .75/np.maximum(v, .5)-1
    for N in (8, 32, 128, 512):
        nodes, d = grid(N)
        w = weights(b, d)
        l1 = np.sum(w*abs(nodes[None, :]-b[:, None]), axis=1)
        assert l1.max() <= 1/np.sqrt(N)+1e-13
        approx = w @ np.exp(-1j*energy(nodes))
        bound = 3/np.sqrt(N)
        error = abs(approx-np.exp(-1j*energy(b))).max()
        assert error <= bound+1e-13
        print(f"{N:3d} {error:24.8f} {bound:14.8f}")

    # A finite vector with three possible Schmidt modes per particle.
    # Compare the static pair contraction with its defining Gram matrix.
    nodes, d = grid(12)
    coeff = weights(np.linspace(.5, 1., 9), d)
    rng = np.random.default_rng(20270101)
    q, _ = np.linalg.qr(rng.normal(size=(9, 9))+1j*rng.normal(size=(9, 9)))
    f = np.outer([1., 0., 0.], [1., 0., 0.]).ravel()
    modes = (q @ ((q.conj().T @ f)[:, None]*coeff)).T.reshape(13, 3, 3)
    K = np.einsum("lab,mcb->lmac", modes, modes.conj())
    x = energy(nodes)
    for tau in (0, .2, 1., 2., 4.):
        rho = np.einsum("lm,lmac->ac", np.exp(-1j*tau*(x[:, None]-x[None, :])), K)
        z = np.einsum("l,lab->ab", np.exp(-1j*tau*x), modes)
        np.testing.assert_allclose(rho, z @ z.conj().T, atol=2e-13, rtol=0)
        assert np.linalg.eigvalsh(rho).min() > -1e-12
        assert np.trace(rho).real <= 1+1e-12
        if tau == 0:
            np.testing.assert_allclose(rho, np.diag([1., 0., 0.]), atol=1e-13)
    print("Initial correlations: 5 phase-difference contractions passed.")


if __name__ == "__main__":
    print("Part X. Finite checks only. No quantum time propagation.")
    check_orbits()
    check_rotations()
    check_fraction_basis()
    check_phases()
    print("All assertions passed.")
