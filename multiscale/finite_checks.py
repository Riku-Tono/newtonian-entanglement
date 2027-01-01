"""Finite toy models only. No Newtonian dynamics. Run with Python 3 and NumPy."""
from itertools import product

import numpy as np


def entropy(w):
    w = w[w > 0]
    return -np.dot(w, np.log2(w))


def flat(n, modular, rng, first):
    # Distinct (x,y) land in distinct (a,b); in Z the image has a parity constraint.
    x = np.arange(n)
    a, b = x[:, None] + x, x[:, None] - x
    if modular:
        a, b, d = a % n, b % n, n
    else:
        b, d = b + n - 1, 2*n - 1
    assert np.unique(a*d + b).size == n*n

    def state(u, v):
        g = np.zeros((d, d), complex)
        g[a, b] = np.outer(u, v)/n
        rho = g @ g.conj().T
        lam = np.linalg.eigvalsh(rho)
        assert lam.min() > -1e-12 and abs(lam.sum() - 1) < 1e-12
        return entropy(lam), np.vdot(rho, rho).real

    ones = np.ones(n)
    s0, _ = state(ones, ones)
    sc, pc = state(np.exp(2j*np.pi*((x*x) % n)/n), ones)
    if modular:
        assert abs(s0) < 1e-10 and abs(sc - np.log2(n)) < 1e-10
    else:
        # Geometric sum for rows of equal parity, distinct modulo odd n.
        assert n % 2 == 1 and pc <= 4/(3*n) + 1e-12

    # For independent phases on each particle (not each pair), nondegenerate
    # rectangles in Tr(rho^2) have zero mean. Count rows + columns - diagonal.
    pa, pb = np.bincount(a.ravel())/n**2, np.bincount(b.ravel())/n**2
    ep = pa@pa + pb@pb - 1/n**2
    m2 = 1/n if modular else (2*n*n+1)/(3*n**3)
    assert abs(ep - (2*m2 - 1/n**2)) < 1e-12
    if n == 3 and modular:
        phases = np.exp(2j*np.pi*np.array(list(product(range(3), repeat=n)))/3)
        exact = np.mean([state(u, v)[1] for u in phases for v in phases])
        assert abs(exact - ep) < 1e-12
        print(f"p=3: all 3^6 phase choices, mean purity={exact:.10f}, formula={ep:.10f}")
    if first:
        print("   n     S_flat    S_chirp  S_rand_mu  S_rand_sd  purity_mu  E[purity]   log2(n)")
    samples = [state(*np.exp(2j*np.pi*rng.random((2, n)))) for _ in range(32)]
    s, purity = np.array(samples).T
    print(f"{n:4d} {s0:10.6f} {sc:10.6f} {s.mean():10.6f} {s.std():9.6f} "
          f"{purity.mean():10.7f} {ep:10.7f} {np.log2(n):10.6f}")


def biased(k):
    # Independent ternary digit strings with digits 0,1; Y has an extra sign.
    p, r = 65537, 0.15
    assert 4*3**k < p
    digits = np.array(list(product([0, 1], repeat=k)))
    x = digits @ (3**np.arange(k))
    w = np.prod(np.where(digits, r, 1-r), axis=1)
    y = np.r_[3**k + x, -3**k - x]
    weights = np.outer(w, np.tile(w/2, 2)).ravel()
    a, b = ((x[:, None] + sign*y).ravel() % p for sign in [1, -1])
    pa, pb = (np.bincount(c, weights, minlength=p) for c in [a, b])
    ha, hb = entropy(pa), entropy(pb)
    f = -weights @ np.log2(np.maximum(pa[a], pb[b]))
    u, v, z = (1-r)**2, r*(1-r), r**2
    hs, hd = entropy(np.array([u, 2*v, z])), entropy(np.array([v, u+z, v]))
    assert np.allclose([ha, hb], 1+k*(hs+hd)/2, rtol=0, atol=1e-10)
    assert f < min(ha, hb)
    print(f"{k:4d} {ha:10.6f} {hb:10.6f} {f:10.6f} {min(ha,hb)-f:10.6f}")


if __name__ == "__main__":
    print("Finite toy models only; no Newtonian simulation. Entropies in bits.")
    print("Uniform product input on 0,...,n-1. Chirp exp(2 pi i x^2/n) on x only.")
    print("Random = independent phases per particle, 32 draws, seed 20270101.")
    rng = np.random.default_rng(20270101)
    for modular, sizes in [(True, [3, 17, 67, 127]), (False, [9, 17, 33, 65, 129])]:
        print("\n(a,b) = (x+y,x-y)", "mod odd prime n" if modular else "over integers")
        for n in sizes:
            flat(n, modular, rng, n == sizes[0])
    print("\nBiased independent inputs mod 65537, Bernoulli(0.15) digits.")
    print("F = E[min(-log2 pa[a], -log2 pb[b])], gap = min(H_A,H_B) - F")
    print("   k        H_A        H_B          F        gap")
    for k in [1, 4, 8]:
        biased(k)
