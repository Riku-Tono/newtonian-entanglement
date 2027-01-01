"""Boundary, singular-tail and entropy diagnostics for Part VI, Addendum 2.

Requires NumPy and SciPy. No manuscript code is imported. The finite models
do not simulate the full nine-dimensional Schrodinger evolution.
"""
from collections import Counter
from decimal import Decimal as Dec, localcontext
from itertools import product
from math import ceil, log2
import os

if not __debug__:
    raise SystemExit("Run without -O.")
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.integrate import quad


def entropy(p):
    positive = p[p > 0]
    return -float(positive @ np.log2(positive))


def shift_box():
    print("Shift box  k=0   M    rank       S       upper log2(rank)")
    for m in (3, 7, 15, 31, 63, 127, 255):
        a = np.arange(m)
        b = np.arange(2*m-1)
        Y = ((0 <= b-a[:,None]) & (b-a[:,None] < m)).astype(float)/m
        gram = Y @ Y.T
        assert np.allclose(gram, (m-abs(a-a[:,None]))/m**2, atol=2e-15, rtol=0)
        p = np.linalg.eigvalsh(gram)[::-1]
        assert p[-1] > 0 and abs(p.sum()-1) < 3e-14
        if m == 3:
            assert np.allclose(p, [(7+np.sqrt(33))/18, 2/9, (7-np.sqrt(33))/18])
        for rank in range(1, m):
            assert p[rank:].sum() <= 1/rank+2e-14
        print(f"               {m:4d}  {len(p):5d}  {entropy(p):9.6f}  {log2(m):12.6f}")


def shared_coordinate():
    # A=(x+y,z), B=(x-y,z). U has columns (1,1,0), (1,-1,0), (0,0,1).
    # Test every coset, including the one that would be missed if det=1
    # were silently assumed. z factors as a maximally correlated pair.
    print("Two cosets k=1   M   S-log2(M)     S")
    for m in (3,5,9,15,25):
        lim = m//2
        Y = np.zeros((2*m-1,2*m-1))
        for x,y in product(range(-lim,lim+1), repeat=2):
            Y[x+y+m-1,x-y+m-1] = 1/m
        p = np.repeat(np.linalg.svd(Y,compute_uv=False)**2/m, m)
        assert abs(p.sum()-1) < 2e-14 and p[0] <= 1/m+1e-14
        for j in range(ceil(log2(m))+1):
            step = ceil(m/(1 << j))
            count = Counter()
            for x,y,z in product(range(-lim,lim+1), repeat=3):
                parity=(x+y)%2
                u,v = (x+y-parity)//2, (x-y-parity)//2
                count[parity, u//step, v//step, z//step] += 1
            cubes=sum(n == step**3 for n in count.values())
            discarded = 1 - cubes*step**3/m**3
            R = m**3//step**2
            assert cubes*step <= R
            assert discarded <= 12*(step-1)/m+1e-14
            assert p[R:].sum() <= discarded+1e-13
        assert entropy(p) >= log2(m)-1e-13
        print(f"               {m:4d}  {entropy(p)-log2(m):10.6f}   {entropy(p):9.6f}")


def singular_and_cubic():
    # Scaled integral pi^(-3/2) int exp(-|r-b|^2)/|r|^2 dr.
    # After angular integration, the integrand below remains regular at 0.
    print("Relative singularity   scaled |b|   Gaussian average")
    for b in (0., .5, 1., 2., 5., 10.):
        def radial(r):
            factor=4 if r*b == 0 else -np.expm1(-4*r*b)/(r*b)
            return np.exp(-(r-b)**2)*factor/np.sqrt(np.pi)
        val,err=quad(radial,0,np.inf,epsabs=1e-12,epsrel=1e-12)
        assert 0 < val <= 2+1e-11 and err<1e-10
        if b==0:
            assert abs(val-2)<1e-12
        print(f"                       {b:8.2f}    {val:.8f}")
    # A separated collinear three-particle slice, common dilation 1+w,
    # V(w)=-5/[2(1+w)]. Compute cancellation at high precision.
    with localcontext() as ctx:
        ctx.prec=120
        for L in (24,48,96,192):
            h=Dec(2)**(-L)
            w=Dec(2)**(-(L//3))/L
            R=abs(-Dec('2.5')/(1+w)+Dec('2.5')*(1-w+w*w))
            scaled=R*L**3/h
            assert abs(scaled*(1+w)-Dec('2.5'))<Dec('1e-40')
            print(f"Cubic  L={L:3}   |R| n^3/h={scaled:.12f}  (n=L)")


def entropy_transfer():
    # Check the asymmetric comparison for arbitrary, noncommuting reductions.
    rng=np.random.default_rng(3864)
    for _ in range(250):
        def vec():
            x=rng.normal(size=(15,23))+1j*rng.normal(size=(15,23))
            return x/np.linalg.norm(x)
        x=vec()
        y=x+10**rng.uniform(-5,-.1)*vec()
        y/=np.linalg.norm(y)
        p,q=[np.linalg.svd(z,compute_uv=False)**2 for z in (x,y)]
        c=np.minimum(p,q)
        d=.5*abs(p-q).sum()
        assert d<=np.linalg.norm(x-y)+1e-13
        mix=entropy(np.array([d,1-d]))
        gap=entropy(p)-entropy(q)
        assert -mix-d*entropy((q-c)/d)-1e-12<=gap<=mix+d*entropy((p-c)/d)+1e-12
        assert entropy((q-c)/d)<=2*log2(np.sqrt(q).sum())-log2(d)+1e-10
    print("250 spectral overlap tests passed")
    for L in (8,16,32,64):
        q=L**(-6)
        distance=np.sqrt(2*q/(1+np.sqrt(1-q)))
        S=entropy(np.array([1-q,q]))+q*L**7
        assert S>=L and distance<1.01/L**3
        print(f"No energy bound   L={L:2d}   distance={distance:.3e}   S={S:.8f}")


if __name__ == "__main__":
    shift_box()
    shared_coordinate()
    singular_and_cubic()
    entropy_transfer()
    print("PASS. Finite diagnostics only.")
