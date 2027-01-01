"""Independent diagnostics for entropy-audit.md §§6, 12, 15, 19.

Run with Python 3 and NumPy. This does not import entropy_checks.py, use its
variational equations or evolve a quantum state. Array order is (particle, q/p, axis).
"""
from collections import defaultdict
from itertools import combinations, product
from math import erfc, exp, factorial, pi, sqrt
import sys

import numpy as np


def check_risk():
    T = 0.001
    vmax, r0, rmin = 6, 0.05, 0.025
    disp = vmax*T + 2.5*T**2/rmin**2
    assert r0-2*disp > rmin
    tail = erfc(vmax/sqrt(2)) + sqrt(2/pi)*vmax*exp(-vmax**2/2)
    old = 6*tail + 15*r0**3/(6*sqrt(pi))
    assert old < 0.00018
    # Compare to the volume of a capsule about the free relative path.
    y = (10*T*T)**(1/3)
    a = y+5*T*T/y**2
    volume = 4*pi*a**3/3 + pi*a*a*T*(4/sqrt(pi))
    new = 15*volume/(4*pi)**1.5
    assert new < 0.0000501 < old
    for name, bound in (("original", old), ("capsule", new)):
        print(f"{name}: e <= {bound:.15g}, 27*bound={27*bound:.12g}, "
              f"3*(1-bound)={3*(1-bound):.12g}")


Q = [[-1,-.1,.2],[1,.4,-.1],[-.6,1.4,.7],[.45,-1.5,1.1],
     [1.5,1.3,-1.2],[-1.6,.25,-1.5]]
P = [[.3,.2,.1],[-.15,.1,.2],[.25,-.3,-.45],[-.5,.3,.05],
     [.5,-.5,.22],[.14,-.13,.3]]


def jacobian(n, t, eps, steps):
    """Complex-step derivatives of the RK4 map for all 6n initial coordinates."""
    def rhs(z):
        q = z[:, :, 0, :]
        dq = q[:, None, :, :] - q[:, :, None, :]
        # Bilinear dot without conjugation is the analytic continuation.
        # Adding one on the diagonal keeps the self term finite and zero.
        r2 = (dq*dq).sum(axis=-1) + eps**2 + np.eye(n)
        out = np.empty_like(z)
        out[:, :, 0, :] = z[:, :, 1, :]
        out[:, :, 1, :] = (dq*r2[...,None]**(-1.5)).sum(axis=2)
        return out

    step = 1e-22
    z = np.stack((Q[:n], P[:n]), axis=1) + 1j*step*np.eye(6*n).reshape(6*n,n,2,3)
    dt = t/steps
    for _ in range(steps):
        a = rhs(z)
        b = rhs(z+dt*a/2)
        c = rhs(z+dt*b/2)
        d = rhs(z+dt*c)
        z += dt*(a+2*b+2*c+d)/6
    return z.imag.reshape(6*n,6*n).T/step


def check_flow():
    for t in (0.01,0.001,0.0001):
        cross = jacobian(2,t,0.,32)[6:,:6]
        # B has eigenvalues (-2,1,1)/r**3.
        r = np.linalg.norm(np.subtract(Q[0],Q[1]))
        ratio = np.linalg.det(cross) * 12**3 * r**18/(4*t**12)
        print(f"t={t} scaled two-body determinant={ratio:.10g}")
        assert abs(ratio-1) < 2.2*t
    refs = {0.: [3.0855281e-6,8.7835054e-8,8.7797235e-8],
            0.15: [3.0781255e-6,8.7981832e-8,8.7944495e-8]}
    for eps, expected in refs.items():
        J1, J = (jacobian(6,0.125,eps,s) for s in (64,128))
        delta = np.max(abs(J1-J))
        print(f"eps={eps} max |J64-J128|={delta:.4g}")
        assert delta < 5e-12
        for m, ref in enumerate(expected,1):
            idx = [np.array([6*i+k for i in group for k in range(6)])
                   for group in combinations(range(6),m)]
            blocks = np.stack([J[np.ix_(i,j)] for i,j in product(idx,repeat=2)])
            least = np.linalg.svd(blocks,compute_uv=False)[:,-1].min()
            print(f"  {len(blocks):3d} blocks, minimum singular value={least:.10g}")
            assert abs(least/ref-1) < 1e-6


def check_phase_moment():
    # Tr[(GG*)^3] = ||GG*G||_HS^2. Sum squared Fourier coefficients
    # (Parseval) instead of averaging over the 64 phase assignments.
    x = np.arange(1,61).reshape(3,4,5)
    B = np.sin(.3*x)+1j*np.cos(.7*x)
    B /= np.sqrt((abs(B)**2).sum(axis=(1,2)))[:,None,None]
    A = B*np.sqrt([.15,.32,.53])[:,None,None]
    e = np.eye(3,dtype=int)
    coeff = defaultdict(lambda: np.zeros((4,5),dtype=complex))
    for i,j,k in product(range(3),repeat=3):
        coeff[tuple(e[i]-e[j]+e[k])] += A[i] @ A[j].conj().T @ A[k]
    moment = sum((abs(M)**2).sum() for M in coeff.values())
    bound = factorial(3)*max(np.linalg.norm(M,2) for M in B)**4
    print(f"phase moment via Parseval={moment:.10g}, bound={bound:.10g}")
    assert abs(moment-.54698549)<1e-8 and moment <= bound


if __name__ == "__main__":
    print("Python",sys.version.split()[0],"NumPy",np.__version__)
    check_risk()
    check_flow()
    check_phase_moment()
    print("Independent diagnostics passed.")
