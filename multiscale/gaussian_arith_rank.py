"""Rank certificate for differentiated dilation and rotation identities.

Run directly with Python and NumPy. The 3+3+3 initial parents, and the
integer enclosure of the integrated pair matrix M, are shared with
gaussian_slow_rigidity.py. Floating point only proposes a left inverse.
"""
import math
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

if __package__:
    from .gaussian_slow_rigidity import Q, V, VFAC, block, SCALE, SQ
else:
    from gaussian_slow_rigidity import Q, V, VFAC, block, SCALE, SQ


I3 = np.eye(3, dtype=object)
L2 = np.kron([[2, 3], [0, -1]], I3)
LINV = np.kron([[1, 3], [0, -2]], I3)
OMEGA = [np.kron(np.eye(2, dtype=object), np.cross(np.eye(3, dtype=int), e))
         for e in np.eye(3, dtype=int)]
LEFT = 2**32


def hessian(d):
    """Integer approximation to SCALE*H(d), entrywise error < 2."""
    d = d.astype(object)
    r2 = d@d
    assert type(r2) is int and r2 >= 1
    inv = math.isqrt(SQ**2//r2)
    assert r2*inv**2 <= SQ**2 < r2*(inv+1)**2
    # Each numerator entry has modulus <= 4*r2. Replacing 1/sqrt(r2)
    # by inv/SQ costs <= 4/SQ; the final floor costs < 1/SCALE.
    assert 4*SCALE < SQ
    return (SCALE*inv*(r2*I3 - 3*np.outer(d,d)))//(r2**2*SQ)


def unknowns():
    # Remove simultaneous spatial rotation and scalar from A by fixing
    # upper off-diagonal entries in the q-q block and the last diagonal.
    # Translations and boosts set x of the first parent to zero.
    A = np.zeros((80, 6, 6), dtype=object)
    index = 0
    for i,j in np.ndindex(6,6):
        if i < j < 3 or i == j == 5:
            continue
        A[index,i,j] = 1
        index += 1
    assert index == 32
    x = np.zeros((9, 6, 80), dtype=object)
    x[1:,:,32:] = np.eye(48, dtype=object).reshape(8,6,48)
    return A, x


def pair(i, c, A, x):
    """Contribution of (i,c) to 12*SCALE times the limiting constraints."""
    d, w = Q[i]-Q[c], V[i]-V[c]
    d6 = np.r_[6*d, w].astype(object)
    assert VFAC == 6 and max(abs(d6)) <= 72
    dx = x[i]-x[c]
    M = block(d, w)
    H = hessian(d)
    comm = A@M - M@A

    def E(B):
        # Six times M B dx + [A,M] B (z_i-z_c), scaled by SCALE.
        return 6*M@B@dx + (comm@B@d6).T

    accel = np.vstack((np.zeros((3, 80), dtype=object), H@dx[:3]))
    variation = LINV@(E(L2)+18*accel)
    return np.vstack([2*E(O)-O@variation for O in OMEGA])


def verify():
    assert SCALE == 2**60 and SQ == 2**112
    assert np.array_equal(L2@LINV, 2*np.eye(6, dtype=object))
    A, x = unknowns()
    blocks = {(i,c):pair(i,c,A,x) for i in range(6) for c in range(6,9)}
    T = np.vstack([blocks[a,c]+blocks[b,c] for a in range(3)
                   for b in range(3,6) for c in range(6,9)])
    assert T.shape == (486,80) and all(type(t) is int for t in T.flat)

    # Infinity norms of errors of integer M,H are bounded by 12 and 6
    # respectively. On each individual basis column ||A||,||dx|| <= 1,
    # ||6*(z_i-z_c)|| <= 72. Thus E(B) has entry error <= 1800*||B||.
    # ||O||=1, ||L2||=5, ||LINV||=4. Each triple uses two pairs.
    e = 6*12 + 2*12*72
    entry_error = 2*(2*e + 4*(5*e + 18*6))
    assert entry_error == 80064
    scale = 12*SCALE

    u, s, vt = np.linalg.svd(T.astype(float)/scale, full_matrices=False)
    candidate = (vt.T/s)@u.T
    B = np.array([[round(LEFT*float(t)) for t in row] for row in candidate],
                 dtype=object)
    residual = np.eye(80, dtype=object)*(LEFT*scale) - B@T
    assert all(type(t) is int for t in residual.flat)
    res = max(abs(residual).sum(axis=1))
    norm = max(abs(B).sum(axis=1))
    num, den = res + norm*(80*entry_error), LEFT*scale
    print("Time 1, parent rows (q, 6p), three rows per particle.")
    print(np.column_stack((Q,V)))
    print("Gauge x_1=0, A_12=A_13=A_23=A_66=0 (one-based).")
    print("Limiting matrix shape", T.shape)
    print(f"Diagnostic singular values min {s[-1]:.10e}, max {s[0]:.10e}")
    print("M and H entry errors < 2/2^60, scaled matrix entry error <=", entry_error)
    print("Integer matrix denominator 12*2^60; left inverse denominator 2^32.")
    print("Integer residual infinity norm", res)
    print("Integer left multiplier infinity norm", norm)
    print(f"Certified residual <= {num}/{den} ({num/den:.5e})")
    assert num < den
    print("PASS. Exact rank 80 after removing the ten gauge directions.")


if __name__ == "__main__":
    verify()
