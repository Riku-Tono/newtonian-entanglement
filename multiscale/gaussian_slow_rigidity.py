"""Rigorous rank certificate for three arrays of three parents at time one.

Floating point only proposes a left inverse. All error bounds, the check of
the residual and the final comparison use exact integer arithmetic.
"""
import os
import math

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

# First, second and third particles occupy three consecutive rows each.
# Initial position is Q and velocity is V/VFAC.
Q = np.array([[0,0,0],[6,0,2],[2,8,2],[5,4,1],[7,7,4],[3,4,7],
              [0,0,5],[2,-2,-5],[-4,7,6]], dtype=int)
V = np.array([[1,2,-2],[-1,-2,1],[2,2,-2],[-2,-1,2],[-2,2,-2],
              [2,-2,-1],[1,1,1],[-1,2,2],[2,-1,-1]], dtype=int)
VFAC = 6
N = 96
SQ = 2**112
LEFT = 2**32
SCALE = 2**60


def moments(D, a, b):
    """Five exact integrals of s^j times the binomial series through order N.

    Expand (1+(a*s+b*s^2)/D)^(-5/2), 0 <= s <= 1.
    The sum of absolute coefficients at binomial order k is bounded by
    binom(k+2,2)*2^(-k), using (|a|+b)/D <= 1/2. Thus the truncated
    polynomial has absolute value <= 8, and the tail is bounded by
    4*(N+3)^2/2^N (the ratio beyond N is < 3/4).
    """
    assert 2*(abs(a)+b) <= D and b >= 0 and N >= 8
    den = (2*D)**N * math.factorial(N)
    coeff = den
    poly = [0]*(2*N+1)
    for k in range(N+1):
        for l in range(k+1):
            poly[k+l] += coeff*math.comb(k,l)*a**(k-l)*b**l
        if k < N:
            coeff, rem = divmod(-coeff*(2*k+5), 2*D*(k+1))
            assert rem == 0
    mult = math.lcm(*range(1, 2*N+6))
    vals = [sum(c*(mult//(i+j+1)) for i,c in enumerate(poly))
            for j in range(5)]
    return vals, den*mult


def block(d, w):
    """Return integer approximation to SCALE*M with entrywise error < 2."""
    # z = d + s*w. The force Hessian at z/VFAC is
    # VFAC^3*(|z|^2 I - 3 z z^T)/(D^2 sqrt(D)) times the series in moments().
    d = d.astype(object)*VFAC
    w = w.astype(object)
    D, a, b = d@d, 2*(d@w), w@w
    assert type(D) is int and D >= VFAC**2
    vals, den = moments(D, a, b)
    inv = math.isqrt((SQ*SQ)//D)
    assert D*inv**2 <= SQ**2 < D*(inv+1)**2

    # Every numerator entry is <= 4*|z|^2 <= 6*D in absolute value.
    # Series error <= 6 times the tail as D >= VFAC^2. The absolute error
    # from truncating 1/sqrt(D) to inv/SQ is <= 6*VFAC^3*8/SQ.
    # |K_ij(s)| <= 1. Together these errors are < 1/SCALE. Flooring the
    # final rational entries adds < 1/SCALE.
    assert SCALE*(6*4*(N+3)**2*SQ + 6*VFAC**3*8*(2**N)) < SQ*(2**N)
    I = np.eye(3, dtype=object)
    A = D*I - 3*np.outer(d,d)
    B = a*I - 3*(np.outer(d,w) + np.outer(w,d))
    C = b*I - 3*np.outer(w,w)
    H = [A*vals[j]+B*vals[j+1]+C*vals[j+2] for j in range(3)]
    mat = np.block([[-H[1],-H[2]],[H[0],H[1]]])
    return (SCALE*VFAC**3*inv*mat)//(D**2*SQ*den)


def matrix(blocks):
    """Row-major vectorization of {Xa-Xc,Mac}+{Xb-Xc,Mbc}, gauge X0=0."""
    n = 3
    I = np.eye(6, dtype=next(iter(blocks.values())).dtype)
    B = {key: np.kron(I,M.T)+np.kron(M,I) for key,M in blocks.items()}
    out = np.zeros((n**3,36,3*n,36),dtype=I.dtype)
    for a,b,c in np.ndindex((n,n,n)):
        row=out[a*n*n+b*n+c]
        b+=n
        c+=2*n
        row[:,a,:]=B[a,c]
        row[:,b,:]=B[b,c]
        row[:,c,:]=-B[a,c]-B[b,c]
    return out[:,:,1:,:].reshape(n**3*36,(3*n-1)*36)


def verify():
    blocks = {(i,j):block(Q[i]-Q[j], V[i]-V[j])
              for i in range(6) for j in range(6,9)}
    A = matrix(blocks)
    assert A.shape == (972,288) and all(type(x) is int for x in A.flat)
    print("Position and velocity numerators. Denominators 1 and 6 respectively.")
    print(np.column_stack((Q,V)))
    print("Gauge X0=0. Anticommutator matrix shape", A.shape)

    approx = A.astype(float)/SCALE
    u, s, vt = np.linalg.svd(approx, full_matrices=False)
    print(f"Diagnostic singular values min {s[-1]:.10e}, max {s[0]:.10e}")
    candidate = (vt.T/s) @ u.T
    B = np.array([[round(float(x)*LEFT) for x in row] for row in candidate],
                 dtype=object)

    # Exact residual of the integer product. Sparse columns save time.
    m = A.shape[1]
    E = np.eye(m, dtype=object)*(LEFT*SCALE)
    for i in range(m):
        ids = np.flatnonzero(A[:,i])
        E[:,i] -= B[:,ids] @ A[ids,i]
    assert all(type(x) is int for x in E.flat)
    res = max(abs(E).sum(axis=1))
    norm = max(abs(B).sum(axis=1))
    # Any coefficient involves at most four entries of M, each with
    # scaled error < 2. Thus ||A_true - A/SCALE||_inf <= 8*m/SCALE.
    num, den = res + norm*(8*m), LEFT*SCALE
    print(f"Binomial order {N}, inverse square root denominator 2^112.")
    print("Entry error of M < 2/2^60. Left inverse denominator 2^32.")
    print("Integer residual infinity norm", res)
    print("Integer left multiplier infinity norm", norm)
    print(f"Certified residual <= {num}/{den} ({num/den:.5e})")
    assert num < den
    print("PASS. Exact rank 288. The only solutions have all nine X equal.")

if __name__ == "__main__":
    verify()
