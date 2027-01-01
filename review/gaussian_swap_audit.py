"""Adversarial tests for the common row permutation in Part VI, Addendum 2.

Run with Python -B and the main project's NumPy and SciPy.  No imports
from the manuscript calculations.  Finite tests do not prove genericity.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def permutation(order):
    return np.kron(np.eye(3, dtype=int)[list(order)], np.eye(6, dtype=int))


P = permutation((1, 0, 2))
Q = permutation((2, 1, 0))
J = np.kron(np.eye(3), np.kron([[0, 1], [-1, 0]], np.eye(3)))


def check_exact():
    # Fourth-order radial shift, expressed as B/nu.  The angle modes
    # (1,2) and (1,-2) combine before using rational arithmetic.
    k = Fr(12, 5)
    b = 3 - Fr(9, 2) - 9*k/(2*(4*k-1))
    shift = k*b/6
    diff = shift+k/2
    assert shift == -Fr(237, 215) and diff == Fr(21, 215)
    print(f"Normal form: B/nu={b}, radial shift={shift}, difference={diff}")
    # Each row on parent labels below acts on every phase coordinate.
    transform = np.array([[1, 0, 0], [1, -1, 1], [0, 0, 1]])
    delta = np.kron(np.ones((3, 1), dtype=int), np.eye(6, dtype=int))
    assert np.array_equal(transform @ transform, np.eye(3))
    assert np.array_equal(np.kron(transform, np.eye(6, dtype=int)),
                          -Q + delta @ np.kron([[1, 0, 1]], np.eye(6, dtype=int)))
    centralizer = []
    for order in permutations(range(3)):
        s = permutation(order)
        if np.array_equal(s @ Q, Q @ s):
            centralizer.append("".join(str(i+1) for i in order))
    assert centralizer == ["123", "321"]
    assert np.any(P @ Q != Q @ P)
    print("Mirror pair: involution, centralizer by row order", *centralizer)
    # Covariance of (a,b+,b-,c) in each coordinate.
    gram2 = np.array([[2, 1, 1, 0], [1, 2, 0, 1],
                      [1, 0, 2, 1], [0, 1, 1, 2]])
    assert np.array_equal(gram2 @ [1, -1, -1, 1], np.zeros(4))
    def det3(x):
        return sum(int(x[0,i]*(x[1,j]*x[2,k]-x[1,k]*x[2,j]))
                   for i,j,k in ((0,1,2),(1,2,0),(2,0,1)))
    assert all(det3(gram2[np.ix_(ids, ids)]) == 4
               for ids in combinations(range(4), 3))
    print("Gaussian covariance: rank 3/4 per component, all principal triples nonsingular")


def rhs(_, state):
    # Particle order (q1,p1,q2,p2,q3,p3).  Assemble the derivative from
    # three pair incidences, not from a reduced two-vector system.
    z = state[:18].reshape(3, 6)
    dz = np.zeros_like(z)
    dz[:, :3] = z[:, 3:]
    a = np.zeros((18, 18))
    for i in range(3):
        a[6*i:6*i+3, 6*i+3:6*i+6] = np.eye(3)
    for i, j in ((0,1), (1,2), (2,0)):
        d = z[i,:3]-z[j,:3]
        r = np.linalg.norm(d)
        force = -d/r**3
        dz[i,3:] += force
        dz[j,3:] -= force
        hess = (3*np.outer(d,d)/r**2-np.eye(3))/r**3
        for u, v in ((i,j), (j,i)):
            rows = slice(6*u+3,6*u+6)
            a[rows,6*u:6*u+3] += hess
            a[rows,6*v:6*v+3] -= hess
    return np.concatenate((dz.ravel(), (a @ state[18:].reshape(18,18)).ravel()))


def flow(z, t):
    out = solve_ivp(rhs, (0.,t), np.r_[z.ravel(),np.eye(18).ravel()],
                    rtol=2e-13, atol=4e-15, method="DOP853")
    if not out.success:
        raise RuntimeError(out.message)
    f = out.y[18:,-1].reshape(18,18)
    assert np.max(abs(f.T @ J @ f-J)) < 5e-11
    return f


def check_mirror():
    x = np.array([[.2,-.3,.5, .1,.04,-.03],
                  [2.,1.3,-.15, -.3,.2,.1],
                  [-1.,.8,.1, .08,.15,.2]])
    y = x.copy()
    y[1] = x[0]+x[2]-x[1]
    t = .32
    f, g = flow(x,t), flow(y,t)
    good = np.max(abs(g-Q @ f @ Q.T))
    bad = np.max(abs(P @ g-Q @ P @ f @ Q.T))
    y[1,0] += 1e-4
    perturbed = np.max(abs(flow(y,t)-Q @ f @ Q.T))
    assert good < 1e-11 and bad > .9 and perturbed > 1e-8
    print(f"Mirror relation max residual: original {good:.2e}, row swap {bad:.6f}, "
          f"changed parent {perturbed:.2e}")


def check_subarrays():
    z = np.zeros((3, 6))
    z[0,0], z[1,1] = 1., 1.
    def pair(x, y, t):
        w = z.copy()
        w[2,:2] = [x,y]
        return flow(w,t)[[3,9],12]
    errors = []
    for s in (.08,.04,.02,.01):
        d = 2e-5
        jac = np.column_stack([pair(x,y,s)-pair(-x,-y,s)
                               for x,y in [(d,0.),(0.,d)]])/(2*d*s)
        errors.append(np.max(abs(jac-np.diag([-6.,3.]))))
        print(f"s={s:.2f}  scaled Jacobian determinant={np.linalg.det(jac):.6f}")
    assert errors[-1]<.01 and all(v<.35*u for u,v in zip(errors,errors[1:]))
    # One real-valued relation among three evaluations with two shared
    # parents. No inference about field automorphisms from roundoff.
    s = .04
    first, second = pair(-.011, .012, s), pair(.011, -.012, s)
    def defect(x):
        return 2*pair(x,.026,s)[0]-first[0]-second[0]
    x3 = brentq(defect,-.02,.02,xtol=1e-15)
    third = pair(x3,.026,s)
    du, dv = 2*third-first-second
    assert abs(du) < 1e-12 and abs(dv) > 1e-3
    print(f"Three triples: |2u3-u1-u2|={abs(du):.2e}, |2v3-v1-v2|={abs(dv):.6f}")


if __name__ == "__main__":
    check_exact()
    check_mirror()
    check_subarrays()
    print("PASS. Finite diagnostics only.")
