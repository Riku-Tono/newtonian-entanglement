"""Finite checks for the entropy obstruction in the Gaussian three-body problem.

Run with Python and NumPy. These tests concern derivatives, entropy profiles
and a scalar projection model. They do not simulate the quantum evolution.
"""
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


I3 = np.eye(3)
I6 = np.eye(6)
J = np.kron(np.eye(3), np.kron([[0., 1.], [-1., 0.]], I3))


def rhs(y):
    """One state column and 18 variational columns in particle order (q_i,p_i)."""
    z = y.reshape(3, 6, 19)
    dz = np.zeros_like(z)
    dz[:, :3] = z[:, 3:]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        diff = z[j, :3] - z[i, :3]
        d = diff[:, 0]
        r2 = d @ d
        tidal = (I3 - 3*np.outer(d, d)/r2)/r2**1.5
        force = diff.copy()
        force[:, 0] = d/r2**1.5
        force[:, 1:] = tidal @ diff[:, 1:]
        dz[i, 3:] += force
        dz[j, 3:] -= force
    return dz.reshape(y.shape)


def flow_derivative(radius, s, steps):
    """Classical Newton equations with G=m_i=1, from rest to t=1 by RK4."""
    y = np.zeros((18, 19))
    y[::6, 0] = radius*np.array([0., 1., s])
    y[:, 1:] = np.eye(18)
    h = 1/steps
    for _ in range(steps):
        k1 = rhs(y)
        k2 = rhs(y + (h/2)*k1)
        k3 = rhs(y + (h/2)*k2)
        k4 = rhs(y + h*k3)
        y += (h/6)*(k1 + 2*k2 + 2*k3 + k4)
    return y[:, 1:]


def ratio(f):
    return np.linalg.solve(f[12:, :6], f[12:, 6:12])


def slope(radius, steps, delta):
    def odd(x):
        return (ratio(flow_derivative(radius, 3+x, steps))
                - ratio(flow_derivative(radius, 3-x, steps)))
    return (8*odd(delta) - odd(2*delta))/(12*delta)


def check_transversality():
    print("Newton flow from q=R*(0,1,s)*e1, p=0, s=3, t=1. RK4, 80 steps.")
    print("A = solve(F31,F32). Targets A = (27/8) I, dA/ds = (-27/16) I.")
    print("Minima over all three input particles. Norms are spectral.")
    print("   R  R^3 min sv(F3i)  R^3 min sv(comp)  sympl.err"
          "      A err    dA/ds err   FD/RK diff")
    prev = None
    for radius in (4, 8, 16, 32, 64, 128):
        f = flow_derivative(radius, 3., 80)
        sympl = np.linalg.norm(f.T @ J @ f - J, 2)
        assert sympl < 1e-10
        minima = []
        for i in range(3):
            cols = np.arange(18)//6 == i
            block, comp = f[12:, cols], f[:12, ~cols]
            # Complementary minors agree by symplecticity and Jacobi's formula.
            assert np.isclose(np.linalg.det(block), np.linalg.det(comp),
                              rtol=1e-8, atol=0)
            minima.append([np.linalg.svd(b, compute_uv=False)[-1]
                           for b in (block, comp)])
        u, v = radius**3*np.min(minima, axis=0)
        assert min(u, v) > 1e-4
        err = np.linalg.norm(ratio(f) - (27/8)*I6, 2)
        a = slope(radius, 80, 1e-3)
        b = slope(radius, 40, 2e-3)
        diff = np.linalg.norm(a - b, 2)
        dev = np.linalg.norm(a + (27/16)*I6, 2)
        assert diff < 1e-7 and dev < 27/32
        if prev is not None:
            assert err < .2*prev[0] and dev < .2*prev[1]
        prev = err, dev
        print(f"{radius:4d}  {u:15.8f}  {v:16.8f}  {sympl:9.2e}"
              f"  {err:9.2e}  {dev:11.4e}  {diff:11.2e}")
    print("Derivative check uses a centered fourth-order stencil in s.")
    print("Last column compares (80 steps, ds=.001) to (40 steps, ds=.002).")


def suffix(increments, n):
    """Find the first low nonoverlapping n-block and shortest preceding suffix."""
    assert np.all((0 <= increments) & (increments <= 6))
    totals = increments.reshape(-1, n).sum(axis=1)
    first = int(np.flatnonzero(totals <= n/4)[0])
    assert first >= 2 and np.all(totals[first-2:first] > n/4)
    end = first*n
    sums = np.cumsum(increments[end-2*n:end][::-1])
    length = int(np.flatnonzero(sums >= n/2)[0]) + 1
    a = sums[length-1]
    assert length == 1 or sums[length-2] < n/2
    assert n/12 <= length <= 2*n
    assert n/2 <= a <= n/2 + 6
    assert a + totals[first] <= 3*n/4 + 6
    return length, a - n/2


def check_blocks():
    rng = np.random.default_rng(20270101)
    print("First low n-block and shortest preceding suffix.")
    for n in (96, 192, 384):
        dense = np.full(2*n, 6.)
        # With barely more than n/4 per preceding block, all 2n steps are needed.
        marginal = np.full(2*n, .25 + 1/(16*n))
        low = np.full(n, .25)
        cases = [suffix(np.r_[x, low], n) for x in (dense, marginal)]
        for _ in range(500):
            middle = rng.uniform(0., 1., (5, n))
            middle *= rng.choice([.2, .6, 2., 6.], size=(5, 1))
            cases.append(suffix(np.r_[dense, middle.ravel(), low], n))
        lengths, extras = np.array(cases).T
        assert lengths.min() == n//12 and lengths.max() == 2*n
        print(f"n={n:3d}  profiles={len(cases)}  suffix length"
              f" {int(lengths.min())}..{int(lengths.max())}"
              f"  max(A-n/2)={extras.max():.6f}")


def check_projection():
    """Integrate the scalar close-pair event over slopes without sampling."""
    print("Scalar model X,Y independent uniform on {0,...,M-1}/M.")
    print("Close-pair probability for X+aY within 1/M^2, same a in both draws.")
    print("   M     a=1 exact   mean over a in [1,2]   M^2 times mean")
    for m in (8, 16, 32, 64, 128, 256):
        # Displacement numerators u,v have weights (m-|u|)(m-|v|)/m^4.
        # For v=0 only u=0 contributes. Use symmetry for v<0.
        u = np.arange(1-m, m)[None, :]
        v = np.arange(1, m)[:, None]
        lo = np.maximum(1., (-u - 1/m)/v)
        hi = np.minimum(2., (-u + 1/m)/v)
        weights = (m - np.abs(u))*(m - v)
        mean = (m*m + 2*np.sum(weights*np.maximum(0., hi-lo)))/m**4
        fixed = (2*m*m + 1)/(3*m**3)
        assert 1 < m*m*mean < 5 and mean < fixed
        print(f"{m:4d}  {fixed:12.8f}  {mean:21.10f}  {m*m*mean:15.8f}")


if __name__ == "__main__":
    check_transversality()
    check_blocks()
    check_projection()
    print("PASS. Finite diagnostics only.")
