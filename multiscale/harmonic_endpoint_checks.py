"""Finite tests for the harmonic time bound. No continuum entropy limit test."""
import os
from fractions import Fraction
from itertools import product

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.special import roots_hermitenorm

from harmonic_midpoint_checks import factors, flow_ratio


J = np.array([[0., -1.], [1., 0.]])
BASIS = np.array([[[1., 0.], [0., 0.]], [[0., 0.], [0., 1.]],
                  [[0., 1.], [1., 0.]]])
BASIS[2] /= np.sqrt(2.)


def sigma(z, y):
    """Each column of z, y is a phase-space point (q,p) on one spatial axis."""
    return np.sum(z[..., 1, :]*y[..., 0, :]-z[..., 0, :]*y[..., 1, :], axis=-1)


def sym(a):
    return (a+a.swapaxes(-1, -2))/2


def check_flow():
    print("Harmonic flow. K=B(-t) A(-t)^(-1), S=J^T K.")
    print(" omega  omega*t/pi     |tr K|   ||S-S^T||  ||K'||_F   ||a|| ||b||")
    for omega, theta in ((0.8, -1.5), (1, -0.5), (1, 0), (1, 0.5),
                         (1.7, 1.5), (0.8, 2), (1.7, 2.5)):
        t = theta*np.pi/omega
        k, dk = flow_ratio(t, omega)
        _, a, b = factors(t, omega)
        s = J.T @ k
        trace, asym = abs(np.trace(k)), np.linalg.norm(s-s.T)
        speed = np.linalg.norm(dk)
        predicted = np.linalg.norm(a)*np.linalg.norm(b)
        assert max(trace, asym, abs(np.trace(dk))) < 1e-11
        assert abs(speed-predicted) < 1e-10 and speed > 1e-6
        print(f"{omega:6.2f} {theta:11.2f} {trace:10.2e} {asym:11.2e}"
              f" {speed:10.6f} {predicted:12.6f}")


def check_gaussian():
    # Frobenius orthonormal coordinates. In particular S12 has variance 1/2.
    assert np.allclose(np.einsum("ijk,ljk->il", BASIS, BASIS), np.eye(3))
    nodes, weights = roots_hermitenorm(32)
    weights /= np.sqrt(2*np.pi)
    coords = np.stack(np.meshgrid(nodes, nodes, nodes, indexing="ij"), -1)
    w = np.einsum("i,j,k->ijk", weights, weights, weights).ravel()
    s = np.einsum("ni,ijk->njk", coords.reshape(-1, 3), BASIS)
    m = J @ s
    assert abs(w.sum()-1) < 1e-13 and abs(w @ s[:, 0, 1]**2-.5) < 1e-13
    assert np.max(abs(np.trace(m, axis1=1, axis2=2))) < 1e-13
    x = np.array([[.7, -.2, .5], [.3, .8, -.6]])
    y = np.array([[-.4, .1, .8], [.6, -.2, .5]])
    ortho = np.eye(2, 3)
    print("\nGaussian average on symmetric 2x2 matrices. 32^3 Hermite nodes.")
    print("    h   ||sym(x y^T)||   phase error     quadrature         formula")
    for h, u, v in ((.4, x, y), (.2, x, y), (.3, ortho, J @ ortho),
                    (.15, ortho, (J+.2*BASIS[2]) @ ortho)):
        a = sym(u @ v.T)
        phase = sigma(m @ u, v)
        error = np.max(abs(phase-np.einsum("nij,ij->n", s, a)))
        integral = w @ np.exp(1j*phase/h)
        expected = np.exp(-np.sum(a*a)/(2*h*h))
        assert error < 1e-12 and abs(integral-expected) < 1e-11
        print(f"{h:5.2f} {np.linalg.norm(a):16.9f} {error:13.2e}"
              f" {integral.real:15.10f} {expected:15.10f}")

    # An explicit positive characteristic function. Take y=Y-Y' with iid Y,Y'.
    # Compare the modulus square to the Gaussian average over ordered pairs.
    atoms = np.array([x, y, np.zeros_like(x)])
    prob = np.array([.2, .5, .3])
    h = .4
    char = sum(p*np.exp(1j*sigma(m @ x, z)/h) for p, z in zip(prob, atoms))
    lhs = w @ abs(char)**2
    rhs = sum(p*q*np.exp(-np.linalg.norm(sym(x @ (v-z).T))**2/(2*h*h))
              for p, v in zip(prob, atoms) for q, z in zip(prob, atoms))
    assert abs(lhs-rhs) < 1e-11
    print(f"Discrete difference law: squared modulus {lhs:.10f}, pair sum {rhs:.10f}.")


def check_small_singular_value():
    # Generate admissible pairs in singular-vector coordinates. A large
    # off-diagonal entry is cancelled by the other one before symmetrization.
    rng = np.random.default_rng(20270101)
    print("\nSmall singular value test, seed=20270101. Frobenius norms.")
    print("  R/r    h     pairs  max ||xy^T||/((R/r)h)   bound")
    for radius, r, h in ((1., 1., .125), (1., .5, 2.**-10),
                         (2., .25, 2.**-16), (4., .125, 2.**-20)):
        n = 1024
        left = np.linalg.qr(rng.normal(size=(n, 2, 2)))[0]
        right = np.linalg.qr(rng.normal(size=(n, 3, 3)))[0]
        large = rng.uniform(.5, 1., n)
        small = rng.uniform(0, h/r, n)
        small[0] = 0.
        small[1] = h/r
        y = np.zeros((n, 2, 3))
        y[:, 0, 0], y[:, 1, 1] = large, small
        x = rng.uniform(-.3, .3, (n, 2, 3))*radius
        x[:, 0, 0] = rng.uniform(-.3, .3, n)*h/large
        x[:, 0, 1] = rng.uniform(-.8, .8, n)*radius
        x[:, 1, 0] = (rng.uniform(-.3, .3, n)*h-small*x[:, 0, 1])/large
        x[:, 1, 1] = rng.uniform(-.3, .3, n)*r
        x, y = left @ x @ right, left @ y @ right
        z = x @ y.swapaxes(1, 2)
        assert np.max(np.linalg.norm(x, axis=(1, 2))) <= radius
        assert np.max(np.linalg.svd(y, compute_uv=False)[:, 1]) <= h/r+1e-14
        assert np.max(np.linalg.norm(sym(z), axis=(1, 2))) <= h
        ratio = np.max(np.linalg.norm(z, axis=(1, 2)))*r/(radius*h)
        assert ratio < 5
        print(f"{radius/r:5.1f} {h:9.3e} {n:6d} {ratio:20.8f} {5:10d}")


def check_powers():
    print("\nPowers of delta, h=delta^2. Three counts and the h^2 tube cost.")
    exponents = (3+3, 2+4, (2+1)*2)
    for name, exponent in zip(("I", "II", "III"), exponents):
        remaining = Fraction(exponent, 2)-2
        assert remaining == 1
        print(f"{name:>3}: delta^{exponent} / h^2 = h^{remaining}")


def count_grid(n):
    """Exact integer convolution on triples (x1.y1, x2.y2, x1.y2+x2.y1)."""
    # Each column independently uses four entries in {-n,...,n}.
    a, b, c, d = np.array(list(product(range(-n, n+1), repeat=4))).T
    values, counts = np.unique(np.stack([a*c, b*d, a*d+b*c], axis=1),
                               axis=0, return_counts=True)
    counts = counts.astype(np.int64)
    offset = n*n*np.array([2, 2, 4])
    two = np.zeros(2*offset+1, dtype=np.int64)
    for v, k in zip(values, counts):
        # For fixed v these indices are distinct.
        two[tuple((values+v+offset).T)] += k*counts
    assert two.sum() == (2*n+1)**8
    # 2||sym(x y^T)||_F^2/h^2 = 2u^2+2v^2+w^2 for the three-column sum.
    def ways(target):
        return int(counts @ two[tuple((offset-values+target).T)])
    exact = ways((0, 0, 0))
    near = sum(ways((u, v, w)) for u, v, w in product((-1, 0, 1), repeat=3)
               if 2*u*u+2*v*v+w*w <= 2)
    if n == 1:
        # Direct enumeration checks the normalization and the convolution.
        full = np.array(list(product(range(-1, 2), repeat=6))).reshape(-1, 2, 3)
        z = full[:, None] @ full.swapaxes(1, 2)
        norm = (sym(z)**2).sum(axis=(2, 3))
        assert exact == np.sum(norm == 0) and near == np.sum(norm <= 1)
    return exact, near


def check_grid():
    print("\nFinite grid, delta=1/m. Each entry is uniform on j*delta, |j|<=floor(m/2).")
    print("The grid is a counting model, not an assertion about a pure quantum state.")
    print(" m       pairs     exact   norm<=h   Pr(exact)/delta^6   Pr(norm<=h)/delta^6")
    for n in (1, 2, 3, 4):
        m = 2*n+1
        exact, near = count_grid(n)
        assert 0 < exact < near < m**12
        print(f"{m:2d} {m**12:11d} {exact:9d} {near:9d}"
              f" {exact/m**6:19.7f} {near/m**6:21.7f}")


if __name__ == "__main__":
    print("Finite identities and counting checks. No continuum entropy limit test.")
    check_flow()
    check_gaussian()
    check_small_singular_value()
    check_powers()
    check_grid()
