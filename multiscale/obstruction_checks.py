"""Finite checks accompanying Part XI. No Newtonian time propagation."""
import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from obstruction_cube_checks import check_cube
from obstruction_measure_checks import check_measurements
from obstruction_local_checks import check_local


def entropy(p):
    p = np.maximum(p, 0.)
    np.testing.assert_allclose(p.sum(), 1., rtol=0, atol=1e-11)
    return -p @ np.log2(np.maximum(p, 1e-300))


def compress(A, count):
    """Choose basis directions as in (16), retaining a common diagonal basis."""
    n = A.shape[-1]
    occupied = np.zeros(n, dtype=bool)
    forbidden = np.empty((n, 0), dtype=complex)
    U = []
    labels = []
    for i in range(count):
        lengths = np.sum(abs(forbidden)**2, axis=1)
        k = int(np.argmin(np.where(occupied, np.inf, lengths)))
        assert lengths[k] <= (len(A)+1)*i/(n-i)+2e-12
        occupied[k] = True
        labels.append(k)
        v = -forbidden @ forbidden[k].conj()
        v[k] += 1
        v /= np.linalg.norm(v)
        U.append(v)
        columns = np.column_stack([v, (A @ v).T])
        columns -= forbidden @ (forbidden.conj().T @ columns)
        extra, r = np.linalg.qr(columns)
        assert np.min(abs(np.diag(r))) > 1e-6
        forbidden = np.column_stack([forbidden, extra])
    U = np.column_stack(U)
    np.testing.assert_allclose(U.conj().T @ U, np.eye(count), atol=1e-11)
    diag = U.conj().T @ A @ U
    values = diag.diagonal(axis1=1, axis2=2).real.T
    np.testing.assert_allclose(diag, np.array([np.diag(v) for v in values.T]),
                               rtol=0, atol=1e-11)
    return U, values, np.array(labels)


def common_combinations(values):
    # Pair across the median in each successive coordinate. This elementary
    # construction uses more points than Tverberg, but is easy to check.
    weights = np.eye(len(values))
    for col in values.T:
        y = weights @ col
        idx = np.argsort(y)
        lo, hi = idx[:len(idx)//2], idx[len(idx)//2:]
        lower = (y[hi]-np.median(y))/(y[hi]-y[lo])
        weights = lower[:, None]*weights[lo] + (1-lower[:, None])*weights[hi]
    np.testing.assert_allclose(weights.sum(axis=1), 1., atol=1e-12)
    assert np.all((weights > 0).sum(axis=0) == 1)
    assert np.max(np.ptp(weights @ values, axis=0)) < 2e-12
    return weights


def check_compression():
    n, m, count = 512, 2, 32
    rng = np.random.default_rng(20270102)
    raw = rng.normal(size=(m, n, n)) + 1j*rng.normal(size=(m, n, n))
    A = (raw + raw.conj().transpose(0, 2, 1))/(2*np.sqrt(n))
    U, v, labels = compress(A, count)
    weights = common_combinations(v)
    answers = []
    print("Two dense Hermitian observations. Disjoint convex representations.")
    print("groups   expectation 1  expectation 2   label entropy (bits)")
    for r in [1, 2, 4, 8]:
        p = weights[:r].mean(axis=0)
        ref = np.eye(n)[:, labels]
        errors = []
        for _ in range(24):
            c = rng.choice([-1., 1.], size=count)*np.sqrt(p)
            errors.append((np.linalg.norm((U-ref) @ c), c))
        coeff = min(errors, key=lambda pair: pair[0])[1]
        z = U @ coeff
        mean = (z.conj() @ A @ z).real
        np.testing.assert_allclose(mean, weights[0] @ v, atol=2e-12, rtol=0)
        h = entropy(abs(z)**2)
        answers.append(h)
        print(f"{r:6d}{mean[0]:16.8f}{mean[1]:15.8f}{h:22.6f}")
    assert answers[-1] > answers[0]+1


def check_time_grid():
    print("Independent time parameters. Constant row moduli, Fourier interpolation.")
    for n in [8, 32, 128]:
        k = np.arange(n)
        errors = []
        for x in np.linspace(0, 1, 17):
            row = k*np.clip(x*(n-1)-k+1, 0, 1)
            D = np.exp(2j*np.pi*np.outer(row, k)/n)/n
            np.testing.assert_allclose(abs(D)**2, 1/n**2, atol=1e-13)
            h = entropy(np.linalg.svd(D, compute_uv=False)**2)
            if x == 0 or x == 1:
                assert abs(h-x*np.log2(n)) < 2e-12
            errors.append(abs(h-x*np.log2(n)))
        assert max(errors) < 2
        print(f"N={n:3d}, endpoint entropies 0 and {np.log2(n):.0f}, "
              f"max absolute interpolation error {max(errors):.6f} bits")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Run without -O or PYTHONOPTIMIZE.")
    print("Part XI. Finite examples only. No semiclassical limit tests.")
    for check in [check_local, check_cube, check_compression, check_time_grid,
                  check_measurements]:
        print()
        check()
    print("All assertions passed.")
