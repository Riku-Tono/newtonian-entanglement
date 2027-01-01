"""Kepler checks from apocentre to pericentre. Requires only NumPy.

These are finite checks on the classical flow and its linearization. They
do not simulate the quantum evolution or test the entropy limit directly.
"""

import math
import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def _orbit(n, t, k):
    """Return initial (r,v) and the fixed-time relative Jacobian B.

    The columns used at both endpoints are time shift, a, k and rotations
    about x, y, z. The x rotation is divided by k at both endpoints.
    """
    omega = (2*n + 1)*math.pi/t
    a = (2/omega**2)**(1/3)
    e = math.sqrt(1 - k*k)

    def endpoint(c, s):
        # c = cos E. Avoid subtracting e from 1 at pericentre.
        w = 1 + e if c < 0 else k*k/(1 + e)
        r = np.array([c*a*w, 0., 0.])
        v = np.array([0., c*a*omega*k/w, 0.])
        shift = np.r_[v, -2*r/(a*w)**3]
        # The elapsed time is held fixed, not the eccentric anomaly.
        da = np.r_[r/a, -v/(2*a)] - 3*s/(2*a)*shift
        dk = np.array([a*k/e, 0., 0., 0., -a*omega/(e*w), 0.])
        rot = [np.r_[np.cross(ax, r), np.cross(ax, v)] for ax in np.eye(3)]
        return np.r_[r, v], np.column_stack((shift, da, dk, rot[0]/k, *rot[1:]))

    initial, start = endpoint(-1, 0.)
    _, finish = endpoint(1, t)
    return initial, np.linalg.solve(start.T, finish.T).T


def _propagate(z, t):
    """Independent Cartesian orbit evaluation for differences near apocentre."""
    r, v = z[:3], z[3:]
    radius = np.linalg.norm(r)
    a = 1/(2/radius - np.dot(v, v)/2)
    angular = np.cross(r, v)
    ecc = np.cross(v, angular)/2 - r/radius
    e = np.linalg.norm(ecc)
    k = np.linalg.norm(angular)/math.sqrt(2*a)
    x = ecc/e
    y = np.cross(angular/np.linalg.norm(angular), x)
    initial = math.atan2(np.dot(r, y)/(a*k), np.dot(r, x)/a + e)
    mean = math.remainder(initial - e*math.sin(initial) + t*math.sqrt(2/a**3),
                          2*math.pi)
    # All differences used here end close to E = 0 modulo 2 pi.
    anomaly = 0.
    for _ in range(12):
        residual = anomaly - e*math.sin(anomaly) - mean
        anomaly -= residual/(1 - e*math.cos(anomaly))
    assert abs(anomaly - e*math.sin(anomaly) - mean) < 1e-13
    c, s = math.cos(anomaly), math.sin(anomaly)
    return np.r_[a*((c-e)*x + k*s*y),
                 math.sqrt(2/a)*(-s*x + k*c*y)/(1-e*c)]


def _difference_error(n, t, k):
    z, b = _orbit(n, t, k)
    step = 1e-4*k**3/(2*n + 1)

    def difference(delta):
        return np.column_stack([
            (_propagate(z + delta*axis, t) - _propagate(z - delta*axis, t))
            / (2*delta) for axis in np.eye(6)
        ])

    estimate = (4*difference(step/2) - difference(step))/3
    return np.max(np.linalg.norm(estimate - b, axis=0)/np.linalg.norm(b, axis=0))


def _volume(f, b):
    """Compare log2 V by tall QR and the three expanding singular values."""
    m = np.linalg.solve(f, b)
    sigma = np.linalg.svd(m, compute_uv=False)[:3]
    log_volume = np.log2((sigma + 1/sigma)/2).sum()
    # Geometric volume of the columns. Forming the Gram matrix directly
    # would square the condition number near pericentre.
    r = np.linalg.qr(np.vstack((f.T, b.T))/math.sqrt(2), mode="r")
    via_qr = np.log2(abs(r.diagonal())).sum()
    return sigma, log_volume, abs(log_volume - via_qr)


def _integral(n, k, nodes, weights):
    """Integrate (1-e cos E)^(-9/2) from pi to 2(n+1) pi.

    Each half period has the same integral. Use panels on the scale k
    near pericentre and double their widths away from the peak.
    """
    e = math.sqrt(1 - k*k)
    left, right = 0., k
    total = 0.
    while left < math.pi:
        half = (right-left)/2
        anomaly = (left+right)/2 + half*nodes
        w = k*k/(1+e) + 2*e*np.sin(anomaly/2)**2
        total += half*np.dot(weights, w**(-4.5))
        left, right = right, min(2*right, math.pi)
    return (2*n + 1)*total


def check_orbits():
    """Print the diagnostics and check the finite numerical comparisons."""
    if not __debug__:
        raise RuntimeError("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    t = 1.
    f = np.eye(6)
    f[:3, 3:] = t*np.eye(3)
    rule = np.polynomial.legendre.leggauss(32)
    print(f"Kepler ellipses at t={t:g}. Relative motion has r'' = -2r/|r|^3.")
    print("sigma: largest three singular values of F^(-1) B. Slopes vs log2(1/k).")
    print("I: integral of (1-e cos E)^(-9/2) from pi to 2(n+1) pi.")
    print(" n          k      sigma1      sigma2      sigma3"
          "     log2 V   slope V     log2 I   slope I")
    max_qr_error = 0.
    for n in (0, 2):
        previous = None
        for power in range(1, 8):
            k = 2.**(-power)
            _, b = _orbit(n, t, k)
            sigma, log_v, error = _volume(f, b)
            max_qr_error = max(max_qr_error, error)
            integral = _integral(n, k, *rule)
            log_i = math.log2(integral)
            current = np.r_[np.log2(sigma), log_v, log_i]
            slope_v = slope_i = "-"
            if previous is not None:
                slopes = current - previous
                slope_v, slope_i = (f"{value:.5f}" for value in slopes[-2:])
            print(f"{n:2d} {k:10.7f}" + "".join(f"{s:12.4e}" for s in sigma)
                  + f"{log_v:11.5f}{slope_v:>10}{log_i:11.5f}{slope_i:>10}")
            previous = current
        np.testing.assert_allclose(slopes, [4, 2, 2, 8, 8], rtol=0, atol=.002)
        # E = k x gives 2^(9/2) times the integral of (1+x^2)^(-9/2).
        limit = (2*n + 1)*2**4.5*16/35
        np.testing.assert_allclose(k**8*integral, limit, rtol=2e-4)
    assert max_qr_error < 1e-5, max_qr_error
    print("Tall QR and reciprocal-pair log2 V agree within 1e-5 bits.")
    errors = [_difference_error(n, t, k) for n in (0, 2) for k in (.75, .5, .35)]
    assert max(errors) < 1e-6, errors
    print(f"Cartesian finite differences: {len(errors)} orbits,"
          " all six Jacobian columns within relative error 1e-6.")


if __name__ == "__main__":
    check_orbits()
