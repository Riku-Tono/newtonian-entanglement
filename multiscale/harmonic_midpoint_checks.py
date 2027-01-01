"""Finite checks of the harmonic secant geometry. No entropy limit test."""
import os
from fractions import Fraction

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import expm


def flow_ratio(t, omega):
    """K=B(-t) A(-t)^(-1) and its derivative from Hamilton's equations."""
    k = omega**2/2
    generator = np.array([[0, 1, 0, 0], [-k, 0, k, 0],
                          [0, 0, 0, 1], [k, 0, -k, 0]])
    flow = expm(-t*generator)
    a, b = np.hsplit(flow[:2], 2)
    da, db = np.hsplit((-generator @ flow)[:2], 2)
    ratio = b @ np.linalg.inv(a)
    return ratio, (db-ratio @ da) @ np.linalg.inv(a)


def factors(t, omega):
    """Independent closed form, also analytic for complex t near regular times."""
    c, s = np.cos(omega*t), np.sin(omega*t)
    osc = np.array([[c, -s/omega], [omega*s, c]])
    finv = np.array([[1, t], [0, 1]])
    w = np.linalg.inv(np.eye(2)+osc @ finv)
    return w, (w @ osc)[:, 1], -2*omega**2*(finv @ w)[0]


def check_derivatives():
    print("One axis. K=B(-t) A(-t)^(-1). Independent matrix exponential and complex step.")
    print(" omega   omega*t/pi     det(a,a')        det W       angle'    rank K'")
    for omega, theta in [(0.8, -1.5), (1, -0.5), (1, 0), (1, 0.5), (1.7, 1.5),
                         (0.8, 2), (1.7, 2.5)]:
        t = np.pi*theta/omega
        ratio, derivative = flow_ratio(t, omega)
        w, a, b = factors(t, omega)
        step = 1e-20
        da = factors(t+1j*step, omega)[1].imag/step
        area = np.linalg.det(np.column_stack((a, da)))
        assert np.allclose(ratio, 2*w-np.eye(2), rtol=0, atol=1e-11)
        assert np.allclose(derivative, np.outer(a, b), rtol=0, atol=1e-10)
        assert abs(area-np.linalg.det(w)) < 1e-11
        rank = np.linalg.matrix_rank(derivative, tol=1e-10)
        assert rank == 1 and abs(area) > 1e-8
        print(f"{omega:6.2f} {theta:12.2f} {area:13.8f} {np.linalg.det(w):12.8f}"
              f" {area/(a@a):12.8f} {rank:10d}")


def check_midpoints():
    # The columns of y are the three spatial axes, each ordered as (q,p).
    y = np.array([[0.7, -0.2, 0.5], [0.3, 0.8, -0.6]])
    print("\nThree axes. m=(s+t)/2, u=s-t, z=K(t)^(-1)y, y'=K(s)z.")
    print("Error = Frobenius norm of y'-y-u K'(m)z. Reverse secant checked separately.")
    print(" omega   omega*m/pi         u          error     error/u^3    order")
    for omega, theta in [(1, 0.5), (1.7, 1.5)]:
        mid = np.pi*theta/omega
        _, a, b = factors(mid, omega)
        previous = None
        for j in range(3, 10):
            u = 2.0**(-j)
            kt, _ = flow_ratio(mid-u/2, omega)
            ks, _ = flow_ratio(mid+u/2, omega)
            z = np.linalg.solve(kt, y)
            end = ks @ z
            rem = end-y-u*np.outer(a, b @ z)
            back = np.linalg.solve(ks, end)
            reverse = kt @ back-end+u*np.outer(a, b @ back)
            assert np.linalg.norm(reverse+rem) < 1e-11
            error = np.linalg.norm(rem)
            order = np.log2(previous/error) if previous is not None else None
            if j >= 7:
                assert abs(order-3) < 0.05
            value = f"{order:8.4f}" if order is not None else "       -"
            print(f"{omega:6.2f} {theta:12.2f} {u:9.7f} {error:14.7e}"
                  f" {error/u**3:13.8f} {value}")
            previous = error


def check_powers():
    # Exponent arithmetic only. Here h=delta^2, r=delta^a and v=delta^b.
    a = Fraction(2, 3)
    for b in (Fraction(0), Fraction(1, 9), Fraction(1, 4), Fraction(1, 3), Fraction(1, 2)):
        lower = a-3*b                       # r/v^3 in front of P_v^2
        near = 2-b-lower                    # (h/v)/(r/v^3)
        far = (4+2*(a-1)-2*b-lower)/2      # sqrt(h^2 (r/delta)^2/v^2 / (r/v^3))
        assert near == Fraction(4, 3)+2*b
        assert far == Fraction(4, 3)+b/2
    print("\nPower bookkeeping only: near and far give h^(2/3) times v^2 and sqrt(v).")


if __name__ == "__main__":
    print("Finite geometric checks only. These do not prove a time-averaged entropy bound.")
    check_derivatives()
    check_midpoints()
    check_powers()
