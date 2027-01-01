"""Three-time Gram and secant checks. No continuum entropy limit test."""
import os
from fractions import Fraction

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from harmonic_midpoint_checks import factors, flow_ratio


def weyl(psi, q, p):
    """One-axis Weyl translation on Z/N with odd N and symmetric phase."""
    n = psi.size
    half = (n+1)//2
    phase = (p*(np.arange(n)-half*q)) % n
    return np.exp(2j*np.pi*phase/n) * np.roll(psi, q)


def check_gram():
    # These samples test the operator algebra only. No continuum quadrature.
    print("Finite Weyl model. N=43, 24 times, nonuniform weights, seed=20270101.")
    print(" case  distinct       p^3      <B^3>    triple      upper    max Weyl error")
    rng = np.random.default_rng(20270101)
    n, count = 43, 24
    weights = np.arange(1., count+1)
    weights /= weights.sum()
    block = np.arange(count)//4
    near = abs(block[:, None]-block[None, :]) <= 1
    for case, start in enumerate((-1.6, 0.9, 3.7), 1):
        psi = rng.normal(size=n)+1j*rng.normal(size=n)
        psi /= np.linalg.norm(psi)
        times = np.linspace(start, start+0.5, count)
        x = np.array([0.7, 0.1])
        labels = np.rint([n*flow_ratio(t, 1.)[0] @ x for t in times]).astype(int)
        vectors = np.column_stack([weyl(psi, q, p) for q, p in labels])
        k = vectors.conj().T @ vectors
        c = vectors.conj().T @ psi
        diff = labels[None, :, :]-labels[:, None, :]
        g = np.array([[abs(np.vdot(psi, weyl(psi, q, p)))**2 for q, p in row]
                      for row in diff])
        err = np.max(abs(abs(k)**2-g))
        assert err < 1e-13

        B = (vectors*weights) @ vectors.conj().T
        p = np.vdot(psi, B @ psi).real
        cubic = np.vdot(psi, B @ B @ B @ psi)
        triple = np.einsum("t,ts,s,su,u->", weights*c.conj(), k, weights, k, weights*c)
        gram = np.sqrt(weights[:, None]*weights[None, :])*k
        local = np.linalg.norm(gram*near, ord=2)
        distant = np.linalg.norm(gram*(~near), ord="fro")
        upper = p*(local+distant)**2
        assert abs(cubic-triple) < 1e-13 and abs(cubic.imag) < 1e-13
        assert abs(p-weights @ abs(c)**2) < 1e-13
        assert p**3 <= cubic.real+1e-13 <= upper+2e-13
        assert abs(distant**2-weights @ (g*(~near)) @ weights) < 1e-13
        distinct = np.unique(labels % n, axis=0).shape[0]
        print(f"{case:5d} {distinct:9d} {p**3:9.3e} {cubic.real:9.3e}"
              f" {triple.real:9.3e} {upper:10.3e} {err:17.3e}")


def check_secants():
    # K and K' come from a matrix exponential, a and b from the closed form.
    x = np.array([[0.7, -0.2, 0.5], [0.3, 0.8, -0.6]])
    print("\nThree axes. z=(K(m+u/2)-K(m-u/2))x. j maximizes |b(m)^T x_j|.")
    print("J=det(d_u z_j,d_m z_j), C=det(a,a') (b^T x_j)^2.")
    print("Orders for secant error, J/u-C, and the smaller singular value s2.")
    print(" omega   omega*m/pi      u         J/u           C       s2/u^3"
          "     ord(z)  ord(J/u)  ord(s2)")
    for omega, theta in ((0.8, -0.5), (1, 0.5), (1.7, 1.5)):
        m = np.pi*theta/omega
        _, a, b = factors(m, omega)
        da = factors(m+1j*1e-20, omega)[1].imag/1e-20
        db = factors(m+1j*1e-20, omega)[2].imag/1e-20
        j = np.argmax(abs(b @ x))
        det_a = np.linalg.det(np.column_stack((a, da)))
        det_b = np.linalg.det(np.column_stack((b, db)))
        target = det_a*(b @ x[:, j])**2
        # det(Ks-Kt) = u^4 det(a,a') det(b,b') / 12 + O(u^6).
        small = abs(det_a*det_b)/(12*np.linalg.norm(a)*np.linalg.norm(b))
        assert min(abs(target), small) > 1e-6
        previous = None
        for i in range(3, 9):
            u = 2.**(-i)
            kt, dt = flow_ratio(m-u/2, omega)
            ks, ds = flow_ratio(m+u/2, omega)
            z = (ks-kt) @ x
            du = (ds+dt) @ x[:, j]/2
            dm = (ds-dt) @ x[:, j]
            jac = np.linalg.det(np.column_stack((du, dm)))
            s2 = np.linalg.svd(ks-kt, compute_uv=False)[-1]
            errors = np.array([np.linalg.norm(z-u*np.outer(a, b @ x)),
                               abs(jac/u-target), s2])
            orders = np.log2(previous/errors) if previous is not None else None
            if i >= 7:
                assert np.max(abs(orders-[3, 2, 3])) < 0.03
                assert abs(jac/u-target) < 0.001*abs(target)
                assert abs(s2/u**3-small) < 0.001*small
            value = "        -         -        -" if orders is None else (
                f"{orders[0]:9.4f} {orders[1]:9.4f} {orders[2]:8.4f}")
            print(f"{omega:6.2f} {theta:12.2f} {u:9.7f} {jac/u:11.7f}"
                  f" {target:11.7f} {s2/u**3:11.7f}  {value}")
            previous = errors


def check_powers():
    # Exponents of delta: h=delta^2, R=c min(delta^r, beta), beta=delta^b, U=delta^a.
    print("\nExact powers of delta. h=delta^2, R=c min(delta^r,beta), U=delta^a.")
    print("Refined HS^2/(h^2 beta^2) factor: U^3 eta^2 (1+U^3/delta)^2 / delta^2.")
    print("    a    eta exponent   factor exponent")
    for a in (Fraction(1, 5), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(1)):
        eta = min(1, max(0, 2-3*a))
        factor = 3*a-2+2*eta+2*min(0, 3*a-1)
        assert factor == (9*a-2 if 3*a <= 1 else abs(3*a-2))
        print(f"{str(a):>5} {str(eta):>15} {str(factor):>17}")
    for r, goal in ((Fraction(1, 2), Fraction(3, 4)), (Fraction(1, 5), Fraction(9, 10))):
        for j in range(61):
            b = Fraction(j, 60)
            window = max(r, b)
            support = 3*b-window
            near = 2-b+support
            assert near >= 2*goal
            # The far range delta/beta <= U <= R is empty if b+window>1.
            for i in range(int(window*60), 61-j):
                a = Fraction(i, 60)
                cover = 4*(a+b-1)
                inverse_area = 4-a-2*b
                if r == Fraction(1, 2):
                    input_mass = 2-b
                    hs_square = cover+input_mass+inverse_area
                    assert hs_square == 2+3*a+b
                else:
                    eta = min(1, max(0, 2-3*a))
                    thick = min(0, 3*a-1)
                    input_mass = 2+2*eta
                    hs_square = cover+2*thick+input_mass+inverse_area
                    assert hs_square == 4+2*b+3*a-2+2*eta+2*thick
                    assert hs_square >= 4+2*b-r
                far = (hs_square+support)/2
                assert far >= 2*goal
                if a == r and b == 0:
                    assert far == near == 2*goal
    print("At beta=1, up to constants:")
    print("Coarse:   r=1/2, h/R = h R/delta = h^(3/4).")
    print("Refined:  r=1/5, h/R = h R^4/delta = h^(9/10).")


if __name__ == "__main__":
    print("Finite checks only. These do not prove a time-averaged entropy bound.")
    check_gram()
    check_secants()
    check_powers()
