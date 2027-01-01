"""Finite KS, Bargmann and rotation checks for H = -Delta - 1/|x| in 3D."""
import math

import numpy as np


def _ks(u):
    """Hopf map with complex coordinates a+ib, c+id."""
    a, b, c, d = u.T
    return np.column_stack((2*(a*c+b*d), 2*(b*c-a*d), a*a+b*b-c*c-d*d))


def _ks_identities():
    # Dyadic test points. Centered differences are exact on this quadratic map.
    u = (np.indices((3,)*4).reshape(4, -1).T-1)/2
    r = (u*u).sum(axis=1)
    x = _ks(u)
    np.testing.assert_allclose((x*x).sum(axis=1), r*r, atol=1e-13)
    step = 1/8
    jac = np.stack([(_ks(u+e)-_ks(u-e))/(2*step) for e in step*np.eye(4)], axis=2)
    gram = jac @ jac.transpose(0, 2, 1)
    np.testing.assert_allclose(gram, 4*r[:, None, None]*np.eye(3), atol=1e-13)
    # Off the origin, a fiber is a circle of length 2*pi*sqrt(r).
    nz = r > 0
    density = 2*np.pi*np.sqrt(r[nz])/np.sqrt(np.linalg.det(gram[nz]))
    np.testing.assert_allclose(density, np.pi/(4*r[nz]), rtol=1e-13)

    def lifted(v):
        a, b, c = _ks(v).T
        return a*a + 2*b*b + 3*c*c + a*b - b*c + c

    # The five-point second derivative is exact on the lifted quartic.
    lap = sum((-lifted(u+2*e)+16*lifted(u+e)-30*lifted(u)
               +16*lifted(u-e)-lifted(u-2*e))/(12*step**2)
              for e in step*np.eye(4))
    np.testing.assert_allclose(lap, 4*r*12, atol=1e-12)
    print(f"KS: {len(u)} Jacobian and Laplacian tests, {nz.sum()} regular fibers.")


def _hermite_grid():
    """Product quadrature for exp(-|u|^2) du in four real dimensions."""
    points, weights = np.polynomial.hermite.hermgauss(12)
    idx = np.indices((12,)*4).reshape(4, -1).T
    u, w = points[idx], weights[idx].prod(axis=1)
    r, x1 = (u*u).sum(axis=1), _ks(u)[:, 0]
    for m in range(5):
        # Integral of |u|^2 K_1(u)^(2m) exp(-|u|^2) du divided by
        # the 3D integral of x_1^(2m) exp(-|x|) dx.
        integral3 = 4*np.pi*math.factorial(2*m+2)/(2*m+1)
        ratio = w @ (r*x1**(2*m))/integral3
        np.testing.assert_allclose(ratio, np.pi/4, rtol=1e-12)
    print(f"KS weighted measure: 5 Gaussian moments, ratio = pi/4 = {ratio:.9f}.")
    return u, w


def _rotation(omega):
    """Integrate the rotation weight on the monomials of degrees 0 through 12."""
    points, weights = np.polynomial.legendre.leggauss(96)
    theta = np.pi*(1+points)
    alpha = 2-1/omega
    # Higher Fourier correction modes are orthogonal to every degree tested.
    k = np.arange(25)
    correction = 1/(k+alpha)-1/(k+1)
    weight = (1j*(theta-np.pi)*np.exp(1j*theta)
              + np.exp(-1j*np.outer(theta, k)) @ correction)
    degree = np.arange(13)
    rotation = np.exp(1j*np.outer(theta, degree))
    multipliers = (weights*weight) @ rotation/(2*omega)
    np.testing.assert_allclose(multipliers, 1/(omega*(degree+2)-1),
                               atol=2e-12, rtol=0)
    return multipliers


def _radial_check(omega, multipliers, u, w):
    """Compute R_lambda(H+lambda) on |x|^m exp(-omega |x|), up to normalization.

    Lift to R^4 and substitute u = sqrt(2 omega) times the lifted coordinate.
    The Bargmann transform of a radial lift is a polynomial in z.z, so its
    coefficients on z=(s,0,0,0) determine all homogeneous components.
    """
    degree = np.arange(len(multipliers))
    # exp(sqrt(2) s u_1 - s^2/2) is the Hermite generating function.
    herm = np.polynomial.hermite.hermvander(u[:, 0], degree[-1])
    herm /= 2.**(degree/2)*np.array([math.factorial(n) for n in degree])
    kernel = (2*omega/np.pi)/(2*omega)**2 * w[:, None]*herm
    v = (u*u).sum(axis=1)  # 2 omega |x|
    for m in range(5):
        scale = (2*omega/np.pi)/np.sqrt(math.factorial(2*m+1))
        lifted = scale*v**m
        # |x|(H+lambda)f after differentiating in the 3D radial variable.
        source = (2*omega*(m+1)-1)*lifted
        if m:
            source -= scale*2*omega*m*(m+1)*v**(m-1)
        target = lifted @ kernel
        recovered = (source @ kernel)*multipliers
        np.testing.assert_allclose(recovered, target, atol=2e-11, rtol=0)
        np.testing.assert_allclose(target[2*m+1:], 0, atol=2e-12)
        # Fock norm squared of (z.z)^j in complex dimension four.
        norm2 = sum(abs(target[2*j])**2 * 4**j * math.factorial(j)
                    * math.factorial(j+1) for j in range(m+1))
        np.testing.assert_allclose(norm2, 1, atol=2e-11, rtol=0)


def check_rotations():
    """Check the unscaled relative resolvent. No time propagation is sampled."""
    _ks_identities()
    u, w = _hermite_grid()
    print("Bargmann rotations: degrees 0..12. Radial R_lambda(H+lambda): m=0..4.")
    print("  lambda   multiplier(0)   multiplier(2)  multiplier(12)   radial tests")
    for lam in (1, 2, 9, 64):
        omega = np.sqrt(lam)
        values = _rotation(omega)
        _radial_check(omega, values, u, w)
        print(f"{lam:8d}" + "".join(f"{values[n].real:16.9f}" for n in (0, 2, 12))
              + "            5/5")


if __name__ == "__main__":
    check_rotations()
