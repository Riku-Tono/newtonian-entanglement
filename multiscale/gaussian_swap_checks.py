"""Numerical checks of the vertical family and an exact toy twist.

The shooting and variational equations use separate coordinate systems.
The finite examples test algebraic identities, not the existence of a
field involution for the Newtonian flow or a semiclassical limit.
"""
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag
from scipy.optimize import brentq


MU = 4/5  # G*m in units r0=omega=1
NU = np.sqrt(3*MU)
T0 = 2*np.pi/NU
ELLIPTIC = np.sqrt((2*np.sqrt(51)-1)/5)
HYPERBOLIC = np.sqrt((2*np.sqrt(51)+1)/5)
OPT = dict(method="DOP853", rtol=1e-13, atol=2e-15)


def shoot(eps):
    """r is the binary radius. eps*w is the height of body 3 above its plane."""
    def equations(_, state):
        r, u, w, v, _ = state
        k = MU/(r*r + (eps*w)**2)**1.5
        return u, 1/r**3-MU/(4*r*r)-k*r, v, -3*k*w, 1/(r*r)

    def through_plane(_, state):
        return state[2]

    through_plane.terminal = True
    through_plane.direction = -1

    def quarter(radius):
        sol = solve_ivp(equations, (0., T0/2), [radius, 0., 1., 0., 0.],
                        events=through_plane, **OPT)
        assert sol.success and sol.status == 1
        return sol.t[-1], sol.y[1, -1], sol.y[4, -1]

    r = brentq(lambda x: quarter(x)[1], .97, 1.03, xtol=1e-15)
    time, speed, angle = quarter(r)
    assert abs(speed) < 5e-14
    return r, 4*time, 4*angle


def linearized(_, state):
    """Cartesian q1,q2,q3,v1,v2,v3 and a full 18 by 18 fundamental matrix."""
    q = state[:9].reshape(3, 3)
    jac = state[18:].reshape(18, 18)
    acc = np.zeros_like(q)
    deriv = np.zeros((9, 9))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d = q[j]-q[i]
        rr = d @ d
        k = MU/rr**1.5
        acc[i] += k*d
        acc[j] -= k*d
        grad = k*(np.eye(3)-3*np.outer(d, d)/rr)
        a, b = slice(3*i, 3*i+3), slice(3*j, 3*j+3)
        deriv[a, b] = deriv[b, a] = grad
        deriv[a, a] -= grad
        deriv[b, b] -= grad
    return np.concatenate([state[9:18], acc.ravel(), jac[9:].ravel(),
                           (deriv @ jac[:9]).ravel()])


def rotation(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def relative_modes(eps):
    radius, period, theta = shoot(eps)
    initial = np.array([[radius, 0, -eps/3], [-radius, 0, -eps/3],
                        [0, 0, 2*eps/3], [0, 1/radius, 0],
                        [0, -1/radius, 0], [0, 0, 0]]).ravel()
    sol = solve_ivp(linearized, (0., period), np.r_[initial, np.eye(18).ravel()],
                    **OPT)
    assert sol.success
    state = sol.y[:, -1]
    back = np.kron(np.eye(6), rotation(-theta))
    g = back @ state[18:].reshape(18, 18)
    perm = np.eye(3)[[1, 0, 2]]
    d = np.kron(np.kron(np.eye(2), perm), np.diag([-1, -1, 1]))
    assert np.max(np.abs(d @ initial-initial)) < 1e-14
    fixed = np.max(np.abs(back @ state[:18]-initial))
    parity = np.max(np.abs(d @ g-g @ d))
    assert fixed < 2e-11 and parity < 2e-10
    # Relative basis in the order pair-odd, pair-even, for positions and velocities.
    basis = np.array([[1., -1., 0.], [1., 1., -2.]])/np.sqrt([[2.], [6.]])
    b = np.kron(np.kron(np.eye(2), basis), np.eye(3))
    signs = np.tile([1, 1, -1, -1, -1, 1], 2)
    assert np.allclose(b @ d @ b.T, np.diag(signs), rtol=0, atol=1e-14)
    com = np.kron(np.kron(np.eye(2), np.ones((1, 3))/np.sqrt(3)), np.eye(3))
    expected = np.kron([[1., period], [0., 1.]], rotation(-theta))
    assert np.max(np.abs(com @ g @ com.T-expected)) < 1e-10
    assert np.max(np.abs(com @ g @ b.T)) < 1e-10
    positive, negative = b[signs > 0], b[signs < 0]
    ep = np.linalg.eigvals(positive @ g @ positive.T)
    em = np.linalg.eigvals(negative @ g @ negative.T)
    radial = ep[np.abs(ep-1) > 1e-3]
    assert len(radial) == 2 and max(abs(abs(radial)-1)) < 1e-10
    assert max(abs(ep[np.abs(ep-1) <= 1e-3]-1)) < 1e-5
    frequency = (2*np.pi-max(np.angle(radial)))/period
    tilt = em[np.abs(em-np.exp(1j*theta)) < 1e-7]
    assert len(tilt) == 1 and abs(tilt[0]-np.exp(1j*theta)) < 1e-10
    hyp = em[np.abs(em.imag) < 1e-7].real
    assert len(hyp) == 2 and min(hyp) > 0 and abs(hyp.prod()-1) < 1e-7
    rate = np.log(max(hyp))/period
    elliptic = em[(abs(em.imag) > 1e-7) & (em.real > 0)]
    assert len(elliptic) == 2 and max(abs(abs(elliptic)-1)) < 1e-9
    beta = (2*np.pi+max(np.angle(elliptic)))/period
    return period, theta, fixed, parity, frequency, beta, rate


def check_family():
    print("Vertical family, G*m=4/5, angular momentum r^2*phi'=1.")
    print("D+ relative: four units and radial pair. D-: tilt, elliptic, hyperbolic.")
    print("   eps      period      theta    max|Gx-x|   max|DG-GD|   radial f"
          "     beta        gamma     (f-theta/T)/eps^2")
    errors = []
    for eps in [0., .08, .04, .02, .01, .005]:
        period, theta, fixed, parity, f, beta, rate = relative_modes(eps)
        if eps == 0:
            assert np.allclose([period, theta, f, beta, rate],
                               [T0, T0, 1., ELLIPTIC, HYPERBOLIC], rtol=0, atol=1e-10)
            ratio = "       -"
        else:
            value = (f-theta/period)/eps**2
            errors.append(abs(value-21/215))
            ratio = f"{value:12.9f}"
        print(f"{eps:6.3f} {period:11.8f} {theta:11.8f} {fixed:11.2e} {parity:11.2e}"
              f" {f:11.8f} {beta:11.8f} {rate:11.8f} {ratio}")
    assert errors[-1] < 2e-5 and all(b < .4*a for a, b in zip(errors, errors[1:]))
    print(f"Analytic target 21/215 = {21/215:.9f}")


def rank_mod(a, p):
    a = a.copy() % p
    pivot = 0
    for col in range(a.shape[1]):
        nonzero = np.flatnonzero(a[pivot:, col])
        if nonzero.size:
            a[[pivot, pivot+nonzero[0]]] = a[[pivot+nonzero[0], pivot]]
            row = a[pivot]*pow(int(a[pivot, col]), -1, p) % p
            a[pivot+1:] = (a[pivot+1:]-np.outer(a[pivot+1:, col], row)) % p
            pivot += 1
    return pivot


def check_twist():
    """Test paired digits for F_7[i], i^2=-1. Coordinates are q, p per particle."""
    p = 7
    one = np.eye(2, dtype=int)
    imag = np.array([[0, -1], [1, 0]])
    sigma = np.diag([1, -1])
    swap = np.eye(3, dtype=int)[[1, 0, 2]]
    eye = np.eye(3, dtype=int)
    # Orthogonal projection onto the odd mode of particles 1,2.
    odd = (eye-swap)*pow(2, -1, p) % p
    # Multiply its position by i and its momentum by -i.
    u = (np.kron(eye-odd, np.eye(4, dtype=int)) +
         np.kron(odd, block_diag(imag, -imag))) % p
    op = np.kron(swap, np.eye(4, dtype=int))
    conj = np.kron(np.eye(6, dtype=int), sigma)
    j = np.kron(np.kron(eye, -imag), one)
    # Re(a^T J conjugate(b)) uses I2 as the two-component trace pairing.
    edge = j @ op
    for t in range(1, p):
        for v in range(1, p):
            kick = np.eye(6, dtype=int)
            drift = kick.copy()
            kick[1::2, ::2] = t*np.array([[-3, 1, 2], [1, -4, 3], [2, 3, -5]])
            drift[::2, 1::2] = v*eye
            f = (u @ np.kron(kick @ drift @ kick, one)) % p
            assert not np.any((conj @ f @ conj-op @ f) % p)
            assert not np.any((f.T @ (j @ conj) @ f-j @ conj) % p)
            assert not np.any((f.T @ edge @ f-j) % p)
    zero = np.zeros_like(j)
    def ranks(matrix):
        polar = np.block([[zero, matrix], [matrix.T, zero]])
        party = np.tile(np.repeat(np.arange(3), 4), 2)
        return [rank_mod(polar[party == k][:, party != k], p) for k in range(3)]
    assert ranks(j) == [0, 0, 0] and ranks(edge) == [8, 8, 0]
    print("F_7[i], 36 symplectic maps. Same input form. Paired ranks 0,0,0 -> 8,8,0.")


if __name__ == "__main__":
    check_family()
    check_twist()
    print("PASS. Finite diagnostics only.")
