"""Classical derivatives, flight-time quadrature and a finite digit model.

The reflection test reconstructs flight times, not trajectories inside the wall.
No semiclassical entropy limit is computed.
"""
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import block_diag, expm
from scipy.optimize import brentq
from scipy.special import ndtr, roots_legendre


I = np.eye(3)
J = np.kron(np.eye(2), np.kron([[0, 1], [-1, 0]], I))


def canonical_flow(m1, m2, t, relative):
    """Relative derivative in (r,v), returned flow in (q1,p1,q2,p2)."""
    w1, w2 = m1/(m1+m2), m2/(m1+m2)
    free = np.kron([[1, t], [0, 1]], I)
    diff = free-relative
    vel = np.block([[free-w2*diff, w2*diff], [w1*diff, free-w1*diff]])
    mass = block_diag(I, m1*I, I, m2*I)
    return mass @ vel @ np.linalg.inv(mass)


def check(name, flow, reference, expected):
    err = np.max(np.abs(flow-reference))
    sym = np.max(np.abs(flow.T @ J @ flow-J))
    assert max(err, sym) < 1e-9, (name, err, sym)
    blocks = [x for row in np.vsplit(flow, 2) for x in np.hsplit(row, 2)]
    a, b, c, d = np.linalg.matrix_rank(blocks, tol=1e-9)
    assert (a, b, c, d) == (*expected, *expected[::-1]), name
    q = min(6, a+d, b+c)
    print(f"{name:21} {a} {b} {c} {d}   {q/6:.6f}  {err:9.2e}  {sym:9.2e}")


def central(name, amp, beta, mu=0.0):
    # W(r) = amp * r**beta * exp(-mu*r), unequal masses.
    m1, m2, t = 2., 3., 1.3
    z = np.array([1., .3, 0., 0., .7, .2, -.4, 0., .2, .2, -1., .1])
    q1, p1, q2, p2 = np.split(z, 4)

    def variational(_, y):
        x, v, jac = y[:3], y[3:6], y[6:].reshape(6, 6)
        r = np.linalg.norm(x)
        b = beta-mu*r
        f = (1/m1+1/m2)*amp*r**(beta-2)*np.exp(-mu*r)
        hess = f*(b*I+((b-2)*b-mu*r)*np.outer(x, x)/r**2)
        return np.r_[v, -f*b*x, jac[3:].ravel(), (-hess @ jac[:3]).ravel()]

    def particles(_, y):
        # Complex-step derivative of the original two-body equations.
        a, p, b, w = np.split(y.reshape(12, 12), 4)
        r = np.sqrt(np.sum((a-b)**2, axis=0))
        force = amp*np.exp(-mu*r)*r**(beta-2)*(mu*r-beta)*(a-b)
        return np.vstack((p/m1, force, w/m2, -force)).ravel()

    def integrate(rhs, y):
        sol = solve_ivp(rhs, (0, t), y, method="DOP853", rtol=2e-13, atol=1e-15)
        assert sol.success
        return sol.y[:, -1]

    init = np.r_[q1-q2, p1/m1-p2/m2, np.eye(6).ravel()]
    rel = integrate(variational, init)[6:].reshape(6, 6)
    dz = z[:, None]+1j*1e-20*np.eye(12)
    direct = integrate(particles, dz.ravel()).imag.reshape(12, 12)/1e-20
    check(name, canonical_flow(m1, m2, t, rel), direct, (6, 6))


def harmonic(m1, m2, axes, t, expected, name=None):
    # Relative frequency 1 on the first 'axes' coordinates, free elsewhere.
    on = np.diag(np.arange(3) < axes).astype(float)
    zero = np.zeros((3, 3))
    k = on/(1/m1+1/m2)
    gen = np.block([[zero, I/m1, zero, zero], [-k, zero, k, zero],
                    [zero, zero, zero, I/m2], [k, zero, -k, zero]])
    c, s = np.cos(t), np.sin(t)
    rel = np.kron([[c, s], [-s, c]], on)+np.kron([[1, t], [0, 1]], I-on)
    if name is None:
        name = f"axes={axes} m={m1},{m2} t={t/np.pi:g}pi"
    flow = canonical_flow(m1, m2, t, rel)
    check(name, flow, expm(t*gen), expected)
    if axes == 1 and t == 2*np.pi:
        # Active positions in units t/(m1+m2). Undo the local momentum shears.
        units = np.kron(np.eye(2), block_diag(I-on+on*t/(m1+m2), I))
        shift = np.block([[zero, on], [zero, zero]])
        local = np.eye(12)
        local[:3, 3:6] = -on-(I-on)*t/m1
        local[6:9, 9:] = -on-(I-on)*t/m2
        target = np.eye(12)+np.kron([[0, 1], [1, 0]], shift)
        assert np.allclose(local @ np.linalg.solve(units, flow @ units), target,
                           rtol=0, atol=1e-12)


def short_time():
    """Test the two singular-value asymptotics using a signed Hessian."""
    m1, m2 = 2., 3.
    k = np.array([[3., .6, .2], [.6, -2., .3], [.2, .3, .5]])
    zero = np.zeros((3, 3))
    gen = np.block([[zero, I/m1, zero, zero], [-k, zero, k, zero],
                    [zero, zero, zero, I/m2], [k, zero, -k, zero]])
    sv = np.linalg.svd(k, compute_uv=False)
    print("\nShort-time singular values. Max relative errors, fast and slow groups.")
    last = np.full(2, np.inf)
    for t in (.1, .05, .025, .0125):
        b = expm(t*gen)[:6, 6:]
        vals = np.linalg.svd(b, compute_uv=False)
        prediction = np.r_[t*sv, t**3*sv/(12*m1*m2)]
        err = np.max(np.abs(vals/prediction-1).reshape(2, 3), axis=1)
        print(f"t={t:.4f}  {err[0]:.3e}  {err[1]:.3e}")
        assert np.all(err < .35*last)
        last = err
    assert np.max(last) < 1e-4


def digit(m):
    # Full period, one coupled axis. Local relabeling leaves qx -> qx + px_other.
    # All six coordinates per particle range over 0,...,m-1. No wraparound.
    x, y, z, u, v, w = np.indices((m,)*6).reshape(6, -1)
    rest = (((y*m+z)*m+u)*m+v)*m+w
    left = (x[:, None]+u)*m**5+rest[:, None]
    phase = np.exp(2j*np.pi*x*y/m)
    coeff = np.zeros(((2*m-1)*m**5,)*2, complex)
    coeff[left, left.T] = np.outer(phase, phase)/m**6
    prob = np.linalg.svd(coeff, compute_uv=False)**2
    rank = np.count_nonzero(prob > 1e-12)
    assert rank == m**2 and np.allclose(prob[:rank], 1/rank, atol=1e-12, rtol=0)
    assert abs(prob.sum()-1) < 1e-12
    print(f"M={m}  K={m**6}  Schmidt rank={rank}  purity={prob @ prob:.9f}")


def extra_root():
    # det(F-O) = 4 sin(x) (sin(x)-x cos(x)), x = omega*t/2.
    x = brentq(lambda u: np.sin(u)-u*np.cos(u), np.pi, 1.5*np.pi, xtol=1e-14)
    print(f"\nOne-axis extra root. omega*t={2*x:.12f}  t/T={x/np.pi:.12f}")
    print("Offsets in omega*t, m1=m2=2. Compare with expm.")
    print("case                  A B C D        q/6     direct        sym")
    for offset in (-.001, 0., .001):
        harmonic(2, 2, 1, 2*x+offset, (6, 1 if offset == 0 else 2),
                 f"root {offset:+.3f}")


def profile(u):
    """Return g(u) and u*g'(u) for positive energies in the smooth-wall example."""
    g, scaled = np.ones_like(u), np.zeros_like(u)
    low, high = u < 1, u > 2
    v = u[low]
    part = np.exp(-1/(1-v))/v
    g[low] = 1/np.log(np.e+part)
    scaled[low] = g[low]**2 * (part/(np.e+part)) * (1+v/(1-v)**2)
    w = u[high]-2
    g[high] += w*np.exp(-1/w)
    scaled[high] = u[high]*np.exp(-1/w)*(1+1/w)
    return g, scaled


def abel_quadrature(n):
    # X(u) = (2/pi) integral_0^(pi/2) g(u sin^2 theta) dtheta.
    # sqrt(E)*(Abel X)'(E) = integral_0^1 [X(u)+2u X'(u)] dy, u=E(1-y^2).
    # Cluster nodes near u=0 and theta=0 for the logarithmic endpoint.
    t, weights = roots_legendre(n)
    z = (t+1)/2
    weights = 2*weights*z**3
    arg = np.outer(z**4*(2-z**4), np.sin(np.pi/2*z**4)**2)

    def recover(energy):
        g, scaled = profile(energy*arg)
        return weights @ (g+2*scaled) @ weights

    return recover


def reflection():
    energies = np.array([.15, .8, 1.05, 1.4, 1.9, 2.6, 4.])
    target, _ = profile(energies)
    print("\nAbel reconstruction of g at seven energies.")
    for n in (128, 256, 512):
        recover = abel_quadrature(n)
        values = np.array([recover(e) for e in energies])
        err = np.max(np.abs(values-target))
        print(f"n={n:4d}  max absolute error={err:.3e}")
    assert err < 1e-8

    # Keep the finest quadrature. Time inside the wall is twice the one-way time.
    t, step = 3., .001

    def outgoing(x, v):
        returned = -x/v + 2*recover(v*v/2)/v
        assert returned < t
        return np.array([-v*(t-returned), -v])

    rel = np.zeros((6, 6))
    error = 0.
    for i, (x, v) in enumerate(((-.5, 1.45), (-1., 1.55), (-1.5, 1.65))):
        error = max(error, np.max(np.abs(outgoing(x, v)-[2-x-t*v, -v])))
        for j, (dx, dv) in enumerate(((step, 0.), (0., step))):
            diff = outgoing(x+dx, v+dv)-outgoing(x-dx, v-dv)
            rel[[i, i+3], i+3*j] = diff/(2*step)
    assert error < 1e-9
    print(f"Reflection from flight times at t=3. Max output error={error:.3e}")
    print("Central differences vs. exchange with free flight, and symplectic form.")
    print("case                  A B C D        q/6     direct        sym")
    free = np.kron([[1, t/2], [0, 1]], I)
    check("three reflections", canonical_flow(2, 2, t, rel),
          np.kron([[0, 1], [1, 0]], free), (0, 6))

    # x and v have variances 2 and 1/2. Compare density integrals and the CDF.
    px = quad(lambda x: np.exp(-x*x/4)/(2*np.sqrt(np.pi)), -2, 0)[0]
    pv = quad(lambda v: np.exp(-v*v)/np.sqrt(np.pi), np.sqrt(2), 2)[0]
    mass = ((ndtr(np.sqrt(2))-.5)*(ndtr(2*np.sqrt(2))-ndtr(2.)))**3
    assert mass > 0 and abs((px*pv)**3-mass) < 1e-18
    print(f"Gaussian mass of the three-axis box={mass:.9e}")


if __name__ == "__main__":
    print("Classical 3D flow. Max entry errors vs. complex step or expm, and symplectic form.")
    print("case                  A B C D        q/6     direct        sym")
    central("Newton -1/r", -1, -1)
    central("Coulomb +1/r", 1, -1)
    central("Yukawa -exp(-.7r)/r", -1, -1, .7)
    central("Linear +r", 1, 1)
    central("Power +r^4/8", .125, 4)
    harmonic(1, 1, 3, np.pi, (3, 6))
    harmonic(2, 3, 3, np.pi, (6, 6))
    harmonic(2, 3, 1, np.pi, (6, 2))
    for n in range(4):
        harmonic(2, 3, n, 2*np.pi, (6, n))
    short_time()
    print("\nOne-axis period. Integer digits with local phases exp(2 pi i qx qy / M).")
    for m in (2, 3):
        digit(m)
    extra_root()
    reflection()
    print("PASS. Finite checks only, no continuous entropy limit computed.")
