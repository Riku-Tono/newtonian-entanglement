"""Continuous Weyl-purity quadrature and symbolic checks for the two supplements.

Run without -O with NumPy and SymPy. No files are written. The test quadratic
maps are exact linear position changes, not Newtonian time evolution.
"""
import os
if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
import sympy as sy


def packets(x, packet, h):
    """Unnormalized superposition of normalized D_h(u,v) g_0."""
    return (np.pi*h)**(-0.25) * sum(
        c*np.exp((-(x-u)**2/2 + 1j*v*(x-u/2))/h) for u, v, c in packet
    )


def chi(q, p, packet, h):
    """Weyl overlap, including both Weyl cocycles."""
    return sum(
        np.conj(c)*d*np.exp(
            -((q+w-u)**2 + (p+y-v)**2)/(4*h)
            + 0.5j*(p*w-q*y + u*(p+y)-v*(q+w))/h)
        for u, v, c in packet for w, y, d in packet
    )


def direct(B, inputs, h, n):
    # y=B x on positions. Form the actual wave function in output coordinates.
    nodes, weights = np.polynomial.hermite.hermgauss(n)
    y = np.stack(np.meshgrid(*(np.sqrt(h)*nodes,)*3, indexing="ij"))
    x = np.linalg.solve(B, y.reshape(3, -1))
    wave = np.prod([packets(x[j], f, h) for j, f in enumerate(inputs)], axis=0)
    wave = wave.reshape(n, n, n)/np.sqrt(abs(np.linalg.det(B)))
    w = np.sqrt(np.sqrt(h)*weights*np.exp(nodes**2))
    wave *= w[:, None, None]*w[None, :, None]*w[None, None, :]
    purities = []
    for i in range(3):
        mat = np.moveaxis(wave, i, 0).reshape(n, -1)
        rho = mat @ mat.conj().T
        purities.append(np.vdot(rho, rho).real)
    return np.array(purities)


def weyl(B, inputs, h, n, wrong=False):
    # The blocks in the pulled-back displacement have entries
    # (B^{-1})_{bi} and B_{ib}. Reversing the propagation is a negative test.
    nodes, weights = np.polynomial.hermite.hermgauss(n)
    W = weights*np.exp(nodes**2)
    qmap, pmap = np.linalg.inv(B), B.T
    if wrong:
        qmap, pmap = B, np.linalg.inv(B).T
    assert np.all(np.abs(qmap*pmap) > 1e-5)
    values = []
    for Q, P in zip(qmap.T, pmap.T):
        sq = np.sqrt(2*h/(Q @ Q))
        sp = np.sqrt(2*h/(P @ P))
        q, p = sq*nodes[:, None], sp*nodes[None, :]
        factors = [abs(chi(a*q, b*p, f, h))**2
                   for a, b, f in zip(Q, P, inputs)]
        values.append(sq*sp*(W @ np.prod(factors, axis=0) @ W)/(2*np.pi*h))
    return np.array(values)


def check_purity():
    rng = np.random.default_rng(421573)
    h = .37
    base = np.array([[1., .23, -.28], [-.18, .91, .16], [.28, -.24, 1.07]])
    errors, controls = [], []
    for a in range(3):
        # A tensor product over the three spatial axes. For each axis one
        # partner takes conjugate coefficients and the other picks one packet.
        left, right, reverse = np.ones((3, 3))
        for axis in range(3):
            B = base + .012*rng.normal(size=(3, 3))
            g = (rng.normal(size=3)+1j*rng.normal(size=3))/np.sqrt(6)
            coeffs = [g, g.conj(), np.eye(3)[np.argmax(abs(g))]]
            inputs = []
            for b in range(3):
                c = coeffs[(b-a) % 3]
                u, v = rng.uniform(-.65, .65, size=(2, 3))
                packet = list(zip(u, v, c))
                norm = np.sqrt(chi(0., 0., packet, h).real)
                # Keep a known nonunit scale. Do not divide rho by its trace.
                inputs.append([(x, y, z*(1+.04*(b+1))/norm) for x, y, z in packet])
            left *= direct(B, inputs, h, 36)
            right *= weyl(B, inputs, h, 36)
            reverse *= weyl(B, inputs, h, 36, wrong=True)
        errors.extend(abs(left-right))
        controls.extend(abs(left-reverse))
    print(f"P3 quadrature: 9 input/output pairs, maximum error {max(errors):.3e}")
    print(f"Negative control using F in place of its inverse: max {max(controls):.3e}")
    assert max(errors) < 2e-10 and max(controls) > 1e-3

def check_exponential_moment():
    """Finite Weyl system, exact complex-Gaussian mgf at each displacement."""
    rng = np.random.default_rng(34721)
    tested = 0
    ratios = []
    for n, D in [(5, 3), (11, 7), (17, 12)]:
        E = rng.normal(size=(n, D))+1j*rng.normal(size=(n, D))
        E /= np.linalg.norm(E, axis=0)
        assert np.linalg.norm(E, ord=2) <= 2
        s = np.sqrt(D*np.log(np.e*D))/8
        mass = np.zeros(2)
        hs2 = 0.
        for q in range(n):
            for p in range(n):
                moved = np.exp(2j*np.pi*p*np.arange(n)/n)[:, None]*np.roll(E, q, axis=0)
                H = E.conj().T @ moved
                hs2 += np.vdot(H, H).real/n
                for j, K in enumerate([(H+H.conj().T)/2, (H-H.conj().T)/(2j)]):
                    t = s*np.linalg.eigvalsh(K)/D
                    plus, minus = [(-u-np.log1p(-u)).sum() for u in (t, -t)]
                    assert max(plus, minus) <= s**2*np.vdot(H, H).real/D**2+1e-14
                    mass[j] += (np.expm1(plus)+np.expm1(minus))/(2*n)
                    tested += 1
        assert abs(hs2-D*D) < 1e-10
        ratios.extend(mass/(s*s*np.exp(4*s*s/D)))
    assert max(ratios) < 1
    print(f"P4/P5 finite Weyl test: {tested} Hermitian parts, max integrated ratio {max(ratios):.6f}")


def check_direct_sum():
    rng = np.random.default_rng(519)
    n = 3
    worst = 0.
    for _ in range(12):
        blocks = rng.standard_normal((n, n, n, 3, 4)) + 1j*rng.standard_normal((n, n, n, 3, 4))
        fourth = (np.linalg.svd(blocks, compute_uv=False)**4).sum(axis=-1)
        # Let both partners pick a common most favorable pair of parents.
        b, c = np.unravel_index(np.argmax(fourth.sum(axis=0)), (n, n))
        p, q = np.eye(n)[b], np.eye(n)[c]
        for _ in range(2):
            weights = np.broadcast_to(p[:, None]*q[None, :]/np.sqrt(n), fourth.shape)
            mats = (weights[..., None, None]*blocks).reshape(-1, 3, 4)
            direct_sum = np.zeros((len(mats)*3, len(mats)*4), complex)
            for j, mat in enumerate(mats):
                direct_sum[3*j:3*j+3, 4*j:4*j+4] = mat
            s = np.linalg.svd(direct_sum, compute_uv=False)
            lhs, rhs = sum(s**4), np.sum(weights**4*fourth)
            worst = max(worst, abs(lhs-rhs)/rhs)
            assert lhs <= fourth.max(axis=(1, 2)).sum()/n**2 + 1e-10
            for r in [1, 4, 19, 81]:
                assert np.sum(s[:r]**2)**2 <= r*lhs + 1e-10
            p, q = rng.random((2, n))
            p, q = p/np.linalg.norm(p), q/np.linalg.norm(q)
    assert worst < 1e-12
    print(f"P7 tagged direct sum: 24 tests, max relative fourth-power error {worst:.3e}")


def check_circle():
    # Form the Cartesian generator in rotating position and rotating inertial
    # velocity coordinates from the three pair forces, then restrict by parity.
    mu = sy.Rational(4, 5)
    kappa = 3*mu
    radii = [1, -1, 0]
    K = sy.zeros(9)
    for a in range(3):
        for b in range(3):
            if a == b:
                continue
            block = mu*sy.diag(-2, 1, 1)/abs(radii[a]-radii[b])**3
            I, J = slice(3*a, 3*a+3), slice(3*b, 3*b+3)
            K[I, I] -= block
            K[I, J] += block
    rot = sy.kronecker_product(sy.eye(3), sy.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]]))
    M = (-rot).row_join(sy.eye(9)).col_join(K.row_join(-rot))
    swap = sy.eye(3)[[1, 0, 2], :]
    D = sy.kronecker_product(sy.eye(2), swap, sy.diag(-1, -1, 1))
    assert D*M == M*D
    x = sy.Symbol("x")
    target = {1: x**4*(x*x+1)*(x*x+kappa),
              -1: (x*x+1)**3*(x**4+(2-kappa)*x*x+(1+2*kappa)*(1-kappa))}
    for sign in (1, -1):
        S = sy.Matrix.hstack(*(D-sign*sy.eye(18)).nullspace())
        A = (S.T*S).inv()*S.T*M*S
        assert S*A == M*S
        char = A.charpoly(x).as_expr()
        assert sy.expand(char-target[sign]) == 0
        print(f"N3 circle generator, parity {sign:+d}, dim {A.rows}: {sy.factor(char)}")
    beta2 = (2*sy.sqrt(51)-1)/5
    gamma2 = (2*sy.sqrt(51)+1)/5
    assert sy.expand(target[-1] - (x*x+1)**3*(x*x+beta2)*(x*x-gamma2)) == 0
    assert sy.expand(25**2*beta2**2+10*25*beta2-5075) == 0


def check_splitting():
    # Recompute the variational coefficients from the potential instead
    # of substituting the proposed value of the frequency difference.
    r, z = sy.symbols("r z", positive=True)
    k = sy.Rational(12, 5)
    nu = sy.sqrt(k)
    V = 1/(2*r**2)-1/(5*r)-4/(5*sy.sqrt(r*r+z*z))
    ar, az = -V.diff(r), -3*V.diff(z)

    def at0(expr):
        return sy.simplify(expr.subs({r: 1, z: 0}))

    radial = -at0(ar.diff(r))
    vertical = -at0(az.diff(z))
    assert (at0(ar), at0(az), radial, vertical) == (0, 0, 1, k)
    U0 = at0(ar.diff(z, 2))/(4*radial)
    U2 = at0(ar.diff(z, 2))/(4*(radial-4*k))
    assert U0 == k/4 and U2 == k/(4*(1-4*k))
    mean_diag = at0(ar.diff(r, 2))*U0 + at0(ar.diff(r, z, z))/4
    y_forcing = at0(az.diff(r, z))
    x_coupling = at0(ar.diff(z, z))
    assert y_forcing == 3*k and x_coupling == k
    W = sy.simplify(sum(y_forcing/2/(vertical-(1+s*nu)**2) for s in (1, -1)))
    delta = sy.simplify(-(mean_diag+x_coupling*W/2)/2)
    theta2 = -2*U0
    assert W == 3*k/(4*k-1)
    assert delta == -sy.Rational(237, 215) and delta-theta2 == sy.Rational(21, 215)
    print(f"N4/N5: U0={U0}, U2={U2}, Wsum={W}, phi2={delta}, theta2={theta2}, gap={delta-theta2}")
    print("N9: (5 beta)^4 + 10 (5 beta)^2 - 5075 = 0")


if __name__ == "__main__":
    check_purity()
    check_exponential_moment()
    check_direct_sum()
    check_circle()
    check_splitting()
    print("PASS. Finite tests only. No inference of all-order nonresonance from sampled angles.")
