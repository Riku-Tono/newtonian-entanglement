"""Short-time harmonic geometry, finite Weyl algebra and power checks."""
import os
from fractions import Fraction

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from harmonic_gram_checks import weyl
from harmonic_midpoint_checks import flow_ratio


def check_inverse():
    # K and dK come from the matrix exponential of the two-particle flow.
    # The derivative of K(u)^(-1)y is taken with y fixed at K(u0)x.
    print("K=B(-u) A(-u)^(-1), x=(q,p), y=K(u)x, v=|q|.")
    print("Limits of det(K)/u^4, s_min(K)/|u|^3, |y1+u*y2/2|/(|p||u|^3),")
    print(" -<q,y2'>/v^2, u^2 |(K^(-1))' y|/v: w^4/48, w^2/24, w^2/24, w^2/2, 6.")
    print("   w           u       det/u^4     s_min/|u|^3      residual      speed     inverse")
    q = np.array([.7, -.2, .5])
    p = np.array([.3, .8, -.6])
    x, v = np.stack((q, p)), np.linalg.norm(q)
    for w, sign in ((.8, -1), (1., 1), (1.7, 1)):
        expected = np.array([w**4/48, w**2/24, w**2/24, w**2/2, 6.])
        previous = None
        for j in range(4, 10):
            u = sign*2.**(-j)
            k, dk = flow_ratio(u, w)
            y, dy = k @ x, dk @ x
            dback = -np.linalg.solve(k, dy)
            det = np.linalg.det(k)
            small = np.linalg.svd(k, compute_uv=False)[-1]
            residual = np.linalg.norm(y[0]+(u/2)*y[1])/np.linalg.norm(p)
            assert abs(k[0, 0]+u*k[1, 0]/2) < 1e-14
            assert abs(np.trace(k)) < 1e-14
            assert np.max(abs(np.linalg.solve(k, y)-x)) < 1e-9
            inv = np.linalg.inv(k)
            scales = np.array([[u*u, u], [u**3, u*u]])
            assert np.max(abs(inv*scales))*w**2 < 26
            power_data = np.array([det, small, residual, -q@dy[1]/v**2,
                                   np.linalg.norm(dback)/v])
            ratios = power_data*abs(u)**np.array([-4, -3, -3, 0, 2])
            if j >= 8:
                orders = np.log2(previous/power_data)
                assert np.max(abs(orders-[4, 3, 3, 0, -2])) < .03
                assert np.max(abs(ratios/expected-1)) < .02
            print(f"{w:4.1f} {u:11.7f} {ratios[0]:13.8f} {ratios[1]:15.8f}"
                  f" {ratios[2]:13.8f} {ratios[3]:10.6f} {ratios[4]:11.6f}")
            previous = power_data


def random_basis(rng, n):
    return np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))[0]


def check_weyl():
    # On Z/n use counting measure divided by n for the n^2 displacement labels.
    # Phi is a Schmidt truncation, without renormalizing the retained terms.
    n = 17
    print("\nFinite Weyl, n=17, seed=20270101. All n^2 x and y; three centers.")
    print("r is the inverse eigenvalue threshold. m is the number of retained terms.")
    print("   r   m   mass   max(trace err)  max(local err)   local/bound   overlap/bound")
    rng = np.random.default_rng(20270101)
    eye = np.eye(n)
    labels = np.array([(i, j) for i in range(n) for j in range(n)])
    d = np.array([np.column_stack([weyl(col, i, j) for col in eye])
                  for i, j in labels])
    g = np.exp(-np.pi*np.minimum(np.arange(n), n-np.arange(n))**2/n)
    g /= np.linalg.norm(g)
    gz = d @ g
    assert np.allclose(gz.T @ gz.conj()/n, eye, atol=1e-12)
    window = abs(gz @ g)**2
    weights = .7**np.arange(n)
    weights /= weights.sum()
    u, v = random_basis(rng, n), random_basis(rng, n)
    for r in (4, 11, 31):
        lam = weights[weights >= 1/r]
        m, mass = len(lam), lam.sum()
        a, b = u[:, :m], v[:, :m]
        phi = (a*np.sqrt(lam)) @ b.T
        raw = d @ phi
        # Literal bipartite amplitude <Phi,(D_x tensor D_y)Phi>.
        direct = np.einsum("ij,xik,yjk->xy", phi.conj(), raw, d, optimize=True)
        compressed = b.conj().T @ d @ b
        c = a*np.sqrt(lam)
        t = c @ compressed.swapaxes(1, 2) @ c.conj().T
        trace = np.einsum("yij,xji->xy", t, d)
        tr_err = np.max(abs(trace-direct))
        assert tr_err < 1e-12
        qa = np.max(abs(gz.conj() @ a)**2 @ lam)
        qb = np.max(abs(gz.conj() @ b)**2 @ lam)
        f = np.einsum("i,yij,j->y", lam, abs(compressed)**2, lam)
        row_bound = qa*np.einsum("i,yij->y", lam, abs(compressed)**2)
        assert np.all(row_bound <= qa*r*f+1e-12)
        loc_err, local_ratio = 0., 0.
        for center in (0, 26, 139):
            diff = (labels-labels[center]) % n
            w = window[diff[:, 0]*n+diff[:, 1]]/n
            lhs = w @ abs(trace)**2
            hdiag = np.einsum("zi,yij,zj->zy", gz.conj(), t @ d[center], gz,
                              optimize=True)
            rhs = np.sum(abs(hdiag)**2, axis=0)/n
            loc_err = max(loc_err, np.max(abs(lhs-rhs)))
            assert loc_err < 1e-12
            assert np.all(lhs <= row_bound+1e-12)
            assert w @ f <= qb*mass+1e-12
            assert w @ lhs <= r*qa*qb*mass+1e-12
            local_ratio = max(local_ratio, np.max(lhs/row_bound))
        # Independent rank/purity inequality with a non-product comparison state.
        target = phi+.02*random_basis(rng, n)
        target /= np.linalg.norm(target)
        purity = np.linalg.norm(target @ target.conj().T)**2
        overlap_ratio = abs(np.vdot(target, phi))**2/(mass*np.sqrt(m*purity))
        assert overlap_ratio <= 1+1e-12
        print(f"{r:4d} {m:3d} {mass:6.4f} {tr_err:16.3e} {loc_err:15.3e}"
              f" {local_ratio:13.6f} {overlap_ratio:15.6f}")


def check_powers():
    # Exponents of h, without the inverse Schmidt threshold r.
    u, delta = Fraction(1, 6), Fraction(1, 2)
    assert delta == 3*u
    print("\nExact h exponents. U=h^(1/6), delta=U^3, v=h^b.")
    print("    b    y cover    x cover   time fraction    averaged purity / r")
    for b in (Fraction(0), u/3, u/2, u):
        y_cover = 3*(u+b-delta)+(2*u+b-delta)
        x_cover = -delta
        time_fraction = 1-u-b
        power = 3+y_cover+x_cover+time_fraction
        assert power == 2+u+3*b
        print(f"{str(b):>5} {str(y_cover):>10} {str(x_cover):>10}"
              f" {str(time_fraction):>15} {str(power):>24}")
    slow = 3+3*(2*u-delta)
    assert slow == 2+3*u
    threshold = (2+u)/2
    assert threshold == Fraction(13, 12)
    print(f"Slow part: {slow}. Squared-overlap bound r*h^{threshold}.")
    # A conservative dyadic extension. V=U*h^k. Use V^3 balls in y,
    # and cover each h/V^3 neighborhood in x by O((U/V)^18) delta balls.
    for k in (Fraction(1, 1000), Fraction(1, 800), Fraction(1, 600)):
        w = u+k
        big = 3-7*w-delta-18*k+1-w
        small = 3-3*w-18*k
        assert big == 2+u-26*k and small == slow-21*k and small >= big
    print("Conservative V=U*h^k cover: fast exponent 13/6-26k, slow 5/2-21k.")


if __name__ == "__main__":
    print("Finite checks only. These do not establish a continuum entropy limit.")
    check_inverse()
    check_weyl()
    check_powers()
