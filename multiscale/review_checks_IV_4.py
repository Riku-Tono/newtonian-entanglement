"""Independent finite checks for the review of Part IV, Appendix 4 (harmonic-return.md).

Finite algebra, Gaussian closed forms and short-time geometry only.
Nothing here proves the continuum lower bound 13/12.

Run in this folder:  python -B review_checks_IV_4.py   (no -O: asserts are the checks)
"""
import os
from fractions import Fraction
from math import factorial

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import expm

SEED = 20270101
ORDER = 10


# ---------------------------------------------------------------- 1. K_u, eq. (10)-(11)
def s_mul(a, b):
    out = [Fraction(0)]*ORDER
    for i, ai in enumerate(a):
        if ai:
            for j in range(ORDER-i):
                out[i+j] += ai*b[j]
    return out


def s_inv(a):
    out = [Fraction(0)]*ORDER
    out[0] = 1/a[0]
    for n in range(1, ORDER):
        out[n] = -sum(a[k]*out[n-k] for k in range(1, n+1))/a[0]
    return out


def s_add(*terms):
    return [sum(t[i] for t in terms) for i in range(ORDER)]


def s_scale(c, a):
    return [Fraction(c)*x for x in a]


def closed_k(u, om):
    """Reviewer's closed form of K_u = B_u A_u^(-1) for one axis."""
    th = om*u
    s, c = np.sin(th), np.cos(th)
    den = 2+2*c+th*s
    return np.array([[th*s, (2*s-2*th*c)/om], [-2*om*s, -th*s]])/den


def manuscript_k(u, om):
    """Literal definitions of section 4: backward free and oscillator flows."""
    s, c = np.sin(om*u), np.cos(om*u)
    free = np.array([[1, -u], [0, 1]])
    osc = np.array([[c, -s/om], [om*s, c]])
    a, b = (free+osc)/2, (free-osc)/2
    return a, b, b @ np.linalg.inv(a)


def generator(om):
    k = om**2/2
    return np.array([[0, 1, 0, 0], [-k, 0, k, 0], [0, 0, 0, 1], [k, 0, -k, 0.]])


def check_flow():
    print("1. K_u (eqs. 9-11). theta = omega*u. Exact rational Taylor coefficients.")
    theta = [Fraction(0)]*ORDER
    theta[1] = Fraction(1)
    sin = [Fraction((-1)**(n//2), factorial(n)) if n % 2 else Fraction(0)
           for n in range(ORDER)]
    cos = [Fraction((-1)**(n//2), factorial(n)) if n % 2 == 0 else Fraction(0)
           for n in range(ORDER)]
    two = [Fraction(2)]+[Fraction(0)]*(ORDER-1)
    inv_den = s_inv(s_add(two, s_scale(2, cos), s_mul(theta, sin)))
    a = s_mul(s_scale(-2, sin), inv_den)                     # a(u)/omega
    k11 = s_mul(s_mul(theta, sin), inv_den)
    k12 = s_mul(s_add(s_scale(2, sin), s_scale(-2, s_mul(theta, cos))), inv_den)
    b = s_add(k12, s_scale(Fraction(-1, 2), s_mul(theta, k11)))   # omega*b(u)
    det = s_add(s_scale(-1, s_mul(k11, k11)), s_scale(-1, s_mul(k12, a)))
    assert a[0] == 0 and a[1] == Fraction(-1, 2) and a[2] == 0
    assert b[:3] == [0, 0, 0] and b[3] == Fraction(1, 24) and b[4] == 0
    assert det[:4] == [0, 0, 0, 0] and det[4] == Fraction(1, 48) and det[5] == 0
    assert k11 == s_scale(Fraction(-1, 2), s_mul(theta, a))       # K11 = -u K21/2
    assert det[:ORDER-1] == s_scale(-1, s_mul(a, b))[:ORDER-1]    # det K = -a b
    print(f"   a/omega   = {a[1]} th + {a[3]} th^3 + {a[5]} th^5 + ...")
    print(f"   omega*b   = {b[3]} th^3 + {b[5]} th^5 + {b[7]} th^7 + ...")
    print(f"   det K     = {det[4]} th^4 + {det[6]} th^6 + ...")
    worst = 0.
    for om in (.8, 1., 1.7):
        for u in (.4, .1, .02, -.07):
            a_m, b_m, k_m = manuscript_k(u, om)
            back = expm(-u*generator(om))
            worst = max(worst, abs(k_m-closed_k(u, om)).max(),
                        abs(back[:2, :2]-a_m).max(), abs(back[2:, :2]-b_m).max())
            th = om*u
            assert abs(np.linalg.det(a_m)-(2+2*np.cos(th)+th*np.sin(th))/4) < 1e-14
    assert worst < 1e-13
    print(f"   manuscript K_u vs closed form vs blocks of exp(-uG): max error {worst:.1e}")


# ---------------------------------------------------------------- 2. eq. (9), Gaussians
def check_purity_identity():
    # One axis per particle, R=(x1,p1,x2,p2). Pure Gaussian with covariance (h/2) S S^T.
    # Left: purity of the first reduced state after the forward flow exp(uG).
    # Right: |det A_u|^(-1) * int F(x, K_u x) dx/(2 pi h) with F = |<Phi,D(x)xD(y)Phi>|^2.
    print("\n2. Eq. (9) on entangled two-mode Gaussians (forward flow vs backward K_u).")
    print("      h   omega       u    purity(flow)   purity(eq. 9)    rel. error")
    rng = np.random.default_rng(SEED)
    j2 = np.array([[0, 1], [-1, 0.]])
    jj = np.kron(np.eye(2), j2)
    worst = 0.
    for h, om, u in ((.05, 1., .3), (.01, .8, .12), (.002, 1.7, .05), (.01, 1., 1.3),
                     (.02, 1.3, 2.9)):
        sym = rng.normal(size=(4, 4))
        s0 = expm(jj @ (sym+sym.T)*.35)
        assert abs(s0.T @ jj @ s0-jj).max() < 1e-10
        sigma = h/2*s0 @ s0.T
        flow = expm(u*generator(om))
        left = h/(2*np.sqrt(np.linalg.det((flow @ sigma @ flow.T)[:2, :2])))
        a_m, _, k_m = manuscript_k(u, om)
        embed = jj @ np.vstack((np.eye(2), k_m))       # (q,p) -> (p,-q) on each particle
        quad = embed.T @ sigma @ embed/h**2
        right = 1/(2*h*abs(np.linalg.det(a_m))*np.sqrt(np.linalg.det(quad)))
        worst = max(worst, abs(right/left-1))
        print(f"  {h:5.3f} {om:7.2f} {u:7.2f} {left:15.8e} {right:15.8e} {abs(right/left-1):13.1e}")
    assert worst < 1e-9


# ---------------------------------------------------------------- 3. Lemma 1, finite Weyl
def weyl_table(n):
    """D(q,p)psi(x) = zeta^(p(x-q/2)) psi(x-q) on Z/n, n odd. Label z = q*n+p."""
    half, x = (n+1)//2, np.arange(n)
    ops = np.empty((n, n, n, n), complex)
    for q in range(n):
        shift = np.roll(np.eye(n), q, axis=0)
        for p in range(n):
            ops[q, p] = np.exp(2j*np.pi*((p*(x-half*q)) % n)/n)[:, None]*shift
    return ops.reshape(n*n, n, n)


def check_lemma1():
    n = 13
    print(f"\n3. Lemma 1 on Z/{n}. Measure = counting/n. All {n*n} centers x0 and y0.")
    print("   Errors: Tr(T_y D(x)), eq. (7), cross-ambiguity identity, self-duality of F.")
    print("   Ratios: (local x-mass)/(maxQ1*H), (local H-mass)/(m*maxQ2), (joint)/(m*maxQ1*maxQ2).")
    print("   case                  r   m   mass   trace    eq.(7)    cross     dual   first  second   joint")
    rng = np.random.default_rng(SEED+1)
    d = weyl_table(n)
    eye = np.eye(n)
    gram = np.einsum("zab,wab->zw", d.conj(), d)
    assert abs(gram-n*np.eye(n*n)).max() < 1e-10            # Tr(D(z)^* D(w)) = n delta
    dist = np.minimum(np.arange(n), n-np.arange(n))
    g = np.exp(-np.pi*dist**2/n)
    g /= np.linalg.norm(g)
    gz = d @ g
    assert abs(gz.T @ gz.conj()/n-eye).max() < 1e-12        # resolution of the identity
    win = abs(gz.conj() @ g)**2
    q, p = np.divmod(np.arange(n*n), n)
    minus = ((q[None, :]-q[:, None]) % n)*n+(p[None, :]-p[:, None]) % n   # [x0,x]: x-x0
    plus = ((q[None, :]+q[:, None]) % n)*n+(p[None, :]+p[:, None]) % n    # [y0,z]: z+y0
    wmat = win[minus]
    assert abs(wmat.sum(axis=1)/n-1).max() < 1e-12

    def unit(v):
        return v/np.linalg.norm(v)

    def rand_vec():
        return unit(rng.normal(size=n)+1j*rng.normal(size=n))

    x = np.arange(n)
    kick = np.exp(2j*np.pi*np.outer(x, x)/n)
    fourier = np.exp(2j*np.pi*np.outer(x, x)/n)/np.sqrt(n)
    skew = .8**x
    skew /= skew.sum()
    rand = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    cases = [
        ("random, no cut", unit(rand), 10**6),
        ("random, cut 1/r", unit(rand), 20),
        ("random, cut 1/r", unit(rand), 8),
        ("kicked product", np.outer(rand_vec(), rand_vec())*kick, 10**6),
        ("kicked product, cut", np.outer(rand_vec(), rand_vec())*kick, 20),
        ("max. entangled", eye/np.sqrt(n), n),
        ("position x momentum", (eye*np.sqrt(skew)) @ fourier, 10**6),
        ("product", np.outer(rand_vec(), rand_vec()), 1),
    ]
    for name, phi, r in cases:
        left, sv, right = np.linalg.svd(phi)
        keep = sv**2 >= 1/r-1e-12
        a, b, lam = left[:, keep], right[keep].T, sv[keep]**2
        m, mass = len(lam), lam.sum()
        c = a*np.sqrt(lam)
        cut = c @ b.T
        amp = np.einsum("xbd,ybd->xy", np.einsum("ab,xac,cd->xbd", cut.conj(), d, cut), d)
        mat = np.einsum("ai,yab,bj->yij", b.conj(), d, b)
        t = np.einsum("ai,yji,bj->yab", c, mat, c.conj())           # C M(y)^T C^*
        tr_err = abs(np.einsum("yab,xba->xy", t, d)-amp).max()
        f = abs(amp)**2
        hy = np.einsum("i,yij->y", lam, abs(mat)**2)
        q1 = abs(gz.conj() @ a)**2 @ lam
        q2 = abs(gz.conj() @ b)**2 @ lam
        qb = abs(gz.conj() @ b)**2
        assert abs(f.sum()/n**2-mass**2) < 1e-10                    # total mass ||Phi||^4
        # Two-particle symplectic Fourier transform of F equals F (used in (8)).
        f4 = f.reshape(n, n, n, n)                                  # [q1,p1,q2,p2]
        dual = np.fft.ifft(np.fft.fft(f4, axis=1), axis=0)*n
        dual = np.fft.ifft(np.fft.fft(dual, axis=3), axis=2)*n
        dual_err = abs(dual.transpose(1, 0, 3, 2)/n**2-f4).max()
        local = wmat @ f/n                                          # [x0,y]
        id7 = 0.
        for x0 in (0, 31, 100):
            inner = np.einsum("zyb,zb->zy", np.einsum("za,yab->zyb", gz.conj(), t),
                              gz @ d[x0].T)
            id7 = max(id7, abs(np.sum(abs(inner)**2, axis=0)/n-local[x0]).max())
        bound1 = q1.max()*hy
        assert np.all(local <= bound1[None, :]+1e-12)
        ok = bound1 > 1e-9
        first = (local[:, ok]/bound1[None, ok]).max()
        lhs2 = (wmat @ abs(mat).reshape(n*n, m*m)**2/n).reshape(n*n, m, m)
        rhs2 = np.einsum("yzi,zj->yij", qb[plus], qb)/n
        cross = abs(lhs2-rhs2).max()
        hmass = wmat @ hy/n
        assert np.all(hmass <= m*q2.max()+1e-12)
        joint = wmat @ f @ wmat.T/n**2
        assert np.all(joint <= m*q1.max()*q2.max()+1e-12)
        assert max(tr_err, id7, cross, dual_err) < 1e-11
        print(f"   {name:20s} {min(r, 999):3d} {m:3d} {mass:6.4f} {tr_err:8.1e} {id7:8.1e}"
              f" {cross:8.1e} {dual_err:8.1e} {first:7.4f} {hmass.max()/(m*q2.max()):7.4f}"
              f" {joint.max()/(m*q1.max()*q2.max()):7.4f}")


# ---------------------------------------------------------------- 4. fast band geometry
def check_geometry():
    # Three axes, x=(q,p) stored as rows. P is the momentum cut-off (C_1 L in the text).
    print("\n4. Fast band (section 5.2), 200 samples per row, P = momentum cut-off.")
    print("   (16): |y2|/(Dv) range and max |y1+u y2/2|/(P D^3);")
    print("   (18): max |I_y| v/(P D^2) and max preimage curve length / P, y fixed;")
    print("   (19): min speed of <Y2,-q/|q|> / (omega^2 v), and max time measure / (8w/(omega^2 v)).")
    print("   Each row has v >= 8 D P. Expected: |I_y| <= (8/3)/(1-DP/v), length = O(1), speed >= 1/4.")
    print("   omega      D      v  DP/v   |y2|/(Dv)      resid   |I_y|   length   speed    time")
    rng = np.random.default_rng(SEED+2)
    pmax, w = 3., 1e-8
    for om, big_d, v in ((1., .02, 1.), (1., .01, .5), (1.7, .005, .25), (.8, .005, 2.),
                         (1.7, .0025, .06), (1., .0025, .06), (1., .000625, .015)):
        assert v >= 8*big_d*pmax
        grid = np.linspace(big_d, 2*big_d, 4001)
        kk = np.array([closed_k(u, om) for u in grid])
        a_u, b_u = kk[:, 1, 0], kk[:, 0, 1]+grid*kk[:, 1, 1]/2
        stats = np.zeros(7)
        stats[0] = stats[5] = np.inf
        for _ in range(200):
            qdir, pdir = rng.normal(size=3), rng.normal(size=3)
            qv = qdir/np.linalg.norm(qdir)*rng.uniform(v, 2*v)
            pv = pdir/np.linalg.norm(pdir)*rng.uniform(0, pmax)
            xv = np.stack((qv, pv))
            u0 = rng.uniform(big_d, 2*big_d)
            k0 = closed_k(u0, om)
            y = k0 @ xv
            a0, b0 = k0[1, 0], k0[0, 1]+u0*k0[1, 1]/2
            assert abs(y[1]-a0*(qv+u0*pv/2)).max() < 1e-13*v
            assert abs(y[0]+u0*y[1]/2-b0*pv).max() < 1e-13*v
            ratio = np.linalg.norm(y[1])/(big_d*v)
            stats[0], stats[1] = min(stats[0], ratio), max(stats[1], ratio)
            stats[2] = max(stats[2], np.linalg.norm(y[0]+u0*y[1]/2)/(pmax*big_d**3))
            # Preimage curve of the fixed y: K_u^(-1) y = (q0(u), p0(u)), eq. (11).
            p0 = (y[0][None, :]+grid[:, None]*y[1][None, :]/2)/b_u[:, None]
            q0 = y[1][None, :]/a_u[:, None]-grid[:, None]*p0/2
            allowed = np.flatnonzero(np.linalg.norm(p0, axis=1) <= pmax)
            assert len(allowed) and np.all(np.diff(allowed) == 1)      # one interval
            stats[3] = max(stats[3], len(allowed)*(grid[1]-grid[0])*v/(pmax*big_d**2))
            steps = np.diff(np.hstack((q0, p0))[allowed], axis=0)
            stats[4] = max(stats[4], np.linalg.norm(steps, axis=1).sum()/pmax)
            # Speed of the output momentum along -q/|q| over the whole band, x fixed.
            along = a_u*((qv+grid[:, None]*pv/2) @ (-qv/np.linalg.norm(qv)))
            stats[5] = min(stats[5], np.diff(along).min()/(grid[1]-grid[0])/(om**2*v))
            # Time set {u: |K_u x - y| <= w} (Euclidean). If the speed is >= omega^2 v/4,
            # it lies within 4w/(omega^2 v) of u0 and has measure <= 8w/(omega^2 v).
            half = 4*w/(om**2*v)
            local = np.linspace(max(big_d, u0-1.5*half), min(2*big_d, u0+1.5*half), 6001)
            inside = np.array([np.linalg.norm(closed_k(u, om) @ xv-y) <= w for u in local])
            assert not inside[np.abs(local-u0) > half].any()
            far = np.abs(grid-u0) > half
            assert np.linalg.norm(kk[far] @ xv-y, axis=(1, 2)).min() > w
            stats[6] = max(stats[6], inside.sum()*(local[1]-local[0])/(2*half))
        print(f"   {om:5.2f} {big_d:8.6f} {v:6.3f} {big_d*pmax/v:5.3f}  {stats[0]:5.3f}-{stats[1]:5.3f}"
              f" {stats[2]:10.4f} {stats[3]:7.3f} {stats[4]:8.3f} {stats[5]:7.3f} {stats[6]:7.3f}")
        assert .2*om**2 < stats[0] and stats[1] < 2.2*om**2 and stats[2] < .36*om**2
        assert stats[3] < (8/3)/(1-big_d*pmax/v)*1.02 and stats[4] < 8
        assert stats[5] > .25 and stats[6] <= 1


# ---------------------------------------------------------------- 5. (22), sections 7-8
def check_rank_inequalities():
    print("\n5. Rank inequalities: (22), the Ky Fan triangle inequality of section 8,")
    print("   and the entropy step of section 7. 200 random instances each.")
    rng = np.random.default_rng(SEED+3)
    n, worst = 12, np.zeros(3)
    for _ in range(200):
        terms = [rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)) for _ in range(5)]
        terms = [t/np.linalg.norm(t)*rng.uniform(.2, 1) for t in terms]
        xi = terms[0]
        sigma = xi @ xi.conj().T
        rank = int(rng.integers(1, n))
        basis = np.linalg.qr(rng.normal(size=(n, rank))+1j*rng.normal(size=(n, rank)))[0]
        top = np.sort(np.linalg.eigvalsh(sigma))[::-1][:rank].sum()
        bound = np.sqrt(rank*np.linalg.norm(sigma)**2)
        worst[0] = max(worst[0], np.linalg.norm(basis.conj().T @ xi)**2/bound, top/bound)

        def ky_fan(mat):
            return (np.linalg.svd(mat, compute_uv=False)[:rank]**2).sum()
        total = ky_fan(sum(terms))
        worst[1] = max(worst[1], np.sqrt(total)/sum(np.sqrt(ky_fan(t)) for t in terms))
        worst[2] = max(worst[2], total/(len(terms)*sum(ky_fan(t) for t in terms)))
        # Section 7: S >= beta*L*(1 - mass of eigenvalues above h^beta).
        mu = rng.dirichlet(np.full(200, rng.uniform(.05, 2)))
        cut = 2.**(-rng.uniform(2, 9))
        entropy = -(mu[mu > 0]*np.log2(mu[mu > 0])).sum()
        assert entropy >= np.log2(1/cut)*(1-mu[mu > cut].sum())-1e-12
        assert (mu > cut).sum() < 1/cut
    assert np.all(worst <= 1+1e-12)
    print(f"   max ratios: (22) {worst[0]:.4f}, sqrt(M_R) triangle {worst[1]:.4f},"
          f" M_R(sum) <= N sum M_R {worst[2]:.4f}")


# ---------------------------------------------------------------- 6. exponents
def check_exponents():
    print("\n6. Exponents (rational arithmetic). U=h^(1/6), delta=U^3, D=U h^k.")
    u, delta = Fraction(1, 6), Fraction(1, 2)
    # Fast band, v=1: r h^3 * N_y * N_x * time, with (U/D) powers 7, 18, 1.
    fast = 3+(-7*u)+(-delta)+(1-u)
    slow = 3-3*u
    assert fast == Fraction(13, 6) and slow == Fraction(5, 2)
    assert 7+18+1 == 26 and 3+18 == 21
    print(f"   (20): h^{fast} (U/D)^26.  (15): h^{slow} (U/D)^21.")
    print(f"   (23): r^(1/2) h^{fast/4} (U/D)^{Fraction(26, 4)}.  Threshold alpha < {fast/2}.")
    print("   (24)-(25) with kappa = min(1/200, (13-12a)/180), eta = min(1/500, (13-12a)/400):")
    print("     alpha     kappa   near-pair exp.  band exp.       eta")
    for alpha in (Fraction(0), Fraction(1, 2), Fraction(9, 10), Fraction(1), Fraction(21, 20),
                  Fraction(129, 120)):
        kappa = min(Fraction(1, 200), (13-12*alpha)/180)
        band = (Fraction(13, 6)-2*alpha-26*kappa)/4
        eta = min(Fraction(1, 500), (13-12*alpha)/400)
        assert 0 < kappa < Fraction(1, 100) and kappa < (Fraction(13, 6)-2*alpha)/26
        assert band >= kappa and 0 < eta < kappa/2
        print(f"   {str(alpha):>7} {str(kappa):>9} {str(kappa):>16} {str(band):>10} {str(eta):>9}")
    for i in range(1, 130):                                    # all alpha = i/120 < 13/12
        alpha = Fraction(i, 120)
        kappa = min(Fraction(1, 200), (13-12*alpha)/180)
        assert (Fraction(13, 6)-2*alpha-26*kappa)/4 >= kappa > 2*min(Fraction(1, 500), (13-12*alpha)/400) > 0
    # Dyadic band weights of (24): sum (D/U)(U/D)^(13/2) <= 2 (U/D_min)^(11/2).
    for levels in (1, 5, 40):
        total = sum(2.**(-j)*2.**(6.5*j) for j in range(1, levels+1))
        assert total <= 2*2.**(5.5*levels)
    for s in (Fraction(1), Fraction(3), Fraction(3, 2)):
        a = Fraction(1, 2)-s/6
        assert 1-2*a == s/3 and 3*(1-2*a) == s                 # hhat = h^(s/3), hhat^3 = h^s
        assert 6*(Fraction(1, 2)-a) == s                       # fine cells per coarse cell
        print(f"   s={s}: a={a}, hhat=h^{s/3}, corollary bound {Fraction(13, 12)*s/3}")


if __name__ == "__main__":
    print("Reviewer's finite checks for Appendix 4. These do not prove the continuum bound.")
    check_flow()
    check_purity_identity()
    check_lemma1()
    check_geometry()
    check_rank_inequalities()
    check_exponents()
    print("\nAll assertions passed.")
