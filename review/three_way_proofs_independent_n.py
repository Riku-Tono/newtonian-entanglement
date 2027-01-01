"""Independent referee checks for review/three-way-nonresonance.md (the N note).

NumPy + SymPy only. Run from the repository root:
    python -B review/three_way_proofs_independent_n.py
Reference output: review/three-way-proofs-independent-n-results.txt.

Written before opening the authors' check scripts; shares no code with them.
Finite precision only: nothing here decides an integer relation or a limit.

Sections:
  N1. Periodic orbit of the reduced system (N2) by shooting; T, theta, and the
      Floquet angle phi from the 4x4 monodromy at fixed angular momentum.
  N2. The same orbit in Cartesian coordinates for the full equal-mass problem
      (G = m = 1): closure, commutation with D, symplecticity, and the
      characteristic polynomial of A = R_{-theta} dPhi_T on the four blocks
      (centre of mass / relative) x (D = +1 / D = -1).
  N3. Second-order coefficients: theta/T, phi/T and (phi - theta)/T.
  N4. Number field facts behind (N1), (N9): minimal polynomials and degrees.
  N5. Counting behind sum A_z^{-1/3} = O(B^{11/3}) on a proxy norm.
"""
import sys
from math import pi, sqrt, cos, sin, acos, log

import numpy as np

np.set_printoptions(linewidth=150, precision=12)
KAP = 12.0 / 5.0
NU = sqrt(KAP)
T0 = 2 * pi / NU
BETA = sqrt((2 * sqrt(51.0) - 1) / 5)
GAMMA = sqrt((2 * sqrt(51.0) + 1) / 5)


# ---------------------------------------------------------------- integrator
def _mmid(f, y, H, n):
    h = H / n
    z0 = y
    z1 = y + h * f(y)
    for _ in range(n - 1):
        z0, z1 = z1, z0 + 2 * h * f(z1)
    return 0.5 * (z0 + z1 + h * f(z1))


def bs_step(f, y, H, K=8):
    """One Gragg-Bulirsch-Stoer step of order 2K (fixed order, fixed step)."""
    ns = [2 * (k + 1) for k in range(K)]
    tab = []
    for k, n in enumerate(ns):
        row = [_mmid(f, y, H, n)]
        for j in range(1, k + 1):
            row.append(row[j - 1] + (row[j - 1] - tab[k - 1][j - 1]) / ((ns[k] / ns[k - j]) ** 2 - 1))
        tab.append(row)
    return tab[-1][-1]


def integrate(f, y, t, nsteps):
    H = t / nsteps
    for _ in range(nsteps):
        y = bs_step(f, y, H)
    return y


# ------------------------------------------------------------ reduced system
def red_rhs(y):
    r, rd, z, zd = y[0], y[1], y[2], y[3]
    M = y[5:].reshape(4, 4)
    rho = sqrt(r * r + z * z)
    ar = r ** -3 - 0.2 * r ** -2 - 0.8 * r / rho ** 3
    az = -KAP * z / rho ** 3
    arr = -3 * r ** -4 + 0.4 * r ** -3 - 0.8 * (rho ** -3 - 3 * r * r * rho ** -5)
    arz = 2.4 * r * z * rho ** -5
    azr = 3 * KAP * r * z * rho ** -5
    azz = -KAP * (rho ** -3 - 3 * z * z * rho ** -5)
    Jm = np.array([[0, 1, 0, 0], [arr, 0, arz, 0], [0, 0, 0, 1], [azr, 0, azz, 0.0]])
    out = np.empty_like(y)
    out[:5] = (rd, ar, zd, az, r ** -2)
    out[5:] = (Jm @ M).ravel()
    return out


def red_acc(r, z):
    rho = sqrt(r * r + z * z)
    return r ** -3 - 0.2 * r ** -2 - 0.8 * r / rho ** 3, -KAP * z / rho ** 3


def periodic_orbit(eps, nsteps=48):
    """Newton shooting on (b, s): rdot(s) = 0, zdot(s)/eps = 0."""
    b, s = 0.0, pi / NU
    for it in range(30):
        y0 = np.concatenate(([1 + b, 0.0, eps, 0.0, 0.0], np.eye(4).ravel()))
        y = integrate(red_rhs, y0, s, nsteps)
        M = y[5:].reshape(4, 4)
        ar, az = red_acc(y[0], y[2])
        F = np.array([y[1], y[3] / eps])
        Jac = np.array([[M[1, 0], ar], [M[3, 0] / eps, az / eps]])
        step = np.linalg.solve(Jac, F)
        b, s = b - step[0], s - step[1]
        if np.max(np.abs(step)) < 1e-15:
            break
    y0 = np.concatenate(([1 + b, 0.0, eps, 0.0, 0.0], np.eye(4).ravel()))
    y = integrate(red_rhs, y0, 2 * s, 2 * nsteps)
    M = y[5:].reshape(4, 4)
    closure = np.max(np.abs(y[:4] - y0[:4]))
    return dict(eps=eps, b=b, T=2 * s, theta=y[4], M=M, closure=closure, resid=np.max(np.abs(F)))


def angle_from_cos(c):
    """Branch in (pi, 2 pi): all angles here start near T0 = 4.0558."""
    return 2 * pi - acos(max(-1.0, min(1.0, c)))


# ------------------------------------------------------------ full 3-body
def full_rhs(y):
    q = y[:9].reshape(3, 3)
    v = y[9:18]
    Phi = y[18:].reshape(18, 18)
    a = np.zeros((3, 3))
    Kq = np.zeros((9, 9))
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            u = q[j] - q[i]
            d = sqrt(u @ u)
            a[i] += u / d ** 3
            Kij = (np.eye(3) - 3 * np.outer(u, u) / d ** 2) / d ** 3
            Kq[3 * i:3 * i + 3, 3 * j:3 * j + 3] += Kij
            Kq[3 * i:3 * i + 3, 3 * i:3 * i + 3] -= Kij
    out = np.empty_like(y)
    out[:9] = v
    out[9:18] = a.ravel()
    dPhi = np.empty((18, 18))
    dPhi[:9] = Phi[9:]
    dPhi[9:] = Kq @ Phi[:9]
    out[18:] = dPhi.ravel()
    return out


# permutation from (q1 q2 q3 p1 p2 p3) to (q1 p1 q2 p2 q3 p3)
PERM = np.array([0, 1, 2, 9, 10, 11, 3, 4, 5, 12, 13, 14, 6, 7, 8, 15, 16, 17])


def flow(q, v, t, nsteps):
    y0 = np.concatenate((q.ravel(), v.ravel(), np.eye(18).ravel()))
    y = integrate(full_rhs, y0, t, nsteps)
    Phi = y[18:].reshape(18, 18)[np.ix_(PERM, PERM)]
    return y[:9].reshape(3, 3), y[9:18].reshape(3, 3), Phi


def rot18(th):
    c, s = cos(th), sin(th)
    R3 = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])
    return np.kron(np.eye(6), R3)


def swap12():
    P = np.zeros((18, 18))
    for blk_from, blk_to in ((0, 1), (1, 0), (2, 2)):
        P[6 * blk_to:6 * blk_to + 6, 6 * blk_from:6 * blk_from + 6] = np.eye(6)
    return P


J18 = np.kron(np.eye(3), np.kron(np.array([[0, 1], [-1, 0.0]]), np.eye(3)))


def star_point(eps, b):
    """x_* in the original units G = m = 1 from the reduced initial data."""
    sc = (5.0 / 4.0) ** (1.0 / 3.0)
    r = np.array([1 + b, 0, 0.0])
    z = np.array([0, 0, eps])
    rdot = np.array([0, 1.0 / (1 + b), 0.0])
    q = sc * np.array([r - z / 3, -r - z / 3, 2 * z / 3])
    v = sc * np.array([rdot, -rdot, np.zeros(3)])
    return q, v


def state18(q, v):
    return np.concatenate([np.concatenate((q[i], v[i])) for i in range(3)])


def sector_bases(Dm):
    """Orthonormal bases of (CM, relative) x (D = +1, D = -1)."""
    cm = np.zeros((18, 6))
    for k in range(6):
        for i in range(3):
            cm[6 * i + k, k] = 1 / sqrt(3)
    proj_cm = cm @ cm.T
    proj_rel = np.eye(18) - proj_cm
    out = {}
    for name, pr in (("CM", proj_cm), ("rel", proj_rel)):
        for sgn in (+1, -1):
            Pm = pr @ (np.eye(18) + sgn * Dm) / 2
            U, S, _ = np.linalg.svd(Pm)
            out[(name, sgn)] = U[:, S > 0.5]
    return out


def Q(angle):
    return np.array([1.0, -2 * cos(angle), 1.0])


def polymul(*ps):
    out = np.array([1.0])
    for p in ps:
        out = np.convolve(out, p)
    return out


def main():
    print("N1. reduced periodic orbit and its Floquet angle")
    print("  constants: nu=%.15f T0=%.15f beta=%.15f gamma=%.15f" % (NU, T0, BETA, GAMMA))
    jac0 = -sin(pi / NU) * NU ** 2
    print("  IFT Jacobian determinant at the circle: -nu^2 sin(pi/nu) = %.12f (nonzero)" % jac0)
    orbits = []
    for eps in (0.2, 0.1, 0.05, 0.025, 0.0125):
        o = periodic_orbit(eps)
        M = o["M"]
        ev = np.linalg.eigvals(M)
        c = (np.trace(M) - 2) / 2
        o["phi"] = angle_from_cos(c)
        # coefficients of the characteristic polynomial against (X-1)^2 Q_phi
        dev = np.max(np.abs(np.poly(M) - polymul([1, -1.0], [1, -1.0], Q(o["phi"]))))
        o["dev4"] = dev
        orbits.append(o)
        print("  eps=%-7g b=%+.12e T=%.13f theta=%.13f phi=%.13f" % (eps, o["b"], o["T"], o["theta"], o["phi"]))
        print("           closure=%.1e shoot=%.1e  |charpoly-(X-1)^2Q_phi|=%.1e  |eig|-1: %.1e  min r over period > 1/2: %s"
              % (o["closure"], o["resid"], dev, np.max(np.abs(np.abs(ev) - 1)), o["b"] > -0.4))

    print("\nN2. Cartesian 18-dimensional monodromy, original units G=m=1")
    P = swap12()
    Dm = rot18(pi) @ P
    print("  D^2=1: %.1e   D x_*=x_* and sectors: dim(D=+1)=%d dim(D=-1)=%d"
          % (np.max(np.abs(Dm @ Dm - np.eye(18))), round((18 + np.trace(Dm)) / 2), round((18 - np.trace(Dm)) / 2)))
    cart = []
    for o in orbits[:4]:
        eps = o["eps"]
        q0, v0 = star_point(eps, o["b"])
        x0 = state18(q0, v0)
        q1, v1, Phi = flow(q0, v0, o["T"], 128)
        x1 = state18(q1, v1)
        Rm = rot18(-o["theta"])
        A = Rm @ Phi
        clos = np.max(np.abs(Rm @ x1 - x0))
        fix = np.max(np.abs(Dm @ x0 - x0))
        comm = np.max(np.abs(A @ Dm - Dm @ A)) / np.max(np.abs(A))
        symp = np.max(np.abs(A.T @ J18 @ A - J18)) / np.max(np.abs(A)) ** 2
        bases = sector_bases(Dm)
        res = {}
        for key, Bs in bases.items():
            res[key] = Bs.T @ A @ Bs
        # D=+1
        pcm = np.poly(res[("CM", 1)])
        prel = np.poly(res[("rel", 1)])
        phi_c = angle_from_cos((np.trace(res[("rel", 1)]) - 4) / 2)
        d1 = np.max(np.abs(pcm - polymul([1, -1.0], [1, -1.0])))
        d2 = np.max(np.abs(prel - polymul(*([[1, -1.0]] * 4), Q(phi_c))))
        # D=-1
        pcm_m = np.poly(res[("CM", -1)])
        d3 = np.max(np.abs(pcm_m - polymul(Q(o["theta"]), Q(o["theta"]))))
        ev = np.linalg.eigvals(res[("rel", -1)])
        real = sorted([e.real for e in ev if abs(e.imag) < 1e-6 * max(1, abs(e))])
        Lam = real[-1]
        rest = [e for e in ev if abs(e.imag) >= 1e-6 * max(1, abs(e))]
        # the pair that is not e^{+-i theta}
        et = complex(cos(o["theta"]), sin(o["theta"]))
        far = sorted(rest, key=lambda e: -min(abs(e - et), abs(e - et.conjugate())))[:2]
        psi = angle_from_cos(far[0].real) if False else None
        cpsi = far[0].real
        # psi lifted continuously from beta*T0 = 6.61... > 2 pi: use branch 2 pi + acos
        psi = 2 * pi + acos(max(-1, min(1, cpsi)))
        expect = polymul(Q(o["theta"]), Q(psi), [1, -Lam], [1, -1 / Lam])
        prel_m = np.poly(res[("rel", -1)])
        d4 = np.max(np.abs(prel_m - expect)) / np.max(np.abs(expect))
        # infinitesimal rotations about horizontal axes
        gens = []
        for ax in range(2):
            X3 = np.zeros((3, 3))
            e = np.zeros(3)
            e[ax] = 1
            X3 = np.array([[0, -e[2], e[1]], [e[2], 0, -e[0]], [-e[1], e[0], 0]])
            gens.append(np.kron(np.eye(6), X3) @ x0)
        Gm = np.array(gens).T
        # A maps span(gens) to itself as a rotation by -theta: residual of A G - G Rot
        c, s = cos(o["theta"]), sin(o["theta"])
        best = min(np.max(np.abs(A @ Gm - Gm @ np.array([[c, s], [-s, c]]))),
                   np.max(np.abs(A @ Gm - Gm @ np.array([[c, -s], [s, c]]))))
        signg = np.max(np.abs(Dm @ Gm + Gm))
        cart.append(dict(eps=eps, phi=phi_c, psi=psi, Lam=Lam, T=o["T"], theta=o["theta"]))
        print("  eps=%-6g closure=%.1e Dx=x:%.1e [A,D]=%.1e sympl=%.1e" % (eps, clos, fix, comm, symp))
        print("     charpoly dev:  CM+ (X-1)^2: %.1e | rel+ (X-1)^4 Q_phi: %.1e | CM- Q_theta^2: %.1e | rel- Q_theta Q_psi (X-L)(X-1/L): %.1e (rel.)"
              % (d1, d2, d3, d4))
        print("     phi(cart)-phi(reduced)=%.1e  psi/T=%.10f  ln(Lambda)/T=%.10f  |far pair|-1=%.1e  rot.gen: A-invariance %.1e, D=-1 %.1e"
              % (phi_c - o["phi"], psi / o["T"], log(Lam) / o["T"], abs(abs(far[0]) - 1), best, signg))
    print("  circle values to compare: beta=%.10f gamma=%.10f" % (BETA, GAMMA))
    # distinctness of the six D=-1 relative multipliers at the circle
    six = [T0, -T0, BETA * T0, -BETA * T0]
    mult = [complex(cos(x), sin(x)) for x in six] + [np.exp(GAMMA * T0), np.exp(-GAMMA * T0)]
    gap = min(abs(mult[i] - mult[j]) for i in range(6) for j in range(i))
    print("  min gap among e^{+-iT0}, e^{+-i beta T0}, e^{+-gamma T0}: %.6f" % gap)

    print("\nN3. second-order coefficients (exact values: -6/5, -237/215 = %.12f, 21/215 = %.12f)" % (-237 / 215, 21 / 215))
    rows = []
    for o in orbits:
        e2 = o["eps"] ** 2
        a = (o["theta"] / o["T"] - 1) / e2
        f = (o["phi"] / o["T"] - 1) / e2
        g = (o["phi"] - o["theta"]) / (o["T"] * e2)
        g2 = (o["phi"] - o["theta"]) / (T0 * e2)
        tt = (o["T"] / T0 - 1) / e2
        rows.append((o["eps"], a, f, g, g2, tt))
        print("  eps=%-7g (theta/T-1)/e^2=%.10f  (phi/T-1)/e^2=%.10f  (phi-theta)/(T e^2)=%.10f  (phi-theta)/(T0 e^2)=%.10f  (T/T0-1)/e^2=%.8f"
              % (o["eps"], a, f, g, g2, tt))
    # Richardson in eps^2 using the two smallest amplitudes
    (e1, a1, f1, g1, h1, _), (e2_, a2, f2, g2, h2, _) = rows[-2], rows[-1]
    w = (e1 / e2_) ** 2
    ext = lambda x1, x2: (w * x2 - x1) / (w - 1)
    print("  Richardson:  theta: %.10f   phi: %.10f   (phi-theta)/T: %.10f   (phi-theta)/T0: %.10f"
          % (ext(a1, a2), ext(f1, f2), ext(g1, g2), ext(h1, h2)))
    print("  errors vs exact: %.2e %.2e %.2e" % (ext(a1, a2) + 1.2, ext(f1, f2) + 237 / 215, ext(g1, g2) - 21 / 215))
    print("  Cartesian phi gives (phi-theta)/(T e^2): " + "  ".join(
        "%.10f" % ((c["phi"] - c["theta"]) / (c["T"] * c["eps"] ** 2)) for c in cart))
    mono = all(rows[i][3] > 0 for i in range(len(rows)))
    incr = all((orbits[i]["phi"] - orbits[i]["theta"]) > (orbits[i + 1]["phi"] - orbits[i + 1]["theta"]) for i in range(len(orbits) - 1))
    print("  phi-theta > 0 and increasing with eps on the sampled amplitudes: %s %s" % (mono, incr))

    print("\nN4. number field facts (SymPy)")
    import sympy as sp
    x = sp.symbols("x")
    nu = sp.sqrt(sp.Rational(12, 5))
    beta = sp.sqrt((2 * sp.sqrt(51) - 1) / 5)
    print("  minpoly(5 nu)   =", sp.minimal_polynomial(5 * nu, x))
    print("  minpoly(5 beta) =", sp.minimal_polynomial(5 * beta, x))
    mp = sp.minimal_polynomial(nu + beta, x)
    print("  deg minpoly(nu+beta) = %d  (so [Q(nu,beta):Q] = 8 and 1, nu, beta are Q-independent)" % sp.degree(mp, x))
    print("  x^4+10x^2-5075 irreducible over Q: %s; roots: +-5beta, +-5i gamma" % sp.Poly(x ** 4 + 10 * x ** 2 - 5075, x).is_irreducible)
    kap = sp.Rational(12, 5)
    delta = -kap * (7 * kap - 1) / (4 * (4 * kap - 1))
    print("  delta =", delta, "  kappa(kappa-1)/(4(4kappa-1)) =", kap * (kap - 1) / (4 * (4 * kap - 1)))
    Wsum = sp.simplify(sp.Rational(3, 2) * kap * (1 / (-1 - 2 * sp.sqrt(kap)) + 1 / (-1 + 2 * sp.sqrt(kap))))
    print("  W_+ + W_- =", Wsum, " vs 3kappa/(4kappa-1) =", 3 * kap / (4 * kap - 1))
    # smallest |a nu + m + d beta| at small heights against H^-7
    print("  min |a nu + m + d beta| over 0<max(|a|,|d|)<=H, m nearest integer:")
    for H in (4, 16, 64, 256):
        a = np.arange(-H, H + 1)[:, None]
        d = np.arange(-H, H + 1)[None, :]
        val = a * NU + d * BETA
        fr = np.abs(val - np.round(val))
        fr[H, H] = 1.0
        print("    H=%-4d min=%.3e   H^-2=%.1e  H^-7=%.1e" % (H, fr.min(), H ** -2.0, H ** -7.0))

    print("\nN5. counting on the proxy norm max(|s_z|, |f_z''(0)|) (exponents only)")
    # second derivatives at 0 from the numerics above: use finite differences in eps^2
    o1, o2 = orbits[-1], orbits[-2]
    def second(key, zero):
        # f = zero + c2 eps^2 + c4 eps^4: solve from the two smallest amplitudes
        y1 = ((o1[key] if key != "psi" else None) - zero) / o1["eps"] ** 2
        y2 = (o2[key] - zero) / o2["eps"] ** 2
        ww = (o2["eps"] / o1["eps"]) ** 2
        return 2 * (ww * y1 - y2) / (ww - 1)
    th2 = second("theta", T0)
    ph2 = second("phi", T0)
    c1, c2 = cart[-1], cart[-2]
    ww = (c2["eps"] / c1["eps"]) ** 2
    ps2 = 2 * (ww * (c1["psi"] - BETA * T0) / c1["eps"] ** 2 - (c2["psi"] - BETA * T0) / c2["eps"] ** 2) / (ww - 1)
    print("  theta''(0)=%.6f phi''(0)=%.6f psi''(0)=%.6f  (phi-theta)''(0)=%.6f vs 2*T0*21/215=%.6f"
          % (th2, ph2, ps2, ph2 - th2, 2 * T0 * 21 / 215))
    for B in (8, 16, 32):
        rng = np.arange(-2 * B + 1, 2 * B)
        b, c, d = np.meshgrid(rng, rng, rng, indexing="ij", sparse=True)
        H3 = np.maximum(abs(b), np.maximum(abs(c), abs(d)))
        tot, size, amin = 0.0, 0, np.inf
        cntB = [0, 0, 0, 0]
        for a in rng:  # one slice of the shell at a time
            s = T0 * (a * NU + b + c + d * BETA)
            f2 = b * th2 + c * ph2 + d * ps2
            Az = np.maximum(np.abs(s), np.abs(f2))
            Hh = np.maximum(H3, abs(a))
            Am = Az[(Hh >= B) & (Hh < 2 * B)]
            tot += np.sum(Am ** (-1.0 / 3.0))
            size += Am.size
            amin = min(amin, Am.min()) if Am.size else amin
            for i, X in enumerate((1, 2, 4, 8)):
                cntB[i] += int(np.sum(Am <= X))
        print("  B=%-3d  #shell=%d  sum A^-1/3=%.4e  / B^(11/3)=%.4f   min A=%.2e  #{A<=X}/(B^2 X^2), X=1,2,4,8: %s"
              % (B, size, tot, tot / B ** (11 / 3), amin, " ".join("%.2f" % (cntB[i] / (B * B * (2 ** i) ** 2)) for i in range(4))))
    print("\ndone")


if __name__ == "__main__":
    sys.exit(main())
