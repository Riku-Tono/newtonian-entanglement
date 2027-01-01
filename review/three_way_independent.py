"""Independent referee checks for multiscale/three-way.md. NumPy only.

Run from the repository root (takes a few minutes):
    python -B review/three_way_independent.py
Reference output: review/three-way-independent-results.txt.

Shares no code with multiscale/three_way_checks.py. Finite computations only:
nothing here tests the continuum limit, the Newtonian flow or rare-event
probabilities. The minimisation in section 4 is a local search, so its values
are upper bounds on the true minimum.

Sections:
  1. J, the convexity of u -> J(sqrt u), and cheaper-law attempts for (17).
  2. Minimal q from all inequalities (not via the closed formula).
  3. Convex-order comparison used for (16) on a toy seminorm.
  4. A three-party finite-field toy model: the structure of (16) and an
     adversarial test of "sup inside the expectation" as in (14).
  5. The same model with the realised overlap q instead of the nominal one.
"""
import platform
import sys
from math import log, log2, pi, sqrt

import numpy as np

rng = np.random.default_rng(20270102)


# ---------------------------------------------------------------- 1. J
_U = 2 * pi * np.arange(4096) / 4096
_COS = np.cos(_U)


def log_i0(s):
    # ln I0(s) = s + ln mean exp(s(cos u - 1)); no overflow for large s
    return float(s + np.log(np.mean(np.exp(s * (_COS - 1.0)))))


def mean_of_tilt(s):
    # periodic trapezoid rule on 4096 nodes: spectrally accurate for the s used here (s < 5000)
    w = np.exp(s * (_COS - 1.0))
    return float(np.sum(w * _COS) / np.sum(w))


def J(a):
    if a <= 0:
        return 0.0
    if a >= 1:
        return float("inf")
    lo, hi = 0.0, 1.0
    while mean_of_tilt(hi) < a:
        hi *= 2
    for _ in range(70):
        mid = (lo + hi) / 2
        if mean_of_tilt(mid) < a:
            lo = mid
        else:
            hi = mid
    s = (lo + hi) / 2
    return s * a - log_i0(s)


def section1():
    print("== 1. rate J and cost comparisons ==")
    a = 0.5 ** (1 / 6)
    print(f"J(2^(-1/6)) = {J(a):.9f}   (paper: 1.149942815)")
    print(f"J((3/4)^(1/6)) = {J(0.75 ** (1 / 6)):.9f}   (target (1,3/4,1/2))")
    for eps in (0.1, 0.01):
        print(f"J({eps}) / ({eps}^2 + {eps}^4/4) = {J(eps) / (eps**2 + eps**4 / 4):.6f}")
    # convexity of phi(u) = J(sqrt u): second differences
    us = np.linspace(0.0, 0.98, 50)
    phi = np.array([J(sqrt(u)) for u in us])
    d2 = phi[2:] - 2 * phi[1:-1] + phi[:-2]
    print(f"min second difference of J(sqrt u) on [0,0.98]: {d2.min():.3e} (must be >= 0)")
    assert d2.min() > -1e-9
    # (a) unequal biases with the same q = prod a_i^2
    q = 0.5
    best = (float("inf"), None)
    for a1 in np.linspace(0.80, 0.999, 30):
        for a2 in np.linspace(0.80, 0.999, 30):
            a3 = sqrt(q) / (a1 * a2)
            if not 0 < a3 < 0.9995:
                continue
            c = (J(a1) + J(a2) + J(a3)) / 3
            if c < best[0]:
                best = (c, (a1, a2, a3))
    print(f"(a) min over unequal biases, q=0.5: {best[0]:.6f} at {tuple(round(v, 4) for v in best[1])};"
          f" equal gives {J(q ** (1 / 6)):.6f}")
    assert best[0] >= J(q ** (1 / 6)) - 1e-9
    # (b) align only a fraction rho of the labels (e.g. some parents), |m|^2 = rho*a1^2
    u = q ** (1 / 3)
    rows = []
    for rho in (1.0, 0.95, 0.9, 0.85, 0.8):
        a1 = sqrt(u / rho)
        rows.append((rho, rho * J(a1) if a1 < 1 else float("inf")))
    print("(b) fraction rho of labels tilted, same |m_a|^2: "
          + ", ".join(f"rho={r:.2f}: {c:.6f}" for r, c in rows))
    assert all(c >= rows[0][1] - 1e-12 for _, c in rows)
    # (c) two-level tilts inside one particle: t*J(a_hi)+(1-t)*J(a_lo) vs J(sqrt(mean square))
    worst = float("inf")
    for _ in range(2000):
        t, lo_, hi_ = rng.uniform(0, 1), rng.uniform(0, 0.99), rng.uniform(0, 0.99)
        lhs = t * J(hi_) + (1 - t) * J(lo_)
        rhs = J(sqrt(t * hi_**2 + (1 - t) * lo_**2))
        worst = min(worst, lhs - rhs)
    print(f"(c) min of [mixture cost - J(rms)] over 2000 random two-level tilts: {worst:.3e} (>= 0)")
    assert worst > -1e-9


# ---------------------------------------------------------------- 2. geometry
def in_P(y, tol=1e-12):
    y = np.asarray(y)
    return (y.min() >= -tol and y.max() <= 1 + tol
            and all(y[i] <= y.sum() - y[i] + tol for i in range(3)))


def section2():
    print("== 2. minimal q from the full inequality list ==")
    worst = 0.0
    n_in = 0
    for _ in range(3000):
        x = rng.uniform(0, 1, 3)
        d = x.sum() - 2 * x.max()
        # smallest q in (0,1] such that (x-(1-q)e)/q lies in P, by scanning then bisection
        qs = np.linspace(1e-6, 1, 200)
        feas = [in_P((x - (1 - q)) / q) for q in qs]
        if d < 0:
            assert not any(feas)
            continue
        n_in += 1
        k = int(np.argmax(feas))
        assert all(feas[k:])  # feasible set is an upper interval
        lo, hi = (qs[k - 1] if k else 0.0), qs[k]
        for _ in range(50):
            mid = (lo + hi) / 2
            if mid > 0 and in_P((x - (1 - mid)) / mid):
                hi = mid
            else:
                lo = mid
        worst = max(worst, abs(hi - (1 - d)))
    print(f"{n_in} random points of P: max |q_min - (1-d(x))| = {worst:.2e}")
    x = np.array([1, 0.75, 0.5])
    d = x.sum() - 2 * x.max()
    y = (x - d) / (1 - d)
    print(f"x=(1,3/4,1/2): d={d}, q*={1 - d}, y={y}, y in P: {in_P(y)}, d(y)={y.sum() - 2 * y.max():.1e}")
    w12, w13, w23 = (y[0] + y[1] - y[2]) / 2, (y[0] + y[2] - y[1]) / 2, (y[1] + y[2] - y[0]) / 2
    print(f"   digit-pair shares: (12)={w12:.4f}, (13)={w13:.4f}, (23)={w23:.4f}, id={1 - y.sum() / 2:.4f}")


# ---------------------------------------------------------------- 3. comparison
def section3():
    print("== 3. E B(U) <= 4 sqrt(pi) E B(g) on a toy seminorm, adaptive martingale ==")
    n, trials = 24, 2000
    mats = [rng.normal(size=(5, n)) + 1j * rng.normal(size=(5, n)) for _ in range(6)]

    def B(v):
        return max(np.linalg.norm(m @ v) for m in mats)

    # adaptive law with nonzero conditional means: X_k = dir_k * (+1 w.p. 0.8, -1 w.p. 0.2),
    # dir_k chosen from the past to push the currently largest functional.
    # Then m_k = 0.6 dir_k and U_k = X_k - m_k is a martingale difference with |U_k| <= 1.6.
    vals = []
    for _ in range(trials):
        U = np.zeros(n, complex)
        for k in range(n):
            if k:
                g = [m[:, k].conj() @ (m[:, :k] @ U[:k]) for m in mats]
                direction = np.exp(1j * np.angle(max(g, key=abs)))
            else:
                direction = 1.0
            U[k] = direction * ((1 if rng.random() < 0.8 else -1) - 0.6)
        vals.append(B(U))
    eb_u = float(np.mean(vals))
    g = (rng.normal(size=(trials, n)) + 1j * rng.normal(size=(trials, n))) / sqrt(2)
    eb_g = float(np.mean([B(v) for v in g]))
    print(f"E B(U) (adaptive directions) = {eb_u:.4f},  E B(g) = {eb_g:.4f},"
          f"  ratio = {eb_u / eb_g:.3f}  (bound 4 sqrt(pi) = {4 * sqrt(pi):.3f})")
    assert eb_u <= 4 * sqrt(pi) * eb_g


# ---------------------------------------------------------------- 4. toy model
class Toy:
    """psi[y] = p^{-3/2} X1[x1] X2[x2] X3[x3],  x = A y mod p,  y in F_p^3.

    A and A^{-1} have no zero entry mod p: the analogue of the invertibility of all
    nine back-propagated blocks used for (15).
    """

    def __init__(self, p):
        self.p = p
        A = np.array([[1, 1, 1], [1, 2, 4], [1, 3, 9]])
        y = np.indices((p, p, p)).reshape(3, -1)
        self.x = (A @ y) % p                      # shape (3, p^3), C-order in y
        assert np.unique(self.x, axis=1).shape[1] == p**3
        inv = np.round(np.linalg.inv(A) * round(np.linalg.det(A))).astype(int)  # adjugate
        assert np.all(A % p != 0) and np.all(inv % p != 0)
        # design with no cross term between y3 and (y1,y2): sum_i c_i i^2 = sum_i c_i i^3 = 0
        c = np.array([18, -9, 2])
        Q = (A.T * c) @ A
        assert Q[0, 2] % p == 0 and Q[1, 2] % p == 0 and Q[0, 1] % p != 0
        k = np.arange(p)
        self.design = np.exp(2j * pi * ((c[:, None] * k * k) % p) / p)   # shape (3,p)

    def state(self, X):
        x = self.x
        return (X[0][x[0]] * X[1][x[1]] * X[2][x[2]]).reshape((self.p,) * 3) / self.p**1.5

    def cut(self, psi, i):
        return np.moveaxis(psi, i, 0).reshape(self.p, -1)

    def coeffs(self, X):
        psi = self.state(X)
        psi = psi / np.linalg.norm(psi)
        out = []
        for i in range(3):
            m = self.cut(psi, i)
            lam = np.linalg.eigvalsh(m @ m.conj().T)
            lam = lam[lam > 1e-14]
            out.append(float(-(lam * np.log2(lam)).sum() / log2(self.p)))
        return np.array(out)

    # minimise the entropy of particle 3 over the phases of particles 2 and 3, X1 fixed
    def s3_and_grad(self, X1, th):
        p = self.p
        X = [X1, np.exp(1j * th[:p]), np.exp(1j * th[p:])]
        psi = self.state(X)
        M = self.cut(psi, 2)                        # rows y3, columns (y1,y2)
        rho = M @ M.conj().T
        lam, V = np.linalg.eigh(rho)
        lam = np.clip(lam, 1e-300, None)
        S = float(-(lam * np.log(lam)).sum())
        Lg = (V * np.log(lam)) @ V.conj().T
        G = Lg @ M
        W = (M * G.conj())                           # shape (p, p^2): index (y3; y1,y2)
        W = np.moveaxis(W.reshape(p, p, p), 0, 2).reshape(-1)   # back to C-order (y1,y2,y3)
        im = W.imag
        g2 = 2 * np.bincount(self.x[1], weights=im, minlength=p)
        g3 = 2 * np.bincount(self.x[2], weights=im, minlength=p)
        return S, np.concatenate([g2, g3])

    def minimise_s3(self, X1, th0, iters=400):
        th = th0.copy()
        S, g = self.s3_and_grad(X1, th)
        step = 1.0
        for _ in range(iters):
            improved = False
            for _ in range(12):
                cand = th - step * g
                S2, g2 = self.s3_and_grad(X1, cand)
                if S2 < S - 1e-12:
                    th, S, g, improved = cand, S2, g2, True
                    step *= 1.6
                    break
                step *= 0.5
            if not improved:
                break
        return S / log(self.p)


def tilt_sample(a, size):
    # von Mises angles with mean resultant a
    lo, hi = 0.0, 1.0
    while mean_of_tilt(hi) < a:
        hi *= 2
    for _ in range(60):
        mid = (lo + hi) / 2
        if mean_of_tilt(mid) < a:
            lo = mid
        else:
            hi = mid
    return rng.vonmises(0.0, (lo + hi) / 2, size)


def h2(q):
    return 0.0 if q in (0, 1) else -(q * log2(q) + (1 - q) * log2(1 - q))


def section4(primes_tilt, primes_adv):
    print("== 4. finite-field three-party toy model ==")
    for p in primes_tilt:
        toy = Toy(p)
        d = toy.coeffs(toy.design)
        k = np.arange(p)
        generic = [np.exp(2j * pi * ((c * k * k) % p) / p) for c in (1, 1, 1)]
        print(f"p={p}: design -> {np.round(d, 6)}, generic quadratic -> {np.round(toy.coeffs(generic), 6)}")
        uni = np.mean([toy.coeffs(np.exp(2j * pi * rng.random((3, p)))) for _ in range(5)], axis=0)
        print(f"   independent uniform phases (5 draws): mean C = {np.round(uni, 4)}")
        for q in (0.25, 0.5, 0.75):
            a = q ** (1 / 6)
            runs = []
            for _ in range(5):
                X = toy.design * np.exp(1j * tilt_sample(a, (3, p)))
                runs.append(toy.coeffs(X))
            m = np.mean(runs, axis=0)
            refined = (1 - q) + h2(q) / log2(p)
            print(f"   tilt a=q^(1/6), q={q}: mean C = {np.round(m, 4)};"
                  f" (16) predicts (1,1,{1 - q:.3f}); with the h2(q)/log2 p term: {refined:.4f}")
        # unequal biases: only the product matters
        q = 0.5
        a1, a2 = 0.97, 0.80
        a3 = sqrt(q) / (a1 * a2)
        runs = [toy.coeffs(toy.design * np.exp(1j * np.stack(
            [tilt_sample(a1, p), tilt_sample(a2, p), tilt_sample(a3, p)]))) for _ in range(5)]
        print(f"   unequal biases ({a1},{a2},{a3:.4f}), prod a_i^2 = 0.5: mean C = {np.round(np.mean(runs, axis=0), 4)}")
        # X2 tied to X1 (no independence across particles), X1 uniform: q = 0
        runs = []
        for _ in range(5):
            X1 = np.exp(2j * pi * rng.random(p))
            runs.append(toy.coeffs([X1, toy.design[1] * X1.conj(), toy.design[2]]))
        print(f"   X1 uniform, X2 = design*conj(X1), X3 = design: mean C = {np.round(np.mean(runs, axis=0), 4)}")
    print("-- adversarial: X1 uniform, then minimise S3 over all phases of particles 2 and 3 --")
    for p in primes_adv:
        toy = Toy(p)
        best = []
        draws, n_random, iters = (3, 3, 300) if p <= 61 else (2, 1, 150)
        for _ in range(draws):
            X1 = np.exp(2j * pi * rng.random(p))
            starts = [np.concatenate([np.angle(toy.design[1]), np.angle(toy.design[2])])]
            starts += [2 * pi * rng.random(2 * p) for _ in range(n_random)]
            best.append(min(toy.minimise_s3(X1, s, iters) for s in starts))
        sanity = toy.minimise_s3(toy.design[0], np.concatenate(
            [np.angle(toy.design[1]), np.angle(toy.design[2])]) + 0.3 * rng.normal(size=2 * p), iters)
        print(f"p={p}: min S3/log p found = {np.round(best, 4)} ({draws} draws of X1);"
              f" same optimiser with X1 = design, perturbed start: {sanity:.4f}")
        sys.stdout.flush()


def section5(primes):
    """C3 against (1-q) + h2(q)/log2 p, with q the realised product of squared overlaps."""
    global rng
    rng = np.random.default_rng(20270102)
    print("== 5. toy model with the realised q = prod_i |<design_i, X_i>/p|^2 (12 draws each) ==")
    cases = (("equal a=q^(1/6), q=0.5", (0.5 ** (1 / 6),) * 3),
             ("unequal (0.97,0.80,0.9112)", (0.97, 0.80, sqrt(0.5) / (0.97 * 0.80))),
             ("equal, q=0.25", (0.25 ** (1 / 6),) * 3),
             ("equal, q=0.75", (0.75 ** (1 / 6),) * 3))
    for p in primes:
        toy = Toy(p)
        for label, biases in cases:
            dev_asym, dev_ref, c12 = [], [], []
            for _ in range(12):
                X = toy.design * np.exp(1j * np.stack([tilt_sample(a, p) for a in biases]))
                q_real = float(np.prod(np.abs(np.mean(X * toy.design.conj(), axis=1)) ** 2))
                c = toy.coeffs(X)
                dev_asym.append(c[2] - (1 - q_real))
                dev_ref.append(c[2] - ((1 - q_real) + h2(q_real) / log2(p)))
                c12.append(min(c[0], c[1]))
            print(f"p={p:3d} {label:28s}: C3-(1-q) = {np.mean(dev_asym):+.4f}"
                  f" | C3-[(1-q)+h2(q)/log2 p]: mean {np.mean(dev_ref):+.4f},"
                  f" max abs {np.max(np.abs(dev_ref)):.4f} | min(C1,C2) >= {min(c12):.4f}")
        sys.stdout.flush()


if __name__ == "__main__":
    print(f"Python {platform.python_version()}, NumPy {np.__version__}."
          " Seed 20270102 for sections 1-4, reseeded with the same value for section 5.")
    section1()
    section2()
    section3()
    section4(primes_tilt=(31, 61, 101), primes_adv=(31, 61, 101))
    section5(primes=(61, 101, 151))
    print("DONE (finite checks only)")
