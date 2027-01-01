"""Independent referee checks for review/three-way-purity.md (the P note).

NumPy only. Run from the repository root (a few minutes):
    python -B review/three_way_proofs_independent_p.py
Reference output: review/three-way-proofs-independent-p-results.txt.

First written before opening the authors' check scripts; shares no code with them.
Changed afterwards: chi on the grid is evaluated in closed form (the quadrature-only
version ran for more than an hour), and the fixed-time samples use standard Gaussian
parents so that Delta_h is reported for the distribution of the notes.
Finite computations only: nothing here tests h -> 0, the expectation of a
supremum over all partners, or the true (non-quadratic) three-body propagator.

Sections:
  P1. Newtonian variational equation at short time: orders and signs of the
      four cross blocks, determinants, the nine blocks of F^{-1} at t = 1,
      A_bi = -J F_ib^T J, and the similarity conjugation.
  P2. (P2)-(P3) by two unrelated routes: a truncated Fock-space evolution of
      non-orthogonal packet superpositions under a quadratic Hamiltonian, and
      the displacement integral with A_bi = (F^{-1})_bi. chi is evaluated in
      closed form on the grid and compared with position-space quadrature at
      random points. Wrong index conventions are evaluated as controls.
  P3. (P4)-(P5) for a non-orthogonal packet family with one degree of freedom:
      exact Gaussian expectations from the eigenvalues of Re H and Im H.
  P4. Direct sum: purity, and what fails when one particle cannot read the
      parent triple.
  P5. Scalar facts used in (P5), (P8), (P9).
"""
import sys
from math import pi, sqrt, log, log2, exp, cosh

import numpy as np

np.set_printoptions(linewidth=150, precision=6, suppress=True)


# ------------------------------------------------------------------ P1
def _mmid(f, y, H, n):
    h = H / n
    z0 = y
    z1 = y + h * f(y)
    for _ in range(n - 1):
        z0, z1 = z1, z0 + 2 * h * f(z1)
    return 0.5 * (z0 + z1 + h * f(z1))


def bs_step(f, y, H, K=8):
    ns = [2 * (k + 1) for k in range(K)]
    tab = []
    for k, n in enumerate(ns):
        row = [_mmid(f, y, H, n)]
        for j in range(1, k + 1):
            row.append(row[j - 1] + (row[j - 1] - tab[k - 1][j - 1]) / ((ns[k] / ns[k - j]) ** 2 - 1))
        tab.append(row)
    return tab[-1][-1]


def newton_rhs(y):
    q = y[:9].reshape(3, 3)
    Phi = y[18:].reshape(18, 18)
    a = np.zeros((3, 3))
    Kq = np.zeros((9, 9))
    for i in range(3):
        for j in range(3):
            if i != j:
                u = q[j] - q[i]
                d = sqrt(u @ u)
                a[i] += u / d ** 3
                Kij = (np.eye(3) - 3 * np.outer(u, u) / d ** 2) / d ** 3
                Kq[3 * i:3 * i + 3, 3 * j:3 * j + 3] += Kij
                Kq[3 * i:3 * i + 3, 3 * i:3 * i + 3] -= Kij
    out = np.empty_like(y)
    out[:9] = y[9:18]
    out[9:18] = a.ravel()
    dPhi = np.empty((18, 18))
    dPhi[:9] = Phi[9:]
    dPhi[9:] = Kq @ Phi[:9]
    out[18:] = dPhi.ravel()
    return out


PERM = np.array([0, 1, 2, 9, 10, 11, 3, 4, 5, 12, 13, 14, 6, 7, 8, 15, 16, 17])
J6 = np.kron(np.array([[0, 1], [-1, 0.0]]), np.eye(3))
J18 = np.kron(np.eye(3), J6)


def newton_flow(q, v, t, nsteps):
    y = np.concatenate((q.ravel(), v.ravel(), np.eye(18).ravel()))
    H = t / nsteps
    for _ in range(nsteps):
        y = bs_step(newton_rhs, y, H)
    return y[:9].reshape(3, 3), y[9:18].reshape(3, 3), y[18:].reshape(18, 18)[np.ix_(PERM, PERM)]


def energy(q, v):
    e = 0.5 * np.sum(v * v)
    for i in range(3):
        for j in range(i):
            e -= 1 / np.linalg.norm(q[i] - q[j])
    return e


def blk(F, i, b):
    return F[6 * i:6 * i + 6, 6 * b:6 * b + 6]


def section_p1():
    print("P1. short-time blocks of the Newtonian variational equation")
    rng = np.random.default_rng(20270102)
    q = rng.normal(size=(3, 3)) * 1.5
    v = rng.normal(size=(3, 3)) * 0.7
    for u in (0.02, 0.01, 0.005):
        _, _, F = newton_flow(q, v, u, 4)
        worst = worst_self = 0.0
        detratio = []
        for i in range(3):
            for b in range(3):
                B = blk(F, i, b)
                if i == b:
                    worst_self = max(worst_self, np.max(np.abs(B - np.eye(6))) / u)
                    continue
                w = q[i] - q[b]
                d = np.linalg.norm(w)
                K = (np.eye(3) - 3 * np.outer(w, w) / d ** 2) / d ** 3
                lead = [[u * u * K / 2, u ** 3 * K / 6], [u * K, u * u * K / 2]]
                for a_ in range(2):
                    for c_ in range(2):
                        sub = B[3 * a_:3 * a_ + 3, 3 * c_:3 * c_ + 3]
                        worst = max(worst, np.max(np.abs(sub - lead[a_][c_])) / np.max(np.abs(lead[a_][c_])))
                detratio.append(np.linalg.det(B) / (u ** 12 * (1 / 12) ** 3 * 4 / d ** 18))
        print("  u=%-6g  max rel. error of the four leading cross terms: %.3e (should be O(u));  det F_ib/(u^12 12^-3 4 r^-18): min %.4f max %.4f;  max|self block - I_6| = %.2f u"
              % (u, worst, min(detratio), max(detratio), worst_self))
    print("  2x2 factor det = 1/4-1/6 = %.6f;  K eigenvalues * r^3 = %s"
          % (np.linalg.det(np.array([[.5, 1 / 6], [1, .5]])), np.round(np.linalg.eigvalsh(np.eye(3) - 3 * np.outer([1, 0, 0], [1, 0, 0])), 6)))

    print("  fixed time t = 1, parents drawn from the standard Gaussian N(0, I_6) per particle (six samples, 1600 steps):")
    logs = []
    for trial in range(6):
        q = rng.normal(size=(3, 3))
        v = rng.normal(size=(3, 3))
        q1, v1, F = newton_flow(q, v, 1.0, 1600)
        dE = abs(energy(q1, v1) - energy(q, v))
        Fi = np.linalg.inv(F)
        symp = np.max(np.abs(F.T @ J18 @ F - J18)) / np.max(np.abs(F)) ** 2
        res = max(np.max(np.abs(blk(Fi, b_, i) + J6 @ blk(F, i, b_).T @ J6)) for i in range(3) for b_ in range(3)) / np.max(np.abs(F))
        dets = np.array([[np.linalg.det(blk(F, i, b_)) for b_ in range(3)] for i in range(3)])   # det A_bi = det F_ib
        self_min = np.min(np.abs(np.diag(dets)))
        cross = np.abs(dets[~np.eye(3, dtype=bool)])
        delta = max(1.0, 1 / np.min(np.abs(dets)))
        logs.append(np.log2(delta))
        dmin = min(np.linalg.norm(q[i] - q[j]) for i in range(3) for j in range(i))
        print("    sample %d: dE=%.0e sympl(rel)=%.0e |(F^-1)_bi + J F_ib^T J|(rel)=%.0e  min initial distance %.2f  min|det| self %.2e, cross %.2e..%.2e   Delta=%.1e  log2 Delta=%.1f"
              % (trial, dE, symp, res, dmin, self_min, cross.min(), cross.max(), delta, np.log2(delta)))
    print("    log2 Delta over the samples: min %.1f, median %.1f, max %.1f.  'Delta_h <= L' needs L >= Delta; (P9) itself only needs ln Delta = o(L)"
          % (min(logs), float(np.median(logs)), max(logs)))
    # similarity conjugation
    q = rng.normal(size=(3, 3)) * 2.0
    v = rng.normal(size=(3, 3)) * 0.5
    R, t = 1.7, 1.0
    u = t / R ** 1.5
    _, _, Fu = newton_flow(q, v, u, 300)
    _, _, Ft = newton_flow(R * q, v / sqrt(R), t, 300)
    Bm = np.kron(np.eye(3), np.diag([t / u] * 3 + [1.0] * 3))
    print("  similarity: |F_t(S_R z) - B F_u(z) B^-1| / |F| = %.1e  (block determinants are conjugation invariant)"
          % (np.max(np.abs(Ft - Bm @ Fu @ np.linalg.inv(Bm))) / np.max(np.abs(Ft))))
    # one-particle identification of two triples that differ in one parent of particle 2
    qb = q.copy()
    qb[1] += rng.normal(size=3) * 0.3
    qa1, va1, _ = newton_flow(q, v, 1.0, 300)
    qb1, vb1, _ = newton_flow(qb, v, 1.0, 300)
    print("  one-particle outputs of two triples sharing parents 1 and 3: |difference| per particle = %s"
          % np.round(np.sqrt(np.sum((qa1 - qb1) ** 2 + (va1 - vb1) ** 2, axis=1)), 4))


# ------------------------------------------------------------------ P2
NF = 40  # Fock cutoff per mode
SQ = np.sqrt(np.arange(1, NF))


def lower(psi, ax):
    psi = np.moveaxis(psi, ax, 0)
    out = np.zeros_like(psi)
    out[:-1] = psi[1:] * SQ.reshape((-1,) + (1,) * (psi.ndim - 1))
    return np.moveaxis(out, 0, ax)


def raise_(psi, ax):
    psi = np.moveaxis(psi, ax, 0)
    out = np.zeros_like(psi)
    out[1:] = psi[:-1] * SQ.reshape((-1,) + (1,) * (psi.ndim - 1))
    return np.moveaxis(out, 0, ax)


def xi_op(psi, k):
    """xi = (x1, p1, x2, p2, x3, p3), hbar = 1, a = (x + i p)/sqrt 2."""
    ax = k // 2
    lo, up = lower(psi, ax), raise_(psi, ax)
    return (lo + up) / sqrt(2) if k % 2 == 0 else -1j * (lo - up) / sqrt(2)


def ham(psi, M):
    xs = [xi_op(psi, k) for k in range(6)]
    out = np.zeros_like(psi)
    for j in range(6):
        acc = sum(M[j, k] * xs[k] for k in range(6))
        out += xi_op(acc, j)
    return 0.5 * out


def evolve(psi, M, t, nsteps, order=24):
    dt = t / nsteps
    for _ in range(nsteps):
        term = psi
        acc = psi.copy()
        for n in range(1, order + 1):
            term = ham(term, M) * (-1j * dt / n)
            acc += term
        psi = acc
    return psi


def coherent(q, p):
    al = (q + 1j * p) / sqrt(2)
    v = np.zeros(NF, complex)
    v[0] = exp(-abs(al) ** 2 / 2)
    for n in range(1, NF):
        v[n] = v[n - 1] * al / sqrt(n)
    return v


def expm(A):
    n = max(0, int(np.ceil(np.log2(max(1e-16, np.linalg.norm(A, 2))))) + 4)
    B = A / 2 ** n
    out = np.eye(len(A))
    term = np.eye(len(A))
    for k in range(1, 30):
        term = term @ B / k
        out = out + term
    for _ in range(n):
        out = out @ out
    return out


XG = np.linspace(-16, 16, 641)
DX = XG[1] - XG[0]


def wave(cs, zs, x):
    """sum_j c_j (D(z_j) g_0)(x) with (D(q,p) f)(x) = e^{ip(x-q/2)} f(x-q)."""
    out = np.zeros(np.shape(x), complex)
    for c, (q, p) in zip(cs, zs):
        out += c * np.exp(1j * p * (x - q / 2)) * pi ** -0.25 * np.exp(-(x - q) ** 2 / 2)
    return out


def chi(cs, zs, W):
    """chi_f(w) = <f, D(w) f> by quadrature, for an array W of shape (m, 2)."""
    out = np.empty(len(W), complex)
    fbar = np.conj(wave(cs, zs, XG))
    for s in range(0, len(W), 4000):
        w = W[s:s + 4000]
        qq, pp = w[:, :1], w[:, 1:]
        shifted = wave(cs, zs, XG[None, :] - qq)
        out[s:s + 4000] = np.sum(fbar[None, :] * np.exp(1j * pp * (XG[None, :] - qq / 2)) * shifted, axis=1) * DX
    return out


def _sig(a, b):
    return a[..., 1] * b[..., 0] - b[..., 1] * a[..., 0]


def chi_closed(cs, zs, W):
    """chi_f(w) from <D(z_j) g0, D(w) D(z_k) g0> = exp(i s(w,z_k)/2 - i s(z_j,w+z_k)/2 - |w+z_k-z_j|^2/4)."""
    zs = np.asarray(zs, float)
    cs = np.asarray(cs, complex)
    out = np.zeros(len(W), complex)
    for j in range(len(cs)):
        for k in range(len(cs)):
            d = W + zs[k] - zs[j]
            ph = _sig(W, zs[k]) / 2 - _sig(zs[j], W + zs[k]) / 2
            out += np.conj(cs[j]) * cs[k] * np.exp(1j * ph - np.sum(d * d, -1) / 4)
    return out


def purity_integral(inputs, mats, ygrid_half=11.0, step=0.05):
    """int prod_b |chi_b(A_b z)|^2 dz/(2 pi); substitute y = A_ref z for the best conditioned block."""
    conds = [np.linalg.cond(A) for A in mats]
    ref = int(np.argmin(conds))
    Ainv = np.linalg.inv(mats[ref])
    g = np.arange(-ygrid_half, ygrid_half + step / 2, step)
    Y = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    Zp = Y @ Ainv.T
    val = np.ones(len(Y))
    for (cs, zs), A in zip(inputs, mats):
        val *= np.abs(chi_closed(cs, zs, Zp @ A.T)) ** 2
    return np.sum(val) * step * step / (2 * pi) / abs(np.linalg.det(mats[ref]))


def section_p2():
    print("\nP2. one-triple purity: truncated Fock evolution against the displacement integral (hbar = 1, 1 d.o.f. per particle)")
    J = np.kron(np.eye(3), np.array([[0, 1], [-1, 0.0]]))
    for seed, tfin, amp in ((7, 2.0, 0.35), (11, 1.4, 0.45)):
        rng = np.random.default_rng(seed)
        S = rng.normal(size=(6, 6))
        M = np.eye(6) + amp * (S + S.T) / np.linalg.norm(S + S.T, 2)
        F = expm(tfin * J @ M)
        Fi = np.linalg.inv(F)
        inputs = []
        vecs = []
        for b in range(3):
            zs = rng.uniform(-1.1, 1.1, size=(2, 2))
            cs = rng.normal(size=2) + 1j * rng.normal(size=2)
            cs /= 1.5
            inputs.append((cs, zs))
            vecs.append(sum(c * coherent(q, p) for c, (q, p) in zip(cs, zs)))
        # check the two descriptions of the input agree: norms
        n_fock = [np.vdot(v, v).real for v in vecs]
        n_pos = [np.sum(np.abs(wave(cs, zs, XG)) ** 2) * DX for cs, zs in inputs]
        Wt = rng.uniform(-6, 6, size=(300, 2))
        chi_err = max(np.max(np.abs(chi(cs, zs, Wt) - chi_closed(cs, zs, Wt))) for cs, zs in inputs)
        psi = np.einsum("a,b,c->abc", *vecs)
        out = evolve(psi, M, tfin, int(round(tfin * 100)))
        leak = max(np.sum(np.abs(np.take(out, range(NF - 4, NF), axis=ax)) ** 2) for ax in range(3))
        norm_drift = abs(np.vdot(out, out).real - np.prod(n_fock))
        # classical check: <xi> evolves with F
        def mean_xi(st):
            return np.array([np.vdot(st, xi_op(st, k)).real for k in range(6)]) / np.vdot(st, st).real
        cls = np.max(np.abs(mean_xi(out) - F @ mean_xi(psi)))
        print("  seed %d, t=%.1f: input norms Fock/position agree to %.1e; chi closed form vs quadrature (300 points) %.1e; norm drift %.1e; top-4-level leak %.1e; <xi>_t - F<xi>_0 = %.1e; cond(F)=%.1f"
              % (seed, tfin, max(abs(a - b) for a, b in zip(n_fock, n_pos)), chi_err, norm_drift, leak, cls, np.linalg.cond(F)))
        for i in range(3):
            mat = np.moveaxis(out, i, 0).reshape(NF, -1)
            rho = mat @ mat.conj().T
            direct = np.sum(np.abs(rho) ** 2)
            b2 = lambda X, r, c: X[2 * r:2 * r + 2, 2 * c:2 * c + 2]
            variants = {
                "(F^-1)_bi [P3]": [b2(Fi, b, i) for b in range(3)],
                "(F^-1)_ib": [b2(Fi, i, b) for b in range(3)],
                "F_ib": [b2(F, i, b) for b in range(3)],
                "F_bi": [b2(F, b, i) for b in range(3)],
                "F_ib^T": [b2(F, i, b).T for b in range(3)],
            }
            vals = {k: purity_integral(inputs, m) for k, m in variants.items()}
            coarse = purity_integral(inputs, variants["(F^-1)_bi [P3]"], step=0.07)
            print("    i=%d direct Tr rho_i^2 = %.10f | integral: %s | grid check %.1e"
                  % (i + 1, direct, "  ".join("%s %.10f" % kv for kv in vals.items()), abs(coarse - vals["(F^-1)_bi [P3]"])))
            print("         rel. error of (P3): %.2e" % (abs(vals["(F^-1)_bi [P3]"] - direct) / direct))
    # the two singular examples of section 7 in the 1-d.o.f. analogue
    print("  singular linear models (1 d.o.f. analogue of section 7), a = i = 1:")
    g0 = ([1.0], np.zeros((1, 2)))
    rng = np.random.default_rng(3)
    f1 = (rng.normal(size=3) + 1j * rng.normal(size=3), rng.uniform(-3, 3, size=(3, 2)))
    n1 = np.sum(np.abs(wave(*f1, XG)) ** 2) * DX
    I2, Z2 = np.eye(2), np.zeros((2, 2))
    # example 1: F = I, A_a = I, partner blocks 0 -> integrand |chi_1(z)|^2 * 1 * 1
    g = np.arange(-14, 14.001, 0.05)
    Y = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    ex1 = np.sum(np.abs(chi_closed(*f1, Y)) ** 2) * 0.05 ** 2 / (2 * pi)
    # example 2: A_a = 0, partner blocks I/sqrt2 with equal-width Gaussians
    ex2 = n1 ** 2 * np.sum(np.abs(chi_closed(*g0, Y / sqrt(2))) ** 4) * 0.05 ** 2 / (2 * pi)
    print("    example 1: integral/||f_1||^4 = %.10f   example 2: integral/||f_1||^4 = %.10f   (both 1: output 1 stays pure)" % (ex1 / n1 ** 2, ex2 / n1 ** 2))
    O = np.array([[0, 1, 1], [sqrt(2), 0, 0], [0, -1, 1]]) / sqrt(2)
    print("    O orthogonal: %.1e; (F^-1)_{b1} scalars = %s" % (np.max(np.abs(O @ O.T - np.eye(3))), np.round(O.T[:, 0], 6)))


# ------------------------------------------------------------------ P3
def sig(a, b):
    return a[..., 1] * b[..., 0] - b[..., 1] * a[..., 0]


def H_matrix(Z, centers):
    """H_jk(z) = <D(z_j) g0, D(z) D(z_k) g0> for an array Z (m,2)."""
    zj = centers[None, :, None, :]
    zk = centers[None, None, :, :]
    z = Z[:, None, None, :]
    ph = sig(z, zk) / 2 - sig(zj, z + zk) / 2
    d = z + zk - zj
    return np.exp(1j * ph - np.sum(d * d, -1) / 4)


def section_p3():
    print("\nP3. (P4)-(P5) on a non-orthogonal packet family (1 d.o.f., d lambda = dz/2pi)")
    rng = np.random.default_rng(5)
    # analytic H against quadrature at random points
    centers = np.array([[a, b] for a in (0, 4.0, 8.0) for b in (0, 4.0, 8.0)])
    Zt = rng.uniform(-6, 6, size=(5, 2))
    Han = H_matrix(Zt, centers)
    err = 0.0
    for m, z in enumerate(Zt):
        for j in range(3):
            for k in range(3):
                fj = wave([1.0], centers[j:j + 1], XG)
                fk = wave([1.0], centers[k:k + 1], XG[None, :] - z[0])[0]
                val = np.sum(np.conj(fj) * np.exp(1j * z[1] * (XG - z[0] / 2)) * fk) * DX
                err = max(err, abs(val - Han[m, j, k]))
    print("  closed form of <e_j, D(z) e_k> against quadrature: %.1e" % err)
    for side, spacing in ((3, 4.0), (4, 4.0), (4, 3.0)):
        centers = np.array([[a * spacing, b * spacing] for a in range(side) for b in range(side)])
        D = len(centers)
        G = H_matrix(np.zeros((1, 2)), centers)[0]
        opn = np.linalg.eigvalsh(G).max()
        ext = (side - 1) * spacing + 7.0
        step = 0.1
        g = np.arange(-ext, ext + step / 2, step)
        s_max = D / 8
        s_use = sqrt(D * log(np.e * D)) / 8
        tot_hs = tot_m = 0.0
        sup_hs = sup_op = 0.0
        cosh_int = {s_max: 0.0, s_use: 0.0}
        mgf_viol = 0.0
        for gq in g:  # one line of the grid at a time
            Z = np.stack((np.full_like(g, gq), g), -1)
            Hm = H_matrix(Z, centers)
            hs = np.sum(np.abs(Hm) ** 2, axis=(1, 2))
            tot_hs += hs.sum()
            sup_hs = max(sup_hs, hs.max())
            tot_m += np.sum(np.abs(np.trace(Hm, axis1=1, axis2=2)) ** 2) / D ** 2
            HT = np.conj(np.swapaxes(Hm, 1, 2))
            for part in ((Hm + HT) / 2, (Hm - HT) / 2j):
                lam = np.linalg.eigvalsh(part)
                sup_op = max(sup_op, np.abs(lam).max())
                for s in cosh_int:
                    x = s * lam / D
                    lp = np.sum(-x - np.log1p(-x), axis=1)
                    lm = np.sum(x - np.log1p(x), axis=1)
                    bound = s * s * np.sum(lam * lam, axis=1) / D ** 2
                    mgf_viol = max(mgf_viol, np.max(np.maximum(lp, lm) - bound))
                    cosh_int[s] += np.sum((np.exp(lp) + np.exp(lm)) / 2 - 1)
        w = step * step / (2 * pi)
        print("  D=%d spacing=%.0f: ||E||_op^2=%.4f (<=4)  int||H||_HS^2/D^2=%.8f  D*int|m|^2=%.5f (<=4)  sup||H||_HS^2/D=%.4f (<=4)  sup||H_re,im||_op=%.4f (<=4)"
              % (D, spacing, opn, tot_hs * w / D ** 2, D * tot_m * w, sup_hs / D, sup_op))
        for s in cosh_int:
            # real and imaginary parts were both accumulated: bound is 2 s^2 e^{4s^2/D}
            print("     s=%.4f: E int [cosh(s Re R)-1 + cosh(s Im R)-1] = %.6f  <=  s^2 * int||H||^2/D^2 bound pieces: %.6f  (P5) x2: %.6f;  max(log mgf - s^2||.||^2/D^2) = %.1e"
                  % (s, cosh_int[s] * w, s * s * tot_hs * w / D ** 2 * exp(4 * s * s / D), 2 * s * s * exp(4 * s * s / D), mgf_viol))
    # moment bound for a centred quadratic form with a non-Hermitian matrix
    print("  centred quadratic form, non-Hermitian H (Monte Carlo 2e5): E|g*Hg - Tr H|^{2p} / ||H||_HS^{2p}")
    for D in (4, 32, 256):
        Hn = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
        hs = np.linalg.norm(Hn)
        gs = (rng.normal(size=(200000, D)) + 1j * rng.normal(size=(200000, D))) / sqrt(2)
        qf = np.einsum("ni,ij,nj->n", gs.conj(), Hn, gs) - np.trace(Hn)
        print("     D=%-4d p=1: %.4f  p=2: %.3f  p=3: %.2f   (p=1 is exactly 1)" % (D, *(np.mean(np.abs(qf) ** (2 * p)) / hs ** (2 * p) for p in (1, 2, 3))))


# ------------------------------------------------------------------ P4
def purity(T, i):
    mat = np.moveaxis(T, i, 0).reshape(T.shape[i], -1)
    return np.sum(np.abs(mat @ mat.conj().T) ** 2)


def topmass(T, i, r):
    mat = np.moveaxis(T, i, 0).reshape(T.shape[i], -1)
    s = np.linalg.svd(mat, compute_uv=False)
    return sqrt(np.sum(s[:r] ** 2))


def section_p4():
    print("\nP4. direct sum over parent triples")
    rng = np.random.default_rng(9)
    n0, d = 2, 3
    triples = [(a, b, c) for a in range(n0) for b in range(n0) for c in range(n0)]
    Zs = {t: rng.normal(size=(d, d, d)) + 1j * rng.normal(size=(d, d, d)) for t in triples}
    pw = rng.random(n0)
    pw /= np.linalg.norm(pw)
    qw = rng.random(n0)
    qw /= np.linalg.norm(qw)
    w = {t: n0 ** -0.5 * pw[t[1]] * qw[t[2]] for t in triples}
    nl = len(triples)

    def build(read):
        """read[i] maps a triple to the block of particle i that carries it."""
        T = np.zeros((nl * d,) * 3, complex)
        for t in triples:
            idx = [read[i](t) for i in range(3)]
            sl = tuple(slice(k * d, k * d + d) for k in idx)
            T[sl] += w[t] * Zs[t]
        return T

    full = lambda t: triples.index(t)
    T_all = build([full, full, full])
    target = [sum(abs(w[t]) ** 4 * purity(Zs[t], i) for t in triples) for i in range(3)]
    print("  all three particles read the triple: purity/sum|w|^4 P_i(Z) = %s" % np.round([purity(T_all, i) / target[i] for i in range(3)], 12))
    bnd = n0 ** -2 * sum(max(purity(Zs[(a, b, c)], i) for b in range(n0) for c in range(n0) for i in range(3)) for a in range(n0))
    print("  sum|w|^4 P_i <= n0^-2 sum_alpha K_alpha with K_alpha = max over (beta,gamma,i): %s <= %.6f" % (np.round(target, 6), bnd))
    # weights concentrated on one parent each, and a zero weight
    own = lambda i: (lambda t: t[i])
    T_own = build([own(0), own(1), own(2)])
    print("  each particle reads only its own parent:      purity/target = %s  (not a direct sum)" % np.round([purity(T_own, i) / target[i] for i in range(3)], 4))
    T_1 = build([own(0), full, full])
    print("  particle 1 reads only its own parent:          purity/target = %s  (fails for i = 1 only: its blocks are not orthogonal; for i = 2, 3 the other reader removes the cross terms)"
          % np.round([purity(T_1, i) / target[i] for i in range(3)], 4))
    T_3 = build([full, full, own(2)])
    print("  particle 3 reads only its own parent:          purity/target = %s" % np.round([purity(T_3, i) / target[i] for i in range(3)], 4))
    r = 2
    print("  b_{i,r}^4 <= r * purity on the direct sum (r=%d): %s" % (r, np.round([topmass(T_all, i, r) ** 4 / (r * purity(T_all, i)) for i in range(3)], 4)))
    # Lipschitz: perturb and compare
    E = rng.normal(size=T_all.shape) + 1j * rng.normal(size=T_all.shape)
    E *= 1e-3 / np.linalg.norm(E)
    print("  Lipschitz constants under a perturbation of norm 1e-3: |b_r diff|/1e-3 = %.3f, |P^(1/4) diff|/1e-3 = %.3f (both <= 1)"
          % (abs(topmass(T_all + E, 0, r) - topmass(T_all, 0, r)) / 1e-3, abs(purity(T_all + E, 0) ** .25 - purity(T_all, 0) ** .25) / 1e-3))


# ------------------------------------------------------------------ P5
def section_p5():
    print("\nP5. scalar facts")
    x = np.linspace(-0.5, 0.5, 100001)
    print("  max over |x|<=1/2 of (-x - log(1-x)) / x^2 = %.6f (<= 1)" % np.max(np.where(x != 0, (-x - np.log1p(-x)) / np.where(x != 0, x * x, 1), 0.5)))
    worst = 0.0
    for D in (1, 2, 10, 100, 10 ** 4, 10 ** 6, 10 ** 9):
        s = sqrt(D * log(np.e * D)) / 8
        u = 32 * sqrt(log(np.e * D) / D)
        xs = u * np.exp(np.linspace(0, 6, 4000))
        y = s * xs
        with np.errstate(over="ignore"):
            ratio = np.where(y < 600, xs ** 2 * s ** 2 * np.exp(s * u / 2) / np.expm1(y - np.log(2)) , 0.0)
        worst = max(worst, ratio.max())
        tail = ratio.max() * exp(-s * u / 2 + 4 * s * s / D) * D
        print("    D=%-10d s<=D/8: %s  su=%.3f  sup_{x>=u} x^2 s^2 e^{su/2}/(cosh(sx)-1) ~ %.3f   D * C e^{-su/2+4s^2/D} = %.3e"
              % (D, s <= D / 8 + 1e-12, s * u, ratio.max(), tail))
    # (P9) integral: Gauss-Legendre on the smooth piece [0, s0], exact length on the flat piece
    rng = np.random.default_rng(1)
    xg, wg = np.polynomial.legendre.leggauss(80)
    viol = -np.inf
    for _ in range(20000):
        h = 10 ** -rng.uniform(0.5, 40)
        a = h * 10 ** rng.uniform(-3, 6)
        s0 = min(1.0, max(0.0, log(1 / a) / log(1 / h)))
        ss = 0.5 * s0 * (xg + 1)
        val = 0.5 * s0 * np.sum(wg * (a * h ** -ss) ** 0.25) + (1 - s0)
        viol = max(viol, val - (4 + max(0, log(a / h))) / log(1 / h))
    print("  max of int_0^1 min(1,(a h^-s)^(1/4)) ds - (4 + ln_+(a/h))/ln(1/h) over 2e4 random (a,h): %.3e (<= 0)" % viol)
    # (P8): sum_j lam_j min(1, log2 j / L) = 1 - int_0^1 M_{floor(h^-s)} ds, and the entropy sandwich
    L = 12
    h = 2.0 ** -L
    worst_id = 0.0
    worst_lo, worst_hi = np.inf, -np.inf
    for trial in range(200):
        R = int(rng.integers(2, 6000))
        lam = np.sort(rng.dirichlet(np.full(R, rng.choice([0.05, 0.3, 1, 5]))))[::-1]
        j = np.arange(1, R + 1)
        lhs = np.sum(lam * np.minimum(1, np.log2(j) / L))
        cum = np.concatenate(([0], np.cumsum(lam)))
        # exact integral: floor(h^-s) = k on s in [log2 k / L, log2(k+1)/L)
        k = np.arange(1, 2 ** L + 1)
        lo = np.log2(k) / L
        hi = np.minimum(1, np.log2(k + 1) / L)
        Mk = cum[np.minimum(k, R)]
        integral = np.sum(Mk * (hi - lo))
        worst_id = max(worst_id, abs(lhs - (1 - integral)))
        lam_p = lam[lam > 0]
        S = -np.sum(lam_p * np.log2(lam_p))
        base = np.sum(lam * np.log2(j))
        worst_lo = min(worst_lo, S - base)
        worst_hi = max(worst_hi, S - base - log2(np.sum(1 / j)))
    print("  (P8) identity error %.1e;  S - sum lam_j log2 j in [%.3f, log2 H_R + %.3f] (lower >= 0, upper <= 0)" % (worst_id, worst_lo, worst_hi))
    N = 50
    g = (rng.normal(size=(400000, N)) + 1j * rng.normal(size=(400000, N))) / sqrt(2)
    n2 = np.sum(np.abs(g) ** 2, axis=1) / N
    print("  E|g|^2 = %.4f, E|g|^4 = %.4f vs 1 + 1/N = %.4f;  1/E|G| = %.6f vs sqrt(pi/2) = %.6f;  2*sqrt(pi/2)*sqrt2*2 = %.6f vs 4 sqrt(pi) = %.6f"
          % (n2.mean(), (n2 ** 2).mean(), 1 + 1 / N, 1 / np.mean(np.abs(rng.normal(size=10 ** 6))), sqrt(pi / 2), 2 * sqrt(pi / 2) * sqrt(2) * 2, 4 * sqrt(pi)))
    print("\ndone")


def main():
    section_p1()
    section_p2()
    section_p3()
    section_p4()
    section_p5()


if __name__ == "__main__":
    sys.exit(main())
