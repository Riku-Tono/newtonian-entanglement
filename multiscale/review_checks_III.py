"""Independent referee checks for Part III (finite odd-modulus model only).

1. Eq. (21): exhaustive rectangle enumeration for several odd n (incl. composite
   n with two prime factors) and every divisor d, by pairwise label coincidences.
2. Eqs. (19)-(20): exact identity and inequality via the self-adjoint dilation,
   including the basis-independent bound on the removed rows/columns.
3. Section 3: Monte Carlo of n*E||R||_4^4, sqrt(n)*E| ||R||^2-1 | and top-k mass.
4. Eq. (13) structure: E D, E D_-, H2(w), Holevo gap H(E rho)-E S over w.
"""
import math
import numpy as np

LN2 = math.log(2)
C1 = 2 + 3/LN2          # sup of -f''/2 on |z|<=2


def f(x):
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    nz = np.abs(x) > 0
    out[nz] = -x[nz]**2*np.log2(x[nz]**2)
    return out


def fp(x):
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    nz = np.abs(x) > 0
    out[nz] = -2*x[nz]*np.log2(x[nz]**2) - 2*x[nz]/LN2
    return out


def kernel(n, u, v):
    x = np.arange(n)
    a, b = (x[:, None]+x) % n, (x[:, None]-x) % n
    g = np.empty((n, n), complex)
    g[a, b] = np.outer(u, v)/n
    return g


def chirp(n, d):
    x = np.arange(n)
    return np.exp(2j*np.pi*((x*x) % d)/d)


def ent(Z):
    s = np.linalg.svd(Z, compute_uv=False)
    lam = s[s > 1e-150]**2
    return float(-(lam*np.log2(lam)).sum())


def dil(Z):
    n = Z.shape[0]
    M = np.zeros((2*n, 2*n), complex)
    M[:n, n:] = Z
    M[n:, :n] = Z.conj().T
    return M


def h2(p):
    if p <= 0 or p >= 1:
        return 0.0
    return -p*math.log2(p)-(1-p)*math.log2(1-p)


# ---------------------------------------------------------------- part 1
def purity_formula(n, d, s):
    Dn = (2*n-1)/n**2
    p = np.arange(1, n)
    Rnd = 2*np.cos(4*np.pi*((p*p) % d)/d).sum()/n**2
    return Dn + (1/d-Dn)*math.exp(-4*s*s) + Rnd*(math.exp(-6*s*s)-math.exp(-4*s*s))


def purity_enum(n, d, s):
    inv2 = pow(2, -1, n)
    g = np.arange(n, dtype=np.int64)
    a, b, c, e = (z.ravel() for z in np.meshgrid(g, g, g, g, indexing="ij"))
    rows, cols, sg = (a, c, c, a), (b, b, e, e), (1, -1, 1, -1)
    xs = [((r+k)*inv2) % n for r, k in zip(rows, cols)]
    ys = [((r-k)*inv2) % n for r, k in zip(rows, cols)]
    var = np.zeros(a.size)
    for lab in (xs, ys):
        v = np.full(a.size, 4.0)
        for k in range(4):
            for l in range(k+1, 4):
                v += 2*sg[k]*sg[l]*(lab[k] == lab[l])
        var += v
    ang = 2*np.pi*sum(sk*(xk*xk % d) for sk, xk in zip(sg, xs))/d
    hist = {int(k): int(c_) for k, c_ in zip(*np.unique(var, return_counts=True))}
    return np.exp(1j*ang-0.5*s*s*var).mean(), hist


def part1():
    print("[1] Eq.(21): exhaustive rectangles vs formula, all divisors d")
    worst = 0.0
    for n in (9, 15, 21, 25, 27, 33, 45):
        divs = [d for d in range(1, n+1) if n % d == 0]
        for d in divs:
            for s in (0.0, 0.3, 1.0):
                val, hist = purity_enum(n, d, s)
                worst = max(worst, abs(val-purity_formula(n, d, s)))
            F = kernel(n, chirp(n, d), np.ones(n))
            assert abs(ent(F)-math.log2(d)) < 1e-9, (n, d)
        # counts of total signed-coefficient variance over both particles
        exp_hist = {0: n*n*(2*n-1), 12: n*n*2*(n-1), 8: n*n*((n-1)**2-2*(n-1))}
        assert hist == exp_hist, (n, hist, exp_hist)
        print(f"    n={n:3d} divisors={divs}  variance histogram {hist}")
    print(f"    max |enumeration - formula| = {worst:.2e};  clean S=log2(d) for all (n,d)")


# ---------------------------------------------------------------- part 2
def part2(rng):
    print("[2] Eqs.(19),(20): identity, inequality, removed rows/cols")
    worst_id, min_slack, worst_u8, worst_u1, max_rows = 0.0, 1e9, -1e9, -1e9, 0.0
    for n, ds in ((45, (1, 3, 5, 9, 15, 45)), (81, (1, 9, 81))):
        for d in ds:
            F = kernel(n, chirp(n, d), np.ones(n))
            for sigma in (0.05, 0.2, 0.5, 1.0, 2.0):
                X, Y = np.exp(1j*sigma*rng.standard_normal((2, n)))
                B = kernel(n, chirp(n, d)*X, Y)
                m = math.exp(-sigma**2)
                w = 1-m*m
                R = (B-m*F)/math.sqrt(w)
                A, C = dil(m*F), dil(B)
                y, dv = np.linalg.eigh(A)
                y[np.abs(y) < 1e-13] = 0.0
                x, ev = np.linalg.eigh(C)
                J = 0.5*np.trace((dv*fp(y)) @ dv.conj().T @ (C-A)).real
                lhs = 0.5*f(x).sum()-0.5*f(y).sum()-J
                O = np.abs(ev.conj().T @ dv)**2
                Df = f(x)[:, None]-f(y)[None, :]-fp(y)[None, :]*(x[:, None]-y[None, :])
                worst_id = max(worst_id, abs(lhs-0.5*(O*Df).sum()))
                assert abs(0.5*f(x).sum()-ent(B)) < 1e-9
                G2 = np.abs(ev.conj().T @ dil(R) @ dv)**2
                sR = np.linalg.svd(R, compute_uv=False)**2
                nR = sR.sum()
                for r in (2, 4, 8, 16):
                    bad_i, bad_j = np.abs(x) > r**-0.5, np.abs(y) > r**-0.5
                    max_rows = max(max_rows, bad_i.sum()/r, bad_j.sum()/r)
                    removed = bad_i[:, None] | bad_j[None, :]
                    U = 0.5*G2[removed].sum()
                    worst_u8 = max(worst_u8, U-2*sR[:8*r].sum())
                    worst_u1 = max(worst_u1, U-2*sR[:r].sum())
                    rhs20 = J + w*(math.log2(r)*(nR-U)-C1*nR)
                    min_slack = min(min_slack, (ent(B)-0.5*f(y).sum())-rhs20)
    print(f"    max |(19) lhs-rhs| = {worst_id:.2e}")
    print(f"    min slack of (20) = {min_slack:.4f} (must be >=0), C1 = {C1:.4f}")
    print(f"    max(U_r - 2 M_8r(R)) = {worst_u8:.3e} (<=0),  max(U_r - 2 M_r(R)) = {worst_u1:.3e}")
    print(f"    max removed rows or columns / r = {max_rows:.3f} (paper allows 8)")


# ---------------------------------------------------------------- part 3
def part3(rng, draws=48):
    print("[3] Section 3: fluctuation kernel R (means over draws)")
    print("      n     sigma    d   n*E|R|_4^4  sqrt(n)*E|1-|R|^2|  E M_k(R), k=floor(sqrt n)   sqrt(k/n)")
    for n in (25, 81, 225):
        k = int(math.isqrt(n))
        for d in (1, int(math.isqrt(n)), n):
            F = kernel(n, chirp(n, d), np.ones(n))
            for sigma in (0.02, 0.5, 2.0):
                m = math.exp(-sigma**2)
                w = 1-m*m
                a4 = dev = mk = 0.0
                for _ in range(draws):
                    X, Y = np.exp(1j*sigma*rng.standard_normal((2, n)))
                    R = (kernel(n, chirp(n, d)*X, Y)-m*F)/math.sqrt(w)
                    s2 = np.linalg.svd(R, compute_uv=False)**2
                    a4 += (s2**2).sum()
                    dev += abs(1-s2.sum())
                    mk += s2[:k].sum()
                print(f"    {n:4d} {sigma:8.3f} {d:4d} {n*a4/draws:11.4f} {math.sqrt(n)*dev/draws:16.4f}"
                      f" {mk/draws:22.4f} {math.sqrt(k/n):12.4f}")


# ---------------------------------------------------------------- part 4
def part4(rng, draws=48):
    print("[4] Eq.(13) in the finite model: D = S~ - qS - wL (bits)")
    print("      n     sigma    d      w       wL     E D      sd D    E D_-    H2(w)  H(Erho)-qS-wL  chi/w")
    for n in (25, 81, 225):
        L = math.log2(n)
        for d in (1, int(math.isqrt(n)), n):
            S = math.log2(d)
            for sigma in (0.25/math.sqrt(L), 0.5/math.sqrt(L), 0.5, 1.5):
                q = math.exp(-2*sigma**2)
                w = 1-q
                Ds = []
                for _ in range(draws):
                    X, Y = np.exp(1j*sigma*rng.standard_normal((2, n)))
                    Ds.append(ent(kernel(n, chirp(n, d)*X, Y))-q*S-w*L)
                Ds = np.array(Ds)
                # exact mean state: eigenvalues q/d+w/n (d times), w/n (n-d times)
                lam = np.array([q/d+w/n]*d+[w/n]*(n-d))
                lam = lam[lam > 0]
                Hm = float(-(lam*np.log2(lam)).sum())
                chi = Hm-(Ds.mean()+q*S+w*L)
                print(f"    {n:4d} {sigma:8.4f} {d:4d} {w:7.4f} {w*L:7.3f} {Ds.mean():8.4f} {Ds.std(ddof=1):8.4f}"
                      f" {np.maximum(0, -Ds).mean():8.4f} {h2(w):8.4f} {Hm-q*S-w*L:12.4f} {chi/w:8.3f}")


if __name__ == "__main__":
    rng = np.random.default_rng(31415926)
    part1()
    part2(rng)
    part3(rng)
    part4(rng)
    print("done")
