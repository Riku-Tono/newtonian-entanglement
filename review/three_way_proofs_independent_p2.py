"""Independent referee checks for review/three-way-purity.md, part 2.

NumPy only. Run from the repository root (a few minutes):
    python -B review/three_way_proofs_independent_p2.py
Reference output: review/three-way-proofs-independent-p2-results.txt.

  P6. "The partner picks the largest fluctuation of g." One degree of freedom,
      D packets on a lattice, f = E g / sqrt D, R = chi_f - m. The partner's
      weight is the indicator of a set S of lambda-measure mu chosen after g:
          sup_S int_S |R|^2 d lambda   (inside the expectation)
      against the same supremum taken after the expectation,
          sup_S int_S E|R|^2 d lambda = sup_S int_S ||H||_HS^2 / D^2 d lambda.
      Illustration only: D is far too small for the constants of (P5)-(P6).
  P7. Convexity of u -> J(sqrt u), used in (17) of the integrated note:
      equivalent to I_1(s)/(s I_0(s)) being nonincreasing.

Written after the authors' scripts had been opened; shares no code with them.
"""
import sys
from math import pi, log, sqrt

import numpy as np


def sig(a, b):
    return a[..., 1] * b[..., 0] - b[..., 1] * a[..., 0]


def run(side, spacing, nsamp, rng, step=0.1, half=7.0):
    centers = np.array([[a * spacing, b * spacing] for a in range(side) for b in range(side)], float)
    D = len(centers)
    ext = (side - 1) * spacing + half
    n = int(round(2 * ext / step)) + 1
    g = -ext + step * np.arange(n)
    hw = int(round(half / step))
    cell = step * step / (2 * pi)
    wins, bumps = [], []
    for j in range(D):
        for k in range(D):
            c = centers[j] - centers[k]
            i0 = int(round((c[0] + ext) / step))
            i1 = int(round((c[1] + ext) / step))
            sl = (slice(i0 - hw, i0 + hw + 1), slice(i1 - hw, i1 + hw + 1))
            Z = np.stack(np.meshgrid(g[sl[0]], g[sl[1]], indexing="ij"), -1)
            ph = sig(Z, centers[k]) / 2 - sig(centers[j], Z + centers[k]) / 2
            d = Z + centers[k] - centers[j]
            bumps.append(np.exp(1j * ph - np.sum(d * d, -1) / 4).astype(np.complex64))
            wins.append(sl)
    hs = np.zeros((n, n))
    mgrid = np.zeros((n, n), complex)
    for (j, k), sl, b in zip(((j, k) for j in range(D) for k in range(D)), wins, bumps):
        hs[sl] += np.abs(b) ** 2
        if j == k:
            mgrid[sl] += b
    hs /= D * D
    mgrid /= D
    total = hs.sum() * cell

    def top_mass(field, mu):
        s = np.sort(field.ravel())[::-1]
        return s[:max(1, int(round(mu / cell)))].sum() * cell

    mus = (0.25, 1.0, 4.0)
    sup_e = [top_mass(hs, mu) for mu in mus]
    acc = np.zeros((nsamp, len(mus)))
    tot = np.zeros(nsamp)
    for s in range(nsamp):
        gv = (rng.normal(size=D) + 1j * rng.normal(size=D)) / sqrt(2)
        chi = np.zeros((n, n), complex)
        it = 0
        for j in range(D):
            for k in range(D):
                chi[wins[it]] += (np.conj(gv[j]) * gv[k] / D) * bumps[it]
                it += 1
        R2 = np.abs(chi - mgrid) ** 2
        tot[s] = R2.sum() * cell
        acc[s] = [top_mass(R2, mu) for mu in mus]
    print("  D=%d: int E|R|^2 = int ||H||^2/D^2 = %.5f;  Monte Carlo mean of int |R|^2 = %.4f +- %.4f  (%d samples)"
          % (D, total, tot.mean(), tot.std() / sqrt(nsamp), nsamp))
    for i, mu in enumerate(mus):
        es = acc[:, i].mean()
        print("     mu=%-5g E sup = %.5f +- %.5f   sup E = %.5f   ratio = %.2f   (E sup)*D/(mu*ln(eD)) = %.3f   (sup E)*D/mu = %.3f"
              % (mu, es, acc[:, i].std() / sqrt(nsamp), sup_e[i], es / sup_e[i], es * D / (mu * log(np.e * D)), sup_e[i] * D / mu))


def section_p7():
    print("\nP7. convexity of u -> J(sqrt u)")
    u = np.linspace(-pi, pi, 200000, endpoint=False)
    c = np.cos(u)
    ss = np.concatenate((np.linspace(1e-3, 5, 3000), np.linspace(5, 300, 4000)[1:]))
    a = np.empty_like(ss)
    J = np.empty_like(ss)
    for i, s_ in enumerate(ss):
        w = np.exp(s_ * (c - 1))
        Z = w.mean()
        a[i] = (c * w).mean() / Z                 # I_1/I_0 = J'(.)^{-1}
        J[i] = s_ * a[i] - (np.log(Z) + s_)
    g = a / ss
    slope = ss / (2 * a)                          # dJ/du at u = a^2
    print("  a(s)/s decreasing on the grid: %s (max increment %.1e);  dJ/du = s/(2a) increasing: %s (min increment %.1e)"
          % (bool(np.all(np.diff(g) < 0)), np.diff(g).max(), bool(np.all(np.diff(slope) > 0)), np.diff(slope).min()))
    print("  J(2^(-1/6)) = %.8f (integrated note: 1.149942815)" % np.interp(0.5 ** (1 / 6), a, J))


def main():
    rng = np.random.default_rng(77)
    print("P6. supremum over the partner's set inside and outside the expectation (1 d.o.f., d lambda = dz/2pi)")
    for side, nsamp in ((3, 400), (4, 300), (5, 200), (6, 120)):
        run(side, 4.0, nsamp, rng)
    section_p7()
    print("\ndone")


if __name__ == "__main__":
    sys.exit(main())
