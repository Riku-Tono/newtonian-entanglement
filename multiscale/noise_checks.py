"""Phase noise on the finite odd-modulus sum/difference map. No dynamics."""
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def mean_purity(n, d, sigma):
    """Exact mean for exp(2 pi i x^2/d), d dividing odd n, and two noisy inputs."""
    # For rectangle edge differences 2p, 2q, the chirp contributes exp(4 pi i pq/d).
    # p=0 or q=0 gives 1. Otherwise each input has four signed labels, except
    # for p=+/-q, where a repeated same-sign label raises their squared norm
    # from 4 to 6. Apply the Gaussian characteristic function on each input.
    degenerate = (2*n-1)/n**2
    p = np.arange(1, n)
    repeated = 2*np.cos(4*np.pi*((p*p) % d)/d).sum()/n**2
    return (degenerate + (1/d-degenerate)*np.exp(-4*sigma**2)
            + repeated*(np.exp(-6*sigma**2) - np.exp(-4*sigma**2)))


def mean_change_bounds(n, d, sigma):
    """Bounds on E[delta S] in bits. These are not bounds on individual draws."""
    w = -np.expm1(-2*sigma**2)
    lower = -np.log2(d*mean_purity(n, d, sigma))
    p = w*(1-d/n)
    upper = 0.0 if p == 0 else (
        -(1-p)*np.log2(1-p) - p*np.log2(p) + p*np.log2((n-d)/d))
    assert lower <= upper + 1e-12
    return lower, upper


def check_rectangles():
    """Independently integrate all 9^4 rectangles by counting signed labels."""
    n = 9
    a, b, c, e = np.indices((n,)*4).reshape(4, -1)
    rows, cols = np.array([a, c, c, a]), np.array([b, b, e, e])
    x, y = ((rows+s*cols)*pow(2, -1, n) % n for s in (1, -1))
    signs = np.array([1, -1, 1, -1])
    counts = [np.einsum("i,ijk->jk", signs, np.eye(n)[z]) for z in (x, y)]
    variance = sum((v*v).sum(axis=1) for v in counts)
    for d in (1, 3, 9):
        angle = 2*np.pi*(signs @ (x*x))/d
        # For the mean reduction, integrate the phase difference between
        # two entries in a common column by counting changed inputs.
        row, col = np.indices((n, n))
        i, j = ((row+s*col)*pow(2, -1, n) % n for s in (1, -1))
        diff = sum(2*(z[:, None, :] != z[None, :, :]) for z in (i, j))
        clean = np.exp(2j*np.pi*(i*i % d)/d)/n
        products = clean[:, None, :]*clean[None, :, :].conj()
        for sigma in (0, 0.5, 2):
            exact = np.exp(1j*angle - 0.5*sigma**2*variance).mean()
            assert abs(exact - mean_purity(n, d, sigma)) < 1e-12
            avg = (products*np.exp(-0.5*sigma**2*diff)).sum(axis=2)
            q = np.exp(-2*sigma**2)
            assert np.allclose(avg, q*(clean @ clean.conj().T)+(1-q)*np.eye(n)/n,
                               rtol=0, atol=1e-12)
            eig = np.linalg.eigvalsh(avg)
            eig = eig[eig > 0]
            lo, hi = mean_change_bounds(n, d, sigma)
            assert abs(-(eig @ np.log2(eig))-np.log2(d)-hi) < 1e-12
            if sigma == 0:
                assert max(abs(lo), abs(hi)) < 1e-12
    print("All 9^4 rectangles: Gaussian mean purity verified for d=1,3,9 and sigma=0,0.5,2.")
    print("Mean reduction and entropy upper bound independently checked for the same cases.")


def run_size(m, rng, draws, scale=None):
    n = m*m
    log_n = np.log2(n)
    sigmas = (n**-0.5, 0.5, n**0.25) if scale is None else (scale/np.sqrt(log_n),)
    x = np.arange(n)
    a, b = (x[:, None]+x) % n, (x[:, None]-x) % n
    assert n % 2 == 1 and np.unique(n*a+b).size == n*n
    g = np.empty((n, n), complex)

    def state(u, v):
        g[a, b] = np.outer(u, v)/n
        lam = np.linalg.eigvalsh(g @ g.conj().T)
        assert lam.min() > -1e-12 and abs(lam.sum()-1) < 1e-12
        w = lam[lam > 0]
        return -(w @ np.log2(w))/log_n, lam @ lam

    # Reuse the same independent particle/label draws across designs and sigmas.
    xi = rng.standard_normal((draws, 2, n))
    diagnostics = []
    for d in (1, m, n):
        chirp = np.exp(2j*np.pi*((x*x) % d)/d)
        c = np.log2(d)/log_n
        clean = state(chirp, np.ones(n))
        assert np.allclose(clean, [c, 1/d], rtol=0, atol=1e-11)
        for sigma in sigmas:
            samples = [state(chirp*u, v) for u, v in np.exp(1j*sigma*xi)]
            ratio, purity = np.array(samples).T
            exact = mean_purity(n, d, sigma)
            delta = (ratio-c)*log_n
            lower, upper = mean_change_bounds(n, d, sigma)
            w = -np.expm1(-2*sigma**2)
            gap = (upper-delta.mean())/w
            se = delta.std(ddof=1)/(w*np.sqrt(draws))
            diagnostics.append((n, sigma, d, lower, delta.mean(), upper, gap, se))
            # Broad Monte Carlo sanity check, not a deterministic error bound.
            assert abs(purity.mean()-exact) <= 6*purity.std(ddof=1)/np.sqrt(draws) + 1e-12
            prefix = f"{n:4d} {sigma:9.6f} {d:4d} {c:4.1f}"
            if scale is None:
                prediction = 1-(1-c)*np.exp(-2*sigma**2)
                print(f"{prefix} {ratio.mean():10.6f} {ratio.std(ddof=1):10.6f}"
                      f" {prediction:10.6f} {purity.mean():11.7f} {exact:11.7f}")
            else:
                limit = 2*scale**2*(1-c)
                print(f"{prefix} {delta.mean():10.6f} {delta.std(ddof=1):10.6f}"
                      f" {limit:10.6f} {delta.mean()-limit:11.6f}")
    return diagnostics


if __name__ == "__main__":
    seed, draws = 20270101, 32
    print("Finite (x+y,x-y) mod n only. Uniform weights, chirp exp(2 pi i x^2/d) on x.")
    print(f"Independent Gaussian errors per particle and label. Seed {seed}, {draws} draws.")
    print("sigma = n^(-1/2), 0.5, n^(1/4). Ratio = S/log2(n) per pure state.")
    print("Clean ratio c = log2(d)/log2(n). Trend = 1-(1-c)exp(-2 sigma^2), asymptotic.")
    check_rectangles()
    print("   n     sigma    d    c   ratio_mu   ratio_sd      trend   purity_mu   E[purity]")
    rng = np.random.default_rng(seed)
    diagnostics = []
    for m in (5, 9, 15):
        diagnostics.extend(run_size(m, rng, draws))
    print("\nBit change delta = S_noisy - log2(d). Fresh draws, sigma = a/sqrt(log2(n)), a=0.5.")
    print("Predicted limit = 2 a^2 (1-c) bits. Residual = sample mean minus limit.")
    print("   n     sigma    d    c   delta_mu   delta_sd      limit    residual")
    for m in (5, 9, 15):
        diagnostics.extend(run_size(m, rng, draws, scale=0.5))
    print("\nBounds on the population mean change and estimates from the same draws.")
    print("gap_hat = (upper - delta_mu)/w, w = 1 - exp(-2 sigma^2). SE from sample SD.")
    print("   n     sigma    d      lower   delta_mu      upper    gap_hat     gap_SE")
    for n, sigma, d, lo, mean, hi, gap, se in diagnostics:
        print(f"{n:4d} {sigma:9.6f} {d:4d} {lo:10.6f} {mean:10.6f}"
              f" {hi:10.6f} {gap:10.6f} {se:10.6f}")
