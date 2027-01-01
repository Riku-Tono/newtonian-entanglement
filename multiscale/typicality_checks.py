"""Rate function and finite sum/difference map. No Newtonian evolution."""
import os
from itertools import permutations
from math import comb

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import i0e, i1e


def tilt(a):
    """von Mises concentration and Haar-relative entropy in nats."""
    if a == 0:
        return 0.0, 0.0
    assert 0 < a < 1
    s = brentq(lambda t: i1e(t)/i0e(t)-a, 0, 2/(1-a))
    return s, s*(a-1)-np.log(i0e(s))


def check_rates():
    print("Equal counts, speed N1+N2. Natural logarithms. I(1-eps) = J(eps^0.25).")
    print("  eps      mean a     tilt s            J(a)      min x      min y    min(Jx+Jy)/2")
    for eps in (0.01, 0.1, 0.25, 0.5, 0.75, 0.9):
        a = eps**0.25
        s, j = tilt(a)
        # Allow different mean lengths on the boundary x*y = sqrt(eps).
        product = np.sqrt(eps)
        fit = minimize_scalar(lambda x: (tilt(x)[1]+tilt(product/x)[1])/2,
                              bounds=(product, 1), method="bounded",
                              options={"xatol": 1e-12})
        x, y = fit.x, product/fit.x
        assert fit.success and max(abs(x-a), abs(y-a)) < 1e-7
        assert abs(fit.fun-j) < 1e-11
        print(f"{eps:5.2f} {a:11.7f} {s:10.6f} {j:15.12f}"
              f" {x:10.7f} {y:10.7f} {fit.fun:15.12f}")


def output(u, v):
    """Odd n. The input vectors include their normalization factors."""
    n = len(u)
    assert n % 2 and len(v) == n
    i, j = np.indices((n, n))
    z = np.empty((n, n), complex)
    z[(i+j) % n, (i-j) % n] = np.outer(u, v)
    return z


def characteristic(rho):
    """Tr(rho D(q,p)), D(q,p)f(j) = exp(2 pi i p j/n) f(j-q)."""
    n = len(rho)
    q, j = np.indices(rho.shape)
    return n*np.fft.ifft(rho[(j-q) % n, j], axis=1)


def check_weyl(rng):
    print("\nOdd moduli. 12 complex input pairs per size, including unequal amplitudes.")
    print("   n   max |chi_out - chi_u(q/2,p) chi_v(q/2,p)|   max |purity error|")
    for n in (5, 9, 25, 81):
        errors = []
        half_q = (np.arange(n)*pow(2, -1, n)) % n
        for _ in range(12):
            u, v = rng.normal(size=(2, n))+1j*rng.normal(size=(2, n))
            u /= np.linalg.norm(u)
            v /= np.linalg.norm(v)
            z = output(u, v)
            rho = z @ z.conj().T
            chi = (characteristic(np.outer(u, u.conj()))[half_q]
                   * characteristic(np.outer(v, v.conj()))[half_q])
            errors.append((abs(characteristic(rho)-chi).max(),
                           abs(np.vdot(rho, rho).real - np.sum(abs(chi)**2)/n)))
        err, diff = np.max(errors, axis=0)
        assert max(err, diff) < 1e-12
        print(f"{n:4d} {err:38.3e} {diff:24.3e}")


def check_quadratic(rng):
    # Match E[g^a conjugate(g)^b] of a standard complex Gaussian for a,b <= 2.
    # Four nonzero nodes suffice here since angular orders above two never occur.
    nodes = np.sqrt(2)*np.array([0, 1, -1, 1j, -1j])
    weights = np.array([4, 1, 1, 1, 1])/8
    n = 5
    k = np.indices((5,)*n).reshape(n, -1)
    g, w = nodes[k], weights[k].prod(axis=0)
    h = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    centered = (g.conj()*(h @ g)).sum(axis=0)-np.trace(h)
    assert abs(w @ centered) < 1e-12
    assert abs(w @ abs(centered)**2-np.vdot(h, h).real) < 1e-12
    print("Complex Gaussian E|g*Hg-Tr H|^2 = ||H||_HS^2 verified by 5^5 quadrature nodes.")


def check_conditioning():
    """Condition continuous Haar angles on an event determined by their bins."""
    n, bins = 3, 5
    centers = np.exp(2j*np.pi*np.arange(bins)/bins)
    # Each row of labels lists all of particle 1, then all of particle 2.
    labels = np.indices((bins,)*(2*n)).reshape(2*n, -1).T
    u, v = np.split(centers[labels]/np.sqrt(n), 2, axis=1)
    i, j = np.indices((n, n))
    z = np.empty((len(labels), n, n), complex)
    z[:, (i+j) % n, (i-j) % n] = u[:, :, None]*v[:, None, :]
    lam = np.linalg.eigvalsh(z @ z.conj().transpose(0, 2, 1)).clip(min=0)
    ratios = -(lam*np.log(lam.clip(min=1e-30))).sum(axis=1)/np.log(n)
    threshold = 0.60
    assert np.min(abs(ratios-threshold)) > 1e-6
    event = (ratios <= threshold).reshape((bins,)*(2*n))
    count = int(event.sum())
    assert 0 < count < event.size
    cost = np.log(event.size/count)
    # Conditional relative entropy and predictable means at each step.
    chain, projected = 0., 0.
    lengths2 = []
    for step in range(2*n):
        counts = event.reshape(bins**step, bins, -1).sum(axis=2)
        previous = counts.sum(axis=1)
        rows = previous > 0
        probs = counts[rows]/previous[rows, None]
        weights = previous[rows]/count
        chain += weights @ (probs*np.log((bins*probs).clip(min=1e-30))).sum(axis=1)
        # A continuous uniform arc has shorter mean than its center.
        mean = np.sinc(1/bins)*(probs @ centers)
        lengths2.append(weights @ abs(mean)**2)
        projected += weights @ np.array([tilt(a)[1] for a in abs(mean)])
    bound = n*sum(tilt(np.sqrt(row.mean()))[1]
                  for row in np.array(lengths2).reshape(2, n))
    assert abs(cost-chain) < 1e-12
    assert chain >= projected-1e-12 and projected >= bound-1e-12 and bound > 0
    print(f"\nHaar conditioning on binned ratio <= {threshold:.2f}. "
          f"n={n}, {bins} bins, {count}/{event.size} cells.")
    print(f"-ln P={cost:.8f}, chain={chain:.8f}, "
          f"sum E[J]={projected:.8f}, particle RMS bound={bound:.8f}")


def check_page():
    """Trace moments of n ZZ* for independent uniform phases, odd n."""
    def cycles(p):
        unseen, count = set(range(len(p))), 0
        while unseen:
            count += 1
            i = next(iter(unseen))
            while i in unseen:
                unseen.remove(i)
                i = p[i]
        return count

    print("\nUniform phase moments. Leading pairings by vertex classes and linear forms.")
    for k in range(1, 8):
        basis = np.eye(k, dtype=int)
        leading = 0
        for p in permutations(range(k)):
            # b_i = b_{p(i)} and a_{i+1} = a_{p(i)} for a diagonal pairing.
            dim = cycles(p) + cycles(p[-1:] + p[:-1])
            # Independently eliminate rows in terms of u_i = a_i+b_i, with a_0=0.
            delta = basis[list(p)] - basis
            a = np.cumsum(delta, axis=0) - delta
            v = 2*a - basis
            match = sorted(map(tuple, v+delta)) == sorted(map(tuple, v))
            assert match == np.array_equal(v+delta, v[list(p)])
            assert dim <= k+1 and match == (dim == k+1)
            leading += int(match)
        catalan = comb(2*k, k)//(k+1)
        assert leading == catalan
        print(f"k={k}   leading={leading:3d}   Catalan={catalan:3d}")

    def same_multiset(left, right):
        return (np.sort(left, axis=1) == np.sort(right, axis=1)).all(axis=1)

    print("Exact counts over all n^(2k) row and column assignments, m_k(n) = tr((n ZZ*)^k)/n.")
    for n in (3, 5, 9):
        for k in (2, 3):
            labels = np.indices((n,)*k).reshape(k, -1).T
            count = 0
            for a in labels:
                shifted = np.roll(a, -1)
                # Match multisets, so repeated labels contribute only once.
                plus = same_multiset((a+labels) % n, (shifted+labels) % n)
                minus = same_multiset((a-labels) % n, (shifted-labels) % n)
                # For these small examples, also compare entire edge multisets.
                edges = same_multiset(n*a+labels, n*shifted+labels)
                assert np.array_equal(plus & minus, edges)
                count += int((plus & minus).sum())
            if k == 2:
                assert count == n**2*(2*n-1)
            print(f"n={n}   k={k}   balanced={count:5}   E[m_k(n)]={count/n**(k+1):.9f}")

    # x log(x) against sqrt((4-x)/x)/(2 pi) dx.
    integral, err = quad(lambda x: np.sqrt(x*(4-x))*np.log(x)/(2*np.pi),
                         0, 4, epsabs=1e-12, epsrel=1e-12)
    assert err < 1e-10 and abs(integral-0.5) < 1e-11
    print(f"Limiting density integral = {integral:.12f} nats = {integral/np.log(2):.12f} bits.")


def check_samples(rng, draws):
    print(f"\nIndependent von Mises phases, {draws} draws per row. P = constant phases.")
    print("Ratio = S/log2(n) per pure state. SD is sample SD. LR = d(tilt)/d(Haar).")
    print("   n    eps   ratio_mean   ratio_SD  1-eps  mean ln(LR)/(2n)      J(a)")
    for n in (25, 81, 225):
        for eps in (0.0, 0.25, 0.5):
            s, j = tilt(eps**0.25)
            phases = rng.vonmises(0, s, size=(draws, 2, n))
            cost = s*(np.cos(phases).mean(axis=(1, 2))-1)-np.log(i0e(s))
            ratios = []
            for u, v in np.exp(1j*phases)/np.sqrt(n):
                z = output(u, v)
                lam = np.linalg.eigvalsh(z @ z.conj().T)
                assert lam.min() > -1e-12 and abs(lam.sum()-1) < 1e-12
                p = lam[lam > 0]
                ratios.append(-(p @ np.log2(p))/np.log2(n))
            assert min(ratios) >= -1e-12 and max(ratios) <= 1+1e-12
            # Broad sampling check only. The ratio can have a finite-size bias.
            assert abs(cost.mean()-j) <= 7*cost.std(ddof=1)/np.sqrt(draws)+1e-12
            print(f"{n:4d} {eps:6.2f} {np.mean(ratios):12.6f} {np.std(ratios, ddof=1):10.6f}"
                  f" {1-eps:6.2f} {cost.mean():17.6f} {j:10.6f}")


if __name__ == "__main__":
    seed = 20270101
    print(f"Seed {seed}. Finite checks only. No rare-event probabilities estimated.")
    check_rates()
    rng = np.random.default_rng(seed)
    check_weyl(rng)
    check_quadratic(rng)
    check_conditioning()
    check_page()
    check_samples(rng, draws=48)
    print("All assertions passed.")
