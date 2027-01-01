"""Finite checks for the relaxed-weight logarithmic lower bound.

Run python -B review/three_way_log_check.py without -O (standard library).
The selected sets below use a finite partition. They are not constructed
from two physical partner states. No Newtonian trajectory is simulated.
"""
from cmath import exp as cexp
from fractions import Fraction
from math import comb, exp, pi, sqrt, tau


def overlap(l, j, q, p):
    """Integrate E_l(x) exp(ip(x-q/2)) E_j(x-q) directly at h=1."""
    mid = (l * tau + j * tau + q) / 2
    step = 18 / 192
    xs = (mid - 9 + (i + 0.5) * step for i in range(192))
    return step / sqrt(pi) * sum(
        exp(-(x - l * tau) ** 2 / 2) * cexp(1j * p * (x - q / 2))
        * exp(-(x - q - j * tau) ** 2 / 2) for x in xs
    )


def check_projection(d, m):
    # Add probes away from the lag peak, including one with substantial trace.
    g = [(1 + j / d) * cexp(0.31j * j**2) for j in range(d)]
    for q, p in [(m * tau + 0.4, 0.73), ((m - 0.45) * tau, 0.23), (0.2, -0.04)]:
        h = {(l, j): overlap(l, j, q, p) for l in range(d) for j in range(d)}
        for (l, j), value in h.items():
            exact = cexp(-((q - (l - j) * tau)**2 + p**2) / 4 + 1j * p * (l + j) * pi)
            assert abs(value - exact) < 1e-12
        assert sum(abs(v)**2 for v in h.values()) / d**2 <= 2 / d

        def centered(theta):
            z = [x * cexp(1j * theta * j) for j, x in enumerate(g)]
            return sum((z[l].conjugate() * z[j] - (l == j)) * value
                       for (l, j), value in h.items()) / d

        # All frequencies after multiplication are strictly between -2d and 2d.
        angles = [tau * i / (2 * d) for i in range(2 * d)]
        projected = sum(cexp(1j * m * t) * centered(t) for t in angles) / len(angles)
        lag = sum(g[j + m].conjugate() * g[j] * cexp(1j * tau * j * p)
                  for j in range(d - m))
        target = cexp(-((q - m * tau)**2 + p**2) / 4 + 1j * p * m * pi) * lag / d
        assert abs(projected - target) < 1e-12
        if q > m * tau:
            assert abs(target) > 1e-3


def check_selection(k):
    # One p-cell out of k per base interval. The cell length is 1/(count*k).
    count = 17
    cells = set()
    g = [cexp(0.71j * j**2) for j in range(k)]
    for i in range(count):
        s = (i + 0.5) / (count * k)
        rows = [[cexp(1j * tau * j * (s + b / k)) / sqrt(k)
                 for j in range(k)] for b in range(k)]
        for b, row in enumerate(rows):
            for a in range(b + 1):
                cov = sum(x * y.conjugate() for x, y in zip(row, rows[a]))
                assert abs(cov - (a == b)) < 1e-12
        powers = [k * abs(sum(x * y for x, y in zip(row, g)))**2 for row in rows]
        winner = powers.index(max(powers))
        cells.add(i + count * winner)
    assert max(cells) < count * k
    length = Fraction(len(cells), count * k)
    assert length == Fraction(1, k)
    # Integrate the binomial expansion of 1-(1-exp(-v))**k exactly.
    maximum = sum(Fraction((-1)**(j + 1) * comb(k, j), j) for j in range(1, k + 1))
    assert maximum == harmonic(k)
    return length, k * maximum


def harmonic(k):
    return sum(Fraction(1, j) for j in range(1, k + 1))


def main():
    print("Relaxed indicator weights, h=1, K=2*pi. Finite identity checks.")
    print("D  windows  sum_lambda  window_sum_LB  stated_LB")
    for d in (8, 12, 32, 64):
        area = scaled = Fraction(0)
        for m in range(d // 2, 3 * d // 4):
            k = d - m
            assert k <= m
            if d <= 12:
                check_projection(d, m)
            length, expected_peak = check_selection(k)
            area += length
            scaled += length * expected_peak / (8 * d**2)
        assert area <= 1  # width in q is one, lambda = area/(2*pi)
        stated = harmonic(d // 4) / (32 * d)
        assert scaled >= stated
        print(f"{d:2} {d // 4:8}  {float(area)/tau:.8f}  "
              f"{exp(-5/8)*float(scaled):.9f}    {exp(-5/8)*float(stated):.9f}")
    print("Weyl quadrature and lag projection (D=8,12): errors < 1e-12.")
    print("Normalized DFT covariance errors < 1e-12. Cell lengths and harmonic sums exact.")
    print("LB columns evaluate formulas, not sampled expectations or physical partner weights.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    main()
