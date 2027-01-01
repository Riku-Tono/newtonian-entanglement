"""Exact integer checks for the two Fock-space and minimax certificates.
Python >=3.9, standard library only. No floating-point arithmetic.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from pathlib import Path
import json


def require(cond):
    if not cond:
        raise ArithmeticError('certificate inequality failed')


S = 10 ** 16
K = 40
M = 512
N = 128
weights = json.loads(Path(__file__).with_name('weights.json').read_text('utf8'))


def sqrt_floor(x):
    return isqrt(x.numerator * S * S // x.denominator)


def atan_interval(x):
    a = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(20))
    return a, a + x**41 / 41


al, ah = atan_interval(F(1, 5))
bl, bh = atan_interval(F(1, 239))
pi_lo, pi_hi = 16*al - 4*bh, 16*ah - 4*bl
require(F(31415, 10000) < pi_lo < pi_hi < F(22, 7))

# diagonal L_n = (4/pi)*Gamma(n+3/2)/n!
diagonal = []
d = F(1)
for n in range(N):
    diagonal.append((2*(sqrt_floor(1/pi_hi))*d/S,
                     2*(1+sqrt_floor(1/pi_lo))*d/S))
    d *= F(2*n+3, 2*n+2)

# H[j] proportional to Gamma(j+3/2); normalized radial overlaps
H = [1]
for n in range(M):
    H.append((2*n+3)*H[-1])


@lru_cache(None)
def off_upper(n, m):
    r = isqrt(H[(n+m)//2]**2 * S*S // (H[n]*H[m]))
    return (r+1 + ((m-n)**2-2)) // ((m-n)**2-1)


def check_matrix(index, lam, energy):
    # n>=128, 0<z<=1.  For chi use upper L; for psi use lower L.
    require((lam-energy) * (1-F(131, 1100)) > F(131, 100) * 4 / pi_lo)
    require((energy*pi_hi/4)**2 * F(129, 128) < F(262, 300)**2)
    require(F(2, 3)**96 < F(1, S))
    worst_margin = S
    for sector, data in enumerate(weights[index]):
        def chi(n):
            return n % 4 != sector

        def weight(n):
            if n < K:
                z = data[n//2] * (S // 10**12)
                require(0 < z <= S)
                return z, z
            if not chi(n):
                return S, S
            z = S - sqrt_floor(F(131**2, 100**2*(n+1)))
            return z-1, z

        parity = sector % 2
        zw = {n: weight(n) for n in range(parity, M+1, 2)}
        for n in range(parity, N, 2):
            Llo, Lhi = diagonal[n]
            factor = 1 + ((lam-energy)/Lhi if chi(n) else -energy/Llo)
            lhs = factor * zw[n][0] * S
            rhs = S + sum(off_upper(n,m)*zw[m][1] for m in zw if m != n)
            require(lhs > rhs)
            worst_margin = min(worst_margin, int((lhs-rhs)//S))
    print('lambda', lam, 'energy >=', energy, 'minimum finite margin >=', worst_margin, '/', S)


def lower(m, sigma, lam, energy):
    rho = F(sqrt_floor(1-(2*m*m-1)**4), S)
    d = (1-1/(1+(1-rho)*sigma*sigma/2))/2
    return (energy-lam*d) * F(sqrt_floor(1/(1+2/sigma**2)), S) / 2


e1, e2 = F(107415, 100000), F(1098, 1000)
check_matrix(0, 3, e1)
check_matrix(1, 6, e2)
v = lower(F(4, 5), F(114, 25), 3, e1)
require(v > F(490758, 1000000))
print('m=4/5: liminf sqrt(q) R1 > 0.490758')
for i in range(7460, 7680):
    u = F(i, 10000)
    v = lower(u+F(1, 10000), F(7), 6, e2)
    require(v > 0 and 2*pi_lo*u*u*v*v > 1)
print('0.746 <= m <= 0.768: strict asymptotic separation, 220 intervals')
