"""Finite cyclic phase-noise experiment. Requires Python 3.9+ and NumPy.
Run: python phase_noise.py > phase_noise.csv
The only noisy input is particle 1. Particle 2 has constant phase.
We average pure-state entanglement over draws, never the input states.
"""
import csv
import sys
import numpy as np

SEED = 20270101
DRAWS = 256
ROOTS = (9, 27, 81, 243)

def phase(n, period):
    """Repeated chirp. Its noiseless Schmidt spectrum is flat on period modes."""
    assert n % period == 0 and n % 2 and period % 2
    j = np.arange(n, dtype=np.int64) % period
    return 2*np.pi*((j*j) % period)/period

def spectrum(theta):
    n = theta.shape[-1]
    p = np.abs(np.fft.fft(np.exp(1j*theta), axis=-1)/n)**2
    np.testing.assert_allclose(p.sum(axis=-1), 1., atol=1e-12, rtol=0)
    return p

def entropy(p):
    return -(p*np.log2(np.maximum(p, np.finfo(float).tiny))).sum(axis=-1)

def check():
    rng = np.random.default_rng(13)
    for n in (3, 5, 9, 15, 25, 81):
        u, v = np.indices((n, n))
        x = ((u+v)*((n+1)//2)) % n
        theta = rng.normal(size=n)
        matrix = np.exp(1j*theta[x])/n
        direct = np.linalg.svd(matrix, compute_uv=False)**2
        np.testing.assert_allclose(direct, np.sort(spectrum(theta))[::-1],
                                   rtol=1e-11, atol=1e-13)

def experiment():
    rng = np.random.default_rng(SEED)
    for root in ROOTS:
        n = root**2
        L = np.log2(n)
        settings = [('clean', 0.), ('fixed_0.1', .1), ('fixed_0.3', .3),
                    ('fixed_1', 1.), ('power', n**(-.25)),
                    ('log', L**(-.5)), ('slow', L**(-.25))]
        for label, d in [('flat',1), ('half',root), ('full',n)]:
            theta = phase(n, d)
            s0 = float(entropy(spectrum(theta)))
            np.testing.assert_allclose(s0, np.log2(d), atol=1e-11)
            for schedule, sigma in settings:
                q = -np.expm1(-sigma*sigma)
                c = (1-q)*np.log2(d)/L+q
                if sigma == 0:
                    values = np.full(DRAWS, s0)
                else:
                    batches = []
                    for start in range(0, DRAWS, 16):
                        noise = rng.standard_normal((min(16,DRAWS-start),n))
                        batches.append(entropy(spectrum(theta+sigma*noise)))
                    values = np.concatenate(batches)
                avg = values.mean()
                se = values.std(ddof=1)/np.sqrt(DRAWS)
                # H(E p) computed on the two groups of Fourier bins.
                a, b = (1-q)/d+q/n, q/n
                upper = -d*a*np.log2(a) - ((n-d)*b*np.log2(b) if b else 0.)
                lower = max(0., upper - 6*q/np.log(2))
                yield (n,label,d,schedule,sigma,DRAWS,avg,se,avg/L,c,
                       lower,upper)

if __name__ == '__main__':
    check()
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('N,base,period,schedule,sigma_rad,draws,mean_bits,se_bits,mean_over_log2N,leading_coefficient,lower_mean_bits,upper_mean_bits'.split(','))
    writer.writerows(experiment())
