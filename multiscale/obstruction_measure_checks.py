"""Finite moment, Poisson and joint measurement checks for Part XI."""
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import comb, factorial, log2, prod

import numpy as np


def _laws(m):
    """Split the signed interpolation weights, then undo size bias."""
    nodes = [2**j for j in range(m+1)]
    weights = [Fraction(1, prod(x-y for y in nodes if y != x)) for x in nodes]
    for k in range(m):
        assert sum(w*x**k for w, x in zip(weights, nodes)) == 0
    laws = []
    for sign in (1, -1):
        mass = sum(abs(w) for w in weights if sign*w > 0)
        law = {x: abs(w)/(mass*x) for x, w in zip(nodes, weights) if sign*w > 0}
        law[0] = 1-sum(law.values())
        assert min(law.values()) >= 0 and sum(law.values()) == 1
        assert sum(x*p for x, p in law.items()) == 1
        laws.append(law)
    for k in range(m+2):
        a, b = [sum(x**k*p for x, p in law.items()) for law in laws]
        assert (a == b) == (k <= m)
    return laws


def _poisson_tv(m, n, size):
    """Bound omitted Poisson tails by a factorial moment, not by subtraction."""
    laws = _laws(m)
    with localcontext() as ctx:
        ctx.prec = 80
        scale = Decimal(n)/size
        xmax = 2**m
        cut = 40
        tail = (scale*xmax)**(cut+1)/factorial(cut+1)
        rows = []
        for law in laws:
            row = [Decimal(0)]*(cut+1)
            for x, prob in law.items():
                rate = scale*x
                term = (-rate).exp()*prob.numerator/prob.denominator
                for k in range(cut+1):
                    row[k] += term
                    term *= rate/(k+1)
            assert abs(1-sum(row)) <= tail + Decimal("1e-75")
            rows.append(row)
        tv = sum(abs(a-b) for a, b in zip(*rows))/2
        # The (m+1)-st derivative of a Poisson law has l1 norm <= 2^(m+1).
        # Both laws have E W = 1 and W <= xmax.
        bound = (2*scale)**(m+1)*xmax**m/factorial(m+1)
        assert 0 < tv and tv+tail < bound and tail < Decimal("1e-45")
        return float(tv), float(bound)


def _copy_average(law, size, q, words, fourier):
    # Integrate all phase monomials of degree at most q in each direction.
    roots = np.exp(2j*np.pi*np.arange(q+1)/(q+1))
    phases = np.array(list(product(roots, repeat=size)))
    rho = np.zeros((len(words), len(words)), complex)
    samples = np.zeros(len(words))
    for weights in product(law, repeat=size):
        mass = float(prod(law[x] for x in weights))
        if not mass:
            continue
        # Same convention in both calculations on the all-zero event.
        p = np.array(weights)/sum(weights) if any(weights) else np.full(size, 1/size)
        samples += mass*p[words].prod(axis=1)
        psi = (phases*np.sqrt(p)) @ fourier.T
        copies = psi[:, words].prod(axis=2)
        rho += mass*(copies.T @ copies.conj())/len(phases)
    return rho, samples


def _check_copies(q):
    size = 3
    indices = np.arange(size)
    fourier = np.exp(2j*np.pi*np.outer(indices, indices)/size)/np.sqrt(size)
    words = np.array(list(product(indices, repeat=q)))
    occupation = np.count_nonzero(words[:, :, None] == indices, axis=1)
    _, labels, counts = np.unique(occupation, axis=0, return_inverse=True,
                                  return_counts=True)
    labels = labels.ravel()
    # Columns are normalized sums over all words with the same occupation.
    basis = np.eye(len(counts))[labels]/np.sqrt(counts)
    transform = np.ones((1, 1))
    for _ in range(q):
        transform = np.kron(transform, fourier)
    basis = transform @ basis
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(len(counts)),
                               rtol=0, atol=1e-13)
    rows = []
    for law in _laws(3):
        rho, samples = _copy_average(law, size, q, words, fourier)
        masses = np.bincount(labels, weights=samples)
        expected = (basis*masses) @ basis.conj().T
        np.testing.assert_allclose(rho, expected, rtol=0, atol=1e-13)
        assert abs(np.trace(rho)-1) < 1e-13
        rows.append((rho, samples, masses))
    diff, ordered, grouped = (a-b for a, b in zip(*rows))
    trace_distance = abs(np.linalg.eigvalsh(diff)).sum()/2
    assert abs(trace_distance-abs(ordered).sum()/2) < 1e-13
    assert abs(trace_distance-abs(grouped).sum()/2) < 1e-13
    if q == 1:
        assert trace_distance < 1e-13
    else:
        assert trace_distance > 1e-6
    return trace_distance


def _check_empirical_bias():
    """Compute the mean in (29) by binomial marginals, without sampling."""
    laws = [[1]+[0]*7, [0.5, 0.5]+[0]*6, [1/8]*8,
            [k/36 for k in range(1, 9)]]
    print("Empirical entropy in bits (N=8, four laws, exact binomial sums).")
    print("  q     max bias      bound    max absolute bias after midpoint correction")
    for q in [1, 2, 8, 32]:
        bound = log2(1+7/q)
        biases = []
        for p in laws:
            truth = -sum(x*log2(x) for x in p if x)
            mean = -sum(comb(q, k)*x**k*(1-x)**(q-k)*(k/q)*log2(k/q)
                        for x in p for k in range(1, q+1))
            bias = truth-mean
            assert -1e-12 <= bias <= bound+1e-12
            assert abs(mean+bound/2-truth) <= bound/2+1e-12
            biases.append(bias)
        corrected = max(abs(b-bound/2) for b in biases)
        print(f"{q:3d} {max(biases):12.6f} {bound:10.6f} {corrected:16.6f}")


def check_measurements():
    for m in range(1, 8):
        _laws(m)
    print("Matched iid weights: exact moments through m, different at m+1 (m=1..7).")
    n, size = 8, 512
    tv, bound = _poisson_tv(4, n, size)
    print(f"Poisson mixtures (m=4, n={n}, K={size}): one-site TV {tv:.8e}, "
          f"bound {bound:.8e}, product TV <= {size*bound:.8f}.")
    distances = [_check_copies(q) for q in range(1, 4)]
    print("Fourier phase average (K=3, m=3, q=1..3): trace distance = "
          "ordered sample TV = occupancy TV " + ", ".join(f"{d:.8f}" for d in distances) + ".")
    _check_empirical_bias()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Run without -O or PYTHONOPTIMIZE.")
    check_measurements()
