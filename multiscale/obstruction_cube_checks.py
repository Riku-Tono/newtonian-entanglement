"""Finite sum-difference examples only. No test of a continuous coincidence theorem."""
from itertools import combinations

import numpy as np


def _clipped_pair(blocks, m):
    """Exhibit antipodes with a chosen linear readout zero on both clips."""
    nodes = np.linspace(-1., 1., blocks)
    v = np.vander(nodes, m+1, increasing=True)
    # If m+1 entries were unsaturated, the corresponding least singular
    # value would be at most sqrt(m+1)*tau on this unit vector.
    least = min(np.linalg.svd(v[list(rows)], compute_uv=False)[-1]
                for rows in combinations(range(blocks), m+1))
    tau = least/(2*np.sqrt(m+1))
    inside = np.rint(np.linspace(0, blocks-1, m+2)[1:-1]).astype(int)
    outside = np.setdiff1d(np.arange(blocks), inside)

    # Read a[inside] - W a[outside]. Each row of W has l1 norm below 1/2.
    w = (-1./np.arange(3, 3+m)[:, None])**np.arange(1, len(outside)+1)
    read = np.eye(blocks)[inside] - w @ np.eye(blocks)[outside]
    # Start with the polynomial whose zeros are exactly the inside nodes.
    x0 = np.polynomial.polynomial.polyfromroots(nodes[inside])
    x0 /= np.linalg.norm(x0)
    signs = np.sign(v[outside] @ x0)
    target = w @ signs
    # Orthogonal correction sets the unsaturated values to W times the signs.
    shift = np.linalg.lstsq(v[inside], tau*target, rcond=None)[0]
    x = shift + np.sqrt(1-shift @ shift)*x0
    np.testing.assert_allclose(x @ x, 1, atol=1e-12, rtol=0)
    a = np.clip(v @ x/tau, -1., 1.)
    opposite = np.clip(v @ (-x)/tau, -1., 1.)
    np.testing.assert_array_equal(a[outside], signs)
    np.testing.assert_allclose(a[inside], target, atol=1e-9, rtol=0)
    np.testing.assert_allclose(read @ a, read @ opposite, atol=2e-9, rtol=0)
    np.testing.assert_array_equal(opposite, -a)
    assert np.count_nonzero(abs(a) < 1) == m
    return a, read


def _chirp(a, p):
    """An even phase on the centered representatives of F_p."""
    k = np.arange(p)-p//2
    residue = (k*k+p//2) % p-p//2
    return np.exp((2j*np.pi/p)*np.asarray(a)[..., None]*residue)


def _entropy(matrix, p):
    weights = np.linalg.svd(matrix, compute_uv=False)**2
    np.testing.assert_allclose(weights.sum(axis=-1), 1, atol=1e-12, rtol=0)
    return -(weights*np.log(weights.clip(min=1e-30))).sum(axis=-1)/np.log(p)


def _blocks(a, b, p):
    """Entropies in units of log(p) for individual sum-difference blocks."""
    x, y = _chirp(a, p), _chirp(b, p)
    k = np.arange(p)-p//2
    u, v = (k[:, None]+k) % p, (k[:, None]-k) % p
    matrix = np.zeros((len(a), p, p), complex)
    matrix[:, u, v] = x[:, :, None]*y[:, None, :]/p
    return _entropy(matrix, p)


def _correlations(a, b, p):
    """All lags for each factor. The product correlation is their tensor product."""
    def cyclic(z):
        return np.array([np.vdot(z, np.roll(z, k)) for k in range(p)])

    for x, y in zip(_chirp(a, p), _chirp(b, p)):
        np.testing.assert_allclose(np.correlate(x, x, "full"), np.correlate(y, y, "full"),
                                   atol=1e-11, rtol=0)
        np.testing.assert_allclose(cyclic(x), cyclic(y), atol=1e-11, rtol=0)


def _direct_product():
    """Independently assemble the full three-coordinate matrix over F_5."""
    p = 5
    a = np.array([1., -.375, -1.])
    b = np.array([1., 0., -1.])
    grid = np.indices((p,)*3).reshape(3, -1).T
    x = grid-p//2
    digits = p**np.arange(2, -1, -1)
    rows = ((x[:, None]+x) % p) @ digits
    cols = ((x[:, None]-x) % p) @ digits
    y = _chirp(b, p)[np.arange(3), grid].prod(axis=1)
    reference = None
    for signs in np.ndindex((2,)*3):
        az = a*(1-2*np.array(signs))
        z = _chirp(az, p)[np.arange(3), grid].prod(axis=1)
        matrix = np.zeros((p**3, p**3), complex)
        matrix[rows, cols] = np.outer(z, y)/p**3
        np.testing.assert_allclose(_entropy(matrix, p), _blocks(az, b, p).sum(),
                                   atol=1e-11, rtol=0)
        # With side 2p-1 there is no wraparound in the linear correlation.
        correlations = []
        for n in (p, 2*p-1):
            spectrum = np.fft.fftn(z.reshape((p,)*3), s=(n,)*3, axes=(0, 1, 2))
            correlations.append(np.fft.ifftn(abs(spectrum)**2)/p**3)
        if reference is None:
            reference = correlations
        for value, base in zip(correlations, reference):
            np.testing.assert_allclose(value, base, atol=1e-12, rtol=0)
    print("F_5^3: all 8 sign patterns, full matrix entropy and both autocorrelations.")


def check_cube():
    """Run deterministic examples with explicitly chosen linear readouts."""
    print("Finite phase cubes only. No continuous coincidence theorem is tested.")
    _direct_product()
    p = 7
    print("F_7: clipped Vandermonde pairs. Entropy divided by B log(7).")
    print("  B   m       low      high       gap    (B-m)/B")
    for blocks, m in ((4, 1), (6, 2), (8, 3), (8, 4), (8, 6)):
        a, _ = _clipped_pair(blocks, m)
        sat = abs(a) == 1
        b = np.where(sat, a, 0.)
        _correlations(a, -a, p)
        low, high = _blocks(a, b, p), _blocks(-a, b, p)
        np.testing.assert_allclose(low[sat], 0, atol=1e-11)
        np.testing.assert_allclose(high[sat], 1, atol=1e-11, rtol=0)
        np.testing.assert_allclose(low[~sat], high[~sat], atol=1e-11, rtol=0)
        gap = high.mean()-low.mean()
        np.testing.assert_allclose(gap, 1-m/blocks, atol=1e-11, rtol=0)
        print(f"{blocks:3d}{m:4d}{low.mean():10.6f}{high.mean():10.6f}"
              f"{gap:10.6f}{1-m/blocks:11.6f}")

    # Groups of sizes 4,8,16 with 1,2,4 unsaturated entries respectively.
    # Reversing group i changes the sum by 3*2^i and keeps the readout fixed.
    groups = [_clipped_pair(4*m, m) for m in (1, 2, 4)]
    a = np.concatenate([z for z, _ in groups])
    b = np.where(abs(a) == 1, a, 0.)
    baseline = _blocks(a, b, p).mean()
    gaps = []
    for mask in range(8):
        parts = [(-z if (mask >> i) & 1 else z) for i, (z, _) in enumerate(groups)]
        code = np.concatenate([read @ z for z, (_, read) in zip(parts, groups)])
        np.testing.assert_allclose(code, 0, atol=2e-9, rtol=0)
        other = np.concatenate(parts)
        _correlations(a, other, p)
        gaps.append(_blocks(other, b, p).mean()-baseline)
    np.testing.assert_allclose(gaps, 3*np.arange(8)/28, atol=1e-11, rtol=0)
    print(f"Groups 4,8,16: one common readout, fixed partner, baseline {baseline:.6f}.")
    print("Binary increments in units of 3/28:", *np.rint(np.array(gaps)*28/3).astype(int))


if __name__ == "__main__":
    check_cube()
