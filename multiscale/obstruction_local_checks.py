"""Finite sum/difference checks for inputs with identical local reductions.

The flag contributes one bit at both times. Only the finite matrices are
tested here, not their realization by the continuous Newtonian flow.
"""

import math
import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def _labels(p, d):
    return np.indices((p,)*d).reshape(d, -1).T


def _quadratic(p, d, rank):
    """Coefficients for q = |L(k+l)|^2/2 + k^T H k/2 over the prime field."""
    k = _labels(p, d)
    # Both triangular matrices are invertible. If T consists of the first
    # rank rows of the lower triangular matrix then H = T^T T has that rank.
    upper = np.triu(np.ones((d, d), dtype=int))
    t = upper.T[:rank]
    ax = (k[:, None] + k[None, :]) % p
    row_phase = np.sum((ax @ upper.T)**2, axis=2)
    extra = np.sum((k @ t.T)**2, axis=1)
    phase = (pow(2, -1, p)*(row_phase + extra[:, None])) % p
    return np.exp(2j*np.pi*phase/p)/len(k)


def _propagate(matrix, p, d):
    """Permute child coordinates by (k,l) -> (k+l,k-l), keeping both flags."""
    k = _labels(p, d)
    place = p**np.arange(d-1, -1, -1)
    rows = ((k[:, None] + k[None, :]) % p) @ place
    cols = ((k[:, None] - k[None, :]) % p) @ place
    count = len(k)
    flags = len(matrix)//count
    blocks = matrix.reshape(flags, count, flags, count).transpose(0, 2, 1, 3)
    output = np.zeros_like(blocks)
    output[:, :, rows, cols] = blocks
    return output.transpose(0, 2, 1, 3).reshape(matrix.shape)


def _reductions(matrix):
    return matrix @ matrix.conj().T, matrix.T @ matrix.conj()


def _entropy(matrix, expected_rank):
    """Check the entire Schmidt spectrum and return the entropy in bits."""
    weights = np.linalg.svd(matrix, compute_uv=False)**2
    expected = np.zeros_like(weights)
    expected[:expected_rank] = 1/expected_rank
    np.testing.assert_allclose(weights, expected, atol=2e-13, rtol=0)
    weights = weights[weights > 0]
    return -np.dot(weights, np.log2(weights))


def _flagged(p, half, swap):
    """Two equally weighted parents, with active and passive child factors."""
    k = _labels(p, half)
    count = len(k)**2
    active = _quadratic(p, half, half if swap else 0)
    # Equal passive phases separate after the map. Opposite flag choices
    # leave a full-rank mixed term between the sum and difference.
    phase = (pow(2, -1, p)*np.sum(k**2, axis=1)) % p
    passive = [np.exp(2j*np.pi*j*phase/p)/math.sqrt(len(k)) for j in (0, 1)]
    matrix = np.zeros((2*count, 2*count), complex)
    for j in (0, 1):
        other = j ^ swap
        block = np.kron(active, np.outer(passive[j], passive[other]))
        matrix[j*count:(j+1)*count, other*count:(other+1)*count] = block/math.sqrt(2)
    return matrix


def check_local():
    """Print normalized finite entropies and test both full input marginals."""
    p, d = 3, 4
    count = p**d
    scale = math.log2(count)
    print(f"Sum/difference map over F_{p}^{d}. K = {count} children per parent.")
    print("Both input marginals are I/K. Entropies in units of log2 K.")
    print("rank H    input   output   change")
    for rank in range(d+1):
        state = _quadratic(p, d, rank)
        for rho in _reductions(state):
            np.testing.assert_allclose(rho, np.eye(count)/count, atol=2e-13, rtol=0)
        initial = _entropy(state, count)/scale
        final = _entropy(_propagate(state, p, d), p**rank)/scale
        np.testing.assert_allclose([initial, final], [1, rank/d], atol=1e-12, rtol=0)
        change = 0. if abs(final-initial) < 1e-12 else final-initial
        print(f"{rank:6d}{initial:9.2f}{final:9.2f}{change:+9.2f}")

    print("Two flags. Both input marginals agree. Values are (S - 1 bit)/log2 K.")
    print("pairing   rank in   rank out    input   output   change")
    matched, swapped = (_flagged(p, d//2, swap) for swap in (0, 1))
    for left, right in zip(_reductions(matched), _reductions(swapped)):
        np.testing.assert_allclose(left, right, atol=2e-13, rtol=0)
    for name, state, target in (("matched", matched, 0), ("swapped", swapped, 1)):
        rank_in = 2*p**(d//2)
        rank_out = 2*count**target
        initial = (_entropy(state, rank_in) - 1)/scale
        final = (_entropy(_propagate(state, p, d), rank_out) - 1)/scale
        np.testing.assert_allclose([initial, final], [.5, target], atol=1e-12, rtol=0)
        if abs(final) < 1e-12:
            final = 0.
        print(f"{name:8}{rank_in:9d}{rank_out:11d}{initial:9.2f}"
              f"{final:9.2f}{final-initial:+9.2f}")


if __name__ == "__main__":
    check_local()
