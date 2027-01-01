"""Finite checks for the independent-record argument. Only NumPy is required.

No Newtonian propagation, limiting statement or codebook size is tested.
"""
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def gaussian(rng, shape):
    return (rng.normal(size=shape) + 1j*rng.normal(size=shape))/np.sqrt(2)


def unit(x):
    return x / np.linalg.norm(x)


def flatten(t, rows):
    """Use the indicated axes as row coordinates, keeping all other axes."""
    cols = tuple(i for i in range(t.ndim) if i not in rows)
    height = int(np.prod([t.shape[i] for i in rows]))
    return t.transpose(rows + cols).reshape(height, -1)


def op(t):
    return np.linalg.norm(t, 2)


def contraction(rng, u, cubature=False):
    """Compare the direct output, the R contraction and the centered channel."""
    na, nb, ni, ny = u.shape
    r = np.einsum("abiy,cbjz->ijacyz", u, u.conj())
    y, f = unit(gaussian(rng, ny)), unit(gaussian(rng, na))
    yy = np.outer(y, y.conj())
    eye = np.eye(ni)
    mean = np.einsum("iiacyz,yz->ac", r, yy)

    def reduced(g):
        z = np.einsum("abiy,i,y->ab", u, g, y)
        return z @ z.conj().T

    # The complex Gaussian has covariance I. No division by ni is used here.
    direct_mean = sum(reduced(e) for e in eye)
    np.testing.assert_allclose(mean, direct_mean, atol=1e-11, rtol=1e-11)
    balanced = flatten(u, (1, 2))  # (b,i) by (a,y)
    tall = flatten(u, (0, 1, 2))
    quadratic = np.linalg.norm(balanced @ np.kron(f.conj(), y))**2
    np.testing.assert_allclose(np.vdot(f, mean @ f), quadratic, atol=1e-11)
    np.testing.assert_allclose(mean.trace(), np.linalg.norm(tall @ y)**2, atol=1e-11)
    assert op(mean) <= op(balanced)**2 + 1e-10
    assert np.linalg.norm(mean) <= op(balanced)*op(tall) + 1e-10

    for _ in range(8):
        g = gaussian(rng, ni)
        centered = np.einsum("ij,ijacyz->acyz", np.outer(g, g.conj()) - eye, r)
        via_r = mean + np.einsum("acyz,yz->ac", centered, yy)
        np.testing.assert_allclose(via_r, reduced(g), atol=1e-10, rtol=1e-11)

    if cubature:
        # Each variable is zero with probability 1/2, else sqrt(2) times
        # a uniform cube root of unity. This matches all moments E[g^a gbar^b]
        # for 0 <= a,b <= 2 of a standard circular complex Gaussian.
        points = np.r_[0, np.sqrt(2)*np.exp(2j*np.pi*np.arange(3)/3)]
        weights = np.array([1/2, 1/6, 1/6, 1/6])
        second = 0.
        for choice in np.ndindex((4,)*ni):
            g = points[list(choice)]
            center = np.tensordot(np.outer(g, g.conj()) - eye, r, axes=2)
            second += weights[list(choice)].prod()*np.linalg.norm(center)**2
        np.testing.assert_allclose(second, np.linalg.norm(r)**2, rtol=1e-11)
        print(f"Gaussian centered channel: {4**ni} cubature nodes,"
              f" E[HS^2] = sum_ij HS(R_ij)^2 = {second:.6f}")

    # R has axes i,j,a,a',y,y'. Test both balanced blocks and both stacks.
    return np.array([op(flatten(r, axes)) for axes in
                     ((0, 2, 3), (1, 2, 3), (2, 3), (0, 1, 2, 3))])


def sumdiff(p):
    """The permutation (i,y) -> (i+y,i-y) mod an odd prime."""
    i, y = np.indices((p, p))
    u = np.zeros((p,)*4, complex)
    u[(i+y) % p, (i-y) % p, i, y] = 1
    return u


def smooth_grid(n):
    """A finite sample of a smooth packet kernel, with no unitarity assumption."""
    a, b, i, y = np.meshgrid(*([np.linspace(-1, 1, n)]*4), indexing="ij")
    da, db = a-(i+y+.1*y*y), b-(i-y+.1*i*i)
    sigma = 1.3/(n-1)
    return np.exp(-(da*da+db*db)/(2*sigma**2) + 1j*(a*y-b*i)/sigma)


def check_tensors(rng):
    print("\nCentered contractions. Axis order of U is (a,b,i,y).")
    dense = gaussian(rng, (3, 4, 3, 2))
    norms = contraction(rng, dense, cubature=True)
    print("R flattening norms: rows (i,a,a'), (j,a,a'), (a,a'), (i,j,a,a').")
    print("model          block 1    block 2       wide       tall")

    def report(label, values):
        print(f"{label:11}" + "".join(f"{n:11.6f}" for n in values))

    report("dense", norms)
    for p in (3, 5, 7):
        norms = contraction(rng, sumdiff(p))
        np.testing.assert_allclose(norms, [1, 1, np.sqrt(p), np.sqrt(p)], atol=1e-11)
        report(f"mod {p}", norms)
    for n in (4, 6):
        report(f"smooth {n}", contraction(rng, smooth_grid(n)))


def outer_test(f, g, distances, radius, order):
    """Choose a maximal separated set of good rows and compare the exterior."""
    d = np.outer(f, f.conj()) - np.outer(g, g.conj())
    square = abs(d)**2
    total = square.sum(axis=1)
    far = (square * (distances > radius)).sum(axis=1)
    eta = np.sqrt(far.sum())
    good = (total > 0) & (4*far <= total)
    exterior = np.ones(len(f), dtype=bool)
    selected = []
    for j in order:
        if good[j] and exterior[j]:
            selected.append(j)
            exterior &= distances[j] > 2*radius
    assert not np.any(exterior & good) and len(selected) <= 2
    assert np.all((distances[selected] <= radius).sum(axis=0) <= 1)

    a, b = f[exterior], g[exterior]
    dot = np.vdot(b, a)
    phase = dot/abs(dot) if dot != 0 else 1
    error2 = np.linalg.norm(a-phase*b)**2
    outside = np.sqrt(square[np.ix_(exterior, exterior)].sum())
    tol = 1e-11*(1+np.vdot(f, f).real+np.vdot(g, g).real)
    assert outside <= 2*eta + tol
    assert error2 <= np.sqrt(2)*outside + tol
    assert error2 <= 2*np.sqrt(2)*eta + tol
    return len(selected), error2/(2*np.sqrt(2)*eta) if eta > tol else 0.


def check_exterior(rng):
    print("\nExterior of the selected closed 2r-balls.")
    print("Ratio = min_phase ||f-phase*g||^2 on exterior / (2 sqrt(2) eta).")
    print("model          cases    0 balls    1 ball   2 balls   max ratio")

    def report(label, samples):
        sizes, ratios = zip(*samples)
        counts = np.bincount(sizes, minlength=3)
        assert counts[2] > 0
        print(f"{label:11}{len(sizes):9d}" + "".join(f"{n:10d}" for n in counts)
              + f"{max(ratios):12.6f}")

    # All sequences on four sites, including zero rows and exact equality.
    alphabet = np.array([0, 1, 1j])
    sequences = alphabet[np.indices((3,)*4).reshape(4, -1).T]
    dist = abs(np.subtract.outer(np.arange(4), np.arange(4)))
    report("exhaustive", (outer_test(f, g, dist, radius, range(4))
                          for f in sequences for g in sequences for radius in (0, 1, 2)))

    cases = []
    for _ in range(120):
        n = 24
        points = rng.uniform(-1, 1, (n, 3))
        dist = np.linalg.norm(points[:, None]-points, axis=-1)
        f, g = gaussian(rng, n), gaussian(rng, n)
        for r in (0., .4, 1.5, 4.):
            cases.append(outer_test(f, g, dist, r, rng.permutation(n)))
        # Two dominant, well separated sites, plus small nonzero tails.
        i, j = np.unravel_index(dist.argmax(), dist.shape)
        f[i] += 100
        g[j] += 100j
        cases.append(outer_test(f, g, dist, .25, rng.permutation(n)))
    report("random 3D", cases)


def tails(x):
    # tail[l] is the Hilbert-Schmidt distance to matrices of rank <= l.
    s = np.linalg.svd(x, compute_uv=False)
    return np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1], 0])


def check_tails(rng):
    print("\nRank-r perturbations plus an optional small residual.")
    print("rank    pairs     max residual   max absolute change in tail^2")
    for r in (1, 3, 7):
        changes, residuals = [], []
        for _ in range(16):
            x = unit(gaussian(rng, (24, 30)))
            q = np.linalg.qr(gaussian(rng, (24, r)))[0]
            # Apply a rank-r reflection to only the first 15 columns.
            y = x.copy()
            y[:, :15] -= 2*q @ (q.conj().T @ x[:, :15])
            assert np.linalg.matrix_rank(y-x, tol=1e-10) == r
            assert abs(np.linalg.norm(y)-1) < 1e-12
            for delta in (0., .005):
                z = unit(y+delta*unit(gaussian(rng, y.shape))) if delta else y
                eps = np.linalg.norm(z-y)
                a, b = tails(x), tails(z)
                ell = np.arange(len(a))
                shifted = np.minimum(ell+r, len(a)-1)
                assert np.all(a[shifted] <= b + eps + 1e-11)
                assert np.all(b[shifted] <= a + eps + 1e-11)
                diff = abs(a*a-b*b)
                assert np.all(diff <= r/(ell+1) + 2*eps + 1e-11)
                changes.append(diff.max())
                residuals.append(eps)
        print(f"{r:4d}{len(changes):9d}{max(residuals):17.6f}{max(changes):32.6f}")


def check_table():
    """Independent records on two ternary chirp coordinates per particle."""
    p = 3
    coords = np.indices((p, p)).reshape(2, -1).T
    phases = np.exp(2j*np.pi*(coords @ (coords**2).T)/p)
    u = sumdiff(p)
    table = np.zeros((p*p, p*p))
    for i, x in enumerate(phases):
        for j, y in enumerate(phases):
            # Two independent copies of the sum-difference permutation.
            z = np.einsum("abiy,cdjz,ij,yz->acbd", u, u, x.reshape(p, p),
                          y.reshape(p, p), optimize=True).reshape(p*p, p*p)/(p*p)
            prob = np.linalg.svd(z, compute_uv=False)**2
            table[i, j] = -prob @ np.log(prob.clip(min=1e-30))/np.log(p*p)
    target = (coords[:, None] != coords).mean(axis=-1)
    np.testing.assert_allclose(table, target, atol=1e-11)
    records = [np.zeros(len(coords), int), *coords.T, np.arange(len(coords))]

    def grouping(code):
        return [np.flatnonzero(code == k) for k in np.unique(code)]

    groups = [grouping(code) for code in records]
    print("\nNormalized entropy on the 9 by 9 chirp table.")
    print("Block diameters for retained coordinates: none, first, second, both.")
    for rows in groups:
        dr = max(np.ptp(table[row], axis=0).max() for row in rows)
        widths = []
        for cols in groups:
            dc = max(np.ptp(table[:, col], axis=1).max() for col in cols)
            width = max(np.ptp(table[np.ix_(row, col)]) for row in rows for col in cols)
            assert max(dr, dc)-1e-11 <= width <= dr+dc+1e-11
            widths.append(width)
        print("".join(f"{w:8.3f}" for w in widths))


def check_joint(rng):
    """Check the two regimes of (34) with overlapping components."""
    def top(x):
        return np.sqrt(np.cumsum(np.linalg.svd(x, compute_uv=False)**2))

    low_ratios, high_ratios = [], []
    for r, k in ((6, 3), (12, 8), (16, 9)):
        for _ in range(16):
            z = unit(gaussian(rng, (48, 56)))
            a = np.zeros_like(z)
            a[:r] = rng.uniform(.2, .95, size=(r, z.shape[1]))*z[:r]
            y = z-a
            assert np.vdot(y, a).real > 0 and np.linalg.norm(y) <= 1
            u, s, vh = np.linalg.svd(a, full_matrices=False)
            kept = (u[:, :k]*s[:k]) @ vh[:k, :]
            eps = .002
            yhat = (1-eps)*y
            ahat = kept + eps*unit(gaussian(rng, a.shape))
            ell = np.arange(1, k+1)
            low = abs(top(z)[:k]-top(ahat+yhat)[:k])
            bound = np.sqrt(ell/(k+1))*np.linalg.norm(a) + 2*eps
            low_ratios.append((low/bound).max())
            # Compare to the exceptional term alone using full rank r.
            ell = np.arange(2*r, len(z)+1)
            high = abs(tails(z)[ell]**2-tails(yhat)[ell]**2)
            high_ratios.append((high/(r/(ell+1)+2*eps)).max())
    assert max(low_ratios+high_ratios) <= 1+1e-10
    print("\nJoint pure states. Error / bound for the two ranges of (34).")
    print(f"{len(low_ratios)} overlapping pairs: low {max(low_ratios):.6f}, "
          f"high {max(high_ratios):.6f}")


if __name__ == "__main__":
    seed = 20270101
    print(f"Seed {seed}. Finite models only. No Newtonian evolution or limit tests.")
    rng = np.random.default_rng(seed)
    check_tensors(rng)
    check_exterior(rng)
    check_tails(rng)
    check_table()
    check_joint(rng)
    print("All assertions passed.")
