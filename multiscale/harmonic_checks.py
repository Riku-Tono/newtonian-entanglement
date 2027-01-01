"""One-axis harmonic flow and a finite integer model. No semiclassical limit test."""
import os
from itertools import product

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import block_diag, expm
from scipy.optimize import brentq


def check_flow():
    # Unit masses, k=1/2, relative frequency 1. Coordinates q1,p1,q2,p2.
    generator = np.array([[0, 1, 0, 0], [-0.5, 0, 0.5, 0],
                          [0, 0, 0, 1], [0.5, 0, -0.5, 0]])
    j = np.kron(np.eye(2), [[0, 1], [-1, 0]])
    pi = np.pi
    root_a = brentq(lambda x: np.cos(x)+x*np.sin(x), pi/2, pi, xtol=1e-14)
    root_b = brentq(lambda x: np.sin(x)-x*np.cos(x), pi, 1.5*pi, xtol=1e-14)
    print("One axis, k=1/2, omega=1. Flow checked against the matrix exponential.")
    print("        t      det A      det B  rank A  rank B")
    cases = [(0, (2, 0)), (pi/2, (2, 2)), (pi, (1, 2)),
             (2*root_a, (1, 2)), (2*pi, (2, 1)), (2*root_b, (2, 1))]
    for t, ranks in cases:
        c, s = np.cos(t), np.sin(t)
        free = np.array([[1, t], [0, 1]])
        rotation = np.array([[c, s], [-s, c]])
        a, b = (free+rotation)/2, (free-rotation)/2
        flow = np.block([[a, b], [b, a]])
        assert np.allclose(flow, expm(t*generator), rtol=0, atol=1e-11)
        assert np.allclose(flow.T @ j @ flow, j, rtol=0, atol=1e-12)
        det = np.linalg.det([a, b])
        assert np.allclose(det, [(2+2*c+t*s)/4, (2-2*c-t*s)/4], rtol=0, atol=1e-12)
        assert tuple(np.linalg.matrix_rank([a, b], tol=1e-10)) == ranks
        det[np.abs(det) < 1e-12] = 0
        print(f"{t:9.6f} {det[0]:10.6f} {det[1]:10.6f} {ranks[0]:7d} {ranks[1]:7d}")

    # At a full relative period the free center of mass still drifts.
    period = expm(2*pi*generator)
    assert np.allclose(period @ [0, 1, 0, 1], [2*pi, 1, 2*pi, 1], rtol=0, atol=1e-11)
    # Express positions in units of pi and subtract each local output momentum.
    units = np.diag([pi, 1, pi, 1])
    shear = np.kron(np.eye(2), [[1, -1], [0, 1]])
    expected = np.eye(4)
    expected[0, 3] = expected[2, 1] = 1
    assert np.allclose(shear @ np.linalg.solve(units, period @ units),
                       expected, rtol=0, atol=1e-11)
    print("At 2*pi the full flow is not the identity. Local relabeling verified.")
    check_gaussian(generator, sorted([t for t, _ in cases]+[1.5*pi, 2.5*pi]))


def check_gaussian(generator, times):
    # Unequal pure Gaussians. In units h/2 their physical covariances are
    # D_i D_i^T. The displacement laws in (22) are sqrt(h) D_i N(0,I).
    d1 = np.array([[1.5, 0], [0.4, 2/3]])
    d2 = np.array([[0.8, -0.3], [0, 1.25]])
    cov = block_diag(d1 @ d1.T, d2 @ d2.T)
    j = np.array([[0, -1], [1, 0]])
    eye = np.eye(2)
    print("\nOne-mode Gaussian purity, covariance vs. oscillatory integral (22).")
    print("        t  chart    covariance      integral    norm(K')")
    for t in times:
        left = expm(t*generator)[:2]
        purity = np.linalg.det(left @ cov @ left.T)**(-0.5)
        assert 0 < purity <= 1+1e-12
        finv = np.array([[1, t], [0, 1]])
        osc = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        dt = osc @ [[0, 0], [1, 0]] @ finv
        for chart, sign, u, v in [("A", 1, d1, d2), ("B", -1, d2, d1)]:
            def blocks(s):
                a, b = np.hsplit(expm(-s*generator)[:2], 2)
                return (a, b) if chart == "A" else (b, a)

            a, b = blocks(t)
            jac = abs(np.linalg.det(a))
            if jac < 1e-10:
                continue
            k = b @ np.linalg.inv(a)
            # Integrating exp(i X^T M Y) for independent standard normals.
            m = u.T @ k.T @ j @ v
            integral = 1/(jac*np.sqrt(np.linalg.det(eye + m @ m.T)))
            assert abs(integral-purity) < 1e-11
            w = np.linalg.inv(eye + sign*osc @ finv)
            assert np.allclose(k, 2*w-eye, atol=1e-11, rtol=0)
            dk = -2*sign*w @ dt @ w
            step = 1e-5
            ap, bp = blocks(t+step)
            am, bm = blocks(t-step)
            diff = (bp @ np.linalg.inv(ap) - bm @ np.linalg.inv(am))/(2*step)
            assert np.allclose(dk, diff, atol=1e-8, rtol=1e-6)
            assert np.linalg.matrix_rank(dk, tol=1e-10) == 1
            print(f"{t:9.6f} {chart:>6} {purity:13.9f} {integral:13.9f}"
                  f" {np.linalg.norm(dk, 2):11.6f}")
    print("K' has rank one and matches centered differences on each tested chart.")


def indices(m):
    # Each particle has K=m^2 labels. Each output coordinate pair is encoded
    # by a single integer, keeping the sums in 0,...,2m-2 without wraparound.
    x, u = np.indices((m, m)).reshape(2, -1)
    a = (x[:, None]+u)*m + u[:, None]
    b = a.T
    size = m*(2*m-1)
    assert np.unique(size*a+b).size == m**4
    return a, b, size


def mean_purity(m):
    # For rows (a,u),(a',u') and columns (b,v),(b',v') the two label
    # multisets match iff rows agree, columns agree, or u=u' and v=v'.
    # The last event gives m^6 rectangles. Each of the first two adds
    # m^3 sum_a count(x+v=a)^2 - m^5 more outside the last event.
    count = m**6 + 2*(m**4*(2*m*m+1)//3 - m**5)
    assert 3*count == m**4*(7*m*m-6*m+2) and count <= 4*m**6
    return count/m**8


def check_small(m):
    # Independent enumeration of occupied rectangles by inverse label lookup.
    a, b, size = indices(m)
    labels = {(a[i, j], b[i, j]): (i, j) for i, j in np.ndindex(a.shape)}
    surviving = 0
    for (r, s), (t, w) in product(labels, repeat=2):
        if (t, s) not in labels or (r, w) not in labels:
            continue
        plus = zip(labels[r, s], labels[t, w])
        minus = zip(labels[t, s], labels[r, w])
        surviving += all(sorted(p) == sorted(q) for p, q in zip(plus, minus))
    assert surviving/m**8 == mean_purity(m)
    print(f"m={m}: {surviving} surviving ordered rectangles, E[purity]={mean_purity(m):.9f}")
    if m == 2:
        # Cube roots integrate all phase exponents -2,...,2 exactly.
        k = m*m
        phases = np.exp(2j*np.pi*np.array(list(product(range(3), repeat=2*k)))/3)
        g = np.zeros((len(phases), size, size), complex)
        g[:, a, b] = phases[:, :k, None]*phases[:, None, k:]/k
        rho = g @ g.conj().transpose(0, 2, 1)
        exact = np.vdot(rho, rho).real/len(phases)
        assert abs(exact-mean_purity(m)) < 1e-12
        print(f"All {len(phases)} pairs of ternary phase lists: mean purity={exact:.9f}")


def check_signs(m):
    # On occupied rectangles the inverse linear map gives label1+label3 =
    # label2+label4 on each particle. Even multiplicities then imply matching
    # opposite-sign multisets: if 1=3 and 2=4, the common sums force 1=2.
    a, b, size = indices(m)
    k = m*m
    count = 1 << (2*k)
    batch = 2048
    total = 0
    # Keep integer amplitudes until division by K^4. Each Gram entry is
    # bounded by size <= 15, so squaring is exact in int16 for these checks.
    assert size <= 15
    for start in range(0, count, batch):
        bits = np.arange(start, min(start+batch, count))[:, None] >> np.arange(2*k)
        signs = 1 - 2*(bits & 1)
        g = np.zeros((len(signs), size, size), np.int16)
        g[:, a, b] = signs[:, :k, None]*signs[:, None, k:]
        gram = g @ g.transpose(0, 2, 1)
        total += int((gram*gram).sum(dtype=np.int64))
    mean = total/(count*k**4)
    assert 3*total == count*k**2*(7*m*m-6*m+2)
    assert mean == mean_purity(m)
    print(f"m={m}: all {count} pairs of sign lists, mean purity={mean:.9f}")


def check_shared_signs(m):
    a, b, size = indices(m)
    k = m*m
    # One bit per label, shared between the two particles. A rectangle
    # survives exactly when all eight occurrences have even multiplicity.
    masks = {(a[i, j], b[i, j]): (1 << i) ^ (1 << j) for i, j in np.ndindex(a.shape)}
    surviving = 0
    for (r, s), (t, w) in product(masks, repeat=2):
        if (t, s) in masks and (r, w) in masks:
            surviving += (masks[r, s] ^ masks[t, s] ^ masks[t, w] ^ masks[r, w]) == 0
    count = 1 << k
    signs = 1 - 2*((np.arange(count)[:, None] >> np.arange(k)) & 1)
    g = np.zeros((count, size, size), np.int16)
    g[:, a, b] = signs[:, :, None]*signs[:, None, :]
    gram = g @ g.transpose(0, 2, 1)
    total = int((gram*gram).sum(dtype=np.int64))
    assert total == count*surviving and surviving <= 105*k**3
    print(f"m={m}: all {count} shared sign lists, {surviving} even rectangles,"
          f" mean purity={surviving/k**4:.9f}")


def statistics(g):
    w = np.linalg.eigvalsh(g @ g.conj().T)
    assert w.min() > -1e-12 and abs(w.sum()-1) < 1e-12
    w = w[w > 0]
    return -(w @ np.log2(w)), w @ w


def run_size(m, rng, draws):
    a, b, size = indices(m)
    k = m*m
    flat = np.zeros((size, size), complex)
    flat[a, b] = 1/k
    s0, p0 = statistics(flat)
    # Flat matrix factors after local permutations into T and its transpose.
    z = np.arange(2*m-1)[:, None]-np.arange(m)
    tri = ((0 <= z) & (z < m))/m
    st, pt = statistics(tri)
    assert abs(s0-2*st) < 1e-10 and abs(p0-pt**2) < 1e-12
    samples = []
    for i in range(draws):
        f, g = np.exp(2j*np.pi*rng.random((2, k)))
        state = flat.copy()
        state[a, b] = np.outer(f, g)/k
        s, p = statistics(state)
        samples.append((s, p))
        if i == 0 and m == 2:
            sh, ph = statistics(np.kron(flat, state))
            assert abs(sh-s0-s) < 1e-10 and abs(ph-p0*p) < 1e-12
    entropy, purity = np.array(samples).T
    exact = mean_purity(m)
    # Monte Carlo sanity check only. The exact mean is checked separately.
    assert abs(purity.mean()-exact) <= 6*purity.std(ddof=1)/np.sqrt(draws) + 1e-12
    print(f"{m:3d} {k:4d} {s0:10.6f} {entropy.mean():10.6f} {entropy.std(ddof=1):10.6f}"
          f" {purity.mean():11.7f} {exact:11.7f} {4/k:11.7f} {np.log2(k):10.6f}")


if __name__ == "__main__":
    check_flow()
    print("\nFinite integer labels only, (x,u),(y,v) -> (x+v,u),(y+u,v). No modulo.")
    print("This check does not simulate continuous wave packets or prove a limit.")
    for m in (2, 3, 5):
        check_small(m)
    seed, draws = 20270101, 32
    print(f"\nIndependent uniform phases per particle and label. Seed {seed}, {draws} draws.")
    print("K=m^2 labels per particle. Entropies in bits. Flat = all phases zero.")
    print("  m    K     S_flat  S_rand_mu  S_rand_sd   purity_mu   E[purity]         4/K    log2(K)")
    rng = np.random.default_rng(seed)
    for m in (2, 3, 5, 9, 13):
        run_size(m, rng, draws)
    print("Two-digit tensor product at m=2: entropy addition and purity multiplication verified.")
    print("\nIndependent +/-1 phases, exact integer enumeration on both particles.")
    for m in (2, 3):
        check_signs(m)
    print("\nSame +/-1 list on both particles, exact enumeration vs. rectangle parity.")
    for m in (2, 3):
        check_shared_signs(m)
