"""Finite linear maps and phase data. No Newtonian propagation or limit tests."""
import os

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions disabled. Remove -O and unset PYTHONOPTIMIZE.")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np


def kernel(a, p):
    """Basis columns of the right kernel over the prime field."""
    a = a.copy() % p
    n = a.shape[1]
    pivots = []
    for j in range(n):
        i = len(pivots)
        rows = np.flatnonzero(a[i:, j])
        if not len(rows):
            continue
        a[[i, i + rows[0]]] = a[[i + rows[0], i]]
        a[i] = a[i] * pow(int(a[i, j]), -1, p) % p
        factors = a[:, j].copy()
        factors[i] = 0
        a = (a - factors[:, None] * a[i]) % p
        pivots.append(j)
    free = sorted(set(range(n)) - set(pivots))
    basis = np.eye(n, dtype=int)[:, free]
    basis[pivots] = -a[:len(pivots), free] % p
    return basis


def rank(a, p):
    return a.shape[1] - kernel(a, p).shape[1]


def vectors(p, d):
    return np.indices((p,) * d).reshape(d, -1).T if d else np.zeros((1, 0), int)


def spectrum(z):
    w = np.linalg.svd(z, compute_uv=False) ** 2
    assert np.max(abs(w.sum(axis=-1) - 1)) < 1e-11
    return w


def entropy(w):
    return -(w * np.log2(w.clip(min=1e-30))).sum(axis=-1)


class Model:
    """Compress empty rows and columns only. Each input pair has one image."""
    def __init__(self, p, a, b):
        self.p = p
        self.d = d = a.shape[1] // 2
        assert a.shape == b.shape and a.shape[1] == 2*d
        for block in [*np.hsplit(a, 2), *np.hsplit(b, 2)]:
            assert rank(block, p) == d
        self.u, self.v = kernel(b, p), kernel(a, p)
        assert not np.any(b @ self.u % p) and not np.any(a @ self.v % p)
        self.r = 2*d - self.u.shape[1] - self.v.shape[1]
        self.x = vectors(p, 2*d)
        self.i, self.j = [np.unique(self.x @ m.T % p, axis=0,
                                   return_inverse=True)[1].ravel() for m in (a, b)]
        self.shape = (self.i.max()+1, self.j.max()+1)
        assert len(np.unique(self.i * self.shape[1] + self.j)) == len(self.x)

    def weights(self, phases):
        z = np.zeros((*phases.shape[:-1], *self.shape), complex)
        z[..., self.i, self.j] = phases / self.p**self.d
        return spectrum(z)


def models(p):
    eye = np.eye(2, dtype=int)
    a, b = np.hstack((eye, eye)), np.hstack((eye, -eye))
    extra = np.eye(4, dtype=int)
    return {
        "sumdiff": Model(p, a, b),
        "one-extra": Model(p, np.vstack((a, extra[0])), np.vstack((b, 0*extra[1]))),
        "two-extra": Model(p, np.vstack((a, extra[0])), np.vstack((b, extra[1]))),
    }


def check_quadratics(rng, family):
    # All six quadratic coefficients for d=2, with seeded linear terms.
    print("\nQuadratic phases over F_3. Counts by S/log2(p), checked by full spectrum.")
    print("map          r    S=0    S=1    S=2    S=3")
    for name, model in family.items():
        p, x = model.p, model.x
        coeff = vectors(p, 6)
        c = np.zeros((len(coeff), 4, 4), int)
        c[:, [0, 0, 1, 2, 2, 3], [0, 1, 1, 2, 3, 3]] = coeff
        q = np.einsum("ni,kij,nj->kn", x, c, x)
        q += rng.integers(p, size=(len(c), 4)) @ x.T
        w = model.weights(np.exp(2j*np.pi*(q % p)/p))
        mixed = model.u.T @ (c + c.transpose(0, 2, 1)) @ model.v
        powers = np.array([model.r + rank(m, p) for m in mixed])
        target = p**powers[:, None]
        expected = (np.arange(w.shape[1]) < target) / target
        assert np.max(abs(w - expected)) < 1e-11
        assert np.max(abs(entropy(w)/np.log2(p) - powers)) < 1e-10
        counts = np.bincount(powers, minlength=4)
        print(f"{name:11} {model.r:2d}" + "".join(f"{n:7d}" for n in counts))


def check_classes(rng, model, name, first, second, exhaustive=True):
    # Unknown phases depend on one coordinate per particle.
    p, u, v = model.p, model.u, model.v
    proj = np.eye(4, dtype=int)[[first, 2+second]]
    a, b = proj @ u, proj @ v
    ranks = (rank(a, p), rank(b, p),
             rank(a[:1], p) + rank(b[1:], p), rank(a[1:], p) + rank(b[:1], p))
    mu = min(ranks)
    # A rectangle with steps alpha in ker B and beta in ker A survives
    # the independent Haar averages iff each class coordinate has a zero step.
    du = vectors(p, u.shape[1]) @ a.T % p
    dv = vectors(p, v.shape[1]) @ b.T % p
    survive = ((du[:, None] == 0) | (dv[None] == 0)).all(axis=-1)
    exact = int(survive.sum()) / p**(2*model.d)
    bound = 4 / p**(model.r + mu)
    assert exact <= bound + 1e-12
    if exhaustive:
        # A class phase and its conjugate each occur at most twice in purity.
        # All ternary phases therefore integrate the Haar fourth moments exactly.
        angles = vectors(3, 2*p)/3
    else:
        angles = rng.random((8, 2*p))
    phases = np.exp(2j*np.pi*angles)
    left, right = (model.x @ proj.T % p).T
    multipliers = phases[:, left] * phases[:, p+right]
    w = model.weights(multipliers)
    values = entropy(w)/np.log2(p)
    assert values.min() >= model.r - 1e-10
    assert values.max() <= model.r + mu + 1e-10
    if exhaustive:
        assert abs((w*w).sum(axis=1).mean() - exact) < 1e-11
    else:
        assert mu == 0 and exact > 4 / p**(model.r + min(ranks[:2]))
        assert np.max(abs((w*w).sum(axis=1) - exact)) < 1e-11
    # Also check the diameter bound on a nonconstant base input.
    rng_phase = np.exp(2j*np.pi*rng.random((2, p**model.d)))
    base = np.outer(*rng_phase).ravel()
    shifted = entropy(model.weights(base * multipliers)) / np.log2(p)
    assert np.ptp(shifted) <= mu + 1e-10
    print(f"{name:11} {p:2d}  {first+1},{second+1}   {model.r}  "
          f"{','.join(map(str, ranks))}   {mu}   {len(values):4d}   "
          f"{max(0., values.min()):.3f}   {values.max():.3f}   {exact:.6f}   {bound:.6f}")
    return values.max() - values.min()


def check_ambiguity_bound(rng, family):
    """Check the unnormalised purity identity before (24) and the bound itself."""
    p, d = 3, 2
    g = vectors(p, d)
    K = len(g)
    index = lambda t: (t % p) @ np.array([p, 1])
    shifts = index(g[:, None] + g)
    chars = np.exp(-2j*np.pi*(g @ g.T % p)/p)

    def correlation(x):
        f = x * x[shifts].conj()
        power = abs(f @ chars / K)**2
        return power @ chars, power[1:].max()

    steps = []
    for model in family.values():
        indices = []
        for basis in (model.u, model.v):
            pair = vectors(p, basis.shape[1]) @ basis.T
            indices.append(tuple(index(z) for z in np.hsplit(pair, 2)))
        steps.append(indices)
    runs = 0
    for _ in range(64):
        x = (rng.normal(size=K) + 1j*rng.normal(size=K))/np.sqrt(2)
        y = np.exp(2j*np.pi*rng.random(K))
        rx, peak = correlation(x)
        ry, _ = correlation(y)
        bound = (np.vdot(x, x).real / K)**2 / K + peak
        for model, ((a, b), (c, d2)) in zip(family.values(), steps):
            mat = np.zeros(model.shape, complex)
            mat[model.i, model.j] = np.outer(x, y).ravel()/K
            actual = np.linalg.norm(mat @ mat.conj().T)**2
            predicted = (rx[a[:, None], c] * ry[b[:, None], d2]).sum() / K**2
            assert abs(actual - predicted) < 1e-11
            assert actual <= bound + 1e-11
            runs += 1
    print(f"\nUnnormalised rectangle identity and (24): {runs} comparisons passed.")


def check_alternating(rng):
    """Two copies of F_3^2 with the standard alternating form, in a sum/difference map."""
    p, d = 3, 4
    eye = np.eye(d, dtype=int)
    model = Model(p, np.hstack((eye, eye)), np.hstack((eye, -eye)))
    g = vectors(p, d)
    omega = g[:, 0]*g[:, 3] - g[:, 1]*g[:, 2]
    f = np.exp(2j*np.pi*(np.arange(p)[:, None]*omega % p)/p)
    pairs = (f[:, None, :, None] * f[None, :, None, :]).reshape(p, p, -1)
    actual = entropy(model.weights(pairs)) / np.log2(p)
    assert np.allclose(actual, d*(1-np.eye(p)), atol=1e-10)
    y = np.exp(2j*np.pi*rng.random((8, len(g))))
    trial = (f[:, None, :, None] * y[None, :, None, :]).reshape(p, len(y), -1)
    assert np.max(np.ptp(entropy(model.weights(trial)), axis=0)) <= d*np.log2(p)+1e-10
    print("Alternating form (17), two copies over F_3: 9 pairs, S/log2(p) = 0 or 4.")


def check_chirps():
    print("\nCentered chirps exp(+/- 2 pi i x^2/p). Both autocorrelations checked at every lag.")
    print("Entropies in bits. Integer images retain carries. Modular images discard them.")
    print("   p   modular ++   modular +-   integer ++   integer +-")
    for p in (3, 5, 7, 11, 31, 101):
        x = np.arange(p) - p//2
        u = np.exp(2j*np.pi*((x*x) % p)/p)
        v = u.conj()
        assert max(abs(np.correlate(u, u, "full") - np.correlate(v, v, "full"))) < 1e-10
        cyclic = lambda f: np.array([np.vdot(f, np.roll(f, j)) for j in range(p)])
        assert max(abs(cyclic(u) - cyclic(v))) < 1e-10
        a, b = x[:, None]+x, x[:, None]-x
        modular, integer = [], []
        for y in (u, v):
            z = np.zeros((2*p-1, 2*p-1), complex)
            z[a+p-1, b+p-1] = np.outer(u, y)/p
            small = np.zeros((p, p), complex)
            small[a % p, b % p] = np.outer(u, y)/p
            i, j = np.indices(z.shape) - p + 1
            folded = np.zeros_like(small)
            np.add.at(folded, (i % p, j % p), z)
            assert np.array_equal(folded, small)
            modular.append(entropy(spectrum(small)))
            integer.append(entropy(spectrum(z)))
        assert abs(modular[0]) < 1e-10 and abs(modular[1]-np.log2(p)) < 1e-10
        print(f"{p:4d}" + "".join(f"{abs(s):13.6f}" for s in modular+integer))


if __name__ == "__main__":
    seed = 20270101
    print(f"Seed {seed}. Finite linear maps only. No Newtonian propagation or limit tests.")
    rng = np.random.default_rng(seed)
    family = models(3)
    check_quadratics(rng, family)
    print("\nClass phases. Coords are one-based. S in units of log2(p), constant base.")
    print("F_3 rows exhaust 3^6 choices. F_5 row samples 8. E[purity] counts Haar rectangles.")
    print("map          p   ij   r  ranks     mu   runs   min S   max S   E[purity]  bound")
    for name, model in family.items():
        for i, j in ((0, 0), (0, 1)):
            gap = check_classes(rng, model, name, i, j)
            if name == "sumdiff":
                assert abs(gap - (1+j)) < 1e-10
    check_classes(rng, models(5)["two-extra"], "two-extra", 1, 0, exhaustive=False)
    check_chirps()
    check_alternating(rng)
    check_ambiguity_bound(rng, family)
    print("All assertions passed.")
