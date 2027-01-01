"""Check the integrated lower bound from Part III, section 5.3, on finite matrices."""
import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

if __package__:
    from .review_checks_III import C1, chirp, dil, ent, fp, kernel
else:
    from review_checks_III import C1, chirp, dil, ent, fp, kernel


def main():
    # Compare entropy differences from singular values with the integrated
    # spectral bound from self-adjoint dilations, using K = n in this model.
    rng = np.random.default_rng(20270101)
    slacks = []
    for n in (9, 15, 25, 45, 81):
        for d in range(1, n + 1):
            if n % d:
                continue
            u = chirp(n, d)
            F = kernel(n, u, np.ones(n))
            for s in (1e-4, .01, .1, .5, 1., 2., 6.):
                B = kernel(n, u*np.exp(1j*s*rng.normal(size=n)),
                           np.exp(1j*s*rng.normal(size=n)))
                m, w = np.exp(-s*s), -np.expm1(-2*s*s)
                A, C = dil(m*F), dil(B)
                y, V = np.linalg.eigh(A)
                x, E = np.linalg.eigh(C)
                J = .5*np.trace((V*fp(y)) @ V.conj().T @ (C-A)).real
                G2 = abs(E.conj().T @ dil((B-m*F)/np.sqrt(w)) @ V)**2
                z = np.maximum(abs(x)[:, None], abs(y)[None, :])
                a = np.clip(-2*np.log2(np.maximum(z, 1e-250)), 0, np.log2(n))
                rhs = J + .5*w*np.sum((a-C1)*G2)
                slacks.append(ent(B) - ent(m*F) - rhs)

    if len(slacks) != 147 or not np.all(np.array(slacks) >= -1e-10):
        raise AssertionError("Integrated lower bound failed")
    print(f"PASS  {len(slacks)} cases, minimum slack = {min(slacks):.12g} bits")


if __name__ == "__main__":
    main()
