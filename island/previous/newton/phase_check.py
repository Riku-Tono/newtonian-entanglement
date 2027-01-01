"""Exact character checks and numerical entropy / Bell checks, F_7^2.

Run with Python 3.10+ and NumPy: python -B phase_check.py
No project modules or external data are required.  All logarithms are base 2.
This finite permutation model does not test a continuum propagation theorem.
"""
from itertools import product
import numpy as np


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def near(a, b, label, tol=3e-12):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    require(err <= tol, f"{label}: error {err:g}")
    return err


def H(p):
    positive = np.asarray(p)[np.asarray(p) > 0]
    return float(-positive @ np.log2(positive))


def unit(x):
    v = np.asarray(x, dtype=complex)
    return v / np.linalg.norm(v)


P, D = 7, 2
K, R = P**D, P**(D-1)
L = np.log2(R)
half = pow(2, -1, P)
quarter = half**2 % P
points = np.array(list(product(range(P), repeat=D)), dtype=int)
base = points[:, :-1]
last = points[:, -1]
square = (base**2).sum(axis=1)
phase = (square + last) % P
roots = np.exp((2j*np.pi/P) * np.arange(P))
words = roots[np.outer(np.arange(P), phase) % P] / np.sqrt(K)
pauli = np.array([unit(v) for v in ((1,1), (1,-1), (1,1j), (1,-1j),
                                    (1,0), (0,1))])  # +X,-X,+Y,-Y,+Z,-Z
V = words[:6].T @ pauli.conj() / np.sqrt(3)

# U takes an input coefficient at (k,l) to the unique output at (k+l,k-l).
def index(x):
    return np.ravel_multi_index(np.moveaxis(x % P, -1, 0), (P,)*D)


row = index(points[:, None] + points[None, :])
col = index(points[:, None] - points[None, :])


def scatter(u, v):
    out = np.empty((K,K), dtype=complex)
    out[row,col] = np.outer(u,v)
    return out


def check_characters():
    require(np.array_equal(np.sort((row*K+col).ravel()), np.arange(K*K)),
            "permutation")
    # A uniform histogram of residues makes the sum of characters exactly zero.
    # For a != a', f_a and f_a' differ by such a character.
    for a in range(P):
        for c in range(a):
            counts = np.bincount((a-c)*phase % P, minlength=P)
            require(np.all(counts == K//P), "orthogonal phase words")
    near(words.conj() @ words.T, np.eye(P), "phase Gram")
    near(V.conj().T @ V, np.eye(2), "qubit isometry")
    x = np.array(list(product(range(P), repeat=D-1)), dtype=int)
    cross = base @ base.T
    for b in range(P):
        # Distinct labels in both last coordinates give orthogonal local flags.
        for sign in (-1, 1):
            flags = [(a+sign*b)*half % P for a in range(P)]
            require(sorted(flags) == list(range(P)), "local flags")
        for a in range(P):
            e = np.empty((K,K), dtype=int)
            e[row,col] = (a*phase[:,None] + b*phase[None,:]) % P
            # k=(r+c)/2, l=(r-c)/2. Only the bilinear term affects rank.
            s = ((a+b)*quarter*(square[:,None]+square[None,:])
                 + (a-b)*half*cross + (a+b)*half*last[:,None]
                 + (a-b)*half*last[None,:]) % P
            require(np.array_equal(e, s), "modular phase expansion")
            coef = (a-b)*half % P
            if a == b:
                require(coef == 0, "separable block")
            else:
                for delta in x[1:]:
                    freq = (coef*(x @ delta)) % P
                    require(np.all(np.bincount(freq, minlength=P) == R//P),
                            "orthogonal Fourier rows")
            spectrum_check(scatter(words[a], words[b]), np.eye(P)[a], b)


def spectrum_check(matrix, w, b):
    # Singular values squared are the reduced eigenvalues for this pure input.
    vals = np.linalg.svd(matrix, compute_uv=False)**2
    expected = np.zeros(K)
    start = 0
    for a, weight in enumerate(w):
        rank = 1 if a == b else R
        expected[start:start+rank] = weight / rank
        start += rank
    near(vals, np.sort(expected)[::-1], "full Schmidt spectrum")
    require(np.count_nonzero(vals > 1e-11) == np.count_nonzero(expected > 1e-11),
            "numerical rank check")
    return H(vals)


def binary_check():
    largest = 0.
    for z in (unit([1,0]), unit([0,1]), unit([1,1j]), unit([3,4j]), unit([1,2+3j])):
        w = abs(z)**2
        for b in range(2):
            mat = scatter(z @ words[:2], words[b])
            s = spectrum_check(mat, w, b)
            largest = max(largest, near(s, H(w)+(1-w[b])*L, "binary entropy"))
            if abs(w[0]-.5) < 1e-12:
                near(s-(1-w[b])*L, 1., "binary entropy correction")
    return largest


def tomography(psi):
    probs = abs(pauli.conj() @ psi)**2
    w = probs/3
    ent = np.array([spectrum_check(scatter(V @ psi, words[b]), w, b)
                    for b in range(6)])
    coef = 1-w  # coefficient of log2(R), not the uncorrected finite quotient
    err = near(ent, H(w)+L*coef, "six-label entropy")
    # All probe choices have the same additive entropy H(w), so it cancels.
    opposite = np.arange(6) ^ 1
    recovered = .5 + 1.5*(ent[opposite]-ent)/L
    near(recovered, probs, "six-projector probabilities")
    near(.5+3*(ent.mean()-ent)/L, probs, "mean subtraction")
    near(3*(1-coef), probs, "leading coefficients")
    return recovered, coef, err


def bell_check(kraus):
    # Independent route 1. Apply the channel to half a Bell pair.
    near(sum(m.conj().T @ m for m in kraus), np.eye(2), "trace preservation")
    phi = unit([1,0,0,1])
    bell = sum(abs(phi.conj() @ np.kron(np.eye(2), m) @ phi)**2 for m in kraus)
    # Route 2. For each pure test input, condition on the Kraus branch and
    # weight its probabilities. Do not average amplitudes across outcomes.
    prob, diag, errors = np.zeros(6), np.zeros(6), []
    for j, inp in enumerate(pauli):
        for m in kraus:
            branch = m @ inp
            weight = float(np.vdot(branch,branch).real)
            if weight < 1e-15:
                continue
            q, c, err = tomography(branch/np.sqrt(weight))
            prob[j] += weight*q[j]
            diag[j] += weight*c[j]
            errors.append(err)
    near((3*prob.mean()-1)/2, bell, "Bell from paired entropies")
    near(4-4.5*diag.mean(), bell, "Bell from leading coefficients")
    return bell, max(errors)


def main():
    check_characters()
    print(f"PASS permutation, characters, flags, {P**2} ranks in F_{P}^{D}")
    err = binary_check()
    print(f"PASS binary: balanced value {1+L/2:.12f} bits, H correction 1 bit")
    print(f"PASS binary: maximum entropy discrepancy {err:.3g}")
    eye = np.eye(2, dtype=complex)
    X, Y, Z = (np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]),
               np.diag([1,-1]))
    theta = .37
    rot = np.cos(theta)*eye - 1j*np.sin(theta)*(X+2*Y+3*Z)/np.sqrt(14)
    trials = {
        "identity": [eye], "X": [X], "rotation": [rot],
        "Z dephasing": [np.diag([1,0]), np.diag([0,1])],
        "amplitude damping": [np.diag([1,.8]), np.array([[0,.6],[0,0]])],
        "depolarizing": [m/2 for m in (eye,X,Y,Z)],
    }
    for name, ops in trials.items():
        f, err = bell_check(ops)
        print(f"PASS {name:18s} Bell {f:.12f}, largest entropy error {err:.3g}")


if __name__ == "__main__":
    main()
