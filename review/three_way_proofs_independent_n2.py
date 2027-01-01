"""Independent referee checks for review/three-way-nonresonance.md, part 2.

NumPy only. Run from the repository root (about ten minutes):
    python -B review/three_way_proofs_independent_n2.py
Reference output: review/three-way-proofs-independent-n2-results.txt.

These are falsification attempts on the exchange lemma itself, at low degree
and finite precision. Passing them proves nothing about the field automorphism.
N7-N9 were revised after the authors' scripts had been opened (comparison with
hand-derived identities instead of a bare null-space threshold; N9 added).

  N6. Equivariance used in (N8): F_t(Dx) D = D F_t(x), R_pi D = P, and
      F_{t+nT}(x_*) = R_{n theta} F_t(x_*) A^n on the special orbit.
  N7. Affine-linear identities among the entries of F_t(z) found from random
      samples: one triple, and two triples sharing two parents (parent numbers
      (1,2,1)). The numerical null space is compared with the identities that
      follow from the conservation laws, and both with the row swap.
  N8. Identities of degree <= 2 among two full rows (q1x and q2x), same test,
      with the symplectic relation added to the hand-derived list.
  N9. Dimension count behind "mixed relations must exist": rank of the
      differential of z -> F_t(z) for one triple (18 parameters, 6 of them
      symmetries) and of (z1, z2, z2', z3) -> (F, F') for two triples sharing
      two parents (24 parameters, 6 symmetries).
"""
import sys
from math import pi, sqrt, cos, sin

import numpy as np

sys.path.insert(0, __file__.rsplit("three_way_proofs_independent_n2.py", 1)[0])
import three_way_proofs_independent_n as base  # my own part 1 (integrator, orbit)

PERM = base.PERM
J18 = base.J18
PAIRS = ((0, 1), (0, 2), (1, 2))
EYE3 = np.eye(3)


def rhs_batch(y):
    S = y.shape[0]
    q = y[:, :9].reshape(S, 3, 3)
    Phi = y[:, 18:].reshape(S, 18, 18)
    a = np.zeros((S, 3, 3))
    Kq = np.zeros((S, 9, 9))
    for i, j in PAIRS:
        d = q[:, j] - q[:, i]
        rr = np.sum(d * d, axis=1)
        k = rr ** -1.5
        a[:, i] += k[:, None] * d
        a[:, j] -= k[:, None] * d
        grad = k[:, None, None] * (EYE3[None] - 3 * d[:, :, None] * d[:, None, :] / rr[:, None, None])
        A, B = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
        Kq[:, A, B] += grad
        Kq[:, B, A] += grad
        Kq[:, A, A] -= grad
        Kq[:, B, B] -= grad
    out = np.empty_like(y)
    out[:, :9] = y[:, 9:18]
    out[:, 9:18] = a.reshape(S, 9)
    dPhi = np.empty((S, 18, 18))
    dPhi[:, :9] = Phi[:, 9:]
    dPhi[:, 9:] = Kq @ Phi[:, :9]
    out[:, 18:] = dPhi.reshape(S, 324)
    return out


def flow_batch(q, v, t, nsteps):
    S = q.shape[0]
    y = np.concatenate((q.reshape(S, 9), v.reshape(S, 9), np.tile(np.eye(18).ravel(), (S, 1))), axis=1)
    H = t / nsteps
    for _ in range(nsteps):
        y = base.bs_step(rhs_batch, y, H)
    F = y[:, 18:].reshape(S, 18, 18)[:, PERM][:, :, PERM]
    return y[:, :9].reshape(S, 3, 3), y[:, 9:18].reshape(S, 3, 3), F


def good(F, tol=1e-9):
    res = np.max(np.abs(np.swapaxes(F, 1, 2) @ J18 @ F - J18), axis=(1, 2))
    return res < tol * np.max(np.abs(F), axis=(1, 2)) ** 2


def null_space(X, lo, hi):
    """Right null space of the sample matrix: cut at the largest gap ratio between ranks lo and hi."""
    scale = np.linalg.norm(X, axis=0)
    U, sv, Vt = np.linalg.svd(X / scale, full_matrices=False)
    asc = sv[::-1]
    ratios = asc[1:] / np.maximum(asc[:-1], 1e-300)
    k = lo + int(np.argmax(ratios[lo:hi])) + 1
    return k, Vt[::-1][:k].T, scale, asc, sv.max()


def report(label, X, lo, hi, known, swaps):
    """known: coefficient vectors (columns, in the unscaled monomial basis) of identities derived by hand."""
    k, Nsp, scale, asc, smax = null_space(X, lo, hi)
    print("  %s: %d samples, %d monomials; identities found: %d  (gap %.1e -> %.1e, ratio %.0f)"
          % (label, X.shape[0], X.shape[1], k, asc[k - 1], asc[k], asc[k] / asc[k - 1]))
    Kn = known * scale[:, None]           # same identities in the scaled basis
    Uk, sk, _ = np.linalg.svd(Kn, full_matrices=False)
    Qk = Uk[:, sk > 1e-9 * sk.max()]
    rank = Qk.shape[1]
    resid_known = np.max(np.linalg.norm((X / scale) @ Qk, axis=0)) / smax
    cosines = np.linalg.svd(Qk.T @ Nsp, compute_uv=False)
    print("      hand-derived identities: rank %d, residual on the samples %.1e; principal cosines with the numerical null space: min %.6f (%d of them)"
          % (rank, resid_known, cosines.min(), len(cosines)))
    for name, perm in swaps.items():
        # a substitution maps the identity with coefficients c to the one with coefficients c[inverse perm]
        inv = np.argsort(perm)
        moved = (known[inv] * scale[:, None])
        Um, sm, _ = np.linalg.svd(moved, full_matrices=False)
        Qm = Um[:, sm > 1e-9 * sm.max()]
        dist = np.linalg.norm(Qm - Qk @ (Qk.T @ Qm), 2)
        resid = np.max(np.linalg.norm((X[:, perm] / scale) @ Qk, axis=0)) / smax
        print("      %-40s distance of the substituted span from the span: %.1e;  residual on substituted data: %.1e" % (name + ":", dist, resid))
    return k


def row_perm_matrix(kind):
    """18x18 row substitutions acting on F from the left."""
    M = np.eye(18)
    if kind == "swap12":
        M = base.swap12()
    elif kind == "axes_q1":      # exchange rows q1x and q1y only: not a symmetry
        M[[0, 1]] = M[[1, 0]]
    elif kind == "qp1":          # exchange the q and p rows of particle 1: not a symmetry
        M[[0, 1, 2, 3, 4, 5]] = M[[3, 4, 5, 0, 1, 2]]
    return M


def entry_perm(L, R=None):
    """Permutation of vec(F) (row-major) induced by F -> L F R for permutation matrices."""
    R = np.eye(18) if R is None else R
    idx = np.arange(324).reshape(18, 18)
    return (L @ idx @ R).round().astype(int).ravel()


def section_n9():
    print("\nN9. rank of the differential of the entries of F_t in the parents (central differences, step 1e-4)")
    rng = np.random.default_rng(99)
    t, dl = 0.6, 1e-4
    par = np.concatenate((rng.normal(size=(4, 3)) * 2, rng.normal(size=(4, 3)) * 0.5), axis=1)  # z1, z2, z2', z3 as (q, p)

    def entries(pv):
        pv = pv.reshape(-1, 4, 6)
        qa, va = pv[:, [0, 1, 3], :3], pv[:, [0, 1, 3], 3:]
        qb, vb = pv[:, [0, 2, 3], :3], pv[:, [0, 2, 3], 3:]
        Fa = flow_batch(qa, va, t, 48)[2].reshape(len(pv), 324)
        Fb = flow_batch(qb, vb, t, 48)[2].reshape(len(pv), 324)
        return Fa, Fb

    pts = np.concatenate([par.ravel() + sgn * dl * np.eye(24) for sgn in (1, -1)])
    Fa, Fb = entries(pts)
    Ja = (Fa[:24] - Fa[24:]).T / (2 * dl)          # 324 x 24, zero columns for z2'
    Jb = (Fb[:24] - Fb[24:]).T / (2 * dl)
    sa = np.linalg.svd(Ja, compute_uv=False)
    sj = np.linalg.svd(np.concatenate((Ja, Jb)), compute_uv=False)
    print("  one triple, singular values of d vec(F)/d(z1,z2,z3):   " + " ".join("%.1e" % x for x in sa[:19]))
    print("  two triples sharing parents 1 and 3, d vec(F,F')/d(z1,z2,z2',z3): " + " ".join("%.1e" % x for x in sj[:24]))
    ra = int(np.sum(sa > 1e-5 * sa[0]))
    rj = int(np.sum(sj > 1e-5 * sj[0]))
    print("  numerical ranks (threshold 1e-5 of the largest; the finite-difference error is about 1e-8): %d and %d" % (ra, rj))
    print("  F_t is invariant under common translations and boosts, so one triple has at most 18 - 6 = 12 parameters and")
    print("  the pair at most 24 - 6 = 18 < 12 + 12: relations mixing the two triples exist, although none is affine (N7).")


def main():
    rng = np.random.default_rng(20270102)
    print("N6. equivariance and the composition rule on the special orbit")
    P = base.swap12()
    Dm = base.rot18(pi) @ P
    q = rng.normal(size=(1, 3, 3)) * 2
    v = rng.normal(size=(1, 3, 3)) * 0.5
    t = 0.7
    _, _, F = flow_batch(q, v, t, 80)
    x = base.state18(q[0], v[0])
    xd = Dm @ x
    qd = np.array([xd[6 * i:6 * i + 3] for i in range(3)])[None]
    vd = np.array([xd[6 * i + 3:6 * i + 6] for i in range(3)])[None]
    _, _, Fd = flow_batch(qd, vd, t, 80)
    print("  generic x: |F_t(Dx) D - D F_t(x)| = %.1e   |R_pi F_t(Dx) D - P F_t(x)| = %.1e   |R_pi D - P| = %.1e"
          % (np.max(np.abs(Fd[0] @ Dm - Dm @ F[0])), np.max(np.abs(base.rot18(pi) @ Fd[0] @ Dm - P @ F[0])), np.max(np.abs(base.rot18(pi) @ Dm - P))))
    o = base.periodic_orbit(0.1)
    q0, v0 = base.star_point(0.1, o["b"])
    T, th = o["T"], o["theta"]
    _, _, FT = base.flow(q0, v0, T, 128)
    A = base.rot18(-th) @ FT
    _, _, Ft = base.flow(q0, v0, t, 64)
    for n in (1, 2):
        _, _, Fn = base.flow(q0, v0, t + n * T, 128 * n + 64)
        rhs = base.rot18(n * th) @ Ft @ np.linalg.matrix_power(A, n)
        print("  special orbit eps=0.1, n=%d: |F_{t+nT} - R_{n theta} F_t A^n| / |F| = %.1e" % (n, np.max(np.abs(Fn - rhs)) / np.max(np.abs(Fn))))

    print("\nN7. affine-linear identities among entries of F_t, t = 0.6 (falsification attempt at degree 1)")
    t = 0.6
    S = 1650
    z1q, z2q, z2bq, z3q = (rng.normal(size=(S, 3)) * 2 for _ in range(4))
    z1v, z2v, z2bv, z3v = (rng.normal(size=(S, 3)) * 0.5 for _ in range(4))
    Fa, Fb = [], []
    for s in range(0, S, 275):
        sl = slice(s, s + 275)
        qa = np.stack((z1q[sl], z2q[sl], z3q[sl]), axis=1)
        va = np.stack((z1v[sl], z2v[sl], z3v[sl]), axis=1)
        qb = np.stack((z1q[sl], z2bq[sl], z3q[sl]), axis=1)
        vb = np.stack((z1v[sl], z2bv[sl], z3v[sl]), axis=1)
        Fa.append(flow_batch(qa, va, t, 48)[2])
        Fb.append(flow_batch(qb, vb, t, 48)[2])
    Fa, Fb = np.concatenate(Fa), np.concatenate(Fb)
    ok = good(Fa, 1e-10) & good(Fb, 1e-10)
    Fa, Fb = Fa[ok], Fb[ok]
    print("  accepted samples (symplectic residual < 1e-10): %d of %d" % (ok.sum(), S))
    ones = np.ones((len(Fa), 1))
    ident = np.arange(324)

    # identities derived by hand from the conservation laws and symmetries (constants fitted as sample means):
    #   translations  sum_j F[r, q_j a] = const     boosts   sum_j F[r, p_j a] = const
    #   momentum      sum_i F[p_i a, c] = const     centre   sum_i F[q_i a, c] = const
    def conservation(Fs):
        vecs = []
        for comp in range(3):
            for isp in range(2):
                for r in range(18):
                    c = np.zeros((18, 18))
                    c[r, [6 * j + 3 * isp + comp for j in range(3)]] = 1
                    vecs.append(c.ravel())
                for col in range(18):
                    c = np.zeros((18, 18))
                    c[[6 * i + 3 * isp + comp for i in range(3)], col] = 1
                    vecs.append(c.ravel())
        L = np.array(vecs).T                      # 324 x 216
        const = -np.mean(Fs.reshape(len(Fs), 324) @ L, axis=0)
        spread = np.max(np.std(Fs.reshape(len(Fs), 324) @ L, axis=0))
        return np.concatenate((L, const[None, :]), axis=0), spread

    Ka, spa = conservation(Fa)
    Kb, spb = conservation(Fb)
    print("  the 216 conservation-law combinations are constant over the samples to %.1e" % max(spa, spb))
    swaps1 = {
        "row swap F -> P F (lemma)": entry_perm(P),
        "conjugation F -> P F P": entry_perm(P, P),
        "control: rows q1x <-> q1y": entry_perm(row_perm_matrix("axes_q1")),
        "control: rows q1 <-> p1": entry_perm(row_perm_matrix("qp1")),
    }
    ext = lambda perm: np.concatenate((perm, [324]))
    report("one triple", np.concatenate((Fa.reshape(-1, 324), ones), axis=1), 100, 250, Ka, {k: ext(p) for k, p in swaps1.items()})
    both = np.concatenate((Fa.reshape(-1, 324), Fb.reshape(-1, 324), ones), axis=1)
    Kboth = np.concatenate((
        np.concatenate((Ka[:324], np.zeros((324, Ka.shape[1])), Ka[324:]), axis=0),
        np.concatenate((np.zeros((324, Kb.shape[1])), Kb[:324], Kb[324:]), axis=0)), axis=1)
    two = lambda p: np.concatenate((p, 324 + p, [648]))
    swaps2 = {k: two(p) for k, p in swaps1.items()}
    swaps2["swap only the first triple"] = np.concatenate((entry_perm(P), 324 + ident, [648]))
    k2 = report("two triples sharing parents 1 and 3", both, 250, 450, Kboth, swaps2)
    print("  mixed affine identities beyond those of each triple: %d  (at degree 1 the two triples do not see each other)" % (k2 - 360))

    print("\nN8. identities of degree <= 2 among the rows q1x and q2x of one triple")
    rows = np.concatenate((Fa[:, 0, :], Fa[:, 6, :]), axis=1)  # 36 entries: row q1x then row q2x
    iu = np.triu_indices(36)
    pair = {(a, b): m for m, (a, b) in enumerate(zip(*iu))}

    def monomials(E):
        return np.concatenate((np.ones((len(E), 1)), E, (E[:, :, None] * E[:, None, :])[:, iu[0], iu[1]]), axis=1)

    def induced(perm36):
        quad = np.array([37 + pair[tuple(sorted((perm36[a], perm36[b])))] for a, b in zip(*iu)])
        return np.concatenate(([0], 1 + perm36, quad))

    X = monomials(rows)
    # hand-derived: 12 affine forms (translations and boosts inside each row) times {1, 36 entries}, and the
    # symplectic relation between the two rows
    forms = []
    for r0 in (0, 18):
        for comp in range(3):
            for isp in range(2):
                lin = np.zeros(36)
                lin[[r0 + 6 * j + 3 * isp + comp for j in range(3)]] = 1
                forms.append((lin, -np.mean(rows @ lin)))
    known = []
    for lin, c0 in forms:
        v = np.zeros(703)
        v[0] = c0
        v[1:37] = lin
        known.append(v)
        for a in range(36):
            v = np.zeros(703)
            v[1 + a] += c0
            for b in np.nonzero(lin)[0]:
                v[37 + pair[tuple(sorted((a, b)))]] += lin[b]
            known.append(v)
    sym = np.zeros(703)
    for part in range(3):
        for comp in range(3):
            qc, pc = 6 * part + comp, 6 * part + 3 + comp
            sym[37 + pair[tuple(sorted((qc, 18 + pc)))]] += 1
            sym[37 + pair[tuple(sorted((pc, 18 + qc)))]] -= 1
    known.append(sym)
    known = np.array(known).T
    swap_rows = np.concatenate((18 + np.arange(18), np.arange(18)))
    colswap = np.arange(18)
    colswap[[0, 1]] = [1, 0]
    ctrl = np.concatenate((colswap, 18 + colswap))
    report("two rows, degree <= 2", X, 300, 450, known,
           {"row swap q1x <-> q2x (lemma)": induced(swap_rows), "control: columns q1x <-> q1y": induced(ctrl)})
    section_n9()
    print("\ndone")


if __name__ == "__main__":
    sys.exit(main())
