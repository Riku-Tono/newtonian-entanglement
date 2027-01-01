"""Exact finite checks for the mixed relation in three-way-nonresonance.md.

Run with python -B review/three_way_rotation_check.py (SymPy required).
These tests concern the short-time coefficients of the rotation equations.
They do not approximate the nonlinear flow or prove a field automorphism.
"""
from sympy import Matrix, Rational, diag, eye, zeros, symbols, sqrt

if not __debug__:
    raise SystemExit("Run without -O to enable the exact checks.")

def stack(*a):
    return Matrix.vstack(*a)

def pair(v, i, j):
    return v[3*j:3*j+3, :] - v[3*i:3*i+3, :]

def center(z):
    avg = sum((z[3*i:3*i+3, :] for i in range(3)), zeros(3, z.cols))/3
    return z - stack(avg, avg, avg)

basis = eye(3).columnspace()
q = center(Matrix([0,0,0, 3,0,0, 0,4,0]))
p = center(Matrix([0,0,0, 0,1,1, 0,0,0]))
E = center(eye(9)[:, 3:])   # particle 2 - 1, particle 3 - 1
Q = stack(pair(q,0,1),pair(q,0,2))
P = stack(pair(p,0,1),pair(p,0,2))
assert E*Q == q and E*P == p

def force(x):
    blocks = []
    for i in range(3):
        a = zeros(3,1)
        for j in range(3):
            if j != i:
                d = pair(x,i,j)
                a += d / sqrt(d.dot(d))**3
        blocks.append(a)
    return stack(*blocks)

def derivative(x):
    A = zeros(9)
    for i in range(3):
        for j in range(i+1,3):
            d = pair(x,i,j)
            r = sqrt(d.dot(d))
            T = eye(3)/r**3 - 3*d*d.T/r**5
            a, b = slice(3*i,3*i+3), slice(3*j,3*j+3)
            A[a,b] = A[b,a] = T
            A[a,a] -= T
            A[b,b] -= T
    return A

t = symbols('t')
f = force(q)
jet = derivative(q + t*p + (t**2/2)*f)
H, H1, H2 = [jet.diff(t,k).subs(t,0) for k in range(3)]

def L(A):
    cols = []
    for v in E.columnspace():
        out = Matrix.hstack(*(A*stack(*(a.cross(v[i:i+3, :]) for i in (0,3,6)))
                               for a in basis))
        cols.append(Matrix([(out[b+i,j]+out[b+j,i])/2
                            for b in (0,3,6) for i in range(3) for j in range(i,3)]))
    return Matrix.hstack(*cols)

M, B, C, U = map(L, (H,H1,H2,H*H))
assert M*Q == zeros(18,1) and B*Q == -M*P
assert (C+U)*Q == -2*B*P
assert M[5,:] == zeros(1,6)
assert M.rank() == 5 and (B*P)[5] == Rational(1,27)
print("rank L_H =", M.rank(), "  zz component of L_H1 p =", (B*P)[5])

def block(a,b,c,d):
    return stack(a.row_join(b),c.row_join(d))
K0 = block(M/2,M/6,M,M/2)
K1 = block(B/6,B/12,B/2,B/3)
K2 = block((C+U)/24,(3*C+U)/120,(C+U)/6,(3*C+U)/24)
v0 = stack(zeros(6,1),Q)
v1 = stack(-P/6,P)
assert K0*v0 == zeros(36,1) and K0*v1 + K1*v0 == zeros(36,1)
obstruction = K2*v0 + K1*v1
assert K0[5,:] == zeros(1,12) and 180*obstruction[5] == (B*P)[5]
print("rank K0 =",K0.rank(), " rank with obstruction =",K0.row_join(obstruction).rank())
print("coefficient in row 6 =",obstruction[5])
assert K0.rank() == 10 and K0.row_join(obstruction).rank() == 11
cols = list(K0.rref()[1])
witness = K0[:,cols].row_join(obstruction)
rows = list(witness.T.rref()[1])
print("columns of K0, then obstruction (1-based)", [i+1 for i in cols])
print("rows (1-based)", [i+1 for i in rows])
minor = witness[rows,:].det()
assert minor != 0 and obstruction[5] == Rational(1,4860)
print("determinant =", minor)

# Cross-check K_j via the Taylor recursion for A'' = H(s) A, B'' = H(s) B.
# L_I = 0 removes the free part. The velocity-input columns are divided by t.
def propagate(a0, a1):
    a = [a0, a1]
    for n in range(4):
        rhs = sum((h*a[n-j] for j,h in enumerate([H,H1,H2/2]) if j <= n), zeros(9))
        a.append(rhs / ((n+1)*(n+2)))
    return a

# The missing term H'''(0) in the position-input jet at order 5 is unused.
Ajet = propagate(eye(9),zeros(9))
Bjet = propagate(zeros(9),eye(9))
for j, expected in enumerate((K0,K1,K2)):
    left, right = L(Ajet[j+2]), L(Bjet[j+3])
    assert block(left,right,(j+2)*left,(j+3)*right) == expected
print("K0, K1, K2 from variational recurrence: PASS")

# In the paired test, share the six columns for (q3-q1,p3-p1).
# Reusing one triangle keeps a nonzero common kernel. An independently
# rotated second triangle breaks the common direction even at order zero.
shared = [3,4,5,9,10,11]
private = [0,1,2,6,7,8]
def paired(first, second):
    z = zeros(36,6)
    return stack(Matrix.hstack(first[:,shared],first[:,private],z),
                 Matrix.hstack(second[:,shared],z,second[:,private]))

rot = Matrix([[0,-1,0],[1,0,0],[0,0,1]])
Mrot = L(derivative(diag(rot,rot,rot)*q))
Krot = block(Mrot/2,Mrot/6,Mrot,Mrot/2)
same = paired(K0,K0)
apart = paired(K0,Krot)
assert same.rank() == 16 and apart.rank() == 18
rows = list(apart.T.rref()[1])
assert len(rows) == 18 and apart[rows,:].det() != 0 and same[rows,:].det() == 0
print("paired K0 ranks (coincident, independently rotated) =",same.rank(),apart.rank())
print("rows of a nonzero 18 by 18 minor (1-based)", [i+1 for i in rows])
print("paired determinant =",apart[rows,:].det())
print("PASS. Exact finite jets only.")
