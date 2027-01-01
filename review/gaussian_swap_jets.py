"""Exact stress test of coefficient evaluation with two shared variables.

Optional dependency: SymPy. This polynomial model tests the algebra of
(7)-(11). Its scalar outer factor is not a physical rotation.
"""
from sympy import Matrix, Poly, expand, eye, symbols, __version__

if not __debug__:
    raise SystemExit("Run without -O.")

n, r, b = symbols("n r b")  # n, 3**n, 2**n
x, y, z, u, v = symbols("x y z u v")
w = Matrix([x, y, z])
P = eye(3)
P.row_swap(0, 1)
D = -P
L = {n: 0, r: -1, b: 1}


def coordinates(p):
    x1, x2, x3 = p
    return (x1+x2)/2, (x1-x2)/2, x3


def world(s, d, c):
    return Matrix([s+d, s-d, c])


def outer(p):
    s, d, c = coordinates(p)
    return world(s+c*d, d+s**2+c**2, c)


def g(p, n, r, b):
    s, d, c = coordinates(p)
    a = r*(s+n*c)
    return world(a, b*(d+s**2)-a**2, r*c)


def equal(p, q):
    return all(expand(entry) == 0 for entry in p-q)


assert equal(g(w, 0, 1, 1), w)
assert equal(g(g(w, n, r, b), 1, 3, 2), g(w, n+1, 3*r, 2*b))
assert equal(g(D*w, n, r, b), D*g(w, n, r, b))
assert equal(outer(D*w), D*outer(w))
assert equal(g(w, n, r, b).subs(L), D*w)
F = (r*outer(g(w, n, r, b))).jacobian(w)
target = P*outer(w).jacobian(w)
assert equal(F.subs(L), target)


def mixed(matrix):
    # Three triples with x,z shared. Differentiate first, then select.
    m1, m2, m3 = (matrix.subs(y, name) for name in (y, u, v))
    return (m1[0,2]*m2[1,0] - m1[1,2]*m2[0,0])*m3[1,2] + m1[0,1]*m3[1,0]


# Extract all coefficients in the parent variables BEFORE specialization.
parents = (x, y, z, u, v)
lhs = Poly(mixed(F), *parents)
rhs = Poly(mixed(target), *parents)
assert any(all(i > 0 for i in key) for key in lhs.monoms())
terms = {key: expand(val.subs(L)) for key, val in lhs.terms()}
assert Poly.from_dict(terms, *parents) == rhs
# Negative controls: missing chain-rule factor, wrong sign, lost parent.
wrong_chain = r*outer(w).jacobian(w).subs(dict(zip(w, g(w,n,r,b))), simultaneous=True)
assert not equal(wrong_chain.subs(L), target)
assert not equal(F.subs({**L,b:-1}), target)
assert expand(rhs.as_expr().subs(u,y) - rhs.as_expr()) != 0
print("SymPy", __version__)
print("Iterate law, Jordan term, equivariance and all 9 derivative entries: PASS")
print("Mixed parent coefficients before specialization:", len(terms))
print("Surviving after specialization:", len(rhs.terms()))
print("Negative controls: omitted chain factor, wrong sign, collapsed parents detected.")
