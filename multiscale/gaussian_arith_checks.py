"""Exact rational identities in the radial and circular orbit appendices."""
import sympy as s

if not __debug__:
    raise SystemExit("Run without -O.")

def zero(value):
    assert s.cancel(value) == 0, s.factor(value)

def check_radial():
    u,v,w,e,d,x,y,z,h,k = s.symbols("u v w e d x y z h k")
    def D(t):
        return s.Matrix([[1,t],[0,1]])
    def T(p):
        R = 2/(p*p-e)
        return s.Matrix([[R,R*p],[p,p*p-1/R]])
    def L(p):
        R = 2/(p*p-e)
        return s.Matrix([[p,2*R],[-1/R**2,-p]])
    zero(T(u).det()+1)
    zero(L(u).det()+e)
    X = D(-w)*L(v)*D(-3*w)*L(u).inv()
    Y = D(-w)*T(v)*T(u).inv()
    H = L(v)*D(-3*w)*L(u).inv()*T(u)*T(v).inv()
    delta = x*x-e
    fy = d**2*x*w/2-d*(d+2*x)/delta
    fz = (3*d**4*delta**2*w**2/(16*e) + d**2*(d**2*x+d*e+3*d*x**2+4*e*x)*w/(2*e)
          -d*(d**3+6*d**2*x+3*d*e+9*d*x**2+8*e*x)/(e*delta))
    fh = 3*d**2*(-d*e+3*d*x**2+3*e*x)*w/(2*e)-3*d*(2*d**2*x+d*e+6*d*x**2+6*e*x)/(e*delta)
    for matrix, val in zip([Y, X, H],[fy,fz,fh]):
        zero(matrix.trace()-2-val.subs({x:(u*v-e)/(u-v),d:u-v}))
    print("Radial: determinants and all three traces in (4) verified.")
    ws = 2*(d**2+2*d*x+y*delta)/(d**2*x*delta)
    zero(fy.subs(w,ws)-y)
    b = e*(h/3-3*y)
    M = k**2+3*y
    N = 3*k**2+8*k+y
    B = 3*k**2*y+4*k*y+3*y**2-8*y+2*z
    zero((fz.subs(w,ws).subs(d,k*x)-z)*4*e*x**2-(M*N*x**4-2*e*B*x**2+3*e**2*y**2))
    zero((fh.subs(w,ws).subs(d,k*x)-h)*e/3-(k*M*x**2-b-e*k*y))
    resultant = N*(b+e*k*y)**2-2*e*k*B*(b+e*k*y)+3*e**2*k**2*M*y**2
    zero(resultant-(b**2*N+2*e*k*b*(4*k*y-2*y**2+8*y-2*z)+4*e**2*k**2*y*(y**2+4*y-z)))
    zero(fy.subs(x,0)-d**2/e)
    zero(s.diff(fh,w).subs(x,0)+3*d**3/2)
    print("Radial: substitutions (5), elimination (6) and x=0 verified.")

def check_circle():
    t,w,X,Y,U,V = s.symbols("t w X Y U V")
    a,c,b = s.symbols("a c b")
    k = X+V
    x = 2*k+(X-2*k)*s.cos(t)+(U+Y)*s.sin(t)
    y = Y-3*k*t-2*(X-2*k)*s.sin(t)+2*(U+Y)*(s.cos(t)-1)
    zero(s.diff(x,t,2)-2*s.diff(y,t)-3*x)
    zero(s.diff(y,t,2)+2*s.diff(x,t))
    p = s.Matrix([s.diff(x,t)-y,s.diff(y,t)+x])
    R = s.Matrix([[c,-a],[a,c]])
    J = s.Matrix([[0,-1],[1,0]])
    out = (R*(s.Matrix([x,y])-w*p)).col_join(R*p)
    L = out.jacobian([X,Y,U,V]).subs({s.sin(t):a,s.cos(t):c}).subs(t,w)
    actual = (L*s.diag(J,J)).trace()
    rhs = -4*a*a*w-4*a*c+3*a*w**2-2*a+4*c*w+2*w
    zero(s.rem(s.expand(actual-rhs),c**2+a**2-1,c))
    zero(rhs.subs(c,(b-w*a)/2)-(-2*w*a**2+(w**2-2*b-2)*a+2*(b+1)*w))
    eq = (w*w+4)*a*a-2*b*w*a+b*b-4
    zero(4*(a*a+(b-w*a)**2/4-1)-eq)
    zero(s.discriminant(eq,a)-16*(w*w+4-b*b))
    print("Circle: equations of motion, trace (4), elimination (5) and discriminant verified.")

if __name__ == "__main__":
    check_radial()
    check_circle()
    print("PASS. Exact rational identities only. No density assertion tested.")
