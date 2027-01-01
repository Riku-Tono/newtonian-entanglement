"""Exact checks for the endpoint argument and adaptive pair construction."""
from math import comb
from fractions import Fraction as F

def bayes(q):
    P=[F(i,5) for i in range(6)]
    return sum(min(sum(abs(p-a)*comb(q,k)*p**k*(1-p)**(q-k)
                       for p in P)/6 for a in P) for k in range(q+1))

def pair_check():
    c=F(24,25)
    s=F(7,25)
    u=c*c
    v=s*s
    assert u+v==1
    # The variance identity is polynomial in r, w of bidegree <= (3,2).
    # A rectangular grid of 4 x 3 distinct values proves its identity.
    for r in map(F,range(4)):
        for w in map(F,range(3)):
            h=u+v*w
            D=h+r-1
            # E[U^2]=(1+D)/2, E[V^2]=(1-D)/2
            # E[US]=c*z, E[VS]=-s*y*z, UV=0.
            second2=u*(1+D)+v*w*(1-D)+r/2-2*r*(u-v*w)
            mean2=r*(h-D/2)**2
            diff=second2-2*mean2-(h-r)**2
            expected=2*v*v*w*(1-w)-r**3/2+h*r*r+r*(-v*v*(1-w)**2/2+v*(1+w)-F(1,2))
            assert diff==expected
    assert F(8,100)+2*v<F(1,2)
    assert v**2<(u-F(8,100))**3
    assert (1+1/u)/2-F(5,100)<1
    V=1+v**2/(4*u**2)
    assert V<F(1002,1000) and F(1002,1000)*F(995,1000)<1
    print("pair variance factor <=",V,float(V))

if __name__=='__main__':
    for a,b in [(3,1),(4,3)]:
        assert (a*a+b*b)%5==0 and a%5 and b%5
    vals=[bayes(q) for q in range(2,5)]
    print("six-point priors",vals)
    assert vals==[F(21,125),F(254,1875),F(1106,9375)]
    assert all(x>y for x,y in zip(vals,(F(1,6),F(1,8),F(1,16))))
    assert F(4,5)**5/10>F(1,32)
    pair_check()
