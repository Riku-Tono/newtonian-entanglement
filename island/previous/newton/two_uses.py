"""Exact two-use comparison. Python stdlib, run next to check_hp.py.
The two copies have the SAME phase. Second basis can depend on first outcome.
"""
from fractions import Fraction as F
from functools import lru_cache
from check_hp import ROOT, choices, logical, mul, require

def response(axis):
    w,sgn=logical(0,axis)
    if axis=='Y':
        return {w:25*sgn}
    d={w:sgn}
    for gate in ['IXZ','IZX']:
        out={}
        for u,v in d.items():
            k,r=mul(gate,u)
            require(k%2==1 and r not in d)
            out[u]=4*v
            out[r]=(3 if k==3 else -3)*v
        d=out
    return d

coeff=[response(a) for a in 'XYZ']
@lru_cache(None)
def bases(h=ROOT):
    if len(h)==8:
        return frozenset([h])
    return frozenset().union(*(bases(child) for pair in choices(h) for child in pair))

def designs():
    basis={}
    for h in bases():
        key=tuple(w for w,s in h)
        vector=tuple(sum(s*d.get(w,0) for w,s in h) for d in coeff)
        basis.setdefault(key,[]).append(vector)
    require(len(basis)==135 and all(len(v)==8 for v in basis.values()))
    return sorted(set(tuple(sorted(v)) for v in basis.values()))

# Prior p=i/20, weight w/100. Both copies share the same sign of i.
prior=[(0,22),(5,9),(8,19),(12,19),(15,9),(20,22)]
require(sum(w for i,w in prior)==100)
@lru_cache(None)
def cost(a,b):
    # Each likelihood is divided by 8^2 * 25^2 * 20^2.
    # r_x=0, E[r_y^2]=4p(1-p), r_z=1-2p.
    t=a[1]*b[1]
    weights=[]
    for i,w in prior:
        like=(500+(20-2*i)*a[2])*(500+(20-2*i)*b[2])+4*i*(20-i)*t
        require(like>=0)
        weights.append((i,like*w))
    return min(sum(abs(i-j)*w for i,w in weights) for j,_ in prior)

def lower():
    designs_all=designs()
    raw=min(sum(min(sum(cost(a,b) for b in second) for second in designs_all)
                for a in first_basis) for first_basis in designs_all)
    return F(raw,64*500**2*100*20)

def reduced_lower(c):
    # Two flagged measurements. The unobserved Bernoulli parameter is p.
    z=2*c*c-1
    probabilities=[(F(i,20),F(w,100)) for i,w in prior]
    B=sum(min(sum(w*(1+x*(1-2*p))*(1+y*(1-2*p))*abs(p-q)/16
                  for p,w in probabilities) for q,_ in probabilities)
          for x in [1,-1,z,-z] for y in [1,-1,z,-z])
    Y=sum(w*abs(p-F(1,2)) for p,w in probabilities)
    return min(B,Y)

def loss(p,c):
    r=F(1,2)+c*(p-F(1,2))
    return (1-r)**2*abs(p-F(3,20))+2*r*(1-r)*abs(p-F(1,2))+r*r*abs(p-F(17,20))

def upper(corr):
    # The risk is piecewise cubic. Convert each piece to Bernstein form
    # from the values at 0,1/3,2/3,1 in local coordinates.
    hi=F(0)
    for i in range(100):
        a,b,c,d=[loss(F(3*i+j,300),corr) for j in range(4)]
        e=27*b-8*a-d
        f=27*c-a-8*d
        hi=max(hi,a,(2*e-f)/18,(2*f-e)/18,d)
    return hi

if __name__=='__main__':
    a,b=lower(),upper(F(4,5))
    print('Distinct response tables:',len(designs()))
    print('Output 1 lower bound:',a,float(a))
    print('Outputs 2 and 3 upper bound:',b,float(b))
    require(a==reduced_lower(F(4,5))==F(885897,4000000)>b)
    print('PASS two uses, strict gap at cos(2t)=4/5:',a-b)
    a,b=reduced_lower(F(801,1000)),upper(F(799,1000))
    print('Interval bounds:',a,float(a),b,float(b))
    require(a>F(2214,10000)>F(2205,10000)>b)
    print('PASS on [0.799,0.801], by classical sign randomization')
