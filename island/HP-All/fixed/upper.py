"""Exact Bernstein bounds for risks of a Bernoulli counter.
Only the candidate answers were obtained numerically.
"""
from fractions import Fraction as F
from math import comb
from functools import lru_cache

def mul(P,Q):
    out=[F(0)]*(len(P)+len(Q)-1)
    for i,x in enumerate(P):
        for j,y in enumerate(Q):out[i+j]+=x*y
    return out

def risk_polynomial(a,r,left):
    n=len(a)-1
    total=[F(0)]*(n+2)
    for i,v in enumerate(a):
        row=[F(comb(n,i))]
        for k in range(i):row=mul(row,[(1-r)/2,r])
        for k in range(n-i):row=mul(row,[(1+r)/2,-r])
        row=mul(row,[-v,1] if left>=v else [v,-1])
        total=[x+y for x,y in zip(total,row)]
    return total

def convert(P,x,y):
    # Power basis on [x,y] to Bernstein coefficients.
    n=len(P)-1
    coeff=[(y-x)**j*sum(v*comb(k,j)*x**(k-j) for k,v in enumerate(P) if k>=j)
           for j in range(n+1)]
    return tuple(sum(coeff[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))

def upper(answers,r,steps=80):
    a=[F(i,100000) for i in answers]
    if any(v<0 or v>1 for v in a):raise ValueError(a)
    cuts=sorted(set(a+[F(i,steps) for i in range(steps+1)]))
    bound=F(0)
    for x,y in zip(cuts,cuts[1:]):
        if x in a or not x: poly=risk_polynomial(a,r,x)
        bound=max(bound,*convert(poly,x,y))
    return bound
if __name__=='__main__':
    import json
    from pathlib import Path
    for q,filename in ((9,'prior.json'),(10,'prior10.json')):
        data=json.loads(Path(__file__).with_name(filename).read_text('utf8'))
        risk=upper(data['est'],F(4,5),steps=300)
        print(q,risk,float(risk))
