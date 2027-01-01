"""Exact upper bound for adaptive receiver 1. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import comb, lcm
from pathlib import Path
import json

SCALE=10**8

def mul(P,Q):
    out=[0]*(len(P)+len(Q)-1)
    for j,a in enumerate(P):
        for k,b in enumerate(Q):
            out[j+k]+=a*b
    return out

def likelihoods(n):
    # Numerators with common denominator 2^n * 50^n.
    for u in range(n+1):
        v=n-u
        for i in range(u+1):
            for j in range(v+1):
                p=[comb(n,u)*comb(u,i)*comb(v,j)*50**u]
                for b,lin in [(i,(0,1)),(u-i,(1,-1)),(j,(1,48)),(v-j,(49,-48))]:
                    for _ in range(b):
                        p=mul(p,lin)
                yield p

def upper(n,steps=2000):
    guesses=json.loads(Path(__file__).with_name("flag_answers.json").read_text())[str(n)]
    assert all(isinstance(a,int) and 0<=a<=SCALE for a in guesses)
    ps=list(likelihoods(n))
    assert len(ps)==len(guesses)==comb(n+3,3)
    assert [sum(c) for c in zip(*ps)]==[100**n]+[0]*n
    assert SCALE%steps==0
    cuts=sorted(set(guesses+list(range(0,SCALE+1,SCALE//steps))))
    d=n+1
    weights=[comb(d,k) for k in range(d+1)]
    L=lcm(*weights)
    # Convert R((x+(y-x)t)/SCALE) to Bernstein form on 0<=t<=1.
    # Integer calculations throughout, even for the interval endpoints.
    T=[[comb(i,j)*(L//weights[j]) for j in range(i+1)] for i in range(d+1)]
    best=0
    for x,y in zip(cuts,cuts[1:]):
        if x==0 or x in guesses:
            ris=[0]*(d+1)
            for p,a in zip(ps,guesses):
                sign=1 if a<=x else -1
                for k,t in enumerate(mul(p,[-a,SCALE])):
                    ris[k]+=sign*t
            base=[t*SCALE**(d-k) for k,t in enumerate(ris)]
        c=[(y-x)**j*sum(base[k]*comb(k,j)*x**(k-j) for k in range(j,d+1))
           for j in range(d+1)]
        best=max(best,max(sum(a*b for a,b in zip(row,c)) for row in T))
    return F(best,L*SCALE**(d+1)*100**n)

if __name__=="__main__":
    import sys
    for q in map(int,sys.argv[1:] or (5,6,7)):
        result=upper(q)
        print(q,"adaptive, upper(1)",result,float(result))
        assert result<F({5:132525,6:122956,7:115414}[q],10**6)
