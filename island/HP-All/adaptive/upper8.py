"""Rational Bernstein certificate. Run with plain Python and neighboring bell.json."""
from fractions import Fraction as F
from math import comb,lcm
from pathlib import Path
import json
S=10**8
def mul(P,Q):
    r=[0]*(len(P)+len(Q)-1)
    for i,x in enumerate(P):
        for j,y in enumerate(Q):
            r[i+j]+=x*y
    return r
def likelihoods(n):
    # All probabilities over the denominator 100**n.
    for u in range(n+1):
        v=n-u;r=v%2;L=v//2
        for i in range(u+1):
            for b in range(L+1):
                for c in range(L-b+1):
                    a=v-2*b-2*c
                    for j in range(a+1):
                        mult=sum(comb(r,t)*comb(L,b)*comb(L-b,c)*comb(L-b-c,(j-t)//2)
                                 for t in range(r+1) if 0<=j-t<=a-r and (j-t)%2==0)
                        if not mult:continue
                        z=[comb(n,u)*comb(u,i)*mult]
                        for num,poly in ((i,(0,50)),(u-i,(50,-50)),(j,(1,48)),(a-j,(49,-48)),
                                         (b,(0,2500,-2500)),(c,(98,2108,-2108))):
                            for t in range(num):z=mul(z,poly)
                        yield z

def upper(n,answers,steps=2000):
    probs=list(likelihoods(n))
    assert [sum(c) for c in zip(*probs)]==[100**n]+[0]*n
    assert len(answers)==len(probs) and all(isinstance(a,int) and 0<=a<=S for a in answers)
    assert S%steps==0
    cuts=sorted(set(answers+list(range(0,S+1,S//steps))))
    d=n+1
    weight=[comb(d,k) for k in range(d+1)]
    h=lcm(*weight)
    T=[[comb(i,j)*(h//weight[j]) for j in range(i+1)] for i in range(d+1)]
    best=0
    for x,y in zip(cuts,cuts[1:]):
        if x==0 or x in answers:
            total=[0]*(d+1)
            for p,a in zip(probs,answers):
                sign=1 if a<=x else -1
                for k,t in enumerate(mul(p,[-a,S])):
                    total[k]+=sign*t
            base=[t*S**(d-k) for k,t in enumerate(total)]
        c=[(y-x)**j*sum(base[k]*comb(k,j)*x**(k-j) for k in range(j,d+1))
           for j in range(d+1)]
        best=max(best,max(sum(u*v for u,v in zip(row,c)) for row in T))
    return F(best,h*S**(d+1)*100**n)
if __name__=='__main__':
    ans=json.loads(Path(__file__).with_name('bell.json').read_text())['A']
    bound=upper(8,ans)
    print('adaptive upper 1',bound,float(bound))
