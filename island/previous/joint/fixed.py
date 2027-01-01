"""Rigorous lower bound for a single fixed Clifford on all q copies.
Each expectation is rounded DOWN in the Pauli expansion. A uniform allowance
covers all signs (including negative ones). All arrays are signed int64.
"""
from itertools import product
from fractions import Fraction as F
import numpy as np
from basis import representatives, signed_span

SCALE=10**10
def setup(q,prior):
    N=1<<q
    if q>5 or SCALE*N*N*4**q>=2**63:
        raise ValueError("int64/memory limit of this implementation")
    M=prior['M'];s=prior['prior']; total=sum(w for i,w in s)
    # phase is +i or -i, common to all copies
    # (x,y,z)=(0,+/-2 sqrt(p(1-p)),1-2p) before the rotations
    flags=list(product((0,1,-1),repeat=q))
    mass=np.array([2**f.count(0) for f in flags],dtype=np.int64)
    assert mass.sum()==4**q
    X=np.array([[24*t for t in flag] for flag in flags],dtype=np.int64).T
    Z=np.array([[7 if t else 25 for t in flag] for flag in flags],dtype=np.int64).T
    rows=[]
    denom=total*M*(M*25)**q
    cache={}
    zero=np.zeros((len(flags),len(s)),dtype=np.int64)
    for a in range(N*N):
        x=a%N;z=a//N
        ny=(x&z).bit_count(); nz=(x^z).bit_count()
        if ny%2:
            rows.append(zero)
            continue
        pref=np.ones(len(flags),dtype=np.int64)
        for t in range(q):
            if ((x^z)>>t)&1:pref*=X[t] if x>>t&1 else Z[t]
        # Cache exact integer divisions on repeated flag values.
        for v in set(pref.tolist()):
            key=(ny,nz,v)
            if key in cache:continue
            factor=SCALE*v*25**(q-nz)*M**(q-nz-ny)
            cache[key]=[factor*sum(w*abs(i-b)*(M-2*i)**nz*(4*i*(M-i))**(ny//2)
                                   for i,w in s)//denom for b,_ in s]
        rows.append(np.array([cache[ny,nz,v] for v in pref.tolist()],dtype=np.int64))
    return np.array(rows),mass

def bound(q,prior):
    table,weight=setup(q,prior)
    N=1<<q
    if table.max()>SCALE or table.min() < -SCALE:raise ArithmeticError()
    best=None
    for i,gens in enumerate(representatives(q)):
        span,signs=signed_span(gens,q)
        arr=table[span]*np.array(signs,dtype=np.int64)[:,None,None]
        # Walsh transform yields the risk on each outcome, scaled by N*SCALE.
        h=1
        while h<N:
            v=arr.reshape(N//(2*h),2,h,-1)
            first=v[:,0].copy()
            v[:,0]+=v[:,1]
            v[:,1]=first-v[:,1]
            h*=2
        val=int(arr.min(axis=2).sum(axis=0)@weight)
        if best is None or val<best:best=val
    # N terms in each likelihood. Divide by N for the projector.
    return F(best,N*4**q*SCALE)-F(N,SCALE),i+1

if __name__=='__main__':
    import json,sys
    data=json.load(open('params.json'))
    for q in map(int,sys.argv[1:]):
        ans,size=bound(q,data[str(q)+'a'])
        print(q,ans,float(ans),size,flush=True)
