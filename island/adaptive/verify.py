from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial as fac
from functools import cache
from pathlib import Path
import json
import numpy as np
from basis import representatives,signed_span


DIR=Path(__file__).resolve().parent
UNIT=10**12

def words(q,k):
    # I=0, X=1, Z=2, Y=3. Distinct permutations only within same sign.
    def letters(a): return tuple(((a>>j)&1)+2*((a>>(q+j))&1) for j in range(q))
    def key(w): return tuple(sorted(w[:k])+sorted(w[k:]))
    keys=[key(letters(a)) for a in range(4**q)]
    rep=list(dict.fromkeys(keys))
    num={s:i for i,s in enumerate(rep)}
    return rep,np.array([num[s] for s in keys],np.int32)

@cache
def moment(t,b):
    if t%2 or b%2:return F(0)
    a=t//2; c=b//2
    return F(fac(t)*fac(b),4**(a+c)*fac(a)*fac(c)*fac(a+c))

def average(w,k,p):
    poly=[1]
    for j,axis in enumerate(w):
        if axis not in (1,2):continue
        s=-1 if j<k else 1
        c,d=(s*3,4) if axis==1 else (4,-s*3)
        poly=[c*v+d*u for u,v in zip([0]+poly,poly+[0])]
    ny=w.count(3)
    n=len(poly)-1
    return sum(v*moment(t,ny)*(1-2*p)**(n-t)*(4*p*(1-p))**((t+ny)//2)
               for t,v in enumerate(poly))/5**n

def axes(q,k):
    # Index all choices of k negative positions mapping the same dual to flags.
    N=1<<q
    rep,idx=words(q,k)
    table=[]
    for neg in combinations(range(q),k):
        order=neg+tuple(i for i in range(q) if i not in neg)
        perm=[sum(((b>>j)&1)<<i for i,j in enumerate(order)) for b in range(N)]
        table.append([idx[perm[b%N]+N*perm[b//N]] for b in range(N*N)])
    return rep,np.array(table,np.int32)

def all_signed(q):
    if q==7:
        from extension import canonical
        bases=canonical(q)
    else:
        bases=representatives(q,real=q>=6)
    gs=[signed_span(rows,q) for rows in bases]
    assert len(gs)=={5:1503,6:875,7:6280}[q]
    g,s=zip(*gs)
    return np.array(g,np.int32),np.array(s,np.int8)

def transform(V):
    # Unnormalised Walsh transform on the second axis, in place.
    n,r,h=V.shape
    assert V.flags.c_contiguous
    b=1
    while b<r:
        block=V.reshape(n,r//(2*b),2,b,h)
        x=block[:,:,0];y=block[:,:,1]
        u=x.copy();x+=y;y[:]=u-y
        b*=2
    return V

def bound(q,k,p,w,dual,G,S):
    rep,perms=axes(q,k)
    coeff=[]
    for word in rep:
        v=[average(word,k,a)*b for a,b in zip(p,w)]
        correction=dual.get(''.join(map(str,word)),0)
        coeff.append([round(UNIT*sum(abs(a-b)*c for b,c in zip(p,v)))-correction for a in p])
    N=1<<q
    assert N*max(abs(c) for row in coeff for c in row)<2**63
    values=np.array(coeff,dtype=np.int64)
    best=2**63
    for first in range(0,len(G),128):
        idx=perms[:,G[first:first+128]]
        V=values[idx]*S[None,first:first+128,:,None]
        best=min(best,int(transform(np.ascontiguousarray(V).reshape(-1,N,len(p))).min()))
    return F(best-N//2,UNIT)

def verify(q):
    data=json.loads((DIR/f'witness{q}.json').read_text(encoding='utf-8-sig'))
    prior=data['prior']
    assert all(0<=i<=data['M'] and w>0 for i,w in prior)
    p=[F(i,data['M']) for i,w in prior]
    w=[F(v,sum(z for _,z in prior)) for _,v in prior]
    G,S=all_signed(q)
    print('q',q,'basis representatives',len(G))
    total=0
    for k,d in enumerate(data['dual']):
        assert '0'*q not in d and all(isinstance(v,int) for v in d.values())
        assert all(len(key)==q and key.count("3")%2==0 for key in d)
        L=bound(q,k,p,w,d,G,S)
        print('negative count',k,L,float(L),flush=True)
        total+=comb(q,k)*(1 if 2*k==q else 2)*L/2**q
    assert len(data['dual'])==1+q//2
    print("L(2,3)",total,float(total))
    # Compare to the separate flag_upper.py thresholds for output 1.
    assert total>F({5:132525,6:122956,7:115414}[q],10**6)
    return total

if __name__=='__main__':
    import sys
    for q in map(int,sys.argv[1:] or (5,6,7)):verify(q)
