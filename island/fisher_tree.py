"""Bottom-up Fisher information tree. Qubit permutations only."""
from itertools import permutations
from math import factorial
from fractions import Fraction
import numpy as np
from fisher import SCALE,derivatives
from basis import representatives,signed_span

def terminal(q,G,S):
    # Store scaled, rounded-up classical Fisher contributions, all flags.
    n=1<<q
    assert n*q*q*85**q<2**63
    vals=np.array([[derivatives(p,q,k) for p in range(n*n)] for k in range(q+1)],np.int64)

    C=[]
    a=np.arange(n*n)
    for f in range(n):
        order=sorted(range(q),key=lambda j:-(f>>j&1))
        perm=sum((((a>>j)&1)<<i)+(((a>>(j+q))&1)<<(i+q)) for i,j in enumerate(order))
        C.append(vals[f.bit_count(),perm])
    # Deterministic integer ceiling. Denominator includes the rank-one factor.
    den=n*85**q
    def term(row):
        u,v,w=map(int,row)
        assert u>=0
        if not u:
            assert v==0 and w>=0
            return (SCALE*2*w+den-1)//den
        return (SCALE*v*v+u*den-1)//(u*den)
    V=np.moveaxis(np.asarray(C),0,1)[G]*S[:,:,None,None]
    b=1
    while b<n:
        X=V.reshape(len(G),n//(2*b),2,b,n,3)
        x,y=X[:,:,0],X[:,:,1]
        old=x.copy()
        x+=y
        y[:]=old-y
        b*=2
    return np.fromiter(map(term,V.reshape(-1,3)),np.int64).reshape(len(G),n,n)

def greedy(rows):
    used={0};basis=[]
    for a in rows:
        if a not in used:
            basis.append(a)
            used.update([b^a for b in used])
    return basis

def trees(q):
    assert 1<=q<=5
    n=1<<q
    order=list(permutations(range(q)))
    perm=np.array([[sum(((w>>j)&1)<<i for i,j in enumerate(t)) for w in range(n)] for t in order],np.int32)
    words=perm[:,np.arange(n*n)%n]+n*perm[:,np.arange(n*n)//n]
    rng=np.random.default_rng(20270102)
    hashes=rng.integers(0,2**56,n*n,dtype=np.int64)
    score=hashes[words.T]
    mul=np.array([[(a&b).bit_count()%2 for b in range(n)] for a in range(n)],np.int32)
    gg,ss=zip(*(signed_span(H,q) for H in representatives(q)))
    G=np.array(gg,np.int32);S=np.array(ss,np.int8)
    V=terminal(q,G,S)
    assert V.max()*n<2**63
    print('rank',q,len(G),flush=True)
    expected=1
    for i in range(q):expected*=2**(i+1)+1
    for r in range(q,0,-1):
        m=1<<r; h=m//2
        # Label each hyperplane by a nonzero functional alpha.
        al=np.arange(1,m)
        K=np.array([np.flatnonzero(mul[a,:m]==0) for a in al])
        H=G[:,K].reshape(-1,h)
        # Find all relabelings carrying H to a fixed representative.
        # Equal scores are explicitly checked to give identical groups.
        Hscore=score[H].sum(axis=1)
        a,b=np.nonzero(Hscore==Hscore.max(axis=1)[:,None])
        T=np.sort(words[b[:,None],H[a]],axis=1)
        assert np.all((a[1:]!=a[:-1])|np.all(T[1:]==T[:-1],axis=1))
        T0,start,parent=np.unique(T,axis=0,return_index=True,return_inverse=True)
        parent=parent.ravel()
        ties=np.bincount(a)[a[start]]
        assert np.all(factorial(q)%ties==0)
        # Every parent extends in 4^(q-r+1)-1 ways.
        expected=expected*(m-1)//(4**(q-r+1)-1)
        assert np.sum(factorial(q)//ties)==expected
        gen=np.array([greedy(row.tolist()) for row in T0],np.int32).reshape(len(T0),r-1)
        gg,ss=zip(*(signed_span(row.tolist(),q) for row in gen))
        G0=np.array(gg,np.int32);S0=np.array(ss,np.int8)
        assert np.array_equal(np.sort(G0,axis=1),T0)
        nextval=np.full((len(T0),h,n),-1,np.int64)
        for i in range(0,len(a),4096):
            I=slice(i,i+4096)
            c=a[I]//(m-1);alpha=a[I]%(m-1)+1
            p=parent[I];l=b[I]
            # Use one child character t from each pair t, t xor alpha.
            t=np.arange(h)[None,:]
            pivot=(alpha&-alpha)[:,None]
            t=t+(t&-pivot)
            u=t^alpha[:,None]
            v=V[c[:,None],t]+V[c[:,None],u]
            if r>1:
                # Locate parent generators amongst the original child words.
                W=words[l[:,None],G[c]]
                same=gen[p,:,None]==W[:,None,:]
                assert np.all(same.sum(axis=2)==1)
                j=same.argmax(axis=2)
                sign=(S[c[:,None],j]<0).astype(np.int32)
                chi=mul[t[:,:,None],j[:,None,:]]^sign[:,None,:]
                d=(chi*(1<<np.arange(r-1))).sum(axis=2)
                assert np.all(np.sort(d,axis=1)==np.arange(h))
            else:d=np.zeros((len(c),1),np.int32)
            np.maximum.at(nextval,(p[:,None,None],d[:,:,None],perm[l,None,:]),v)
        assert nextval.min()>=0
        V=nextval;G,S=G0,S0
        print('rank',r-1,len(G),'groups',expected,flush=True)
    vals=[Fraction(int(V[0,0,(1<<k)-1]),q*SCALE) for k in range(q+1)]
    assert all(V[0,0,f]==V[0,0,(1<<f.bit_count())-1] for f in range(n))
    assert vals==vals[::-1]
    return vals

if __name__=='__main__':
    import sys
    for q in map(int,sys.argv[1:] or (5,)):
        v=trees(q)
        print(q,v,list(map(float,v)),flush=True)
        assert max(v)<Fraction(995,1000)
