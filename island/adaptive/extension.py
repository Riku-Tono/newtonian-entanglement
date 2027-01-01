"""Generate 7-wire real Pauli representatives by extending every six-wire
representative via a product factor or a coupled hyperplane.
"""
import numpy as np
from itertools import permutations
from functools import cache
from basis import representatives,span

def extend(H):
    n=len(H); N=1<<n
    def emb(w):return (w%N)+((w//N)<<(n+1))
    def dot(p,h):return (((p%N)&(h//N))^((p//N)&(h%N))).bit_count()%2
    def parity(p):return ((p%N)&(p//N)).bit_count()%2
    base=list(map(emb,H))
    yield base+[N]
    yield base+[2*N*N]
    gen={0:0}
    for j in range(2*n):
        p=1<<j
        a=sum(dot(p,h)<<i for i,h in enumerate(H))
        if a not in gen:gen.update({k^a:v^p for k,v in gen.items()})
    assert len(gen)==N
    for a in range(1,N):
        j=(a&-a).bit_length()-1
        u=H[j];v=gen[a]
        if parity(v):v^=u
        assert parity(v)==0 and dot(v,u)
        K=[h^((a>>i&1)*u) for i,h in enumerate(H) if i!=j]
        yield list(map(emb,K))+[N+emb(u),2*N*N+emb(v)]

def canonical(q):
    # Use only permutation-invariant signatures to constrain the ordering,
    # then sort the actual full groups. Equal keys imply exact equivalence.
    N=1<<q
    W=np.arange(N*N)
    A=np.array([((W>>i)&1)+2*((W>>(i+q))&1) for i in range(q)]).T
    wt=(1<<(3*A)).sum(axis=1)
    rng=np.random.default_rng(3333)
    hashes=rng.integers(0,2**55,(int(wt.max())+1,4),dtype=np.int64)
    feature=hashes[wt[:,None],A]
    lut=np.array([[sum((x>>j&1)<<i for i,j in enumerate(order)) for x in range(N)] for order in permutations(range(q))],np.uint16)
    @cache
    def ties(bl):
        return np.array([i for i,order in enumerate(permutations(range(q))) if tuple(bl[t] for t in order)==bl],np.int32)
    seen=set()
    def proc(batch):
        G=np.array([span(H) for H in batch],np.int32)
        sig=feature[G].sum(axis=1)
        ix=sig.argsort(axis=1)
        labs=np.take_along_axis(sig,ix,axis=1)
        labels=(labs[:,1:]!=labs[:,:-1]).cumsum(axis=1).tolist()
        x,z=G%N,G//N
        x1=sum(((x>>a[:,None])&1)<<i for i,a in enumerate(ix.T))
        z1=sum(((z>>a[:,None])&1)<<i for i,a in enumerate(ix.T))
        for H,X,Z,la in zip(batch,x1,z1,labels):
            T=lut[ties((0,*la))]
            groups=np.sort(T[:,X]+N*T[:,Z],axis=1)
            key=min(row.tobytes() for row in groups)
            if key in seen:continue
            seen.add(key)
            yield H
    batch=[]
    for base in representatives(q-1,real=True):
        for H in extend(base):
            batch.append(H)
            if len(batch)==128:
                yield from proc(batch);batch=[]
    if batch:yield from proc(batch)
