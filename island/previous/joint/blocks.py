"""Classical feedback between disjoint fixed-Clifford blocks.
Exact Bayes cost of a proper split at the root. The remaining option,
one single block of length q, is treated by fixed.py.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
from basis import representatives,signed_span

@lru_cache(None)
def actions(q):
    # Polynomial a(z)+y*b(z), y^2=1-z^2. Store q+1 slots for a and q for b.
    N=1<<q
    flags=list(product((0,-1,1),repeat=q))
    mass=[2**f.count(0) for f in flags]
    tbl=[]
    for word in range(N*N):
        x=word%N;z=word//N
        ny=(x&z).bit_count(); nz=(x^z).bit_count()
        def coeff(f):
            a=25**(q-nz)
            for i in range(q):
                if ((x^z)>>i)&1:
                    a*=24*f[i] if x>>i&1 else (7 if f[i] else 25)
            return a
        tbl.append((nz+(q+1)*(ny%2),ny//2,tuple(map(coeff,flags))))
    ans=set()
    for gen in representatives(q):
        words,s=signed_span(gen,q)
        info=[tbl[w] for w in words]
        cnt=Counter()
        for out in range(N):
            signs=[-v if (i&out).bit_count()%2 else v for i,v in enumerate(s)]
            for t,u in enumerate(mass):
                vec=[0]*(2*q+1)
                for (i,h,cs),sigma in zip(info,signs):
                    v=cs[t]*sigma
                    vec[i]+=v
                    if h:vec[i+2]-=h*v
                    if h==2:vec[i+4]+=v
                if any(vec):cnt[tuple(vec)]+=u
        ans.add(tuple(sorted(cnt.items())))
    return sorted(ans)

def split_bound(q,d):
    if not 2<=q<=5:raise ValueError('implemented for 2 <= q <= 5')
    M=d['M'];inds,wt=zip(*d['prior']);n=len(wt)
    if sorted(inds)!=list(inds):raise ValueError('sort prior first')
    y2=tuple(4*i*(M-i) for i in inds)
    z=tuple(M-2*i for i in inds)
    # Unnormalised branch likelihood incl. prior, a_i +/- b_i*sqrt(y2_i).
    def eval_poly(k,v):
        def part(poly,t):
            return tuple(sum(c*u**j*M**(t-j) for j,c in enumerate(poly)) for u in z)
        return part(v[:k+1],k)+part(v[k+1:],k-1)
    @lru_cache(None)
    def options(k):
        pool={};res=[]
        for action in actions(k):
            group=[]
            for v,c in action:
                if v not in pool:pool[v]=eval_poly(k,v)
                a=pool[v];group.append((a[:n],a[n:],c))
            res.append(group)
        return res
    @lru_cache(60000)
    def leaf(A):
        if min(A)<0:raise ArithmeticError("negative likelihood")
        tot=sum(A);v=0
        for i,t in zip(inds,A):
            v+=2*t
            if v>=tot:break
        return sum(abs(j-i)*w for j,w in zip(inds,A))
    @lru_cache(None)
    def value(k,A,B):
        best=None
        for r in range(1,min(q-1,k)+1):
            for trial in options(r):
                score=0
                for C,D,mass in trial:
                    E=tuple(a*c+b*d*u for a,b,c,d,u in zip(A,B,C,D,y2))
                    if k==r:cost=leaf(E)
                    else:
                        G=tuple(a*d+b*c for a,b,c,d in zip(A,B,C,D))
                        # Reversing the imaginary phase is a permutation of
                        # all future measurements by complex conjugation.
                        if G<tuple(-v for v in G):G=tuple(-v for v in G)
                        cost=value(k-r,E,G)
                    score+=mass*cost
                    if best is not None and score>=best:break
                if best is None or score<best:best=score
        return best
    val=F(value(q,wt,(0,)*n),sum(wt)*M*(8*25*M)**q)
    size=value.cache_info().currsize
    options.cache_clear();value.cache_clear();leaf.cache_clear()
    return val,size

if __name__=='__main__':
    import sys,json
    p=json.load(open('params.json'))
    for q in map(int,sys.argv[1:]):
        raw,size=split_bound(q,p[str(q)+'a'])
        print(q,raw,float(raw),size,flush=True)
