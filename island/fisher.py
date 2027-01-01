"""Per-copy Fisher information bounds. Fixed azimuth (15/17, 8/17).
No third-party packages. Terms at zero are limits along z -> 0.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/"adaptive"))
from basis import sign

SCALE=10**10

def derivatives(p,q,k):
    # Expectation and first two derivatives at z=0, times 85**q.
    a,b,c=1,0,0
    for j in range(q):
        s=-1 if j<k else 1
        axis=((p>>j)&1)+2*((p>>(q+j))&1)
        m,d,e=((85,0,0),(60,51*s,-60),(-45*s,68,45*s),(40,0,-40))[axis]
        a,b,c=m*a,m*b+d*a,m*c+2*d*b+e*a
    return a,b,c

def trees(q):
    n=1<<q
    denom=n*85**q
    K=range(q//2+1)
    vals=[[tuple(t*u for u in derivatives(p,q,k))
           for p in range(n*n) for t in (1,-1)] for k in K]
    sp=[[0 if ((a&(b>>q))^(b&(a>>q))).bit_count()%2 else sign(a,b,q)
        for b in range(n*n)] for a in range(n*n)]

    def term(col,g):
        a,b,c=map(sum,zip(*(col[w] for w in g)))
        assert a>=0
        if a==0:
            assert b==0 and c>=0
            return (SCALE*2*c+denom-1)//denom
        return (SCALE*b*b+a*denom-1)//(a*denom)

    @lru_cache(None)
    def solve(g):
        if len(g)==n:
            return tuple(term(col,g) for col in vals)
        seen={w>>1 for w in g}
        best=[0]*len(K)
        for p in range(1,n*n):
            if p in seen or any(sp[p][w>>1]==0 for w in g):continue
            ext=tuple(w^(p<<1)^int(sp[p][w>>1]<0) for w in g)
            seen.update(w>>1 for w in ext)
            u=solve(tuple(sorted(g+ext)))
            v=solve(tuple(sorted(g+tuple(w^1 for w in ext))))
            for j in K:best[j]=max(best[j],u[j]+v[j])
        return tuple(best)
    ans=[Fraction(x,SCALE*q) for x in solve((0,))]
    nodes=solve.cache_info().currsize
    solve.cache_clear()
    assert nodes==[1,7,91,2467,150451][q]
    return ans,nodes

if __name__=="__main__":
    for q in range(1,5):
        ans,size=trees(q)
        print("copies",q,"nodes",size,"info/copy",ans,list(map(float,ans)),flush=True)
        assert max(ans)<Fraction(99,100)
