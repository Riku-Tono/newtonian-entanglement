"""Exact Bayes lower bound for the adaptive receiver 2 or 3.
State of the dynamic program: signed commuting subgroup on the logical wires.
"""
from basis import sign
from functools import lru_cache
from itertools import product
from fractions import Fraction
import math

def enumerate_tree(q,prior,uniform=True):
    P=prior['M']
    w=prior['prior']
    N=1<<q; mask=N-1
    # Common uniform azimuth or common phase +/- i. We clear 2^q
    # in both cases. For uniform azimuth the even cos/sin moment
    # of orders 2a,2b is (2a)!(2b)! / [4^(a+b) a! b! (a+b)!].
    # Branch choices of the signs of the q rotations: count their negatives.
    costs=[]
    for a in range(N*N):
        x=a&mask;z=a>>q; ny=(x&z).bit_count()
        X=x&~z; Z=z&~x;nx=X.bit_count();nz=Z.bit_count()
        loss=[]
        for k in range(q//2+1):
            # Polynomial in original x, with z powers implicit.
            poly=[1]
            for j in range(q):
                axis=((a>>j)&1)+2*((a>>(q+j))&1)
                if axis not in (1,2): continue
                s=-1 if j<k else 1
                c,d=(s*3,4) if axis==1 else (4,-s*3)
                poly=[c*v+d*u for u,v in zip([0]+poly,poly+[0])]
            for b,_ in w:
                val=0
                for t in range(0,len(poly),2):
                    if ny%2 or (not uniform and t):continue
                    h=(t+ny)//2
                    fact=math.factorial
                    moment=(fact(t)*fact(ny)*2**(q-2*h))//(fact(t//2)*fact(ny//2)*fact(h)) if uniform else N
                    coeff=poly[t]*5**ny*(P*5)**(q-nx-nz-ny)
                    val+=moment*coeff*sum(wt*abs(i-b)*(P-2*i)**(nx+nz-t)*(4*i*(P-i))**h for i,wt in w)
                loss.append(val)
        costs.append(loss)
    signs=tuple(tuple((0 if ((a&(b>>q))^(b&(a>>q))).bit_count()%2 else sign(a,b,q))
                      for b in range(N*N)) for a in range(N*N))
    n=len(w)
    @lru_cache(None)
    def solve(group):
        if len(group)==N:
            # Positive group elements encoded as (word<<1) | signbit.
            vals=[sum(col) for col in zip(*(costs[g>>1] if g%2==0 else [-v for v in costs[g>>1]] for g in group))]
            if min(vals)<0:raise ArithmeticError("negative loss")
            return tuple(min(vals[i:i+n]) for i in range(0,len(vals),n))
        seen={g>>1 for g in group};opt=None
        for a in range(1,N*N):
            if a in seen or any(not signs[a][g>>1] for g in group):continue
            coset=tuple(g^(a<<1)^int(signs[a][g>>1]<0) for g in group)
            seen.update(g>>1 for g in coset)
            left=solve(tuple(sorted(group+coset)))
            right=solve(tuple(sorted(group+tuple(g^1 for g in coset))))
            v=tuple(x+y for x,y in zip(left,right))
            opt=v if opt is None else tuple(map(min,opt,v))
        return opt
    opt=solve((0,))
    # Complementary signs give the same optimal value by Z conjugation
    # and reversal of the common imaginary phase.
    ans=Fraction(sum(math.comb(q,k)*opt[min(k,q-k)] for k in range(q+1)),N**3*(5*P)**q*P*sum(t for _,t in w))
    size=solve.cache_info().currsize
    solve.cache_clear()
    return ans,size
if __name__=='__main__':
    import sys,json
    data=json.load(open("params.json"))
    for q in map(int,sys.argv[1:]):
        result,size=enumerate_tree(q,data[str(q)+'b'])
        print(q,result,float(result),size,flush=True)
