"""9-copy minimax upper bound, exact bivariate Bernstein subdivisions. Python 3.10+."""
from math import comb,lcm
from fractions import Fraction
from pathlib import Path
import json,sys
from functools import lru_cache
n=9
s=10**8
d=n+1
h=n//2
den=2**(2*n)*50**n
def mult(A,B):
    C={}
    for (i,j),x in A.items():
        for (u,v),y in B.items():
            C[i+u,j+v]=C.get((i+u,j+v),0)+x*y
    return C
def prod(k,*factors):
    A={(0,0):k}
    for B,e in factors:
        for _ in range(e):A=mult(A,B)
    return A
P={(1,0):1}
Q={(0,0):1,(1,0):-1}
C={(1,0):5000,(2,0):-5000}
@lru_cache(None)
def tail(m,k):
    X={}
    for i in range(k+1):
        for j in range(m-k+1):
            if (i+j)%2:continue
            for t,y in prod(comb(k,i)*comb(m-k,j)*(-1)**j,(L,k-i),(H,m-k-j),(W,(i+j)//2)).items():
                X[t]=X.get(t,0)+y
    return X
def weights(output):
    for u in (range(n+1) if output==1 else (0,)):
        v=n-u
        for r in range(v//2+1):
            m=v-2*r
            for b in range(r+1):
                for j in range(r+1-b):
                    for l in range(r+1-b-j):
                        a=r-b-j-l
                        coeff=(100**u if output==1 else 2**n)*comb(n,u)*comb(v,r)*(1+(m>0))*comb(r,a)*comb(r-a,b)*comb(r-a-b,j)
                        pair=prod(coeff,(A,a),(B,b),(C,j),(D,l))
                        for k in range(m+1):
                            w=mult(pair,tail(m,k))
                            for i in range(u+1):
                                yield (u,i,m,k,a,b,j,l),mult(w,prod(comb(m,k)*comb(u,i),(P,i),(Q,u-i)))
def basis(l):
    M=lcm(*(comb(l,j) for j in range(l+1)))
    return M,[[comb(i,j)*(M//comb(l,j)) for j in range(i+1)] for i in range(l+1)]
def upper(data,output=1,step=1000,div=8):
    global L,H,W,A,B,D
    assert output in (1,2)
    c,d0=(24,7) if output==1 else (20,15)
    L={(0,0):25-c,(1,0):2*c}
    H={(0,0):25+c,(1,0):-2*c}
    W={(1,1):4*d0*d0,(2,1):-4*d0*d0}
    A=prod(1,(H,2));B=prod(1,(L,2))
    for t0,v0 in W.items():
        A[t0]=-v0;B[t0]=-v0
    D={(0,0):2*d0**2,(1,0):-8*d0**2,(2,0):8*d0**2,(1,1):8*d0**2,(2,1):-8*d0**2}
    tail.cache_clear()
    assert s%step==0
    guesses={tuple(o):a for o,a in zip(data['O'],data['A'],strict=True)}
    assert len(guesses)==len(data['A'])
    pows=[[0]*(h+1) for _ in range(d+1)]
    add={}
    count=0
    for o,Z in weights(output):
        count+=1
        a=guesses[o]
        assert type(a)==int and 0<=a<=s
        u,i,m,k,b,c,j,l=o
        assert guesses[u,u-i,m,m-k,c,b,j,l]==s-a
        change=add.setdefault(a,[[0]*(h+1) for _ in range(d+1)])
        for (t,v),z in Z.items():
            pows[t][v]+=z
            change[t][v]-=a*z
            change[t+1][v]+=s*z
    assert count==len(guesses)
    assert pows[0][0]==den and sum(abs(z) for row in pows for z in row)==den
    bp,T=basis(d);by,Y=basis(h)
    cuts=sorted(set(range(0,s//2+1,s//step))|{v for v in add if v<s//2}|{s//2})
    best=0
    loss=[[0]*(h+1) for _ in range(d+1)]
    for a,delta in add.items():
        for i,row in enumerate(delta):
            for j,v in enumerate(row):loss[i][j]-=v
    denom=den*s**(d+1)*bp*by*div**h
    for x,z in zip(cuts,cuts[1:]):
        if x in add:
            for i,row in enumerate(add[x]):
                for j,v in enumerate(row):loss[i][j]+=2*v
        def values():
            for j in range(h+1):
                temp=[sum(row[t]*c for t,c in enumerate(Y[j]))*s**(d-i) for i,row in enumerate(loss)]
                co=[(z-x)**t*sum(temp[i]*comb(i,t)*x**(i-t) for i in range(t,d+1)) for t in range(d+1)]
                yield [sum(a*b for a,b in zip(row,co)) for row in T]
        for vec in zip(*values()):
            if max(vec)*div**h<=best:continue
            for l in range(div):
                # affine Bernstein change via blossom
                for k in range(h+1):
                    t=vec
                    for i in range(h):
                        m=l+(i<k)
                        t=[(div-m)*a+m*b for a,b in zip(t,t[1:])]
                    best=max(best,t[0])
    return Fraction(best,denom)
if __name__=='__main__':
    for out,name,threshold in [(1,'opp_answers.json',103644),(2,'opp_answers2.json',117704)]:
        v=upper(json.loads(Path(__file__).with_name(name).read_text()),out)
        print('adaptive 9 upper for output',out,v,float(v))
        assert v<Fraction(threshold,1000000)
