"""Exact lower-bound verifier for eight copies. Requires NumPy and lower8.cpp."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,json,math
import numpy as np
from upper8 import upper
ROOT=Path(__file__).resolve().parent
UNIT=10**12
N=256
P=[0,66,106,144,182]
POINTS=[(p,h) for p in P for h in ([0,3,10,17,20] if p else [0])]

def basis(k):
    def code(v):
        w=[((v>>i)&1)+2*((v>>(8+i))&1) for i in range(8)]
        return ''.join(map(str,sorted(w[:k])+sorted(w[k:])))
    keys=[code(u) for u in range(65536)]
    rep=list(dict.fromkeys(keys))
    index={x:j for j,x in enumerate(rep)}
    return rep,np.array([index[x] for x in keys],np.uint32)

def permutations(k,idx):
    x=np.arange(65536,dtype=np.uint32)
    for mask in combinations(range(8),k):
        order=mask+tuple(j for j in range(8) if j not in mask)
        v=sum((((x>>j)&1)<<i)+(((x>>(j+8))&1)<<(i+8)) for i,j in enumerate(order))
        yield idx[v]

DEN=(400*5)**8 * 20**4
def raw(w,k,p,h):
    # DEN times the phase-sign averaged expectation, p/400 and cos^2(phi)=h/20.
    y=w.count('3')
    if y%2:return 0
    poly=[1]
    for j,axis in enumerate(w):
        if axis not in '12':continue
        s=-1 if j<k else 1
        c,d=(s*3,4) if axis=='1' else (4,-s*3)
        poly=[c*v+d*u for u,v in zip([0]+poly,poly+[0])]
    n=len(poly)-1
    return 400**(8-n-y)*5**(8-n)*sum(
        poly[t]*(400-2*p)**(n-t)*(4*p*(400-p))**((t+y)//2)*
        h**(t//2)*(20-h)**(y//2)*20**(4-(t+y)//2) for t in range(0,n+1,2))

def costs(w,k,weights):
    # For the companion input point 1-p, each nonidentity factor changes sign.
    sign=(-1)**w.count('0')
    vals=[raw(w,k,p,h)*mass for (p,h),mass in zip(POINTS,weights)]
    return [sum(r*(abs(p-b)+sign*abs(400-p-b)) for (p,_),r in zip(POINTS,vals)) for b in P]

def tables(f,data):
    weights=data['weights']
    assert len(weights)==len(POINTS) and all(isinstance(w,int) and w>=0 for w in weights) and sum(weights)>0
    common=DEN*400*2*sum(weights)
    out=[]
    for k in range(5):
        rep,idx=basis(k)
        assert len(rep)<=1600
        d=data['dual'][k]
        assert all(w in rep and w.count('3')%2==0 and w.count('0')%2==0 and isinstance(v,int) for w,v in d.items())
        for perm in permutations(k,idx):f.write(perm.astype('<u4').tobytes())
        diff=[[u*UNIT-common*d.get(w,0) for u in costs(w,k,weights)] for w in rep]
        scale=1<<27
        while True:
            a=[[round(F(v*scale,common*UNIT)) for v in row] for row in diff]
            if max(abs(v) for row in a for v in row)*N<2**31:break
            scale//=2
        assert scale>0
        buff=np.zeros((1600,8),dtype='<i4')
        buff[:len(a),:5]=a
        buff[:,5:]=buff[:,4,None]
        f.write(buff.tobytes())
        out.append((F(d['0'*8],UNIT),scale))
    return out

if __name__=='__main__':
    binary=Path(sys.argv[1]).resolve()
    data=json.loads((ROOT/'dual8.json').read_text(encoding='utf-8'))
    with TemporaryDirectory() as wd:
        with open(Path(wd)/'tables8.bin','wb') as f:info=tables(f,data)
        proc=subprocess.run([str(binary)],cwd=wd,text=True,stdout=subprocess.PIPE,check=True,
                            creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        raw_min=list(map(int,proc.stdout.split()))
    assert len(raw_min)==5
    L=F(0)
    for k,(v,(d,s)) in enumerate(zip(raw_min,info)):
        b=d+F(v-N//2,s)
        print('k',k,'scale',s,'raw minimum',v,'lower',b,float(b))
        L+=b*comb(8,k)*(1 if k==4 else 2)/N
    U=upper(8,json.loads((ROOT/'bell.json').read_text())['A'])
    print('L(2,3)',L,float(L))
    print('U(1)',U,float(U))
    print('gap',L-U,float(L-U))
    assert L>U
