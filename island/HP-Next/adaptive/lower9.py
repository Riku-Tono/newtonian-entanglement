from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from tempfile import TemporaryDirectory
from math import factorial,comb
import json,sys,subprocess
import numpy as np
Q=9
N=512
P=[0,62,98,133,167,200,233,267,302,338,400]
W=[34265,108960,80008,106863,113068,113673,113068,106863,80008,108960,34265]
UNIT=10**12
ROOT=Path(__file__).resolve().parent

def ideal():
    return F(sum(min(sum(w*comb(Q,j)*p**j*(400-p)**(Q-j)*abs(p-b) for p,w in zip(P,W))
                     for b in P) for j in range(Q+1)),sum(W)*400**(Q+1))

def words(n):
    return list(combinations_with_replacement(range(4),n))
def reps(k):
    return [a+b for a,b in product(words(k),words(Q-k))]
def permutation_tables(k):
    def table(n):
        v=np.zeros((10,10,10),np.uint16)
        for j,w in enumerate(words(n)):
            v[w.count(1),w.count(2),w.count(3)]=j
        return v
    a,b=table(k),table(Q-k)
    x=np.arange(N*N,dtype=np.uint32)%N;z=np.arange(N*N,dtype=np.uint32)//N
    wt=np.array([j.bit_count() for j in range(N)])
    X=x&~z;Z=z&~x;Y=x&z
    def part(h):return wt[X&h],wt[Z&h],wt[Y&h]
    for mask in combinations(range(Q),k):
        v=sum(1<<j for j in mask)
        yield a[part(v)]*len(words(Q-k))+b[part(511-v)]

DEN=(400*5)**Q * 256
def moment(t,y):
    a=t//2; b=y//2
    r=F(256*factorial(t)*factorial(y),4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))
    assert r.denominator==1
    return int(r)
def pauli(w,k,p):
    y=w.count(3)
    if y%2:return 0
    v=[1]
    for j,r in enumerate(w):
        if r not in (1,2):continue
        s=-1 if j<k else 1
        c,d=(3*s,4) if r==1 else (4,-3*s)
        v=[c*b+d*a for a,b in zip([0]+v,v+[0])]
    n=len(v)-1
    return 400**(Q-n-y)*5**(Q-n)*sum(
        v[t]*(400-2*p)**(n-t)*(4*p*(400-p))**((t+y)//2)*moment(t,y)
        for t in range(0,n+1,2))
def write(path,k,d):
    assert all(len(w)==Q and w.count('3')%2==0 and w.count('0')%2==1 and isinstance(v,int) for w,v in d.items())
    total=DEN*sum(W)*400
    diff=[]
    for w in reps(k):
        base=[pauli(w,k,p)*wt for p,wt in zip(P,W)]
        di=d.get(''.join(map(str,w)),0)
        diff.append([sum(t*abs(p-b) for t,p in zip(base,P))*UNIT-di*total for b in P[:6]])
    scale=1<<26
    while True:
        arr=[[round(F(t*scale,UNIT*total)) for t in row] for row in diff]
        if max(abs(t) for row in arr for t in row)*N<2**31:break
        scale//=2
    assert scale>0
    buf=np.zeros((2048,8),dtype='<i4')
    buf[:len(arr),:6]=arr
    buf[:,6:]=buf[:,5,None]
    with path.open('wb') as f:
        for v in permutation_tables(k): f.write(v.astype('<u2').tobytes())
        f.write(buf.tobytes())
    return F(d['0'*Q],UNIT),scale

def main(binary,start,last):
    D=json.loads((ROOT/'witness9.json').read_text(encoding='utf-8'))
    with TemporaryDirectory() as wd:
        info={k:write(Path(wd)/f'tab{k}.bin',k,D[str(k)]) for k in range(start,last+1)}
        proc=subprocess.run([str(Path(binary).resolve()),str(start),str(last)],cwd=wd,check=True,
                   text=True,stdout=subprocess.PIPE,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        out={int(i):int(v) for s,i,v in [line.split() for line in proc.stdout.splitlines() if line.startswith('minimum ')]}
    L=ideal()
    print('common uniform phase Bayes (unrestricted)',L,float(L))
    total=L
    for k in range(start,last+1):
        d,t=info[k]
        b=d+F(out[k]-256,t)
        print('k',k,'raw',out[k],'scale',t,'bound',b,float(b))
        total+=max(0,b-L)*F(2*comb(9,k),512)
    print('lower, output 2 or 3',total,float(total))
if __name__=='__main__':
    main(sys.argv[1],*([int(x) for x in sys.argv[2:]] if len(sys.argv)>2 else [0,2]))
