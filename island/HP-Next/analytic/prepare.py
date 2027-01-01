"""Build dyadic tables and proposed certificates.  Only proposals use float.
Run with one argument: path to an existing work directory.
"""
import json,math,time,sys
from pathlib import Path
import numpy as np

out=Path(sys.argv[1])
N=430; n=91; U=145
S=2**40; T=2**20; B=10**440
d=json.loads(Path(__file__).with_name("values.json").read_text())
assert len(d['e'])==len(d['v'])==n
assert all(type(x) is int for x in d['e']+d['v'])
assert all(x>=700000 for x in d['v']) and all(x>=0 for x in d['e'])
def atan(d):
    return sum((-1)**j*(B//(d**(2*j+1)*(2*j+1))) for j in range(400))
piB=16*atan(5)-4*atan(239)
ispi=math.isqrt(B**3//piB)
def firstrow(j):
    term=B;ser=B;ex=B
    for k in range(1,1401):
        term=-(term*j*j//(225*k))
        ex+=term
        ser+=term//(2*k+1)
    erf=2*j*ispi*ser//(15*B)
    f=ex*ispi//B
    x=[2*f+2*j*erf//15,-erf,f]
    for k in range(2,2*N):
        x.append(j*x[-1]//15-(k-2)*x[-2]//2)
    return x

def den():
    fac=[math.factorial(k) for k in range(N)]
    return [[math.isqrt(B**2*fac[i]*fac[j]*313//288) for j in range(i,N)] for i in range(N)]
def mat(j,div):
    f=firstrow(j);g=[0]*len(f)
    H=np.zeros((N,N),dtype='<i8')
    for k in range(N):
        H[k,k:]=[(u*S)//v for u,v in zip(f[:N-k],div[k])]
        H[k:,k]=H[k,k:]
        g,f=f,[f[i+2]+(i+k+1)*f[i]-k*g[i+2] for i in range(len(f)-2)]
    return H
def say(*args):
    print(*args,flush=True)
    with (out/'prepare.log').open('a') as f: print(*args,file=f)
def tables():
    t=time.time()
    div=den()
    z=np.array([math.isqrt((a+b)*9996*S*S//10**11) for a,b in zip(d['e'],d['v'])],dtype='<i8')
    J=np.diag(np.array([(v-50)*S//10**7 for v in d['v']+[700000]*(N-n)],dtype='<i8'))
    Z=np.zeros((N,n));Z[:n]=np.diag(z/S)
    GG=[]
    with (out/'galerkin.bin').open('wb') as f:
        z.tofile(f)
        for j in range(U+1):
            A=mat(j,div)+J
            A.tofile(f)
            C=np.linalg.solve(A/S,Z)
            np.rint(S*C.T).astype('<i8').tofile(f)
            G=Z.T@C
            GG.append((G+G.T)/2)
            if j%20==0:say("label",j,round(time.time()-t,1))
    np.save(out/'proposal.npy',np.array(GG))
    say("Galerkin matrices ready",round(time.time()-t,1))

def propose():
    t=time.time()
    G=np.load(out/'proposal.npy')
    J=1j**(np.arange(n)%4)
    R=J[:,None]*J[None,:].conj()
    xy=np.array([(x,y) for x in range(U+1) for y in range(x+1)])
    with (out/'rank.bin').open('wb') as f,(out/'inverse.bin').open('wb') as g:
        for k in range(0,len(xy),40):
            a=xy[k:k+40]
            H=(G[a[:,0]]+G[a[:,1]]*R)/2
            lam,V=np.linalg.eigh(H)
            top=V[:,:,-1].copy().view(np.float64)
            data=np.c_[np.ceil(lam[:,-2:]*T)+35,
                       np.trunc(top*(T-1))].astype('<i8')
            data.tofile(f)
            Q=np.linalg.inv(H+5e-6*np.eye(n))
            Q=(Q+Q.conj().swapaxes(1,2))/2
            np.rint(S*Q).view(np.float64).astype('<i8').tofile(g)
            if k%1600==0:say("rank",k,len(xy),round(time.time()-t,1))
    say("Proposals ready",round(time.time()-t,1))

if __name__=="__main__":
    if 'reuse' not in sys.argv[2:]: tables()
    propose()
