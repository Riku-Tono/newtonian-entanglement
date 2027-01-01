"""Recompute the upper bounds on the finite matrices K(x,y)."""
import numpy as np,json,math,time
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
M=430; n=91
U=145; B=10**440
R=F(288,313) # sigma=24/5
def check(ok,msg):
    if not ok: raise ArithmeticError(msg)
def atan_inv(d):
    return sum((-1)**j * (B//(d**(2*j+1)*(2*j+1))) for j in range(400))
piB=16*atan_inv(5)-4*atan_inv(239)
ispi=isqrt(B**3//piB)
def firstrow(j,M=M):
    term=B;ser=B;ex=B
    for k in range(1,1401):
        term=-(term*j*j//(225*k))
        ex+=term
        ser+=term//(2*k+1)
    erf=2*j*ispi*ser//(15*B)
    f=ex*ispi//B
    x=[2*f+2*j*erf//15,-erf,f]
    for k in range(2,2*M):
        x.append(j*x[-1]//15-(k-2)*x[-2]//2)
    return x

def den(M=M):
    fac=[math.factorial(k) for k in range(M)]
    # integer approximation of B sqrt(i! j!/R)
    return [[isqrt(B**2*fac[i]*fac[j]*313//288) for j in range(i,M)] for i in range(M)]

def mat(j,div,M=M):
    f=firstrow(j,M);g=[0]*len(f)
    H=np.zeros((M,M))
    for k in range(M):
        H[k,k:]=[u/v for u,v in zip(f[:M-k],div[k])]
        H[k:,k]=H[k,k:]
        # store only column k from row k to the end
        g,f=f,[f[i+2]+(i+k+1)*f[i]-k*g[i+2] for i in range(len(f)-2)] if k else [f[i+2]+(i+1)*f[i] for i in range(len(f)-2)]
    return H

def multipliers():
    d=json.loads(Path('values.json').read_text('utf8'))
    e=np.array(d['e'],float)/1e7
    v=np.r_[np.array(d['v'],float)/1e7,np.full(M-n,.07)]
    return e,v

def main():
    e,v=multipliers()
    ell=e+v[:n]
    check(ell.min()>.01 and ell.max()<22,'bad multipliers')
    div=den()
    eye=np.eye(M)
    J=np.diag(v-0.000005)
    Z=np.zeros((M,n))
    Z[:n]=np.diag(np.sqrt(ell))
    GG=[]
    time0=time.time()
    for j in range(U+1):
        H=mat(j,div)
        A=H+J
        C=np.linalg.solve(A,Z)
        check(np.max(np.abs(C))<20 and np.max(np.abs(A))<70,'range')
        check(np.max(np.abs(A@C-Z))<1e-11,'linear residual')
        G=Z.T@C
        GG.append((G+G.T)/2)
        if j%15==0:
            print('label',j,'elapsed',round(time.time()-time0,1),flush=True)
    np.save('tables.npy',np.array(GG))
    print('done',time.time()-time0)

if __name__=='__main__': main()
