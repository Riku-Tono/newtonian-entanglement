"""Numerical checks for the January 2027 research note. Run python entropy_checks.py.
Dependencies are Python 3.10+, NumPy and SciPy. No network, external files or random seed required.
These checks test specific formulas and examples. They do not simulate the quantum six-body limit.
"""
from itertools import combinations, product
from math import sqrt, pi, erfc, exp, log2
import numpy as np
from scipy.integrate import solve_ivp

def six_body_risk():
    tail = erfc(6/sqrt(2)) + 6*sqrt(2/pi)*exp(-18)
    p = 6*tail + 15*0.05**3/(6*sqrt(pi))
    bound = 6*0.001 + .5*5/.025**2*.001**2
    assert .05-2*bound > .025 and p < 1.8e-4
    print(f"Union bound {p:.12g}, displacement {bound:.6g}, residual separation {.05-2*bound:.6g}")
    print(f"Uniform six-body bounds with unrounded probability: {27*p:.9g}, {3*(1-p):.9g}")

def forces(q,eps=0.0):
    n=len(q)
    a=np.zeros_like(q)
    M=np.zeros((3*n,3*n))
    for i,j in combinations(range(n),2):
        x=q[j]-q[i]
        r2=x@x + eps**2
        f=x*r2**(-1.5)
        a[i]+=f
        a[j]-=f
        B=np.eye(3)*r2**(-1.5)-3*np.outer(x,x)*r2**(-2.5)
        for s,l in [(i,j),(j,i)]:
            M[3*s:3*s+3,3*l:3*l+3]+=B
            M[3*s:3*s+3,3*s:3*s+3]-=B
    return a,M

def evolve(z,t,eps=0.0):
    d=len(z)//2
    def rhs(time,x):
        a,M=forces(x[:d].reshape(-1,3),eps)
        V=x[2*d:].reshape(2*d,2*d)
        return np.concatenate((x[d:2*d],a.ravel(),V[d:].ravel(),(M@V[:d]).ravel()))
    r=solve_ivp(rhs,(0,t),np.r_[z,np.eye(2*d).ravel()],method="DOP853",atol=2e-15,rtol=5e-14)
    assert r.success
    return r.y[:2*d,-1],r.y[2*d:,-1].reshape(2*d,2*d)

def idx(labels,d):
    a=np.array([3*i+r for i in labels for r in range(3)])
    return np.r_[a,d+a]

def variations():
    q=np.array([[-1.0,-.1,.2],[1.0,.4,-.1],[-.6,1.4,.7],[.45,-1.5,1.1],
                [1.5,1.3,-1.2],[-1.6,.25,-1.5]])
    p=np.array([[.3,.2,.1],[-.15,.1,.2],[.25,-.3,-.45],[-.5,.3,.05],
                [.5,-.5,.22],[.14,-.13,.3]])
    # Two-particle scaled determinant converges to one after division by the leading term.
    z=np.r_[q[:2].ravel(),p[:2].ravel()]
    B=forces(q[:2])[1][3:6,:3]
    err=[]
    for t in [1.e-2,1.e-3,1.e-4]:
        _,J=evolve(z,t)
        M=J[np.ix_(idx([1],6),idx([0],6))]
        scale=np.linalg.det(M)/(t**12*np.linalg.det(B)**2/12**3)
        err.append(abs(scale-1))
        print(f"Scaled determinant t={t:g}: {scale:.10f}")
    assert err[-1] < 1e-3 and err[-1]<err[0]
    # A full-period circular orbit has a singular cross-Jacobian at that period.
    z0=np.array([-1.,0,0,1,0,0,0,-.5,0,0,.5,0])
    end,U=evolve(z0,4*pi)
    block=U[np.ix_(idx([1],6),idx([0],6))]
    sv=np.linalg.svd(block,compute_uv=False)
    print("Circular orbit return error %.3g, cross singular values"%np.linalg.norm(end-z0),sv)
    assert np.linalg.norm(end-z0)<1e-8 and sv[-1]<1e-8
    for n,eps in [(2,0.),(6,0.),(6,0.15)]:
        d=3*n
        z=np.r_[q[:n].ravel(),p[:n].ravel()]
        _,J=evolve(z,.125,eps)
        O=np.block([[np.zeros((d,d)),np.eye(d)],[-np.eye(d),np.zeros((d,d))]])
        sym=np.linalg.norm(J.T@O@J-O,np.inf)
        v=np.sin(np.arange(2*d)+.37)
        delta=2e-6
        fd=(evolve(z+delta*v,.125,eps)[0]-evolve(z-delta*v,.125,eps)[0])/(2*delta)
        mismatch=np.max(np.abs(fd-J@v))
        print(f"N={n} eps={eps} symplectic residual={sym:.3g}, derivative mismatch={mismatch:.3g}")
        assert sym <1e-10 and mismatch<1.e-7
        for m in range(1,n//2+1):
            sels=list(combinations(range(n),m))
            svals=[np.linalg.svd(J[np.ix_(idx(i,d),idx(j,d))],compute_uv=False)[-1]
                   for i,j in product(sels,repeat=2)]
            print(f"  m={m} blocks={len(svals)} min singular value={min(svals):.8g}")
            assert min(svals)>1.e-12

def entropy(p):
    a=np.asarray(p)
    a=a[a>0]
    return -np.sum(a*np.log2(a))

def phase_test():
    # A separate finite permutation model, not Newtonian time evolution.
    n=17
    X,Y=np.indices((n,n))
    for phase in (False,True):
        P=np.empty((n,n),complex)
        P[(X+Y)%n,(X-Y)%n]=np.exp(2j*pi*phase*X**2/n)/n
        S=entropy(np.linalg.svd(P,compute_uv=False)**2)
        print(f"Finite toy model: chirp={phase}, S={S:.10g}, target={phase*log2(n):.10g}")
        assert abs(S-phase*log2(n))<1e-10
    # Exact discrete phase average. For the 2m-th moment choose more than m roots.
    m=3
    v=np.arange(1,3*4*5+1).reshape(3,4,5)
    B=np.sin(.3*v)+1j*np.cos(.7*v)
    B/=np.linalg.norm(B,axis=(1,2))[:,None,None]
    a=np.sqrt([.15,.32,.53])
    val=[]
    for roots in product(range(m+1),repeat=len(B)):
        R=np.einsum("i,ijk->jk",a*np.exp(2j*pi*np.array(roots)/(m+1)),B)
        val.append(np.sum(np.linalg.svd(R,compute_uv=False)**(2*m)))
    import math
    bound=math.factorial(m)*max(np.linalg.norm(M,2) for M in B)**(2*m-2)
    print(f"Phase moment {np.mean(val):.8g} <= {bound:.8g}")
    assert np.mean(val)<=bound+1e-12

if __name__=="__main__":
    six_body_risk()
    variations()
    phase_test()
    print("All numerical checks passed.")
