"""Numerical stress test only, not part of the analytic proof. Python 3, NumPy, SciPy."""
import math,numpy as np
from scipy.special import gammaln
from math import comb
from fractions import Fraction as F
def check():
    for n in range(1,101):
        k=n//2
        lhs=F(sum(abs(2*i-n)*comb(n,i) for i in range(n+1)),n*2**n)
        assert lhs==F(comb(2*k,k),4**k)
    print("Exact parity identities q=1..100 passed")
def trial(n):
    # Midpoint prior. Restrict only the numerical sum to an exponentially small tail.
    t=math.sqrt(n); e=1/t;N=n+t
    j=np.arange(-int(t/2),n+int(t/2))
    pp=(j+(1+t)/2)/N
    mass=(pp*(1-pp)*4)**(t/2-1);mass/=mass.sum()
    k=np.arange(n+1)
    gam=gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    risk=0.
    for k0 in range(0,n+1,96):
        k1=min(n+1,k0+96)
        keep=(pp*n>k0-6*t)&(pp*n<k1+6*t)&(mass>1e-26)
        if not keep.any():continue
        x=pp[keep];y=k[k0:k1,None]
        wt=mass[keep]*np.exp(gam[k0:k1,None]+y*np.log(x)+(n-y)*np.log1p(-x))
        sel=(np.cumsum(wt,axis=1)>=wt.sum(1)[:,None]/2).argmax(1)
        risk+=2*np.sum(wt*abs(x-x[sel,None]))
    c=math.sqrt(2/math.pi)
    # Pointwise central value of the raw sample mean and lattice phase
    # displaced by one half step.  The latter is compared at z=0 (odd)
    # or z=1/n (even) after factoring out the local standard deviation.
    central=math.comb(2*(n//2),n//2)/4**(n//2)
    z=((n+1)%2)/n
    p=(1+z)/2
    j=n//2
    shift=4*p*(1-p)*math.exp(gammaln(n)-gammaln(j+1)-gammaln(n-j)+j*math.log(p)+(n-1-j)*math.log1p(-p))
    # E|sign sample mean - z| = 4 p (1-p) Pr[Bin(n-1,p)=floor(np)]
    print(n,'%.7f %.7f %.7f'%(n*(central/(e*c)-1),n*(shift/(e*c*math.sqrt(1-z*z))-1),n*(risk/(e*c)-1+e)),flush=True)
if __name__=='__main__':
    check()
    print('q  central_correction  halfstep_correction  discrete_Bayes_third')
    for q in (64,65,256,257,1024,1025,4096,4097,16384,16385,65536,65537):trial(q)
    print('limit +/-0.25 0.25 1.1666667')
