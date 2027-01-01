"""Direct state-vector and one-use minimax checks. Requires NumPy.
This samples angles. The continuous argument is in HP-Newton.md, section 5.
"""
import numpy as np
from itertools import product
from math import cos, sin, pi, sqrt
from functools import reduce
I,X,Y,Z=(np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
kron=lambda *m: reduce(np.kron,m)
P,R,S=kron(X,Z),kron(Z,X),kron(Y,Y)
U0=np.eye(8)
for i,j in [(0,1),(0,2),(1,0),(2,0)]:
    G=np.zeros((8,8))
    for w in range(8):
        G[w^(((w>>(2-i))&1)<<(2-j)),w]=1
    U0=G@U0
def receive(psi,t,j):
    # Ordering A, B2, B3, E2, E3
    rot=(cos(t)*np.eye(4)+1j*sin(t)*P)@(cos(t)*np.eye(4)+1j*sin(t)*R)
    joint=(U0@kron(I,rot))@np.kron(psi[:,None],np.eye(4)/2)
    other=[s for s in range(3) if s!=j]
    M=joint.reshape(2,2,2,2,2).transpose([j,3,4]+other).reshape(8,4)
    return M@M.conj().T

def risk(x,r,w):
    return ((1+r*x)*abs(w-x)+(1-r*x)*abs(w+x))/4

def run():
    err=0.
    for t in np.linspace(0,pi/8,101):
        m=cos(2*t)
        z=cos(4*t)
        for p,delta,j in product([0,.09,.31,.5,.84,1],[0,.42,pi/2,pi],range(3)):
            psi=np.array([sqrt(1-p),np.exp(1j*delta)*sqrt(p)])
            rho=receive(psi,t,j)
            L=[kron(Z,Z,Z),kron(Z,Z,I),kron(Z,I,Z)][j]
            for s in (-1,1):
                op=(np.eye(8)-s*L)/2
                if j:
                    err=max(err,abs(np.trace(rho@op)-(1+s*m*(2*p-1))/2))
                else:
                    for flag,r in [(-1,1),(1,z)]:
                        E=op@(np.eye(8)+flag*kron(I,S))/2
                        err=max(err,abs(np.trace(rho@E)-(1+s*r*(2*p-1))/4))
        v=1/(1+sqrt(1+z))**2
        u=1-(1+z)*v/2
        x=np.r_[np.linspace(0,1,5001),u,v,sqrt(v)]
        a=(risk(x,1,u)+risk(x,z,v))/2
        b=risk(x,m,1/(1+m))
        r1=.25+(1-z)*v/8
        r3=.5/(1+m)
        err=max(err,abs(max(a)-r1),abs(max(b)-r3))
        if t>0 and not (r1<r3 and m*m<m):
            raise ArithmeticError("ordering")
    if err>2e-12:
        raise ArithmeticError(err)
    print("PASS 101 angles, 7272 reduced states, risk formulas and ordering")
    print("Max discrepancy",float(err))
if __name__=='__main__':
    run()
