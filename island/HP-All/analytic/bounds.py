"""Exact rational checks for numerical constants."""
from make import M,n,R,U,check
from fractions import Fraction as F
from math import isqrt
import json
def fixed():
    d=json.load(open('values.json'))
    pp=F(1,2)-F(isqrt(10**30*(625**2-49**2)),1250*10**15)
    total=F(0)
    for i in range(n):
        e=F(d['e'][i],10**7)
        v=F(d['v'][i],10**7)
        check(e>=0 and F(7,100)<=v<=F(20),'range')
        total+=(1-R)*R**i*(F(9996,10000)*(e+v)*(1-i*pp)-v)
    total-=R**n*F(7,100)+R**M*10**9
    check(total>F(999365,10**6),'before rounding')
    sigma=F(24,5)
    # Rational lower bound for exp(z^2/2)
    z2=F(4*U*U,225)*R/sigma**2
    exp=term=F(1)
    for i in range(1,32):
        term*=z2/(2*i)
        exp+=term
    pi_lo=F(314159,100000)
    check(R/(225**2*2*pi_lo)<F(1701,10**6)**2,'rounding')
    check((2*sigma/(z2*exp))**2/(2*pi_lo)<F(148,10**6)**2,'clipping')
    result=F(999365-1701-148,2*10**6)
    check(result**2>F(25,16)/(2*pi_lo),'separation')
    print('liminf sqrt(q) R1 >',result,'= 0.498758')
if __name__=='__main__': fixed()
