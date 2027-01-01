"""Scalar inequalities, all rational. Run from any directory."""
import json
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
def require(ok):
    if not ok: raise ArithmeticError("scalar inequality")
for scale,t in [(2**40,777472127993),(2**20,741455)]:
    require(2*t*t<=scale**2<2*(t+1)**2)
require(3**429 < 10**205)
require(11**25*F(5,2)**75*F(3,2)**300 < 10**110)
require(182*3*4096*2**40 < 2**62 and 430*128*32*2**40 < 2**62)
def at(t):
    z=sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(16))
    return z,z+t**33/33
l,h=at(F(1,5)); u,v=at(F(1,239))
pi0=F(31415926,10000000)
require(pi0<16*l-4*v<16*h-4*u<F(22,7))
D=429
a=10000
N=10**8
R=F(288,313)
s=F(24,5)
d=json.loads(Path(__file__).with_name("values.json").read_text())
require(len(d['e'])==len(d['v'])==91)
require(all(type(z) is int for z in d['e']+d['v']))
b=F(1,2)-F(isqrt(10**30*(625**2-49**2)),1250*10**15)
t=m=0
for i in range(D+1):
    w=(1-R)*R**i
    e=F(d['e'][i],10**7) if i<91 else -F(7,100)
    v=F(d['v'][i],10**7) if i<91 else F(7,100)
    L=F(9996,10000)*(e+v)
    require(0<=L<=22 and F(7,100)<=v<=20)
    t+=w*(L*(1-i*b)-v)
    m+=w*i*i*L
require(t>F(999365,10**6) and m<387)
z2=F(4*145**2,225)*R/s**2
exp=term=F(1)
for i in range(1,32):
    term*=z2/(2*i)
    exp+=term
require((2*s/(z2*exp)*(1-3/z2+15/z2**2))**2/(2*pi0)<F(128,10**6)**2)
require(R/(225**2*2*pi0)<F(1701,10**6)**2)
require(R**(D+1)<F(18,10**9)**2)
require(18*D+21-a < -2200)
require(5*D*a<N)
base=F(999365-128-1701-1,2*10**6)
bound=base-F(387,2)*F(5*a,N)**2
require(base>F(498767,10**6))
require(bound>F(498719,10**6))
require(F(25,16)/(2*pi0)<F(498678,10**6)**2)
print("Scalar checks passed. For q >= 2^100000000:")
print("sqrt(q) R1 >",bound,"> 0.498719; sqrt(q) R2 < 0.498679")
print("liminf sqrt(q) R1 >=",base,"> 0.498767")
