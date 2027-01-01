"""Exact checks. Python 3.10+."""
from fractions import Fraction as F
from itertools import product, combinations

def compression():
    for n in (2,3):
        N=1<<n
        def commute(p,r):
            return not (((p&(r>>n))^(r&(p>>n))).bit_count()&1)
        planes={tuple(sorted((p,r,p^r))) for p,r in combinations(range(1,N*N),2) if commute(p,r)}
        for d in range(1,N//4+1):
            hits=[0]*N
            for g in planes:
                for a in range(d):
                    hits[a]+=sum((a^(p%N))<d for p in g)
            value=F(3*(N*d-1),N*N-1)
            assert all(F(cnt,len(planes))==value for cnt in hits[:d])
            assert value<=F(4*d,N)
            print('compression',n,'qubits',len(planes),'planes d',d,'second moment',value)

def code():
    C=[sum(((mask&x).bit_count()%2)<<(x-1) for x in range(1,16))
       for mask in range(16)]
    one=2**15-1
    assert {x.bit_count()%8 for x in C}=={0}
    assert {(x^one).bit_count()%8 for x in C}=={7}
    counts=[0]*16
    for e in range(1<<15):
        amp=sum((-1)**((x&e).bit_count()) for x in C)
        assert amp in (0,16)
        if amp:counts[e.bit_count()]+=1
    assert counts[0]==1 and counts[1]==counts[2]==0
    assert sum(counts)==2048
    for x,y,z in product([0,1],repeat=3):
        assert 4*x*y*z==x+y+z-(x^y)-(x^z)-(y^z)+(x^y^z)
    print('15 qubits: pass weight enumerator',counts)
    assert F(32,1<<15)==F(1,1024)

def pairs():
    for c,s in [(F(4,5),F(3,5)),(F(24,25),F(7,25))]:
        assert c*c+s*s==1
        for a,b,y,z in product([F(-1),F(-1,3),F(1,3),F(1)],repeat=4):
            # Cleared bias identity degrees <=3 in each variable.
            h=c*c+s*s*b*b
            D=c*c+s*s*y*y+z*z-1
            expK=c*c*z+s*s*b*y*z-a*D/2
            g=a*h-a*(h+a*a-1)/2
            bias=(a-z)*(h-a*a)+expK-g
            assert 2*bias==2*s*s*b*(y-b)*(z-a)-a*((z-a)**2+s*s*(y-b)**2)
        print('pair bias verified at',c,s)
    a=F(1,6)
    assert 9*a/2<1-a and F(1,2)-a>a and F(1,4)>a

if __name__=='__main__':
    compression()
    code()
    pairs()
