"""Run in the directory with params.json. Python 3.11+ and NumPy.
All comparisons use integers/rationals. Floats below are for display only.
"""
import json
from pathlib import Path
from math import comb
from fractions import Fraction as F
from fixed import bound
from adaptive import enumerate_tree
from upper import upper
from blocks import split_bound

def check(test):
    if not test: raise ArithmeticError("certificate failed")

def binomial_bayes(q,d):
    M=d['M'];s=d['prior']
    val=sum(comb(q,k)*min(sum(w*i**k*(M-i)**(q-k)*abs(i-b) for i,w in s)
                          for b,_ in s) for k in range(q+1))
    return F(val,M**(q+1)*sum(w for i,w in s))

def show(tag,q,*args):
    print(tag,q,*(f'{x} ({float(x):.12f})' if isinstance(x,F) else str(x) for x in args),flush=True)

def angle_check(q,d,answer,gap,adapt=False):
    # m in [799/1000,801/1000]. Bound shifts of tau and the reliability.
    m=F(801,1000)
    check(4*(1-m*m)*F(836,1000)**2>1)
    check((2*m*m-1)**2 < F(480,1000)**2*(1-m*m))
    M=d['M'];s=d['prior'];W=sum(w for _,w in s)
    if adapt:
        rate2=q*sum(w*(1-F(2*i*(M-i),M*M)) for i,w in s)/W
    else:
        rate2=2*q*F(sum(w*abs(M-2*i) for i,w in s),M*W)**2
    D=F(max(abs(x-y) for x,y in zip(answer,answer[1:])),100000)
    remaining=gap-F(q,2)*D*(480 if adapt else 1000) # millionths
    check(remaining>0 and remaining**2>836**2*rate2)
    for slack in range(int(remaining),-1,-1):
        if (remaining-slack)**2>836**2*rate2:break
    print('  uniform gap >',slack,'millionths',flush=True)

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('params.json').read_bytes())
    for d in data.values():
        if 'prior' in d:check(all(isinstance(w,int) and w>0 and 0<=i<=d['M'] for i,w in d['prior']))
    # Entries in millionths. Smaller is better.
    fixed=[(222070,220281,11),(193644,190658,45),(174850,171646,228),(161234,158025,1503)]
    adapt=[(194166,207404,91),(164584,169240,2467),(146205,147953,150451)]
    for q in range(2,6):
        a,b,d=(data[str(q)+s] for s in 'abd')
        ll=binomial_bayes(q,d)
        uu=upper(d['est'],F(1))
        check(ll<=uu)
        show('unrestricted',q,ll,uu)
        lo,num=bound(q,a)
        hi=upper(b['est'],F(4,5))
        L,U,count=fixed[q-2]
        check(num==count and lo>F(L,10**6) and hi<F(U,10**6) and L-U>3*q*100)
        show('fixed: lower1 upper2 orbits',q,lo,hi,num)
        angle_check(q,a,b['est'],L-U)
        f=a if q==2 else data[str(q)+'f']
        val,nodes=split_bound(q,f)
        single=lo if q==2 else bound(q,f)[0]
        show('blocks: lower1 split / single / histories',q,val,single,nodes)
        lower=[222070,191645,172956,158995][q-2]
        check(min(val,single)>F(lower,10**6))
        # Half the interval: double the central gap for this check.
        print('blocks, twice the guaranteed half-width gap:')
        angle_check(q,f,b['est'],2*(lower-U))
        if q<5:
            hi=upper(data[str(q)+'e']['est'],F(49,50))
            lo,num=enumerate_tree(q,b)
            U,L,count=adapt[q-2]
            check(num==count and lo>F(L,10**6) and hi<F(U,10**6) and L-U>3*q*100)
            show('adaptive: upper1 lower2 nodes',q,hi,lo,num)
            angle_check(q,b,data[str(q)+'e']['est'],L-U,True)
    print("All comparisons passed.")
