"""Independent small checks of conditional probabilities and table lookup. Pure Python."""
from math import comb,sqrt,factorial,fsum
import json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'adaptive'))
import opp_upper as verify
from fractions import Fraction as F

def check_pairs():
    for number,c,d,table in [(1,24/25,7/25,'opp_answers.json'),(2,4/5,3/5,'opp_answers2.json')]:
        answers=json.loads((here/'adaptive'/table).read_text('utf8'))
        bound=verify.upper(answers,number)
        rows=list(verify.weights(number))
        assert [list(o) for o,_ in rows]==answers['O']
        # Enumerate histogram probabilities as Born probabilities.
        # Compare to the power coefficients on the actual outcome labels.
        delta=0.
        for p in [0,1/13,1/4,.458,.5,.872,1]:
            for w in (0,1/7,.5,1):
                x=2*sqrt(p*(1-p)*w); y=2*sqrt(p*(1-p)*(1-w)); z=1-2*p
                plus,minus=(c*z-d*x),(c*z+d*x)
                xp,xm=c*x+d*z,c*x-d*z
                pair=((1+plus)*(1+minus)/4,(1-plus)*(1-minus)/4,
                      (1+xp*xm+y*y-plus*minus)/4,(1-xp*xm-y*y-plus*minus)/4)
                risk=[]
                for ((u,i,m,k,a,b,j,l),co),guess in zip(rows,answers['A']):
                    v=9-u;r=a+b+j+l
                    weak=comb(m,k)*sum(((1-t)/2)**k*((1+t)/2)**(m-k) for t in (plus,minus))/2
                    ps=(comb(9,u)/512 if number==1 else 1)*comb(u,i)*p**i*(1-p)**(u-i)
                    ps*=comb(v,r)*(1+(m>0))/2**v*weak*factorial(r)
                    for h,t in zip((a,b,j,l),pair):ps*=t**h/factorial(h)
                    polynomial=fsum(t*p**i*w**j for (i,j),t in co.items())/verify.den
                    delta=max(delta,abs(polynomial-ps))
                    risk.append(ps*abs(guess/10**8-p))
                assert sum(risk)<=float(bound)+1e-12
        assert delta<1e-10
        print('output',number,'rows',len(rows),'max numerical discrepancy < 1e-10, exact upper',float(bound))

def lookup():
    # All 4-bit -> 1-bit tables, all inputs at once using bit masks.
    upper=[sum(1<<(i*4+j) for j in range(4)) for i in range(4)]
    lower=[sum(1<<(i*4+j) for i in range(4)) for j in range(4)]
    for table in range(65536):
        out=0
        for i,u in enumerate(upper):
            row=0
            for j,l in enumerate(lower):
                if (table>>(4*i+j))&1:row^=l
            out^=row&u
        assert table==out
    print('lookup all 65536 Boolean truth tables on 4 bits passed')

def correction():
    # One-dimensional dephasing direction for a qubit with multiplier 1-t.
    for b in range(5,100):
        t=F(1,b)
        lam=4*t
        for k in range(-10,11):
            x=F(k,10)
            y=x+(x/(1-t)-x)/lam
            assert abs(y)<=2
            assert (1-t)*((1-lam)*x+lam*y)==x
    print('exact first-moment correction in 1995 scalar cases passed')
if __name__=='__main__':
    check_pairs();lookup();correction()
