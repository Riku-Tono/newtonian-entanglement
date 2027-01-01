# All comparisons use integer or rational arithmetic.
import json,sys
from fractions import Fraction as F
from pathlib import Path
from upper import upper
def table(q,d):
    # p=i/12. Symmetry leaves 6 thresholds t+1/2, t=0..5.
    s=d["12"];w=dict(s)
    assert all(w[i]==w[12-i] for i in range(13))
    W=sum(w.values()); S=1<<(30-q)
    lines=[]
    for y in range(0,q+1,2):
        for v in range(q-y+1):
            a=[w[i]*(12-2*i)**v*(4*i*(12-i))**(y//2) for i in range(13)]
            row=[2*sum(a[:t+1])-sum(a) for t in range(6)]
            for x in range(v+1):
                for z in range(v-x+1):
                    coeff=F(24**x*7**z*S,W*12**(v+y)*25**(x+z))
                    data=[int(r*coeff) for r in row]
                    lines.append(' '.join(map(str,[x,y,v,z,*data])))
    Path(f'table{q}.txt').write_text('\n'.join(lines)+'\n')
    ub=upper(d['est'],F(4,5),steps=120)
    return ub

def clip(q,d):
    rows=[]
    w=dict(d['12']);W=sum(w.values())
    # Scale T, with E-coefficient squares rounded upwards.
    T=1<<20
    for i in range(13):
      for j in range(i+1,13):
        rows.append(str(sum(w[k] for k in range(i,j+1))*T//W))
        for y in range(0,q+1,2):
          for v in range(q-y+1):
            nums=[w[k]*(12-2*k)**v*(4*k*(12-k))**(y//2) for k in range(13)]
            for x in range(v+1):
              l=[]
              for t in range(6):
                value=sum((1 if k<=t else -1)*nums[k] for k in range(i,j+1))
                num=(value*T)**2*288**x*337**(v-x)
                den=(W*12**(v+y))**2*625**v
                l.append(-(-num//den))
              rows.append(' '.join(map(str,l)))
    Path(f'clip{q}.txt').write_text('\n'.join(rows)+'\n')

if __name__=='__main__':
    import subprocess,os
    data=json.load(open("params.json"))
    for q in map(int,sys.argv[1:] or ['6','7','8']):
        if q not in (6,7,8): raise ValueError(q)
        d=data[str(q)]
        ub=table(q,d)
        if q==8:clip(q,d)
        exe=Path('cert.exe' if os.name=='nt' else 'cert').resolve()
        result=subprocess.run([str(exe),str(q)],stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
        print(result.stdout.decode('utf-8','replace'),flush=True)
        result.check_returncode()
        if q==8:
            lb=F(529,4000) # strict by certificate
        else:
            worst={6:18484890394560,7:76017718644864}[q]
            lb=F(1,2)-F(worst,12*(1<<(30+2*q)))-F(1<<q,1<<(31-q))
        target={6:147565,7:139180,8:132233}[q]
        if not(ub<F(target,10**6)<lb): raise ArithmeticError("comparison failed")
        print('verified',q,'lower',lb,float(lb),'upper',ub,float(ub),flush=True)
