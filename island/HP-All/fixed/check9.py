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
    ub=upper(d['est'],F(4,5),steps=300)
    if not (ub<F(126334,10**6)<F(316,2500)): raise ArithmeticError('upper bound')
    print('fixed q=9 R2 <=',ub,float(ub),flush=True)


d=json.load(open("prior.json"))
if len(d['est'])!=10 or any(i!=n or w<1 for n,(i,w) in enumerate(d['12'])) or len(d['12'])!=13: raise ValueError("invalid certificate")
table(9,d)
q=9
w=dict(json.load(open('prior.json'))['12'])
T=1<<15
W=sum(w.values())
cuts=[(t,i,j) for t in range(6) for i in range(t+1) for j in range(t+1,13)]
def moment(y,v,i,j,t):
    return sum((1 if k<=t else -1)*w[k]*(12-2*k)**v*(4*k*(12-k))**(y//2) for k in range(i,j+1))
lines=[]
for y in range(0,10,2):
    line=[moment(y,0,i,j,12)*T*T//(W*12**y) for t,i,j in cuts]
    lines.append(' '.join(map(str,line)))
for y in range(0,10,2):
    for y2 in range(y,10,2):
        for v in range(10-y2):
            for x in range(v+1):
                nums=[moment(y,v,i,j,t)*moment(y2,v,i,j,t) for t,i,j in cuts]
                a,b=T*T*288**x*337**(v-x),W**2*12**(2*v+y+y2)*625**v
                lines.append(' '.join(map(str,[a*l//b for l in nums])))
Path("conditional.txt").write_text('\n'.join(lines)+'\n')

import os,subprocess
exe=Path("fixed9.exe" if os.name=="nt" else "fixed9").resolve()
res=subprocess.run([str(exe)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
print(res.stdout.decode('utf-8','replace'),flush=True)
res.check_returncode()
