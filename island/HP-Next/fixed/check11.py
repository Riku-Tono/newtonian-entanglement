# Integer tables and an exact rational comparison for 11 fixed reads.
import json
from pathlib import Path
from fractions import Fraction as F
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
    ub=upper(d['est'],F(4,5),steps=400)
    if not (ub<F(116788,10**6)<F(1168,10000)): raise ArithmeticError("upper bound")
    print("fixed q=11 R2 <=",ub,float(ub),flush=True)

d=json.load(open('prior11.json'))
if len(d['est'])!=12 or any(i!=n or w<1 for n,(i,w) in enumerate(d['12'])) or len(d['12'])!=13: raise ValueError("invalid certificate")
table(11,d)
q=11
w=dict(json.load(open('prior11.json'))['12'])
T=1<<15
W=sum(w.values())
cuts=[(t,i,j) for t in range(6) for i in range(t+1) for j in range(t+1,13)]
def moment(y,v,i,j,t):
    return sum((1 if k<=t else -1)*w[k]*(12-2*k)**v*(4*k*(12-k))**(y//2) for k in range(i,j+1))
lines=[]
for y in range(0,12,2):
    line=[moment(y,0,i,j,12)*T*T//(W*12**y) for t,i,j in cuts]
    lines.append(' '.join(map(str,line)))
for y in range(0,12,2):
    for y2 in range(y,12,2):
        for v in range(12-y2):
            for x in range(v+1):
                nums=[moment(y,v,i,j,t)*moment(y2,v,i,j,t) for t,i,j in cuts]
                a,b=T*T*288**x*337**(v-x),W**2*12**(2*v+y+y2)*625**v
                lines.append(' '.join(map(str,[a*l//b for l in nums])))
Path("conditional11.txt").write_text('\n'.join(lines)+'\n')


from math import comb
w=dict(json.load(open('prior11.json'))['12'])
T=1<<15;W=sum(w.values())
cuts=[(t,i,j) for t in range(6) for i in range(t+1) for j in range(t+1,13)]
def rows(l,u,a,b):
    m=11-l
    w0=[w[k]*k**a*(12-k)**(u-a)*(108+7*k)**b*(192-7*k)**(l-u-b) for k in range(13)]
    total=sum(w0)
    prob=T*T*total*comb(l,u)*comb(u,a)*comb(l-u,b)//(W*2**l*12**u*300**(l-u))
    yield [prob]
    cut={}
    for y in range(0,m+1,2):
        for v in range(m+1-y):
            pref=[0]
            for k in range(13): pref.append(pref[-1]+w0[k]*(12-2*k)**v*(4*k*(12-k))**(y//2))
            if not v:yield [(pref[j+1]-pref[i])*T*T//(total*12**y) for t,i,j in cuts]
            cut[y,v]=[2*pref[t+1]-pref[i]-pref[j+1] for t,i,j in cuts]
    for y in range(0,m+1,2):
        for y2 in range(y,m+1,2):
            for v in range(m+1-y2):
                den=total**2*12**(2*v+y+y2)*625**v
                for x in range(v+1):
                    scale=T*T*337**(v-x)*288**x
                    yield [scale*a*b//den for a,b in zip(cut[y,v],cut[y2,v])]
with open('oriented11.txt','w') as f:
    for l in range(1,12):
        for u in range(l+1):
            for a in range(u+1):
                for b in range(l-u+1):
                    for row in rows(l,u,a,b): f.write(' '.join(map(str,row))+'\n')


W=dict(json.load(open("prior11.json"))["12"]);S=1<<32
with open("gram11.txt","w") as out:
    print(*W.values(),file=out)
    for y in range(0,12,2):
        print(*(S*(4*i*(12-i))**(y//2)//12**y for i in range(13)),file=out)
    for y in range(0,12,2):
        for z in range(y,12,2):
            for v in range(12-z):
                for x in range(v+1):
                    a=S*288**x*337**(v-x);b=625**v*12**(2*v+y+z)*2
                    Y=[(12-2*i)**v*(4*i*(12-i))**(y//2) for i in range(13)]
                    Z=[(12-2*i)**v*(4*i*(12-i))**(z//2) for i in range(13)]
                    print(*(a*(Y[i]*Z[j]+Y[j]*Z[i])//b for i in range(13)for j in range(13)),file=out)

from math import comb
with open('soft11.txt','w')as f:
    for l in range(1,12):
        for u in range(l+1):
            for a in range(u+1):
                for b in range(l-u+1):
                    w=[W[k]*k**a*(12-k)**(u-a)*(108+7*k)**b*(192-7*k)**(l-u-b) for k in range(13)]
                    m=(1<<20)*sum(w)*comb(l,u)*comb(u,a)*comb(l-u,b)//(sum(W.values())*2**l*12**u*300**(l-u))
                    print(m,*[(1<<18)*x//sum(w) for x in w],file=f)

import os,subprocess
exe=Path("fixed11.exe" if os.name=="nt" else "fixed11").resolve()
res=subprocess.run([str(exe)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
print(res.stdout.decode('utf-8','replace'), flush=True)
res.check_returncode()
