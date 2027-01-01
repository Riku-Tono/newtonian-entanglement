"""Finite checks of all direction-label combinations. Regenerate the tables using make.py first."""
import numpy as np,time
from make import U,n,check
I=np.eye(n); D=(1j**(np.arange(n)%4))
J=D[:,None]*D.conj()
def adj(a):
    return a.conj().swapaxes(-1,-2)
def K(data,xy):
    return (data[xy[:,0]]+J*data[xy[:,1]])*.5
log=open('verify.log','w')
def report(*args):
    print(*args,flush=True)
    print(*args,file=log,flush=True)
def main():
    time0=time.time()
    G=np.load('tables.npy')*.99960
    check(G.shape==(U+1,n,n) and np.max(np.abs(G))<4 and np.array_equal(G,G.transpose(0,2,1)), 'tables')
    xy=np.array([(x,y) for x in range(U+1) for y in range(x+1)])
    ranks=[]; vectors=[]
    for start in range(0,len(xy),50):
        H=K(G,xy[start:start+50])
        lam,V=np.linalg.eigh(H)
        check(np.max(np.abs(adj(V)@V-I))<1e-11 and np.max(np.abs((V*lam[:,None,:])@adj(V)-H))<1e-11 and lam.min()>.0003 and lam.max()<1.1 and np.min(np.diff(lam,axis=1))>=0,'spectral check')
        ranks.append(lam[:,-2:]);vectors.append(V[:,:,-1])
        if start%2000==0: report('eigen',start,len(xy),round(time.time()-time0,1))
    eigs=np.vstack(ranks)+0.000003
    vectors=np.vstack(vectors)
    survive=eigs[:,1]*eigs[:,1].max()>.999999
    report('retained',sum(survive),'of',len(xy),'max',eigs.max(0),round(time.time()-time0,1))
    xy=xy[survive];vectors=vectors[survive];eigs=eigs[survive]
    todo=[]
    for sign in (1,-1):
        for j in (1,3,5,7):
            phase=np.exp((1j*np.pi/4)*((j*np.arange(n))%8))
            VV=(vectors if sign==1 else vectors.conj())*phase
            H=adj(VV)
            for start in range(0,len(xy),80):
                stop=min(start+80,len(xy));ix=np.arange(start,stop)
                dot=np.abs(vectors[ix]@H[:,:stop])**2
                p=eigs[ix,1,None];a=eigs[ix,0,None]
                q=eigs[:stop,1];b=eigs[:stop,0]
                gap=(1-p*b)*(1-q*a)-(p-a)*(q-b)*dot
                l,r=np.nonzero(((gap<1e-8)|(p*b>.999999)|(q*a>.999999))&(np.arange(stop)[None,:]<=ix[:,None])&(p*q>.999999))
                if len(l):
                    todo.append(np.stack([ix[l],r,np.full_like(l,j),np.full_like(l,sign)],axis=1))
            report('filter',sign,j,sum(len(g) for g in todo),round(time.time()-time0,1))
    jobs=np.vstack(todo);jobs=jobs[np.argsort(jobs[:,0])]
    np.savez('jobs.npz',jobs=jobs,xy=xy)
    report('testing',len(jobs),'Cholesky inequalities')
    jph=np.exp((1j*np.pi/4)*np.arange(8))
    done=0; logat=0
    for a in range(0,len(xy),30):
        aa=np.arange(a,min(a+30,len(xy)))
        H=K(G,xy[aa])+2e-6*I
        inv=np.linalg.inv(H)
        inv=(inv+adj(inv))*.5
        check(np.max(np.abs(H@inv-I))<1e-11 and np.max(np.linalg.norm(inv,axis=(1,2)))<3000,'inverse check')
        end=np.searchsorted(jobs[:,0],a+len(aa))
        for head in range(done,end,36):
            l,r,j,sg=jobs[head:min(head+36,end)].T
            HH=K(G,xy[r])
            HH[sg<0]=HH[sg<0].conj()
            phase=jph[(j[:,None]*np.arange(n))%8]
            Z=inv[l-a]-phase[:,:,None]*HH*phase[:,None,:].conj()-4e-6*I
            try:
                L=np.linalg.cholesky(Z)
            except np.linalg.LinAlgError:
                vals=np.linalg.eigvalsh(Z)[:,0]
                i=np.argmin(vals)
                report('failed',vals[i],xy[l[i]],xy[r[i]],j[i],sg[i])
                raise
            check(np.max(np.abs(L@adj(L)-Z))<1e-10 and np.max(np.linalg.norm(L,axis=(1,2)))<220,'factor residual')
        done=end
        if done>=logat:
            report('certificates',done,'of',len(jobs),round(time.time()-time0,1))
            logat=done+10000
    check(done==len(jobs),'count')
    report('passed',len(jobs),round(time.time()-time0,1))

if __name__=='__main__': main()
