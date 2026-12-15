"""Independent rFFT archive implementation of the strain polarization cap. No DNS evolution."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'RAW-SHELL-NS01'))
from shell01 import Grid
CASES={'96-80':'3db5cfbb3ff8c3aa03af24964eaeee335bf26db0456df74b183db486b0e65060','96-160':'b7c3f79a8280985acc9ee9a9709696d8ad1b93b2fec8ca283a9d6bcf39cbc6df','128-80':'34c507117537debb92bd2caf628b3235b94a30ab756b05c62df2e617893ba98e'}
basis=np.zeros((5,3,3))
basis[0]=np.diag([1,-1,0])/np.sqrt(2);basis[1]=np.diag([1,1,-2])/np.sqrt(6)
for i,(a,b) in enumerate([(0,1),(0,2),(1,2)],2):basis[i,a,b]=basis[i,b,a]=1/np.sqrt(2)
def row(g,u,nu,m):
    x=g.x;w=u*(x>=m*m);v=u-w
    Nw=g.nonlin(w);N=g.nonlin(u);Na=g.adv(u)
    G=float(g.shell(u,x*u).sum());Hw=float(g.shell(w,x*x*w).sum());Hl=float(g.shell(v,x*x*v).sum())
    P=float(g.shell(x*u,N).sum());Pw=float(g.shell(x*w,Nw).sum())
    s=1j*np.einsum('aij,i...,j...->a...',basis,w,g.k,optimize=True)
    a=np.sqrt(np.sum(abs(s)**2,axis=0));ref=np.sqrt(x*np.sum(abs(w)**2,axis=0)/2)
    wt=np.broadcast_to(g.wt,x.shape).ravel();r=x.ravel().astype(int);n=int(r.max())+1
    aa=a.ravel();sf=s.reshape(5,-1)
    A=np.cumsum(np.bincount(r,weights=wt*aa,minlength=n))
    E=g.shell(w,x*w)
    C=np.empty((n,5,5));den=np.divide(wt,aa,out=np.zeros_like(aa),where=aa>0)
    for i in range(5):
        for j in range(i,5):
            C[:,i,j]=C[:,j,i]=np.cumsum(np.bincount(r,weights=(sf[i]*sf[j].conj()).real*den,minlength=n))
    eig=np.linalg.eigvalsh(C);lam=np.maximum(eig[:,-1],0.)
    D=np.sqrt(A*np.minimum(A,lam))
    safe=np.sqrt(A*np.minimum(A,np.minimum(np.sqrt(np.sum(C*C,axis=(1,2))),np.max(np.sum(abs(C),axis=2),axis=1))))
    safe=np.minimum.accumulate(safe[::-1])[::-1]
    tol=1e-8*max(1.,A[-1])
    assert np.min(eig[:,0])>=-tol and np.max(abs(np.trace(C,axis1=1,axis2=2)-A))<tol
    assert np.min(np.diff(D))>=-tol and np.min(safe-D)>=-tol and np.max(safe-A)<=tol
    old=2/np.sqrt(6)*float(A@E);new=2/np.sqrt(6)*float(D@E);cert=2/np.sqrt(6)*float(safe@E)
    low=float(np.sum(np.sqrt(x*np.sum(abs(v)**2,axis=0)/2)*g.wt))
    defect=max(float(np.max(abs(a-ref))),abs(float(g.shell(u,N).sum())),float(np.sqrt(max(0.,g.shell(N-Na,N-Na).sum()))))
    assert defect<1e-8*max(1.,G)
    assert Pw<=new+1e-8*max(1.,abs(Pw),new) and new<=cert+1e-8*max(1.,old) and cert<=old+1e-8*max(1.,old)
    assert P-nu*(Hw+Hl)<=2*low*G-nu*Hl+new-nu*Hw+1e-8*max(1.,abs(P),old)
    return dict(m=m,G=G,Hw=Hw,old=old,new=new,safe=cert,ratio=new/old if old else 1.,safe_ratio=cert/old if old else 1.,old_signed=old-nu*Hw,new_signed=new-nu*Hw,actual=Pw-nu*Hw,defect=defect)
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);rows=[]
    for tag,digest in CASES.items():
        path=root/(tag+'.zip')
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            names=sorted(x for x in z.namelist() if x.endswith('.npz'));assert len(names)==3
            for name in names:
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    u=dat['v'];n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);dt=float(dat['dt'])
                g=Grid(n);assert u.shape==g.k.shape and np.max(abs(g.proj(u)-u))<1e-10
                for m in (4,8):
                    q=row(g,u,nu,m);q.update(tag=tag,n=n,nu=nu,t=t,dt=dt);rows.append(q);print('POLAR06_FIELD',json.dumps(q,allow_nan=False),flush=True)
    assert len(rows)==18
    result=dict(scope='18 instantaneous T3 diagnostics on 9 frozen NS09 fields, no evolution',rows=rows,max_defect=max(r['defect'] for r in rows),min_ratio=min(r['ratio'] for r in rows),max_ratio=max(r['ratio'] for r in rows),min_safe_ratio=min(r['safe_ratio'] for r in rows),max_safe_ratio=max(r['safe_ratio'] for r in rows),global_R3='OPEN')
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('POLAR06_FINAL',json.dumps({k:v for k,v in result.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()
