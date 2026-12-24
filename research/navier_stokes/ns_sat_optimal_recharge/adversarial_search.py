
"""Floating point exploratory adversarial search; finalists require exact recheck."""
import numpy as np, json
from scipy.optimize import minimize
raw=[[[1,0,1],[3,-2,-3],[-1,1,1]],[[0,1,0],[-1,0,0],[0,0,0]],[[1,0,0],[0,1088,-1447],[0,-33188,37960]],[[1,1,0],[1,-1,0],[-1,1,2]],[[2,0,1],[0,-1,0],[-2,1,4]],[[1,1,1],[-790,5980,-5190],[-1276,10312,-9036]],[[2,1,1],[-1202,6651,-4247],[-2180,12660,-8300]],[[3,1,1],[58,3558,-3732],[174,7309,-7831]]]
class Model:
 def __init__(self,ks):
    self.ks=np.array(ks,dtype=int); self.n=n=len(ks)
    self.K=np.concatenate((self.ks,-self.ks)); self.k2=(self.K**2).sum(1)
    self.i,self.j=np.indices((2*n,2*n)).reshape(2,-1)
    self.out,self.r=np.unique(self.K[self.i]+self.K[self.j],axis=0,return_inverse=True)
    self.out2=(self.out**2).sum(1)
    self.ix=np.array([np.where(np.all(self.out==k,axis=1))[0][0] for k in self.K])
    self.q=self.K[self.j]
    p=np.cross(self.ks,[1,0,0]); bad=np.all(p==0,axis=1);p[bad]=np.cross(self.ks[bad],[0,1,0])
    q=np.cross(self.ks,p)
    self.intbasis=np.stack([p,q],axis=1)
    self.length=np.linalg.norm(self.intbasis,axis=-1)
    self.basis=self.intbasis/self.length[:,:,None]
 def makeu(self,x):
    x=x.reshape(self.n,4)
    v=np.einsum('nk,nkd->nd',x[:,:2]+1j*x[:,2:],self.basis)
    return np.concatenate([v,v.conj()])
 def flux(self,u):
    au=np.einsum('ij,ij->i',u[self.i],self.q)
    b=np.zeros((len(self.out),3),complex)
    np.add.at(b,self.r,-1j*au[:,None]*u[self.j])
    div=np.einsum('ij,ij->i',self.out,b)/np.maximum(1,self.out2)
    b-=div[:,None]*self.out
    return b,au
 def objective(self,x,metrics=False):
    u=self.makeu(x);a=self.k2[:,None]*u
    b,au=self.flux(u)
    e=np.einsum('ij,ij->i',u.conj(),u).real;U=e.sum();Z=self.k2@e;A=(self.k2**2)@e
    P=np.vdot(a,b[self.ix]).real;B=np.vdot(b,b).real; C=A-Z*Z/U
    if P<=0 or C<=0 or B<=0:
        if metrics:return (2,P,None,None,None)
        return 2+min(1,-P),np.zeros_like(x)
    nu=min(P/(2*C),.9999*P/A) # strict H positive for exploration
    val=1-4*nu*P/B+4*nu*nu*C/B
    if metrics:return (val,P,nu,P-nu*A,B)
    dP=-4*nu/B; dC=4*nu*nu/B; dB=(1-val)/B; dA=0
    if nu==.9999*P/A:
        temp=(-4*P+8*nu*C)/B
        dP+=temp*.9999/A
        dA-=temp*nu/A
    dU=dC*Z*Z/U**2;dZ=-2*dC*Z/U;dA+=dC
    gu=2*(dU+dZ*self.k2+dA*self.k2**2)[:,None]*u+dP*self.k2[:,None]*b[self.ix]
    gb=2*dB*b.copy();gb[self.ix]+=dP*a
    adj=gb[self.r]
    np.add.at(gu,self.i,1j*np.einsum('ij,ij->i',adj,u[self.j].conj())[:,None]*self.q)
    np.add.at(gu,self.j,1j*au.conj()[:,None]*adj)
    g=gu[:self.n]+gu[self.n:].conj()
    coeff=np.einsum('nd,nkd->nk',g,self.basis)
    return val,np.concatenate([coeff.real,coeff.imag],axis=1).reshape(-1)
 def initial(self,raw):
    u=np.array([np.array(re)+1j*np.array(im) for k,re,im in raw])/1000
    q=np.einsum('nd,nkd->nk',u,self.basis)
    return np.concatenate([q.real,q.imag],axis=1).reshape(-1)
 def rational(self,x):
    # affine scale normalization, exact rational basis coefficients
    x=x.reshape(self.n,4)
    v=np.concatenate([x[:,:2]/self.length,x[:,2:]/self.length],axis=1)
    y=np.rint(v/np.max(np.abs(v))*10000000).astype(int)
    # ensure active all modes for exact rational check; min nonzero amplitude 1/1000
    y[np.all(y==0,axis=1),0]=1
    return y.flatten().tolist()
 def expand(self,x,target):
    u=self.makeu(x);b,_=self.flux(u);weight=np.einsum('ij,ij->i',b.conj(),b).real
    used={tuple(k) for k in self.K};new=[];vs=[]
    for idx in np.argsort(-weight):
        k=tuple(self.out[idx]); neg=tuple(-t for t in k)
        if k==(0,0,0) or k in used or neg in used:continue
        used.update([k,neg]);new.append(k);vs.append(b[idx])
        if len(new)==target-self.n:break
    M=Model(np.concatenate([self.ks,new],axis=0))
    coeff=np.einsum('nd,nkd->nk',np.array(vs),M.basis[self.n:])
    z=np.concatenate([coeff.real,coeff.imag],axis=1).reshape(-1)*.00001
    return M,np.concatenate([x,z])
def run():
    M=Model([a[0] for a in raw]);x=M.initial(raw)
    x/=np.linalg.norm(x)
    # finite-difference gradient control on current model
    rng=np.random.default_rng(42);d=rng.normal(size=len(x));d/=np.linalg.norm(d)
    f,g=M.objective(x);fd=(M.objective(x+1e-6*d)[0]-M.objective(x-1e-6*d)[0])/2e-6
    assert abs(fd-g@d)<1e-5,(fd,g@d)
    results=[]
    for n in [8,12,16,32]:
        if n>M.n: M,x=M.expand(x,n)
        best=(M.objective(x)[0],x.copy())
        for attempt in range(2):
            x0=best[1] if attempt==0 else best[1]+rng.normal(size=len(x))*.007
            result=minimize(M.objective,x0,jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-12,'gtol':1e-8,'maxls':40})
            if result.fun<best[0]:best=result.fun,result.x.copy()
        x=best[1]/np.linalg.norm(best[1]);metrics=M.objective(x,metrics=True)
        record=dict(ks=M.ks.tolist(),x=M.rational(x),metrics=metrics,active_energy_fraction=float(np.min(np.sum(x.reshape(n,4)**2,axis=1))/np.sum(x*x)))
        results.append(record);print(json.dumps(record,separators=(',',':')),flush=True)
    return results
if __name__=="__main__":run()
