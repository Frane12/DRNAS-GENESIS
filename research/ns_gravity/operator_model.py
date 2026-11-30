"""Finite Fourier Galerkin high-tail propagator along a computed NS trajectory."""
import json,sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh,svdvals
class Model:
    def __init__(self,shell,K=1,nu=.01):
        self.shell=shell;self.K=K;self.nu=nu
        n=int(np.sqrt(shell));k=np.array([(i,j,l) for i in range(-n,n+1) for j in range(-n,n+1) for l in range(-n,n+1) if 0<i*i+j*j+l*l<=shell]);self.k=k;self.m=len(k);self.k2=(k*k).sum(1)
        self.idx={tuple(x):i for i,x in enumerate(k)};B=[]
        for x in k:
            e=np.eye(3)[np.argmin(abs(x))];p=np.cross(x,e);p=p/np.linalg.norm(p);q=np.cross(x,p)/np.linalg.norm(x);B.append(np.stack([p,q],axis=1))
        self.B=np.array(B);self.low=self.k2<=K*K;self.hi=np.flatnonzero(~self.low);self.d=2*len(self.hi)
        rows=[]
        for i,x in enumerate(k):
            for j,y in enumerate(k):
                p=self.idx.get(tuple(x-y))
                if p is not None:rows.append((i,p,j))
        self.i,self.p,self.q=np.array(rows).T
        ih=np.full(self.m,-1);ih[self.hi]=np.arange(len(self.hi));sel=(ih[self.i]>=0)&(ih[self.q]>=0)
        self.ai,self.ap,self.aq=self.i[sel],self.p[sel],self.q[sel];self.bi,self.bq=ih[self.ai],ih[self.aq]
        self.Bprod=np.einsum('pja,pjb->pab',self.B[self.ai],self.B[self.aq]);self.pBq=np.einsum('pj,pjb->pb',self.k[self.ap],self.B[self.aq]);self.diff=nu*np.repeat(self.k2[self.hi],2);self.band=np.repeat(self.k2[self.hi]<=4*K*K,2)
    def xyz(self,c):return np.einsum('mja,ma->mj',self.B,c)
    def coeff(self,u):return np.einsum('mja,mj->ma',self.B,u)
    def adv(self,u,v):
        val=1j*np.sum(u[self.p]*self.k[self.q],axis=1)[:,None]*v[self.q];out=np.zeros((self.m,3),complex);np.add.at(out,self.i,val);return out
    def rhs(self,c):
        u=self.xyz(c);return -self.coeff(self.adv(u,u))-self.nu*self.k2[:,None]*c
    def operator(self,c):
        u=self.xyz(c);l=u*self.low[:,None];p=self.ap;q=self.aq;udot=np.sum(u[p]*self.k[q],axis=1);lB=np.einsum('pja,pj->pa',self.B[self.ai],l[p]);blocks=-1j*(udot[:,None,None]*self.Bprod+lB[:,:,None]*self.pBq[:,None,:]);A=np.zeros((len(self.hi),2,len(self.hi),2),complex);A[self.bi,:,self.bq,:]=blocks;A=A.reshape(self.d,self.d);A[np.diag_indices(self.d)]-=self.diff
        return A,-self.coeff(self.adv(l,l))[self.hi].ravel()
    def start(self,case):
        u=np.zeros((self.m,3),complex)
        if case=='TG':
            for i in (-1,1):
                for j in (-1,1):
                    for l in (-1,1):u[self.idx[(i,j,l)]]=[-1j*i/8,1j*j/8,0]
        else:
            for k,v,w in [((0,1,0),(1,0,0),'sin'),((2,0,1),(0,1,0),'cos'),((2,1,1),(-1,2,0),'cos')]:
                a=np.array(v)*(.5 if w=='cos' else -.5j);u[self.idx[k]]=a;u[self.idx[tuple(-x for x in k)]]=a.conj()
            if case=='minuswitness':u=-u
        return self.coeff(u)
def run(shell,case,dt,T=1.,K=1):
    M=Model(shell,K);c=M.start(case);h0=c[M.hi].ravel().copy();d=M.d;X=np.column_stack([np.eye(d,dtype=complex),np.zeros(d,complex)]);steps=round(T/dt);dt=T/steps;stride=max(1,round(.2/dt));rows=[];max_id=0.;max_p=0.
    def ev(c,X):
        A,f=M.operator(c);dc=M.rhs(c);dx=A@X;dx[:,-1]+=f;err=np.linalg.norm(dc[M.hi].ravel()-A@c[M.hi].ravel()-f);return dc,dx,err
    def metrics(t):
        nonlocal max_id
        A,f=M.operator(c);h=c[M.hi].ravel();h2=np.vdot(h,h).real;u=M.xyz(c);l=u*M.low[:,None];hh=u-l;H=(A+A.conj().T)/2;alpha=float(eigvalsh(H,subset_by_index=[d-1,d-1])[0]);actual=float(np.vdot(h,A@h).real/h2) if h2>1e-20 else None
        direct=-np.vdot(hh,M.adv(hh,l)).real-M.nu*np.sum(M.k2[:,None]*abs(hh)**2);max_id=max(max_id,abs(np.vdot(h,H@h).real-direct));Phi=X[:,:d];part=X[:,-1];hom=Phi@h0;gain=float(svdvals(Phi)[0]);band=float(svdvals(Phi[:,M.band])[0]) if M.band.any() else 0.
        rows.append(dict(t=t,alpha=alpha,actual=actual,propagator_gain=gain,band_gain=band,homogeneous_realized_gain=float(np.linalg.norm(hom)/np.linalg.norm(h0)) if np.linalg.norm(h0)>1e-12 else None,forced_norm=float(np.linalg.norm(part)),high_norm=float(np.sqrt(h2)),reconstruction_error=float(np.linalg.norm(h-hom-part)),energy=float(np.vdot(c,c).real/2),energy_rate_residual=float(abs(np.vdot(c,M.rhs(c)).real+M.nu*np.sum(M.k2[:,None]*abs(c)**2))),source_norm=float(np.linalg.norm(f)),symmetric_identity_error=float(max_id)))
    metrics(0.)
    for i in range(1,steps+1):
        a,p,e1=ev(c,X);b,q,e2=ev(c+dt*a/2,X+dt*p/2);g,r,e3=ev(c+dt*b/2,X+dt*q/2);j,s,e4=ev(c+dt*g,X+dt*r);c+=dt*(a+2*b+2*g+j)/6;X+=dt*(p+2*q+2*r+s)/6;max_p=max(max_p,e1,e2,e3,e4)
        if i%stride==0 or i==steps:metrics(i*dt)
    return dict(case=case,shell=shell,K=K,dt=dt,nu=M.nu,high_dimension=d,mode_count=M.m,max_operator_identity_error=float(max_p),rows=rows)
if __name__=='__main__':
    shell=int(sys.argv[1]);case=sys.argv[2];dt=float(sys.argv[3]);T=float(sys.argv[4]) if len(sys.argv)>4 else 1.;K=float(sys.argv[5]) if len(sys.argv)>5 else 1.;start=time.monotonic();r=run(shell,case,dt,T,K);out=Path(__file__).with_name(f'{case}_{shell}_{dt:g}_K{K:g}.json');out.write_text(json.dumps(r,indent=2));print(out.name,'seconds',time.monotonic()-start,flush=True)
