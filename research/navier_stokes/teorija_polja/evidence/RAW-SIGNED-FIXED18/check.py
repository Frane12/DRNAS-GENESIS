import numpy as np
from scipy.fft import fftn, ifftn
import json, time
from pathlib import Path
CUTS=np.array([4.,8.,16.,32.,128.,1e6]); NU=.01
AX=(-3,-2,-1)
def cross(a,b):
    return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
class NS:
    def __init__(self,n):
        self.n=n; ks=np.fft.fftfreq(n,1/n);self.k=np.stack(np.meshgrid(ks,ks,ks,indexing='ij')); self.s=np.sum(self.k**2,axis=0); self.mask=np.all(3*abs(self.k)<n,axis=0); self.inv=np.divide(1,self.s,out=np.zeros_like(self.s),where=self.s>0);self.w=self.s[None,...]**1.5/(self.s[None,...]+CUTS[:,None,None,None]**2)
        self.x,self.y,self.z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
    def fft(self,x): return fftn(x,axes=AX,norm='forward')
    def phys(self,x): return ifftn(x,axes=AX,norm='forward').real
    def curl(self,u): return 1j*cross(self.k,u)
    def proj(self,u): return (u-self.k*np.sum(self.k*u,axis=0)*self.inv)*self.mask
    def initial(self,sign,pert):
        x,y,z=self.x,self.y,self.z
        u=np.array([-np.sin(y)+pert*np.cos(z),np.sin(x)+.7*pert*np.cos(z),2.5*(np.cos(2*x)+np.cos(2*y))+sign*6*np.cos(x)*np.cos(y)])
        return self.proj(self.fft(u))
    def nonlin(self,u): return self.proj(self.fft(cross(self.phys(u),self.phys(self.curl(u)))))
    def DN(self,u,v): return self.proj(self.fft(cross(self.phys(v),self.phys(self.curl(u)))+cross(self.phys(u),self.phys(self.curl(v)))))
    def rhs(self,u): return self.nonlin(u)-NU*self.s*u
    def step(self,u,dt):
        a=self.rhs(u);b=self.rhs(u+.5*dt*a);c=self.rhs(u+.5*dt*b);d=self.rhs(u+dt*c);return self.proj(u+dt*(a+2*b+2*c+d)/6)
    def inner(self,a,b):return np.sum(np.conj(a)*b,axis=0).real
    def moment(self,a):return np.sum(self.w*a,axis=(1,2,3))
    def diag(self,u,detail=False):
        N=self.nonlin(u); ee=self.inner(u,u);work=self.inner(u,N); H=self.moment(ee)/2; B=self.moment(ee*self.s)/2; C=self.moment(work); V=self.moment(ee*self.s**2)/(2*H)-(B/H)**2
        r=dict(H=H.tolist(),g=(C/H).tolist(),h=(B/H).tolist(),energy=float(np.sum(ee)/2),div=float(np.max(abs(np.sum(self.k*u,axis=0)))),edge=float(np.sum(ee*self.s**2*(np.max(abs(self.k),axis=0)>=int(self.n/3)-1))/max(np.sum(ee*self.s**2),1e-300)))
        if detail:
            Lap=-self.s*u; J=self.moment(self.inner(N,N)+self.inner(u,self.DN(u,N))); K=self.moment(self.inner(Lap,N)+self.inner(u,self.DN(u,Lap))); CA=self.moment(work*self.s); hd=CA/H-(B/H)*(C/H)-2*NU*V; gd=(J+NU*K)/H-(C/H)**2+2*NU*B*C/H**2
            eps=1e-5;F=self.rhs(u); dm=self.diag(u-eps*F);dp=self.diag(u+eps*F); gd_fd=(np.array(dp['g'])-np.array(dm['g']))/(2*eps); hd_fd=(np.array(dp['h'])-np.array(dm['h']))/(2*eps)
            r.update(J=J.tolist(),K=K.tolist(),C=C.tolist(),V=V.tolist(),gdot=gd.tolist(),hdot=hd.tolist(),gdot_fd_err=float(np.max(abs(gd-gd_fd))),hdot_fd_err=float(np.max(abs(hd-hd_fd))))
        return r

def expected(sign):
    a,b=2.5,sign*6;w=lambda s:s**1.5/(s+CUTS**2)
    return (4*a-b)*((4*a-b)*w(5)-4*a*w(4)+b*w(2))/8

def run(n,dt,pert,T=.04):
    sim=NS(n); u0=[sim.initial(s,pert) for s in [1,-1]]; init=[sim.diag(u,True) for u in u0]; spectrum_diff=float(np.max(abs(abs(u0[0])-abs(u0[1]))))
    out=dict(n=n,dt=dt,pert=pert,T=T,spectrum_diff=spectrum_diff,initial=init,analytic_J_error=(max(float(np.max(abs(np.array(init[i]['J'])-expected(s)))) for i,s in enumerate([1,-1])) if not pert else None),tracks=[])
    for i,u in enumerate(u0):
        rows=[dict(t=0.,**sim.diag(u))];steps=round(T/dt); every=max(1,steps//4)
        for j in range(1,steps+1):
            u=sim.step(u,dt)
            if j%every==0 or j==steps:rows.append(dict(t=j*dt,**sim.diag(u)))
        out['tracks'].append(rows)
    return out
if __name__=='__main__':
    start=time.time(); result=[]
    for n,dt,pert in [(24,.002,0.),(24,.002,.1),(32,.002,.1),(24,.001,.1)]:
        v=run(n,dt,pert);result.append(v)
        print(n,dt,pert,'J+',np.array(v['initial'][0]['J'])*CUTS**2,'J-',np.array(v['initial'][1]['J'])*CUTS**2,'g final',v['tracks'][0][-1]['g'][1],v['tracks'][1][-1]['g'][1], 'time',time.time()-start,flush=True)
        Path(__file__).with_name('result.json').write_text(json.dumps(dict(cuts=CUTS.tolist(),nu=NU,cases=result),indent=2))
