"""Targeted time-resolved T3 Galerkin lifetime audit; not a whole-space certificate."""
import numpy as np, json
from pathlib import Path
NU=.015; KAPPA=np.sqrt(2/27); R=5.5; EPS=1e-5; TEND=.08

def theta(x):
    p=np.zeros_like(x); d=p.copy(); p[x>=2]=1
    m=(x>1)&(x<2); y=x[m]; a=np.exp(-1/(y-1)); b=np.exp(-1/(2-y)); z=a/(a+b)
    p[m]=z; d[m]=z*(1-z)*((y-1)**-2+(2-y)**-2); return p,d

def initial(n):
    x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
    return -np.stack([np.sin(x)*np.cos(y)*np.cos(z)+.3*np.sin(2*y)+.17*np.sin(z),-np.cos(x)*np.sin(y)*np.cos(z)+.4*np.sin(2*z)+.13*np.cos(x),.2*np.sin(2*x)+.11*np.cos(y)],axis=-1)

class Case:
    def __init__(self,n):
        self.n=n; self.ax=(0,1,2)
        self.k=np.stack(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3),indexing='ij'),axis=-1)
        self.k2=np.sum(self.k*self.k,axis=-1); self.kr=np.sqrt(self.k2)
        self.nh=np.divide(self.k,self.kr[...,None],out=np.zeros_like(self.k),where=self.kr[...,None]>0)
        self.mask=np.max(np.abs(self.k),axis=-1)<=((n-1)//3); self.cut=self.kr<=R
    def fft(self,x): return np.fft.fftn(x,axes=self.ax)/self.n**3
    def inv(self,x): return np.fft.ifftn(x,axes=self.ax).real*self.n**3
    def P(self,x): return x-self.nh*np.sum(x*self.nh,axis=-1)[...,None]
    def C(self,T):
        y=self.P(np.einsum('...ij,...j->...i',T,self.nh)); return self.nh[..., :,None]*y[...,None,:]+y[..., :,None]*self.nh[...,None,:]
    def grad(self,u): return self.inv(1j*u[..., :,None]*self.k[...,None,:])
    def sym(self,x): return .5*(x+x.swapaxes(-1,-2))
    def inner(self,x,y): return float(np.real(np.vdot(x,y)))
    def outer(self,x,y): return x[..., :,None]*y[...,None,:]
    def energy(self,uh): return .5*self.inner(uh,uh)
    def enstrophy(self,uh): return float(np.sum(self.k2[...,None]*np.abs(uh)**2))
    def rhs(self,uh):
        u=self.inv(uh); g=self.grad(uh); adv=self.fft(np.einsum('...j,...ij->...i',u,g)); N=self.P(adv)*self.mask[...,None]
        return -NU*self.k2[...,None]*uh-N
    def step(self,uh,dt):
        a=self.rhs(uh); b=self.rhs(uh+.5*dt*a); c=self.rhs(uh+.5*dt*b); d=self.rhs(uh+dt*c)
        return self.P((uh+dt/6*(a+2*b+2*c+d)))*self.mask[...,None]
    def initial_params(self):
        uh=self.fft(initial(self.n)); S=self.sym(self.grad(uh)); psi=KAPPA*np.linalg.norm(S,axis=(-1,-2)); return self.enstrophy(uh),float(np.quantile(psi,.90)),.025*float(np.max(psi))
    def snapshot(self,uh,t,Yref,L,delta):
        ut=self.rhs(uh); Y=self.enstrophy(uh); Yd=2*float(np.real(np.sum(self.k2[...,None]*np.conj(uh)*ut)))
        K0=1.5/2**(1/30); M0=2/2**(1/6); K=K0*(1+Y/Yref)**(1/30); M=M0*(1+Y/Yref)**(1/6)
        Kd=K*Yd/(30*(Yref+Y)); Md=M*Yd/(6*(Yref+Y)); hk,dhk=theta(self.kr/K); hm,dhm=theta(self.kr/M); hkd=dhk*(-self.kr*Kd/K**2); hmd=dhm*(-self.kr*Md/M**2)
        S=self.sym(self.grad(uh)); St=self.sym(self.grad(ut)); psi=KAPPA*np.linalg.norm(S,axis=(-1,-2)); U=np.divide(KAPPA*S,psi[...,None,None],out=np.zeros_like(S),where=psi[...,None,None]>1e-14)
        x=psi-L; q=np.maximum(x,0); dq=(x>0).astype(float); m=(x>0)&(x<delta); z=x[m]/delta
        q[m]=delta*(6*z**3-8*z**4+3*z**5); dq[m]=18*z**2-32*z**3+15*z**4
        Q=q[...,None,None]*U; par=np.sum(U*St,axis=(-1,-2))[...,None,None]*U; ratio=np.divide(q,psi,out=np.zeros_like(q),where=psi>1e-14)
        Qt=KAPPA*(dq[...,None,None]*par+ratio[...,None,None]*(St-par))
        w=self.inv(hk[...,None]*uh); wt=self.inv(hk[...,None]*ut+hkd[...,None]*uh); T=self.outer(w,w); Tt=self.outer(wt,w)+self.outer(w,wt)
        mul=self.kr*hm*self.cut; mdot=self.kr*hmd*self.cut
        A0=lambda x:mul[...,None,None]*self.C(self.fft(x)); Ad=lambda x:mdot[...,None,None]*self.C(self.fft(x))
        a,b=A0(Q),A0(T); at=A0(Qt)+Ad(Q); bt=A0(Tt)+Ad(T); k2=self.k2[...,None,None]; Fa=at+NU*k2*a; Fb=bt+NU*k2*b
        A=np.sqrt(self.inner(a,a)); B=np.sqrt(self.inner(b,b)); e=a/A; h=self.inner(e,b); c=h/B
        mu=self.inner(e,k2*e); residual=b-h*e; d=NU*mu
        Jb=self.inner(e,Fb); Ja=self.inner(residual,Fa)/A; Jh=-2*NU*self.inner(residual,(k2-mu)*e); J=Jb+Ja+Jh; hd=self.inner(e,bt)+self.inner(residual,at)/A
        Ae=np.sqrt(A*A+EPS*EPS); ee=a/Ae; he=self.inner(ee,b); en=self.inner(ee,ee); re=b-he*ee; kshift=k2-M*M; mue=self.inner(ee,kshift*ee); de=NU*M*M*(2-en)
        Je=self.inner(ee,Fb)+self.inner(re,Fa)/Ae-2*NU*self.inner(kshift*ee,b)+NU*mue*he; hed=self.inner(ee,bt)+self.inner(re,at)/Ae
        Z=float(np.mean(q*q)); Cstar=(Yref/27)**(1/3)/(NU*M0*M0)
        return dict(t=t,E=self.energy(uh),Y=Y,K=K,M=M,Z=Z,A=A,B=B,h=h,c=c,mu=mu,d=d,J=J,Jb=Jb,Ja=Ja,Jheat=Jh,h_dot=hd,identity_error=abs(hd+d*h-J),he=he,de=de,Je=Je,he_dot=hed,regularized_identity_error=abs(hed+de*he-Je),ratio=J/(d*h) if h>0 else None,dose=Z**(1/3)*max(h,0)**2,dose_reg=Z**(1/3)*max(he,0)**2,clock_cost=d*max(h,0)**2,source_cost=max(J,0)**2/d,clock_cost_reg=de*max(he,0)**2,source_cost_reg=max(Je,0)**2/de,Cstar=Cstar,weight_ratio=Z**(1/3)/(d*Cstar),weight_ratio_reg=Z**(1/3)/(de*Cstar))

def integrate(n,dt,pars):
    case=Case(n); uh=case.P(case.fft(initial(n)))*case.mask[...,None]; rows=[]
    for i in range(round(TEND/dt)+1):
        rows.append(case.snapshot(uh,i*dt,*pars))
        if i<round(TEND/dt): uh=case.step(uh,dt)
    tt=np.array([r['t'] for r in rows]); integral=lambda k:float(np.trapezoid([r[k] for r in rows],tt)); r0,r1=rows[0],rows[-1]; h0=max(r0['h'],0)**2; h1=max(r1['h'],0)**2; he0=max(r0['he'],0)**2; he1=max(r1['he'],0)**2
    cstar=r0['Cstar']; src=integral('source_cost'); srce=integral('source_cost_reg')
    return dict(n=n,dt=dt,steps=len(rows)-1,h_start=r0['h'],h_end=r1['h'],c_start=r0['c'],c_end=r1['c'],Y_ratio=r1['Y']/r0['Y'],energy_residual=abs(r1['E']-r0['E']+NU*integral('Y')),max_identity_error=max(r['identity_error'] for r in rows),max_regularized_identity_error=max(r['regularized_identity_error'] for r in rows),max_weight_ratio=max(r['weight_ratio'] for r in rows),max_weight_ratio_reg=max(r['weight_ratio_reg'] for r in rows),positive_samples=sum(r['h']>0 for r in rows),underfed_samples=sum(r['h']>0 and r['J']<r['d']*r['h'] for r in rows),source_ratio_start=r0['ratio'],source_ratio_end=r1['ratio'],dose=integral('dose'),dose_bound=cstar*(h0-h1+src),clock_integral=integral('clock_cost'),source_integral=src,clock_bound=h0-h1+src,regularized_dose=integral('dose_reg'),regularized_dose_bound=cstar*(he0-he1+srce),regularized_clock_integral=integral('clock_cost_reg'),regularized_clock_bound=he0-he1+srce,h_endpoint_residual=abs(r1['h']-r0['h']-integral('h_dot')),he_endpoint_residual=abs(r1['he']-r0['he']-integral('he_dot')),rows=rows)

def renewal_audit(r):
    a=r['rows']; t=np.array([v['t'] for v in a]); h=np.array([v['h'] for v in a]); J=np.array([v['J'] for v in a]); rate=np.array([v['d'] for v in a])
    hp=np.maximum(h,0); jp=np.maximum(J,0); jm=np.maximum(-J,0); cost=jp**2/rate
    trap=lambda x: float(np.trapezoid(x,t)); tau=trap(rate); lo=2*max(h[-1]-np.exp(-tau)*h[0],0)**2/(-np.expm1(-2*tau))
    square=trap((jp-rate*hp)**2/rate); rev=trap(2*hp*jm); residual=(hp[-1]**2-hp[0]**2)+trap(rate*hp**2)+square+rev-trap(cost)
    jsrc={k:trap(np.array([v[k] for v in a])) for k in ('Jb','Ja','Jheat')}
    return dict(tau=tau,source_action=trap(cost),endpoint_renewal_lower=lo,source_to_lower_ratio=trap(cost)/lo,integrated_square=square,reverse=rev,exact_ledger_quadrature_residual=residual,integrated_signed_source=jsrc,endpoint_h_ratio=float(h[-1]/h[0]))

if __name__=='__main__':
    pars=Case(25).initial_params(); print('fixed parameters',pars,flush=True)
    results=[]
    for n,dt in [(17,.01),(25,.01),(25,.005)]:
        r=integrate(n,dt,pars); r['renewal_audit']=renewal_audit(r); results.append(r); print(json.dumps({k:v for k,v in r.items() if k!='rows'},indent=2,default=lambda x:x.item()),flush=True)
    out=dict(scope='T3 means, targeted Galerkin trajectories, not R3; fixed smooth clipping and fixed upper output R, no record jumps',nu=NU,upper_output=R,epsilon=EPS,parameters=dict(zip(['Yref','L','delta'],pars)),results=results)
    Path(__file__).with_name('coherence_lifetime_results.json').write_text(json.dumps(out,indent=2,default=lambda x:x.item())+'\n')
