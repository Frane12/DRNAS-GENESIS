"""Independent periodic Fourier-Galerkin 3DNS pilot; not a continuum certificate."""
import json,sys
import numpy as np
from scipy.fft import fftn,ifftn
from numpy.polynomial.legendre import leggauss

class NS:
    def __init__(self,n,nu):
        self.n,self.nu=n,nu
        k=np.rint(np.fft.fftfreq(n)*n)
        self.k=np.array(np.meshgrid(k,k,k,indexing='ij')); self.s=np.sum(self.k**2,axis=0)
        self.mask=(np.max(abs(self.k),axis=0)<n/3)&(self.s>0)
        self.inv=np.divide(1.,self.s,out=np.zeros_like(self.s),where=self.s>0)
    def proj(self,u): return (u-self.k*np.sum(self.k*u,axis=0)*self.inv)*self.mask
    def phys(self,u): return ifftn(u,axes=(1,2,3),norm='forward').real
    def fft(self,u): return fftn(u,axes=(1,2,3),norm='forward')
    def cross(self,a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def curl(self,u): return 1j*self.cross(self.k,u)
    def N(self,u): return self.proj(self.fft(self.cross(self.phys(u),self.phys(self.curl(u)))))
    def DN(self,u,h): return self.proj(self.fft(self.cross(self.phys(h),self.phys(self.curl(u)))+self.cross(self.phys(u),self.phys(self.curl(h)))))
    def ip(self,a,b): return float(np.vdot(a.ravel(),b.ravel()).real)
    def initial(self,seed,sign):
        rng=np.random.default_rng(seed);u=np.zeros((3,self.n,self.n,self.n),complex);used=set()
        while len(used)<24:
            q=tuple(int(x) for x in rng.integers(-3,4,3));neg=tuple(-x for x in q)
            if q==(0,0,0) or q in used:continue
            used.update([q,neg]);a=rng.normal(size=3)+1j*rng.normal(size=3)
            u[(slice(None),)+q]=a;u[(slice(None),)+neg]=a.conj()
        u=self.proj(u);return sign*u/np.sqrt(self.ip(u,u))
    def diag(self,u):
        ip=self.ip;w=self.curl(u);A=self.s*u;N=self.N(u);f=N-self.nu*A
        m=ip(u,u);D=ip(w,w);J=ip(A,A);H=ip(u,w);P=ip(A,N)
        rho=D/m;eta=H/m;W=J/m-rho*rho;U=rho-eta*eta;c=ip(w,A)/m-eta*rho
        R=A-rho*u;z=w-eta*u;beta=c/U if U>1e-14 else 0.;y=R-beta*z;rem=ip(y,y)/m
        md=2*ip(u,f);Dd=2*ip(A,f);hd=2*ip(w,f);rd=(Dd-rho*md)/m
        v=u*(self.s>9);cv=self.curl(v);av=self.s*v;M=ip(v,v);B=ip(cv,cv);Hv=ip(v,cv)
        G=M*av-2*Hv*cv+B*v;diss=B*B+M*ip(av,av)-2*Hv*ip(cv,av)
        Ni=self.N(v);Y=M*B-Hv*Hv;Yd=2*ip(G,f);Ys=2*(M*ip(av,Ni)+ip(G,N-Ni)-self.nu*diss)
        e=np.array([m/2,D/2,rho,Y]);rate=np.array([-self.nu*D,P-self.nu*J,2*(P/m-self.nu*W),Ys])
        errors={'energy':abs(md/2-rate[0]),'enstrophy':abs(Dd/2-rate[1]),'rho':abs(rd-rate[2]),'helicity':abs((hd-eta*md)/m+2*self.nu*c),'gram':abs(Yd-Ys),'gram_psd_violation':max(0.,c*c-U*W),'power_bound_violation':max(0.,P*P-m*rem*ip(N,N)),'square':abs(2*self.nu*m*rd-(ip(N,N)-ip(N-2*self.nu*y,N-2*self.nu*y)-4*self.nu**2*m*beta*c)),'div':float(np.max(abs(np.sum(self.k*u,axis=0))))}
        edge=float(np.sum(abs(u)**2*self.s**2*(np.max(abs(self.k),axis=0)>=int(self.n/3)-1))/max(J,1e-300))
        return f,e,rate,errors,edge,P
    def power(self,u,h=None):
        N=self.N(u);P=self.ip(self.s*u,N)
        return P if h is None else self.ip(self.s*h,N)+self.ip(self.s*u,self.DN(u,h))
    def clock(self,u,ell=.2,order=12):
        N=self.N(u);f=N-self.nu*self.s*u
        def integ(v,h=None):
            x,w=leggauss(order);total=0.
            for t,a in zip((x+1)*ell/2,w*ell/2):
                heat=np.exp(-self.nu*t*self.s);total+=a*self.power(heat*v,None if h is None else heat*h)
            return total
        phi=integ(u);C=integ(u,N);dphi=integ(u,f);boundary=self.power(np.exp(-self.nu*ell*self.s)*u)-self.power(u)
        eps=1e-5;fd=(integ(u+eps*f)-integ(u-eps*f))/(2*eps)
        return {'ell':ell,'order':order,'phi':phi,'C':C,'boundary':boundary,'identity_error':abs(dphi-boundary-C),'fd_error':abs(fd-dphi)}

def run(n,nu,seed,sign,T,dt,clock=False):
    m=NS(n,nu);u=m.initial(seed,sign);a=m.diag(u);initial=a[1].copy();P0=a[5];ledger=np.zeros(4);ipower=0.;errors={k:0. for k in a[3]};edge=0.;steps=round(T/dt);dt=T/steps
    c=m.clock(u) if clock else None
    for j in range(steps):
        a=m.diag(u);b=m.diag(u+dt*a[0]/2);d=m.diag(u+dt*b[0]/2);e=m.diag(u+dt*d[0])
        for s in (a,b,d,e):
            for k,v in s[3].items():errors[k]=max(errors[k],v)
            edge=max(edge,s[4])
        u=m.proj(u+dt*(a[0]+2*b[0]+2*d[0]+e[0])/6)
        ledger+=dt*(a[2]+2*b[2]+2*d[2]+e[2])/6
        ipower+=dt*(a[5]+2*b[5]+2*d[5]+e[5])/6
    end=m.diag(u);edge=max(edge,end[4])
    for k,v in end[3].items():errors[k]=max(errors[k],v)
    out=dict(n=n,nu=nu,seed=seed,sign=sign,T=T,dt=dt,initial=initial.tolist(),end=end[1].tolist(),P0=P0,integrated_P=ipower,ledger_error=abs(end[1]-initial-ledger).tolist(),max_errors=errors,edge_fraction=edge,clock=c)
    print(json.dumps(out),flush=True);return out

if __name__=='__main__':
    configs=[(24,.02,711,1,.04,.004,True),(24,.02,711,-1,.04,.004,False),(24,.002,712,1,.04,.004,False),(36,.002,712,1,.04,.004,False),(36,.002,712,1,.04,.002,False),(24,.01,713,1,.04,.004,False),(36,.01,713,1,.04,.004,False)]
    rows=[run(*c) for c in configs]
    with open(sys.argv[1] if len(sys.argv)>1 else 'results.json','w') as f:json.dump({'scope':'finite dealiased Fourier-Galerkin RK4, periodic torus; not certified continuum','columns':['E','Z','rho','high_Gram'],'rows':rows},f,indent=2)
