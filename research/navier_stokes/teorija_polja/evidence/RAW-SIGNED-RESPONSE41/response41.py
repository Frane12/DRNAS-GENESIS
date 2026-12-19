import numpy as np
import json,sys
from scipy.fft import fftn,ifftn

# Normalized T^3, full retained Fourier--Galerkin dynamics. Strict 3|k_i|<n.
class NS:
    def __init__(self,n,nu):
        self.n=n; self.nu=nu
        k=np.rint(np.fft.fftfreq(n)*n).astype(int)
        self.k=np.array(np.meshgrid(k,k,k,indexing='ij'))
        self.k2=np.sum(self.k*self.k,axis=0); self.mask=(3*np.max(abs(self.k),axis=0)<n)&(self.k2>0)
        self.low=self.mask&(np.max(abs(self.k),axis=0)<=2)
        self.inv=np.divide(1.,self.k2,out=np.zeros_like(self.k2,dtype=float),where=self.k2>0)
    def fft(self,x): return fftn(x,axes=(-3,-2,-1),norm='forward')
    def phys(self,x): return ifftn(x,axes=(-3,-2,-1),norm='forward').real
    def proj(self,x): return (x-self.k*(np.sum(self.k*x,axis=0)*self.inv))*self.mask
    def cross(self,a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def curl(self,a): return 1j*self.cross(self.k,a)
    def grad(self,a): return self.phys(1j*a[:,None]*self.k[None,:])
    def strain(self,a):
        m=self.grad(a);return (m+m.swapaxes(0,1))/2
    def N(self,a): return self.proj(self.fft(self.cross(self.phys(a),self.phys(self.curl(a)))))
    def inner(self,a,b): return float(np.vdot(a.ravel(),b.ravel()).real)
    def norm(self,a): return np.sqrt(max(self.inner(a,a),0.))
    def rhs(self,a,lo=False): return (self.N(a)-self.nu*self.k2*a)*(self.low if lo else 1)
    def residual(self,v): return (self.low.astype(int)-1)*self.N(v)
    def rk(self,x,h,lo=False):
        f=lambda z:self.rhs(z,lo); a=f(x);b=f(x+h*a/2);c=f(x+h*b/2);d=f(x+h*c)
        return x+h*(a+2*b+2*c+d)/6
    def adj(self,v,p):
        vp=self.phys(v); pp=self.phys(p); gv=self.grad(v); gp=self.grad(p)
        return self.proj(self.fft(np.einsum('j...,ij...->i...',vp,gp)-np.einsum('ji...,j...->i...',gv,pp)))-self.nu*self.k2*p
    def Q(self,v): return self.inner(self.k2*v,self.N(v))-self.nu*self.norm(self.k2*v)**2
    def goal(self,v):
        s=self.strain(v); s2=np.einsum('ik...,kj...->ij...',s,s)
        return self.proj(4j*np.sum(self.fft(s2)*self.k[None,:],axis=1))-2*self.nu*self.k2**2*v
    def nonlinear_correction(self,v,e):
        sv=self.strain(v); se=self.strain(e)
        cubic=-4*np.mean(np.einsum('ij...,jk...,ki...->...',sv,se,se))
        pe=self.inner(self.k2*e,self.N(e)); visc=-self.nu*self.norm(self.k2*e)**2
        return cubic+pe+visc
    def metrics(self,v,u):
        e=u-v; f=self.residual(v); m=self.norm(e)**2;b2=self.inner(e,self.k2*e);Ae=self.k2*e; F=self.rhs(u)-self.rhs(v,True)+self.nu*Ae
        q=self.Q(u);qv=self.Q(v);g=self.goal(v);linear=self.inner(g,e);rem=self.nonlinear_correction(v,e)
        # R64 with lambda=1, on mean-zero retained space. Equality uses full retained f.
        lam=1.;L=self.k2+lam
        left=-self.nu*b2-self.inner(e,f)
        right=self.nu*lam*m+self.norm(f/np.sqrt(L))**2/(4*self.nu)-self.nu*self.norm(np.sqrt(L)*e+f/(2*self.nu*np.sqrt(L)))**2
        r59=0.
        if m>1e-22:
            rho=b2/m;R=Ae-rho*e;et=F-self.nu*Ae
            direct=(2*self.inner(Ae,et)-2*rho*self.inner(e,et))/m
            reduced=2*(self.inner(R,F)-self.nu*self.norm(R)**2)/m
            r59=abs(direct-reduced)/max(1.,abs(direct),abs(reduced))
        return dict(q=q,qv=qv,linear=linear,rem=rem,a=np.sqrt(m),b=np.sqrt(max(b2,0)),d=self.norm(Ae),r59=r59,r64=abs(left-right),r67=abs(q-qv-linear-rem),g_norm=self.norm(g),f_norm=self.norm(f))
    def tube(self,vs,vr,dt):
        # Reference-only sampled coefficient caps, not interval arithmetic.
        from scipy.special import exprel
        vals=[0.]; dualwins=0
        for j in range(1,len(vs)):
            vm=(vs[j]+vs[j-1])/2+dt*(vr[j-1]-vr[j])/8
            states=[vs[j-1],vm,vs[j]]
            gg=max(float(np.max(np.sqrt(np.sum(self.strain(v)**2,axis=(0,1))))) for v in states)
            fs=[self.residual(v) for v in states];r0=max(self.norm(f) for f in fs); a=vals[-1]; h=(gg-self.nu)*dt
            direct=a*np.exp(h)+r0*dt*exprel(h);best=direct
            for lam in (0.,1.,4.,16.,64.,256.):
                L=self.k2+lam; inv=np.divide(1.,np.sqrt(L),out=np.zeros_like(L,dtype=float),where=L>0)
                r2=max(self.norm(f*inv)**2 for f in fs);h=2*(gg+self.nu*lam)*dt
                cand=np.sqrt(a*a*np.exp(h)+dt*r2/(2*self.nu)*exprel(h));best=min(best,cand)
            dualwins+=int(best<direct);vals.append(max(a,best))
        return vals,dualwins
    def adjoint_integral(self,vs,us,vr,ur,dt,end,tube):
        p=self.goal(vs[end]); If=In=Ib=It=0.
        def stage(v,u,p,ab):
            e=u-v;f=self.residual(v)
            # Exact signed nonlinear correction and sampled Frobenius upper cap.
            sp=self.strain(p); ephys=self.phys(e)
            inl=float(np.mean(np.einsum('i...,ij...,j...->...',ephys,sp,ephys)))
            cap=float(np.max(np.sqrt(np.sum(sp**2,axis=(0,1)))))*self.norm(e)**2
            return self.adj(v,p),-self.inner(p,f),inl,cap,float(np.max(np.sqrt(np.sum(sp**2,axis=(0,1)))))*ab*ab
        for j in range(end,0,-1):
            # Cubic Hermite midpoint, based only on the already integrated paths.
            vm=(vs[j]+vs[j-1])/2+dt*(vr[j-1]-vr[j])/8
            um=(us[j]+us[j-1])/2+dt*(ur[j-1]-ur[j])/8
            ab=tube[j];a=stage(vs[j],us[j],p,ab);b=stage(vm,um,p+dt*a[0]/2,ab);c=stage(vm,um,p+dt*b[0]/2,ab);d=stage(vs[j-1],us[j-1],p+dt*c[0],ab)
            p=p+dt*(a[0]+2*b[0]+2*c[0]+d[0])/6
            If+=dt*(a[1]+2*b[1]+2*c[1]+d[1])/6;In+=dt*(a[2]+2*b[2]+2*c[2]+d[2])/6;Ib+=dt*(a[3]+2*b[3]+2*c[3]+d[3])/6
            It+=dt*(a[4]+2*b[4]+2*c[4]+d[4])/6
        return If,In,Ib,It

def run(n,nu,dt,seed,amp,T=.12):
    s=NS(n,nu); rng=np.random.default_rng(seed)
    # Grid-independent initial Fourier coefficients on fixed common low support.
    a=np.zeros((3,n,n,n),complex)
    for i in range(-2,3):
      for j in range(-2,3):
       for k in range(-2,3):
        q=(i,j,k)
        if q<tuple(-z for z in q):
         z=rng.normal(size=3)+1j*rng.normal(size=3); a[:,i%n,j%n,k%n]=z; a[:,(-i)%n,(-j)%n,(-k)%n]=z.conj()
    u=s.proj(a)*s.low;u*=amp/s.norm(u);v=u.copy()
    steps=round(T/dt);vs=[v];us=[u];vr=[s.rhs(v,True)];ur=[s.rhs(u)]
    rows=[s.metrics(v,u)]
    for j in range(steps):
        u=s.rk(u,dt);v=s.rk(v,dt,True);us.append(u);vs.append(v);vr.append(s.rhs(v,True));ur.append(s.rhs(u));rows.append(s.metrics(v,u))
    # Two predeclared goal times; independent of observed sign of Q.
    checks=[];tube,dualwins=s.tube(vs,vr,dt)
    for j in [steps//2,steps]:
        r=rows[j];If,In,Ib,It=s.adjoint_integral(vs,us,vr,ur,dt,j,tube)
        # Same terminal remainder on both routes (oracle diagnostic). No certification.
        base=r['g_norm']*r['a'];signed=If+Ib
        # Independent simple finite-mode bound on nonlinear terminal remainder, using actual endpoint norms.
        M=int(s.mask.sum()); b=r['b'];d=r['d'];sv=s.strain(vs[j]);g=float(np.max(np.sqrt(np.sum(sv**2,axis=(0,1)))))
        remcap=2*g*b*b/np.sqrt(6)+np.sqrt(M)*b**3/(3*np.sqrt(3))-nu*d*d
        checks.append(dict(t=j*dt,**r,If=If,In=In,Ib=Ib,r70=abs(r['linear']-If-In),base_linear=base,signed_linear=signed,base_upper=r['qv']+base+remcap,signed_upper=r['qv']+min(base,signed)+remcap,remcap=remcap,tube_a=tube[j],tube_base_linear=r["g_norm"]*tube[j],tube_signed_linear=If+It))
    out=dict(n=n,nu=nu,dt=dt,seed=seed,amp=amp,T=T,dualwins=dualwins,checks=checks,max_r59=max(r['r59'] for r in rows),max_r64=max(r['r64'] for r in rows),max_r67=max(r['r67'] for r in rows))
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    configs=[(16,.02,.004,4101,.6),(16,.02,.002,4101,.6),(20,.02,.004,4101,.6),(16,.005,.004,4102,1.2),(16,.005,.002,4102,1.2),(20,.005,.004,4102,1.2)]
    res=[run(*c) for c in configs]
    with open(sys.argv[1] if len(sys.argv)>1 else 'results.json','w') as f:json.dump(res,f,indent=2)
