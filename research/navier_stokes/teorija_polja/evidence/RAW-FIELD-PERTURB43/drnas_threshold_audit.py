import numpy as np, json
class Flow:
    def __init__(self,n,K,nu):
        self.n=n; self.K=K; self.nu=nu
        k=np.fft.fftfreq(n,1/n).round(); self.k=np.array(np.meshgrid(k,k,k,indexing='ij'))
        self.a=np.sum(self.k**2,axis=0); self.ainv=np.divide(1.,self.a,out=np.zeros_like(self.a),where=self.a!=0)
        self.mask=(np.max(np.abs(self.k),axis=0)<=K)&(self.a>0)
    def fft(self,x): return np.fft.fftn(x,axes=(-3,-2,-1),norm='forward')
    def phys(self,x): return np.fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real
    def proj(self,x): return x-self.k*(np.sum(self.k*x,axis=0)*self.ainv)
    def curl(self,x): return 1j*np.cross(self.k,x,axisa=0,axisb=0,axisc=0)
    def cross(self,u,v): return np.cross(u,v,axisa=0,axisb=0,axisc=0)
    def dot(self,u,v): return float(np.vdot(u,v).real)
    def force(self,u): return self.proj(self.fft(self.cross(self.phys(u),self.phys(self.curl(u)))))
    def rhs(self,u): return self.mask*self.force(u)-self.nu*self.a*u
    def step(self,u,h):
        a=self.rhs(u); b=self.rhs(u+h*a/2); c=self.rhs(u+h*b/2); d=self.rhs(u+h*c)
        return self.mask*self.proj(u+h*(a+2*b+2*c+d)/6)
    def initial(self,seed,phase=1,amp=1):
        n=self.n; rng=np.random.default_rng(seed)
        if seed==0:
            x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij'); v=np.array([np.sin(z),np.sin(x),np.sin(y)-phase*np.sin(x+y)])
            return self.mask*self.proj(self.fft(v))
        n0=12; k0=np.fft.fftfreq(n0,1/n0).round().astype(int)
        v0=self.fft(rng.standard_normal((3,n0,n0,n0)))
        v=np.zeros((3,n,n,n),complex)
        for i,x in enumerate(k0):
            for j,y in enumerate(k0):
                for l,z in enumerate(k0):
                    if 0<x*x+y*y+z*z<=9: v[:,x%n,y%n,z%n]=v0[:,i,j,l]
        v=self.proj(v)
        return phase*amp*v/np.sqrt(self.dot(v,v))
    def diag(self,u):
        a=self.a; nu=self.nu; m=self.dot(u,u); E=m/2; Au=a*u; Z=self.dot(u,Au)/2; rho=Z/E
        R=Au-rho*u; CR=(a-rho)*R; D=nu*self.dot(R,R)
        N=self.force(u); Ng=N*self.mask; h=Ng-nu*Au; P=self.dot(Au,N); F=P-D
        up=self.phys(u); w=self.phys(self.curl(u))
        def dp(d):
            dn=self.proj(self.fft(self.cross(self.phys(d),w)+self.cross(up,self.phys(self.curl(d)))))
            return self.dot(a*d,N)+self.dot(Au,dn)
        Pd=dp(h); Pv=dp(-nu*Au); cutoff=dp(Ng-N)
        Dd=2*nu*self.dot(CR,Ng)-2*nu**2*self.dot(R,a*R)
        grad=np.array([[self.phys(1j*self.k[j]*u[i]) for j in range(3)] for i in range(3)])
        S=(grad+grad.swapaxes(0,1))/2; Sw=np.einsum('ijxyz,jxyz->ixyz',S,w)
        stretch=float(np.mean(np.sum(Sw**2,axis=0)))
        pressure=self.fft(np.einsum('ijxyz,jixyz->xyz',grad,grad))*self.ainv
        hp=np.array([[self.phys(-self.k[i]*self.k[j]*pressure) for j in range(3)] for i in range(3)])
        press=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',w,hp,w)))
        Pg=float(np.mean(np.sum(w*Sw,axis=0)))
        K=2*nu*self.dot(CR,Ng); V=2*nu**2*self.dot(R,a*R)
        return dict(E=E,Z=Z,rho=rho,P=P,D=D,F=F,rhodot=F/E,Zdot=P-nu*self.dot(Au,Au),Fdot=Pd-Dd,stretch=stretch,pressure=press,Pvisc=Pv,transfer=K,variance_visc=V,cutoff=cutoff,pressure_defect=Pd-(stretch-press+Pv+cutoff),P_defect=P-Pg,D_defect=D-nu*(self.dot(Au,Au)-2*Z**2/E),full_tail=np.sqrt(self.dot(N-Ng,N-Ng)),div=float(np.max(np.abs(np.sum(self.k*u,axis=0)))))

def run(n,K,seed,sign,nu,T,dt,amp=1):
    f=Flow(n,K,nu); u=f.initial(seed,sign,amp); steps=round(T/dt); out=[]
    for i in range(steps+1):
        if i%2==0 or i==steps:
            d=f.diag(u); d['t']=i*dt; out.append(d)
        if i<steps: u=f.step(u,dt)
    crossings=[]
    for x,y in zip(out,out[1:]):
        if x['F']*y['F']<0:
            crossings.append(dict(lo=x['t'],hi=y['t'],F0=x['F'],F1=y['F'],Fdot0=x['Fdot'],Fdot1=y['Fdot'],pressure0=x['pressure'],stretch0=x['stretch'],Pvisc0=x['Pvisc'],transfer0=x['transfer'],variance_visc0=x['variance_visc'],cutoff0=x['cutoff']))
    errs=[]
    for i in range(2,len(out)-2):
        hh=out[i+1]['t']-out[i]['t']; der=(out[i-2]['F']-8*out[i-1]['F']+8*out[i+1]['F']-out[i+2]['F'])/(12*hh)
        errs.append(abs(der-out[i]['Fdot']))
    return dict(n=n,K=K,seed=seed,sign=sign,nu=nu,T=T,dt=dt,amp=amp,initial=out[0],final=out[-1],crossings=crossings,max_pressure_defect=max(abs(d['pressure_defect']) for d in out),max_P_defect=max(abs(d['P_defect']) for d in out),max_D_defect=max(abs(d['D_defect']) for d in out),max_Fdot_fd_defect=max(errs,default=None),samples=out)

if __name__=='__main__':
    cases=[(20,4,0,1,.60,.20,.005,1),(20,4,0,1,.60,.20,.0025,1),(28,6,0,1,.60,.20,.005,1),(20,4,141241,1,.02,.16,.005,1.3),(20,4,141241,-1,.02,.16,.005,1.3),(20,4,141242,1,.005,.16,.005,1.3),(20,4,141243,1,.005,.16,.005,1.3),(20,4,141241,1,.02,.04,.0025,1.3),(28,6,141241,1,.02,.04,.0025,1.3),(28,6,141241,1,.02,.04,.00125,1.3)]
    results=[]
    for c in cases:
        d=run(*c); results.append(d); print(json.dumps({k:v for k,v in d.items() if k not in ('samples','initial','final')}|{'F0':d['initial']['F'],'Fend':d['final']['F'],'rho0':d['initial']['rho'],'rhoend':d['final']['rho'],'Z0':d['initial']['Z'],'Zend':d['final']['Z']}),flush=True)
    with open('drnas_threshold_audit.json','w') as f: json.dump(results,f,indent=2)
