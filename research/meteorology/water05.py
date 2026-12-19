"""WATER-05: research moist Boussinesq box, staircase terrain, open x scalar
boundaries and prescribed matched x air flux, impermeable other air faces.
Finite-volume upwind advection, graph pressure projection, first-order time,
constant reference density, linear dry static enthalpy, WATER-02 closure.
Not operational atmosphere, no prognostic density, Coriolis or real forcing.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import factorized
import json,sys
from pathlib import Path
try:
    from water02 import microphysics,saturation,CP,LV,LF,T0,V,L,I,R,S
except ImportError:
    from DRNAS_meteo_water02 import microphysics,saturation,CP,LV,LF,T0,V,L,I,R,S
G=9.81
FALL=np.array([0,0,.2,5,1.,0.]); W=np.array([LV,0,-LF,0,-LF,CP])

class Grid:
    def __init__(self,n,height,U):
        self.shape=(2*n,n//2,n); self.dx=np.array([12000,3000,3000])/self.shape
        X,Y,Z=np.meshgrid(*[(np.arange(m)+.5)*d for m,d in zip(self.shape,self.dx)],indexing='ij')
        h=height*np.sin(np.pi*X[:,:,0]/12000)**6*(.85+.15*np.cos(2*np.pi*Y[:,:,0]/3000))
        self.mask=Z>h[:,:,None]; self.z=Z[self.mask]; self.x=X[self.mask]; self.y=Y[self.mask]; self.N=self.z.size; self.vol=np.prod(self.dx); self.U=U
        ids=np.full(self.shape,-1);ids[self.mask]=np.arange(self.N); self.ids=ids
        pp=[];qq=[];aa=[]
        for a in range(3):
            sl=[slice(None)]*3;sr=sl.copy();sl[a]=slice(None,-1);sr[a]=slice(1,None)
            p=ids[tuple(sl)];q=ids[tuple(sr)];ok=(p>=0)&(q>=0);pp.extend(p[ok]);qq.extend(q[ok]);aa.extend(np.full(ok.sum(),a))
        self.p=np.array(pp);self.q=np.array(qq);self.a=np.array(aa);self.inv=1/self.dx[self.a]; self.M=len(pp)
        ii=np.arange(self.M);self.B=sp.csr_matrix((np.r_[self.inv,-self.inv],(np.r_[self.p,self.q],np.r_[ii,ii])),shape=(self.N,self.M))
        self.BT=self.B.T.tocsr();self.solve=factorized((self.B@self.BT)[1:,1:].tocsc())
        self.left=ids[0][ids[0]>=0];self.right=ids[-1][ids[-1]>=0]; assert len(self.left)==len(self.right)
        self.top=ids[:,:,-1].ravel(); self.bottom=ids[np.arange(self.shape[0])[:,None],np.arange(self.shape[1])[None,:],self.mask.argmax(axis=2)].ravel()
        self.bd=np.zeros(self.N);self.bd[self.left]-=U/self.dx[0];self.bd[self.right]+=U/self.dx[0]
        self.f0=self.project(np.where(self.a==0,U,0.))
        self.vmask=[self.a==a for a in range(3)]
    def project(self,f):
        d=self.B@f+self.bd; p=np.r_[0.,self.solve(d[1:])];return f-self.BT@p
    def velocity(self,f):
        v=np.zeros((3,self.N));
        for a,m in enumerate(self.vmask):
            v[a]=.5*(np.bincount(self.p[m],weights=f[m],minlength=self.N)+np.bincount(self.q[m],weights=f[m],minlength=self.N))
        v[0,self.left]+=self.U/2;v[0,self.right]+=self.U/2;return v
    def transport(self,x,f,left,top,fall,dt):
        # x shape (components,cells); left/top boundary state. All fluxes in concentration/s.
        speed=f[None,:]-fall[:,None]*(self.a==2)[None,:]; F=speed*np.where(speed>=0,x[:,self.p],x[:,self.q]);d=-(self.B@F.T).T
        fi=self.U/self.dx[0]*left;fo=self.U/self.dx[0]*x[:,self.right]; ti=fall[:,None]/self.dx[2]*top;bo=fall[:,None]/self.dx[2]*x[:,self.bottom]
        d[:,self.left]+=fi;d[:,self.right]-=fo;d[:,self.top]+=ti;d[:,self.bottom]-=bo
        return x+dt*d,dt*(fi.sum(1)+ti.sum(1)-fo.sum(1)-bo.sum(1)),dt*bo.sum(1)*self.dx[2]/len(self.bottom)
    def momentum(self,f,b,dt):
        u=self.velocity(f); inlet=np.zeros((3,len(self.left)));inlet[0]=self.U
        adv,_,_=self.transport(u,f,inlet,np.zeros((3,len(self.top))),np.zeros(3),dt)
        diff=(self.B@(self.BT@u.T)).T
        acc=(adv-u)/dt-30.*diff;acc[2]+=b
        a=self.a; return self.project(f+dt*.5*(acc[a,self.p]+acc[a,self.q]))
    def index(self,f,h=.002):
        u=self.velocity(f);u[0]-=self.U;field=np.zeros((3,*self.shape));field[:,self.mask]=u
        # Open-domain diagnostic only: window x,y,z and remove mean. k in km^-1.
        win=np.prod(np.meshgrid(*[np.sin(np.pi*(np.arange(n)+.5)/n)**2 for n in self.shape],indexing='ij'),axis=0);field*=win;field-=field.mean(axis=(1,2,3),keepdims=True)
        spec=np.sum(abs(np.fft.fftn(field,axes=(1,2,3)))**2,axis=0)/(2*np.prod(self.shape)**2)
        r=np.sqrt(sum(t*t for t in np.meshgrid(*[2*np.pi*np.fft.fftfreq(n,d/1000) for n,d in zip(self.shape,self.dx)],indexing='ij')));E=spec.sum();C=(spec*r).sum()
        if C<=h:return 0.,float(E),float(C)
        lo=0.;hi=1.
        def H(k):return (spec*r**3/(r*r+k*k+1e-300)).sum()
        while H(hi)>h:hi*=2
        for _ in range(45):
            mid=(lo+hi)/2
            if H(mid)>h:lo=mid
            else:hi=mid
        return float(E*(lo+hi)/2),float(E),float(C)

def parameters(seed):
    rng=np.random.default_rng(seed)
    return dict(seed=seed,height=float(rng.uniform(300,750)),U=float(rng.uniform(7,15)),Tsurf=float(rng.uniform(272,280)),RH=float(rng.uniform(.78,1.02)),imported=float(rng.uniform(0,.00022)),lapse=float(rng.uniform(.0045,.0065)),blob=float(rng.uniform(.02,.16)))

def run(case,n,dt,mode,end=900.):
    g=Grid(n,case['height'],case['U']); rho=1.; tref=case['Tsurf']-case['lapse']*g.z
    def environment(z):
        t=case['Tsurf']-case['lapse']*z; c=np.zeros((5,len(z)));c[V]=case['RH']*saturation(t);return c,t
    c,T=environment(g.z); c[V]+=case['blob']*saturation(T)*np.exp(-((g.x-4000)/2200)**2-((g.z-1300)/650)**2-((g.y-1500)/1100)**2)
    th=T+G*g.z/CP-T0; X=np.vstack([c,th]);lc,lt=environment(g.z[g.left]);left=np.vstack([lc,lt+G*g.z[g.left]/CP-T0]);top=np.zeros((6,len(g.top)))
    if mode!='no_import':top[S]=case['imported'];top[R]=case['imported']*.35
    f=g.f0.copy();qref=environment(g.z)[0][V];m0=X[:5].sum();e0=W@X.sum(1);mnet=enet=0.;precip=np.zeros(6);mr=er=div=0.;peak=0.;Y0=g.index(f)[0]; Ymid=None
    for i in range(round(end/dt)):
        T=X[5]+T0-G*g.z/CP
        b=G*((T-tref)/tref+.61*(X[V]-qref)-X[1:5].sum(0))
        if mode!='fixed_flow':f=g.momentum(f,b if mode!='no_buoyancy' else np.zeros_like(b),dt)
        # conservative CFL subcycling with outgoing speeds bound
        ns=max(1,int(np.ceil(dt*2*(np.max(abs(f))/min(g.dx)*3+max(FALL)/g.dx[2])/.8)))
        for _ in range(ns):
            X,net,dep=g.transport(X,f,left,top,FALL,dt/ns);mnet+=net[:5].sum();enet+=W@net;precip+=dep
            if X[:5].min()<-1e-15:raise ArithmeticError('negative transport')
        T=X[5]+T0-G*g.z/CP;cc,tt=microphysics(X[:5],T,rho,dt);X=np.vstack([cc,tt+G*g.z/CP-T0])
        mr=max(mr,abs(X[:5].sum()-m0-mnet)/max(m0,1e-10));er=max(er,abs(W@X.sum(1)-e0-enet)/max(abs(e0),1));div=max(div,np.max(abs(g.B@f+g.bd)));peak=max(peak,g.velocity(f)[2].max())
        if i+1==round(end/dt/2):Ymid=g.index(f)[0]
    Y,E,C=g.index(f)
    assert mr<1e-10 and er<1e-9 and div<1e-10 and X[:5].min()>=0
    return dict(seed=case['seed'],n=n,dt=dt,mode=mode,precip_mm=float(precip[R]+precip[S]),snow_mm=float(precip[S]),rain_mm=float(precip[R]),peak_w=float(peak),Y0=Y0,Ymid=Ymid,Yfinal=Y,window_E=E,window_C=C,water_residual=float(mr),static_enthalpy_residual=float(er),divergence=float(div),min_water=float(X[:5].min()))

if __name__=='__main__':
    # Holdout plan frozen before simulation: seeds 52051..52056, no calibration,
    # reference 16-grid full vs 8-grid full / fixed-flow / no hydrometeor inflow.
    seeds=[52050] if '--smoke' in sys.argv else list(range(52051,52057))
    configs=[(8,15.,'full'),(8,15.,'fixed_flow'),(8,15.,'no_import'),(16,7.5,'full')] if '--smoke' not in sys.argv else [(8,15.,'full')]
    out=[]
    for seed in seeds:
        case=parameters(seed);runs=[]
        for n,dt,mode in configs:
            r=run(case,n,dt,mode);runs.append(r);print(json.dumps(r),flush=True)
        out.append(dict(case=case,runs=runs));
        with open(Path(__file__).resolve().parent / ('DRNAS_water05_'+('smoke' if '--smoke' in sys.argv else 'holdout')+'.json'),'w') as f:json.dump(out,f,indent=2)
