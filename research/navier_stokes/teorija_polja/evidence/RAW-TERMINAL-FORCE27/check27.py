import json, math
from pathlib import Path
import numpy as np
from scipy.fft import fftn, ifftn
CUTS=np.array([2.,4.,8.,16.,32.,64.]); NU=.02; T=.05
AX=(-3,-2,-1)
def cross(a,b):
    return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
def phi(q):
    q=np.asarray(q); disc=np.sqrt((q-.5)**2+4*q)
    x=np.where(q<.5,(.5-q+disc)/(2*q),2/(disc+q-.5))
    return x/np.sqrt(1+x)*np.exp(-q*x)
class NS:
    def __init__(self,n):
        self.n=n; k=np.fft.fftfreq(n,1/n);self.k=np.stack(np.meshgrid(k,k,k,indexing='ij')); self.s=np.sum(self.k**2,axis=0);self.r=np.sqrt(self.s);self.mask=np.all(3*np.abs(self.k)<n,axis=0);self.inv=np.divide(1,self.s,out=np.zeros_like(self.s),where=self.s>0);self.w=self.s[None,...]**1.5/(self.s[None,...]+CUTS[:,None,None,None]**2)
        self.x,self.y,self.z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
    def fft(self,x): return fftn(x,axes=AX,norm='forward')
    def phys(self,x): return ifftn(x,axes=AX,norm='forward').real
    def proj(self,u):return (u-self.k*np.sum(self.k*u,axis=0)*self.inv)*self.mask
    def initial(self,seed):
        if abs(seed)>1:
            src=NS(16);rng=np.random.default_rng(seed);v=src.proj(src.fft(rng.normal(size=src.k.shape)))*np.exp(-src.s/7)*(src.s<=9)*(src.s>0)
            q=np.zeros_like(self.k,dtype=complex)
            for i,j,l in np.argwhere(src.s<=9):
                k0,k1,k2=src.k[:,i,j,l].astype(int);q[:,k0%self.n,k1%self.n,k2%self.n]=v[:,i,j,l]
            return q*np.sqrt(2/np.sum(abs(q)**2))
        x,y,z=self.x,self.y,self.z
        return self.proj(self.fft(np.array([-np.sin(y)+.15*np.cos(z),np.sin(x)+.105*np.cos(z),2.5*(np.cos(2*x)+np.cos(2*y))+seed*6*np.cos(x)*np.cos(y)])))
    def N(self,u):return self.proj(self.fft(cross(self.phys(u),self.phys(1j*cross(self.k,u)))))
    def stage(self,u,t):
        N=self.N(u); tau=max(T-t,0);weight=self.w*np.exp(-2*NU*tau*self.s); uu=np.sum(abs(u)**2,axis=0); nn=np.sum(abs(N)**2,axis=0);un=np.sum((u.conj()*N).real,axis=0)
        U=np.sqrt(np.sum(weight*uu,axis=(1,2,3))); V=np.sqrt(np.sum(weight*nn,axis=(1,2,3))); F=np.sum(weight*un,axis=(1,2,3)); proj=F/U
        ncrit=math.sqrt(float(np.sum(nn*np.divide(1,self.r,out=np.zeros_like(self.r),where=self.r>0))));D=float(np.sum(self.s*uu)); E=float(uu.sum()/2)
        edge=float(np.sum(uu*self.s**2*(np.max(abs(self.k),axis=0)>=int(self.n/3)-1))/max(np.sum(uu*self.s**2),1e-300))
        if tau>1e-14:
            q=NU*tau*CUTS**2; kap=CUTS*phi(q); simple=np.minimum(1/np.sqrt(2*math.e*NU*tau),1/(math.e*NU*tau*CUTS));
            assert np.all(V<=kap*ncrit+1e-12); assert np.all(kap<=simple+1e-12)
        else: kap=np.full_like(CUTS,np.inf);simple=kap.copy()
        assert np.all(abs(proj)<=V+1e-12)
        return N-NU*self.s*u,dict(U=U,V=V,F=F,proj=proj,ncrit=ncrit,D=D,E=E,edge=edge,kap=kap,simple=simple,div=float(np.max(abs(np.sum(self.k*u,axis=0)))))
def run(n,dt,seed):
    m=NS(n); u=m.initial(seed);steps=round(T/dt); dt=T/steps
    integ=np.zeros((4,len(CUTS)));budget=0.;rows=[];maxedge=0.;maxdiv=0.;checks=0;worst=0.;rat=[];force_rat=[];align=[]; maxdef=0.; maxe=0.; E0=None;U0=None
    for j in range(steps+1):
        t=j*dt; a,r=m.stage(u,t);U=r['U'];E=r['E']
        if j==0: U0=U.copy();E0=E
        maxdef=max(maxdef,float(np.max(abs(U-U0-integ[0]))));maxe=max(maxe,abs(E-E0+NU*budget));maxedge=max(maxedge,r['edge']);maxdiv=max(maxdiv,r['div'])
        rows.append(dict(t=t,U=U.tolist(),E=E,D=r['D'],ncrit=r['ncrit'],proj=r['proj'].tolist(),V=r['V'].tolist(),I=integ[0].tolist(),Ipos=integ[1].tolist(),Iabs=integ[2].tolist(),Iforce=integ[3].tolist()))
        if j==steps:break
        b,r2=m.stage(u+.5*dt*a,t+.5*dt); c,r3=m.stage(u+.5*dt*b,t+.5*dt); d,r4=m.stage(u+dt*c,t+dt)
        for rr,fac in [(r,1),(r2,2),(r3,2),(r4,1)]:
            pp=rr['proj']; vv=rr['V'];integ+=dt*fac/6*np.array([pp,np.maximum(pp,0),abs(pp),vv]); budget+=dt*fac/6*rr['D'];
            if np.all(np.isfinite(rr['kap'])):
                checks+=len(CUTS);worst=max(worst,float(np.max(vv/(rr['kap']*rr['ncrit']+1e-300))));rat.extend((rr['kap']/rr['simple']).tolist());force_rat.extend((vv/(rr['kap']*rr['ncrit']+1e-300)).tolist());align.extend((abs(pp)/(vv+1e-300)).tolist())
        u=m.proj(u+dt*(a+2*b+2*c+d)/6)
    return dict(n=n,dt=dt,seed=seed,steps=steps,kernel_checks=checks,ledger_max=maxdef,energy_ledger_max=maxe,max_Q_edge=maxedge,max_div=maxdiv,max_filtered_force_over_cap=worst,kernel_over_simple_min=float(np.min(rat)),kernel_over_simple_median=float(np.median(rat)),force_over_cap_median=float(np.median(force_rat)),alignment_abs_median=float(np.median(align)),rows=rows)
def scalar():
    q=np.geomspace(1e-8,1e8,2000);p=phi(q);s=np.minimum(1/np.sqrt(2*math.e*q),1/(math.e*q)); assert np.all(p<=s*(1+1e-13));x=np.geomspace(1e-9,1e9,1000);f=x[None,:]/np.sqrt(1+x[None,:])*np.exp(-q[:,None]*x[None,:]);assert np.all(f.max(axis=1)<=p*(1+1e-13));return dict(q_count=len(q),x_count=len(x),max_sample_over_exact=float(np.max(f.max(axis=1)/p)),min_exact_over_simple=float(np.min(p/s)))
if __name__=='__main__':
    cases=[(24,.005,1),(24,.005,-1),(32,.005,1),(32,.005,-1),(32,.0025,1),(32,.0025,-1),(24,.005,41628),(32,.005,41628)]
    out=dict(cuts=CUTS.tolist(),nu=NU,T=T,scalar=scalar(),cases=[])
    for n,dt,seed in cases:
        v=run(n,dt,seed);out['cases'].append(v);print({k:v[k] for k in ('n','dt','seed','kernel_checks','ledger_max','energy_ledger_max','max_Q_edge','max_filtered_force_over_cap','force_over_cap_median','alignment_abs_median')},flush=True)
        Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2))
