import json, math
from pathlib import Path
import numpy as np
from scipy.fft import fftn, ifftn

# Normalized periodic Fourier-Galerkin checks. No R3 continuum enclosure.
CUTS=np.array([4.,8.,16.,32.,64.,128.]); NU=.02; T=.2
AX=(-3,-2,-1)
def cross(a,b):
    return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
class NS:
    def __init__(self,n):
        self.n=n; k=np.fft.fftfreq(n,1/n);self.k=np.stack(np.meshgrid(k,k,k,indexing='ij')); self.s=np.sum(self.k**2,axis=0);self.mask=np.all(3*np.abs(self.k)<n,axis=0);self.inv=np.divide(1,self.s,out=np.zeros_like(self.s),where=self.s>0);self.w=self.s[None,...]**1.5/(self.s[None,...]+CUTS[:,None,None,None]**2)
        self.x,self.y,self.z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
    def fft(self,x): return fftn(x,axes=AX,norm='forward')
    def phys(self,x): return ifftn(x,axes=AX,norm='forward').real
    def proj(self,u):return (u-self.k*np.sum(self.k*u,axis=0)*self.inv)*self.mask
    def initial(self,sign):
        if abs(sign)>1:
            rng=np.random.default_rng(abs(sign)); q=np.zeros_like(self.k,dtype=complex)
            # Fixed 16^3 seed polynomial embedded unchanged on all grids.
            src=NS(16); v=src.proj(src.fft(rng.normal(size=src.k.shape)))*np.exp(-src.s/9)*(src.s<=16)*(src.s>0)
            for i,j,l in np.argwhere(src.s<=16):
                k0,k1,k2=src.k[:,i,j,l].astype(int);q[:,k0%self.n,k1%self.n,k2%self.n]=v[:,i,j,l]
            return q*np.sqrt(2/np.sum(abs(q)**2))
        x,y,z=self.x,self.y,self.z
        u=np.array([-np.sin(y)+.15*np.cos(z),np.sin(x)+.105*np.cos(z),2.5*(np.cos(2*x)+np.cos(2*y))+sign*6*np.cos(x)*np.cos(y)])
        return self.proj(self.fft(u))
    def N(self,u):return self.proj(self.fft(cross(self.phys(u),self.phys(1j*cross(self.k,u)))))
    def energy(self,u):return np.sum(abs(u)**2,axis=0)/2
    def stage(self,u,t):
        N=self.N(u); work=np.sum((u.conj()*N).real,axis=0)
        F=np.sum(self.w*np.exp(-2*NU*(T-t)*self.s)*work,axis=(1,2,3)); return N-NU*self.s*u,F
    def diag(self,u,t):
        e=self.energy(u); tau=T-t; H=np.sum(self.w*np.exp(-2*NU*tau*self.s)*e,axis=(1,2,3)); E=float(e.sum()); D=float(2*np.sum(self.s*e)); edge=float(np.sum(e*self.s**2*(np.max(abs(self.k),axis=0)>=int(self.n/3)-1))/max(np.sum(e*self.s**2),1e-300)); return H,E,D,edge

def run(n,dt,sign):
    m=NS(n); u=m.initial(sign); count=round(T/dt); dt=T/count; H0,E0,D0,edge0=m.diag(u,0); I=np.zeros(len(CUTS)); absI=I.copy(); rows=[]; maxdef=0.; energydef=0.; maxedge=edge0
    for j in range(count+1):
        t=j*dt;H,E,D,edge=m.diag(u,t);maxedge=max(maxedge,edge);maxdef=max(maxdef,float(np.max(abs(H-H0-I)))); rows.append((t,H.copy(),E,D,I.copy(),absI.copy()))
        if j==count: break
        a,f1=m.stage(u,t);b,f2=m.stage(u+.5*dt*a,t+.5*dt);c,f3=m.stage(u+.5*dt*b,t+.5*dt);d,f4=m.stage(u+dt*c,t+dt);u=m.proj(u+dt*(a+2*b+2*c+d)/6); fs=np.array([f1,f2,f3,f4]); coeff=np.array([1,2,2,1])[:,None];I+=dt*np.sum(fs*coeff,axis=0)/6;absI+=dt*np.sum(abs(fs)*coeff,axis=0)/6
    bounds=0;worst=0.;ratios=[];sel=[];signed_to_abs=[]
    for t,H,E,D,I,absI in rows[:-1]:
        tau=T-t; capE=E*(3/(4*math.e*NU*tau))**1.5/CUTS**2; capD=.5*D*(1/(4*math.e*NU*tau))**.5/CUTS**2; cap=np.minimum(capE,capD);tol=1e-12
        assert np.all(H<=cap+tol); assert np.all(abs(H-H0)<=np.maximum(cap,H0)+tol);worst=max(worst,float(np.max(H/cap)));bounds+=len(CUTS);ratios.extend((capD/capE).tolist());mask=absI>1e-12;signed_to_abs.extend((abs(I[mask])/absI[mask]).tolist())
    for delta in [.025,.05,.075]:
        avail=[r for r in rows if T-2*delta-1e-12<=r[0]<=T-delta+1e-12];best=min(avail,key=lambda r:r[3]); t,H,E,D,I,absI=best; sel.append(dict(delta=delta,a=t,D=D,heat=H.tolist(),recent=(rows[-1][1]-H).tolist()))
    return dict(n=n,dt=dt,sign=sign,max_ledger_defect=maxdef,max_Q_edge=maxedge,bound_checks=bounds,max_heat_cap_ratio=worst,median_D_cap_over_E_cap=float(np.median(ratios)),median_signed_over_absolute=float(np.median(signed_to_abs)),min_signed_over_absolute=float(min(signed_to_abs)),E0=E0,ET=rows[-1][2],H0=H0.tolist(),HT=rows[-1][1].tolist(),I_T=rows[-1][4].tolist(),absI_T=rows[-1][5].tolist(),selected=sel)

if __name__=='__main__':
    cases=[]
    p=Path(__file__).with_name('result.json')
    for n,dt,sign in [(n,dt,s) for n,dt in [(24,.005),(32,.005),(32,.0025)] for s in [1,-1]]+[(n,.0025,s) for n in [32,48] for s in [41626,41627]]:
        v=run(n,dt,sign);cases.append(v);print(n,dt,sign,'defect',v['max_ledger_defect'],'edge',v['max_Q_edge'],'K8 recent',v['selected'][1]['recent'][1],flush=True)
        p.write_text(json.dumps(dict(cuts=CUTS.tolist(),nu=NU,T=T,cases=cases),indent=2))
