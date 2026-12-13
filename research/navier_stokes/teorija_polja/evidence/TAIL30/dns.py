"""Full 3D incompressible periodic pseudo-spectral DNS, RK4, strict 2/3 dealiasing.
No closure model. Length 2pi, E=mean(|u|^2)/2, Fourier normalization forward.
Run: OPENBLAS_NUM_THREADS=1 python dns.py [--stage survey|time|all]
"""
import numpy as np
from scipy.fft import rfftn, irfftn, fftfreq, rfftfreq
from pathlib import Path
import json, csv, argparse, time
ROOT=Path(__file__).parent
RHO=1/16; M=4; K=2*M

def cross(a,b):
    return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))

def random_modes(seed, kind='iso'):
    rng=np.random.default_rng(seed); modes={}
    for (lo,hi),cnt,e in [((1,3),18,.40),((4,7),40,.25),((9,13),80,.35)]:
        cand=[]
        for x in range(-hi,hi+1):
            for y in range(-hi,hi+1):
                for z in range(-hi,hi+1):
                    if (x,y,z)<=(0,0,0): continue
                    k2=x*x+y*y+z*z
                    if lo*lo<=k2<=hi*hi and (kind!='aniso' or abs(z)*2<=max(abs(x),abs(y))+1): cand.append((x,y,z))
        subset=rng.choice(len(cand),size=min(cnt,len(cand)),replace=False)
        block={}
        for j in subset:
            k=cand[j]; a=np.asarray(k,dtype=float); a/=np.linalg.norm(a)
            v=rng.normal(size=3)+1j*rng.normal(size=3); v-=a*np.dot(a,v)
            if kind=='helical': v=(v+1j*np.cross(a,v))/2
            block[k]=v
        scale=np.sqrt(e/sum(np.vdot(v,v).real for v in block.values()))
        for k,v in block.items(): modes[k]=v*scale; modes[tuple(-x for x in k)]=v.conj()*scale
    return modes

def perturb_modes(seed=987,eps=.03):
    # SHARP26 algebra also holds at m=4; add truly 3D, solenoidal broadband noise.
    modes={}
    for k,v in [((2,2,0),(1,-1,0)),((3,0,0),(0,0,1)),((5,2,0),(0,0,1)),((0,20,0),(0,0,1))]:
        modes[k]=-0.5j*np.array(v); modes[tuple(-x for x in k)]=modes[k].conj()
    for k,v in random_modes(seed).items(): modes[k]=modes.get(k,0)+eps*v
    return modes

class DNS:
    def __init__(self,n,nu):
        self.n=n; self.nu=nu; self.c=(n-1)//3
        kx=fftfreq(n,1/n).round()[:,None,None]; ky=fftfreq(n,1/n).round()[None,:,None]; kz=rfftfreq(n,1/n).round()[None,None,:]
        self.k=(kx,ky,kz); self.k2=kx*kx+ky*ky+kz*kz
        self.mask=(abs(kx)<=self.c)&(abs(ky)<=self.c)&(abs(kz)<=self.c)
        self.inv=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
        w=np.full(n//2+1,2.); w[0]=1; w[-1]=1 if n%2==0 else 2; self.weights=w[None,None,:]
        self.W=np.clip((self.k2/K**2-1)/3,0,1)
        self.Us=(self.k2>=M*M).astype(float); self.Ug=np.clip((self.k2/M**2-1)/3,0,1)
        self.Vs=self.W-RHO*self.Us; self.Vg=self.W-RHO*self.Ug
        self.Rg=(self.k2-19/16*K*K)*self.Vg
        self.edge=(np.maximum(np.maximum(abs(kx),abs(ky)),abs(kz))>=self.c-2)&self.mask
        assert np.min(self.Rg)>=-1e-12
    def proj(self,u):
        k=self.k; a=(k[0]*u[0]+k[1]*u[1]+k[2]*u[2])*self.inv
        return (u-np.stack((k[0]*a,k[1]*a,k[2]*a)))*self.mask
    def init(self,modes):
        n=self.n; u=np.zeros((3,n,n,n//2+1),complex)
        for (x,y,z),v in modes.items():
            if z>=0:
                assert max(abs(x),abs(y),abs(z))<=self.c,(n,x,y,z)
                u[:,x%n,y%n,z]=v
        return self.proj(u)
    def nonlinear(self,u):
        kx,ky,kz=self.k
        omega=1j*np.stack((ky*u[2]-kz*u[1],kz*u[0]-kx*u[2],kx*u[1]-ky*u[0]))
        v=irfftn(u,s=(self.n,)*3,axes=(-3,-2,-1),norm='forward',workers=2)
        w=irfftn(omega,s=(self.n,)*3,axes=(-3,-2,-1),norm='forward',workers=2)
        f=rfftn(cross(v,w),axes=(-3,-2,-1),norm='forward',workers=2)
        return self.proj(f)
    def pow(self,u): return np.sum(abs(u)**2,axis=0)*self.weights
    def rhs(self,u): return self.nonlinear(u)-self.nu*self.k2*u
    def step(self,u,dt):
        a=self.rhs(u); u2=u+dt*a/2; b=self.rhs(u2); u3=u+dt*b/2; c=self.rhs(u3); u4=u+dt*c; d=self.rhs(u4)
        D=lambda z: self.nu*np.sum(self.k2*self.pow(z))
        dissip=dt*(D(u)+2*D(u2)+2*D(u3)+D(u4))/6
        return self.proj(u+dt*(a+2*b+2*c+d)/6),dissip
    def diag(self,u):
        N=self.nonlinear(u); p=self.pow(u); work=np.sum((u.conj()*N).real,axis=0)*self.weights
        S=lambda a:float(np.sum(a)); E=S(p)/2; F=S(self.W*p)/2
        kx,ky,kz=self.k; div=kx*u[0]+ky*u[1]+kz*u[2]; divrel=np.sqrt(S(abs(div)**2*self.weights)/max(S(self.k2*p),1e-300))
        zdep=S(p[:,:,1:])/S(p); out=dict(E=E,F=F,nonlinear_energy=S(work),div_rel=float(divrel),edge_fraction=S(p*self.edge)/S(p),z_dependence=zdep)
        for label,U,V,d in [('s',self.Us,self.Vs,31/32),('g',self.Ug,self.Vg,19/8)]:
            B=S(U*p)/2; Z=S(V*p)/2; J=S(V*work); D=S(self.k2*V*p); lam=d*self.nu*K*K
            P=J-self.nu*D+lam*Z; Pcommon=J-self.nu*D+31/32*self.nu*K*K*Z
            Zdot_rhs=S(V*np.sum((u.conj()*(N-self.nu*self.k2*u)).real,axis=0)*self.weights)
            out.update({label+'_B':B,label+'_Z':Z,label+'_J':J,label+'_P':P,label+'_Pcommon':Pcommon,label+'_Zdot':Zdot_rhs,label+'_rhs_resid':Zdot_rhs-(J-self.nu*D)})
        R=S(self.Rg*p); out.update(g_R=R,g_identity_resid=out['g_P']-(out['g_J']-self.nu*R))
        return out

def compare_modes(a,b,na,nb):
    ca=(na-1)//3; cb=(nb-1)//3; assert ca<=cb
    ids=np.r_[np.arange(ca+1),np.arange(nb-ca,nb)]; ia=np.r_[np.arange(ca+1),np.arange(na-ca,na)]
    high=b[:,ids][:,:,ids][:,:,:,:ca+1]; low=a[:,ia][:,:,ia][:,:,:,:ca+1]
    w=np.full(ca+1,2.); w[0]=1
    diff=np.sum(abs(high-low)**2*w); shared=np.sum(abs(high)**2*w)
    wb=np.full(nb//2+1,2.); wb[0]=1; wb[-1]=1
    total=np.sum(abs(b)**2*wb); return float(np.sqrt((diff+max(0,total-shared))/total))

def save(name,rows):
    (ROOT/(name+'.json')).write_text(json.dumps(rows,indent=2)+'\n')
    if rows:
        with (ROOT/(name+'.csv')).open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)

def survey():
    rows=[]
    for i in range(24):
        kind=['iso','helical','aniso'][i%3]; seed=2600+i; modes=random_modes(seed,kind)
        d=DNS(48,0); u=d.init(modes)
        for nu in [0.0001,0.001,0.01,0.04]:
            d.nu=nu; rows.append(dict(seed=seed,kind=kind,N=48,nu=nu,**d.diag(u)))
    save('survey',rows); print('SURVEY complete',len(rows),flush=True)

def trajectory(label,modes,n,nu,dt,T):
    d=DNS(n,nu); u=d.init(modes); E0=d.diag(u)['E']; dissip=0.; rows=[]; steps=round(T/dt); outstep=round(.02/dt)
    assert abs(steps*dt-T)<1e-12 and outstep>=1
    for step in range(steps+1):
        if step%outstep==0 or step==steps:
            diag=d.diag(u); rows.append(dict(case=label,N=n,nu=nu,dt=dt,t=step*dt,energy_balance_rel=(diag['E']-E0+dissip)/E0,**diag))
        if step<steps:
            u,de=d.step(u,dt); dissip+=de
    print('DONE',label,n,nu,dt,T,'E',rows[-1]['E'],'balance',rows[-1]['energy_balance_rel'],flush=True)
    return rows,u

def times():
    jobs=[('iso',random_modes(2600,'iso'),48,.001,.005,.12),('helical',random_modes(2601,'helical'),48,.0001,.005,.12),('aniso',random_modes(2602,'aniso'),48,.01,.005,.12),('iso_viscous',random_modes(2603,'iso'),48,.04,.005,.12),('sharp_3D',perturb_modes(),64,.00017,.005,.12)]
    rows=[]; states={}; comparisons=[]
    for label,modes,n,nu,dt,T in jobs:
        r,u=trajectory(label,modes,n,nu,dt,T); rows+=r; states[label]=(r,u); save('trajectories',rows)
    for label,modes,n,nu,dt,T in [jobs[0],jobs[-1]]:
        r0,u0=states[label]
        for n2,dt2,axis in [(n,dt/2,'time'),(n+16,dt,'space')]:
            r1,u1=trajectory(label,modes,n2,nu,dt2,T); rows+=r1; save('trajectories',rows)
            delta={k:float(max(abs(a[k]-b[k]) for a,b in zip(r0,r1))) for k in ['E','s_Z','g_Z','s_J','g_J','s_Pcommon','g_Pcommon']}
            same_sign=all(np.sign(a[k])==np.sign(b[k]) for a,b in zip(r0,r1) for k in ['s_Pcommon','g_Pcommon'])
            comparisons.append(dict(case=label,axis=axis,N0=n,N1=n2,dt0=dt,dt1=dt2,final_rel_l2=compare_modes(u0,u1,n,n2),same_sign=bool(same_sign),**delta)); save('convergence',comparisons)

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--stage',choices=['survey','time','all'],default='all'); args=p.parse_args(); t=time.time()
    if args.stage in ['survey','all']: survey()
    if args.stage in ['time','all']: times()
    print('elapsed_seconds',time.time()-t,flush=True)
