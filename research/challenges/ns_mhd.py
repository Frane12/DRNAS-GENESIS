#!/usr/bin/env python3
"""Periodic incompressible 3D resistive MHD; b in Alfven-speed units.
Finite Fourier Galerkin model; no continuum proof or direct Maxwell solver."""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn
AX=(-3,-2,-1)
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
class MHD:
    def __init__(self,n,nu,eta,guide,axis):
        self.n=n;self.nu=nu;self.eta=eta
        k=np.rint(np.fft.fftfreq(n)*n);l=np.rint(np.fft.rfftfreq(n)*n)
        self.k=(k[:,None,None],k[None,:,None],l[None,None,:]);self.a=sum(q*q for q in self.k)
        self.cut=(n-1)//3
        shell=np.maximum(np.maximum(abs(self.k[0]),abs(self.k[1])),abs(self.k[2]))
        self.mask=shell<=self.cut;self.tail=(shell>2*self.cut/3)&self.mask
        self.inv=np.divide(1.,self.a,out=np.zeros_like(self.a),where=self.a!=0)
        self.wt=np.ones(len(l));self.wt[1:]=2
        if n%2==0:self.wt[-1]=1
        if isinstance(axis,str):
            vec=np.array([0.,0.,1.]) if axis=='z' else np.ones(3)/math.sqrt(3)
        else:
            vec=np.asarray(axis,dtype=float)
            if vec.shape!=(3,) or not np.all(np.isfinite(vec)) or np.linalg.norm(vec)==0:raise ValueError('invalid guide direction')
            vec=vec/np.linalg.norm(vec)
        self.guide=(guide*vec)[:,None,None,None]
    def fft(self,x):return rfftn(x,axes=AX,norm='forward',workers=1)
    def real(self,h):return irfftn(h,s=(self.n,)*3,axes=AX,norm='forward',workers=1)
    def dot(self,a,b):return float(np.sum((a.conj()*b).real*self.wt))
    def div(self,h):return sum(k*h[j] for j,k in enumerate(self.k))
    def proj(self,h):
        d=self.div(h)*self.inv
        r=np.array([h[j]-q*d for j,q in enumerate(self.k)])*self.mask
        r[:,0,0,0]=0
        return r
    def curl(self,h):
        k=self.k
        return 1j*np.array([k[1]*h[2]-k[2]*h[1],k[2]*h[0]-k[0]*h[2],k[0]*h[1]-k[1]*h[0]])
    def initial(self,case,seed):
        x,y,z=np.meshgrid(*([2*np.pi*np.arange(self.n)/self.n]*3),indexing='ij')
        if case=='tg':u=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])
        elif case=='cyclic':u=np.array([np.sin(z),np.sin(x),np.sin(y)])
        elif case=='alfven':u=np.array([np.sin(z),np.zeros_like(x),np.zeros_like(x)])
        else:raise ValueError(case)
        h=self.proj(self.fft(u));b=np.zeros_like(h)
        if seed:
            b=self.proj(self.fft(np.array([np.sin(y),np.sin(z),np.sin(x)])))
            b*=seed*math.sqrt(self.dot(h,h)/self.dot(b,b))
        return h,b
    def rhs(self,h,g,diagnose=False):
        u=self.real(h);b=self.real(g)+self.guide
        w=self.real(self.curl(h));j=self.real(self.curl(g))
        adv=self.proj(self.fft(cross(u,w)))
        lor=self.proj(self.fft(cross(j,b)))
        ind=self.proj(self.curl(self.fft(cross(u,b))))
        C=self.dot(h,lor);M=self.dot(g,ind)
        Dv=self.nu*self.dot(h,self.a*h);Dr=self.eta*self.dot(g,self.a*g)
        R=self.dot(h,adv)
        speed=float(np.max(np.sqrt(np.sum(u*u,axis=0))+np.sqrt(np.sum(b*b,axis=0))))
        rate=np.array([C,max(C,0.),max(-C,0.),Dv,Dr,M,R])
        dh=adv+lor-self.nu*self.a*h;dg=ind-self.eta*self.a*g
        if not diagnose:return dh,dg,rate,speed
        Ku=.5*self.dot(h,h);Kb=.5*self.dot(g,g)
        Z=.5*self.dot(h,self.a*h);J=.5*self.dot(g,self.a*g)
        div=max(math.sqrt(self.dot(self.div(h),self.div(h))),math.sqrt(self.dot(self.div(g),self.div(g))))
        Cphys=float(np.mean(np.sum(u*cross(j,b),axis=0)))
        wh=self.curl(h)
        stretch=self.dot(wh,self.curl(adv));mag_vort=self.dot(wh,self.curl(lor));dZ=self.nu*self.dot(wh,self.a*wh)
        return dict(Ku=Ku,Kb=Kb,guide_energy=.5*float(np.sum(self.guide**2)),Z=Z,J=J,
            Momega=float(np.sqrt(np.sum(w*w,axis=0)).max()),Mcurrent=float(np.sqrt(np.sum(j*j,axis=0)).max()),
            exchange=C,magnetic_gain=M,Dv=Dv,Dr=Dr,hydro_work=R,exchange_error=abs(C+M),physical_error=abs(C-Cphys),
            div=div,tail_u=self.dot(h,self.a*h*self.tail)/max(2*Z,1e-30),tail_b=self.dot(g,self.a*g*self.tail)/max(2*J,1e-30),
            vortex_stretch=stretch,lorentz_enstrophy=mag_vort,vorticity_dissipation=dZ)
def run(n,nu,eta,case,guide,axis,seed,T,factor):
    s=MHD(n,nu,eta,guide,axis);h,g=s.initial(case,seed)
    q0=s.rhs(h,g,True);rows=[dict(t=0.,**q0)];budget=np.zeros(7);t=0.;steps=0;maxdt=0.
    errs=np.zeros(3)
    for target in np.linspace(0,T,round(T/.25)+1)[1:]:
        while t<target-1e-12:
            a,f,ba,speed=s.rhs(h,g)
            dt=min(target-t,factor*min(.04,.5/(max(nu,eta)*3*s.cut*s.cut),.4/(max(speed,1e-12)*math.sqrt(3)*s.cut)))
            if dt<=0 or steps>=60000:raise RuntimeError('step budget')
            b,k,bb,_=s.rhs(h+dt*a/2,g+dt*f/2);c,l,bc,_=s.rhs(h+dt*b/2,g+dt*k/2);d,m,bd,_=s.rhs(h+dt*c,g+dt*l)
            h=s.proj(h+dt*(a+2*b+2*c+d)/6);g=s.proj(g+dt*(f+2*k+2*l+m)/6)
            budget+=dt*(ba+2*bb+2*bc+bd)/6;t+=dt;steps+=1;maxdt=max(maxdt,dt)
        q=s.rhs(h,g,True);scale=q0['Ku']+q0['Kb']
        e=np.array([q['Ku']-q0['Ku']-budget[0]+budget[3],q['Kb']-q0['Kb']+budget[0]+budget[4],q['Ku']+q['Kb']-scale+budget[3]+budget[4]])
        errs=np.maximum(errs,abs(e)/scale)
        rows.append(dict(t=float(target),**q))
        if round(target/.25)%4==0:
            print('MHD_PROGRESS',json.dumps(dict(N=n,t=float(target),factor=factor,**q),allow_nan=False),flush=True)
    ts=np.array([r['t'] for r in rows]);ms=np.array([r['Momega'] for r in rows]);i=int(ms.argmax());ex=np.array([r['exchange'] for r in rows])
    summary=dict(N=n,case=case,nu=nu,eta=eta,guide=guide,axis=axis,seed=seed,T=T,factor=factor,steps=steps,maxdt=maxdt,
      peak_M=float(ms[i]),peak_t=float(ts[i]),end_M=float(ms[-1]),BKM_sampled=float(np.trapezoid(ms,ts)),
      max_Kb=max(r['Kb'] for r in rows),initial_Ku=q0['Ku'],initial_Kb=q0['Kb'],end_Ku=rows[-1]['Ku'],end_Kb=rows[-1]['Kb'],
      to_kinetic=float(budget[1]),to_magnetic=float(budget[2]),viscous_loss=float(budget[3]),resistive_loss=float(budget[4]),
      exchange_sign_reversal=bool(ex.min()<-1e-8 and ex.max()>1e-8),balance_errors=errs.tolist(),
      max_exchange_error=max(r['exchange_error'] for r in rows),max_physical_error=max(r['physical_error'] for r in rows),
      max_hydro_work=max(abs(r['hydro_work']) for r in rows),max_div=max(r['div'] for r in rows),
      max_tail_u=max(r['tail_u'] for r in rows),max_tail_b=max(r['tail_b'] for r in rows),
      scope='Periodic unforced finite Galerkin MHD; sampled maxima only.',universal_regularity='UNKNOWN')
    summary['audit_pass']=bool(max(errs)<1e-3 and max(summary[k] for k in ('max_exchange_error','max_physical_error','max_hydro_work','max_div'))<1e-9)
    return dict(summary=summary,trace=rows)
def control():
    r=run(12,.02,.02,'alfven',1.,'z',0.,4.,.5)
    err=0.
    for q in r['trace']:
        t=q['t'];e=.25*math.exp(-.04*t)
        err=max(err,abs(q['Ku']-e*math.cos(t)**2),abs(q['Kb']-e*math.sin(t)**2))
    assert err<1e-7 and r['summary']['audit_pass'] and r['summary']['exchange_sign_reversal'],err
    return dict(alfven_energy_error=err,summary=r['summary'])
def compare(a,b):
    x,y=a['summary'],b['summary']
    scale=max(y['initial_Ku']+y['initial_Kb'],1e-12)
    out={}
    for k in ('peak_M','end_M','BKM_sampled'):
        out[k]=abs(x[k]-y[k])/max(abs(y[k]),1e-8)
    for k in ('max_Kb','end_Ku','end_Kb','to_kinetic','to_magnetic','viscous_loss','resistive_loss'):
        out[k]=abs(x[k]-y[k])/scale
    for k in ('Ku','Kb','exchange','Momega','Mcurrent'):
        r=[v[k] for v in b['trace']]
        q=[v[k] for v in a['trace']]
        out[k+'_trace']=max(abs(v-w) for v,w in zip(q,r))/max(max(map(abs,r)),1e-4)
    return out
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=('tg','cyclic'),required=True)
    p.add_argument('--grids',default='48,64')
    p.add_argument('--nu',type=float,default=.02);p.add_argument('--eta',type=float,default=.02);p.add_argument('--guide',type=float,default=0)
    p.add_argument('--axis',choices=('z','diag'),default='z');p.add_argument('--seed',type=float,default=0);p.add_argument('--T',type=float,default=4)
    p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);ctrl=control();print('MHD_CONTROL',json.dumps(ctrl),flush=True)
    (a.out/'control.json').write_text(json.dumps(ctrl,indent=2))
    ns=[int(x) for x in a.grids.split(',')]
    assert len(ns)==2 and ns[0]<ns[1]
    data={}
    for label,n,factor in [('coarse',ns[0],1.),('fine',ns[1],1.),('half',ns[0],.5)]:
        r=run(n,a.nu,a.eta,a.case,a.guide,a.axis,a.seed,a.T,factor)
        data[label]=r
        (a.out/(label+'.json')).write_text(json.dumps(r,allow_nan=False))
        print('MHD_ROW',json.dumps(dict(label=label,**r['summary']),allow_nan=False),flush=True)
    space=compare(data['coarse'],data['fine']);time=compare(data['coarse'],data['half'])
    x,y,z=[data[k]['summary'] for k in ('coarse','fine','half')]
    step_ratio=z['steps']/x['steps'];dt_ratio=z['maxdt']/x['maxdt']
    audit=all(q['audit_pass'] for q in (x,y,z))
    valid=audit and max(space.values())<=.02 and max(time.values())<=.02 and max(y['max_tail_u'],y['max_tail_b'])<=.01 and step_ratio>=1.8 and dt_ratio<=.55
    result=dict(case=a.case,guide=a.guide,axis=a.axis,seed=a.seed,space=space,time=time,step_ratio=step_ratio,dt_ratio=dt_ratio,
        audit_pass=audit,convergence_status='NUMERICALLY_RESOLVED_ON_TESTED_GRIDS' if valid else 'UNKNOWN_REFINEMENT_REQUIRED',
        coarse=x,fine=y,half=z,universal_regularity='UNKNOWN',registered_nhc_certificate=False)
    (a.out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('MHD_SUMMARY',json.dumps(result,allow_nan=False),flush=True)
    if not audit:raise SystemExit('balance audit failed')
if __name__=='__main__':main()
