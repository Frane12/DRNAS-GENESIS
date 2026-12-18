import argparse, csv, json
from pathlib import Path
import numpy as np

def run(n,nu,case,dt,T,out,seed=17):
    k=np.array(np.meshgrid(*[np.fft.fftfreq(n,1/n)]*3,indexing='ij')); q=(k*k).sum(0); safe=np.where(q,q,1); mask=np.max(abs(k),axis=0)<n/3
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    cross=lambda a,b: np.cross(a,b,axisa=0,axisb=0,axisc=0)
    curl=lambda a: 1j*cross(k,a)
    proj=lambda a: (a-k*(k*a).sum(0)/safe)*mask
    grad=lambda a: inv(1j*a[:,None]*k[None])
    dot=lambda a,b: float(np.mean((a*b).sum(0)))
    def nl(a): return proj(fft(cross(inv(a),inv(curl(a)))))
    def rhs(a): return nl(a)-nu*q*a
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    if case=='tg': v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    elif case=='beltrami': v=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
    else:
        rng=np.random.default_rng(seed); v=np.zeros((3,n,n,n))
        for _ in range(32):
            m=rng.integers(-3,4,3); phase=rng.uniform(0,2*np.pi); amp=rng.normal(size=3)
            if np.any(m): v+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    a=proj(fft(v)); a[:,0,0,0]=0; a/=np.sqrt(np.sum(abs(a)**2))
    rows=[]; F=positive=bkm=0.; steps=round(T/dt); dt=T/steps
    for i in range(steps+1):
        wh=curl(a); w=inv(wh); g=grad(a); S=(g+g.swapaxes(0,1))/2; sw=np.einsum('ij...,j...->i...',S,w)
        E=float(np.sum(abs(a)**2)/2); Z=float(np.sum(abs(wh)**2)/2); P=dot(w,sw); D=float(nu*np.sum(q*abs(wh)**2)); C=(P-D)/(2*Z)
        N=nl(a); R=N-nu*q*a; wd=inv(curl(R)); gd=grad(R); sd=(gd+gd.swapaxes(0,1))/2
        Pd=2*dot(wd,sw)+dot(w,np.einsum('ij...,j...->i...',sd,w))
        ph=fft(np.einsum('ij...,ji...->...',g,g))/safe; ph[0,0,0]=0; hp=inv(-k[:,None]*k[None]*ph)
        pressure=-dot(w,np.einsum('ij...,j...->i...',hp,w)); stretch2=dot(sw,sw)
        visc=2*nu*dot(inv(-q*wh),sw)+nu*dot(w,np.einsum('ij...,j...->i...',inv(-q*fft(S)),w))
        wg=grad(wh); r=np.sqrt((w*w).sum(0)); dr=np.einsum('i...,ij...->j...',w,wg)/np.maximum(r,1e-14)
        geom=nu*float(np.mean(np.maximum(0,(wg*wg).sum((0,1))-(dr*dr).sum(0))))
        om=float(r.max()); mass=(abs(a)**2).sum(0); work=np.real((np.conj(a)*N).sum(0))
        if rows:
            prev=rows[-1]; F+=dt*(prev['C']+C)/2; positive+=dt*(max(prev['C'],0)+max(C,0))/2; bkm+=dt*(prev['omega_max']+om)/2
        row=dict(t=i*dt,E=E,Z=Z,P=P,D=D,C=C,Pdot=Pd,pressure=pressure,stretch2=stretch2,visc_Pdot=visc,geom_D=geom,omega_max=om,F=F,F_positive=positive,BKM_sample_integral=bkm,F_log=float(.5*np.log(Z/(rows[0]['Z'] if rows else Z))),div=float(np.max(abs((k*a).sum(0)))),E_error=float(abs(np.real(np.conj(a)*R).sum()+2*nu*Z)),Z_error=float(abs(np.real(np.conj(wh)*curl(R)).sum()-(P-D))),Pdot_residual=Pd-stretch2-pressure-visc)
        for lo,hi in [(0,2),(2,4),(4,8),(8,np.inf)]:
            m=(q>=lo**2)&(q<hi**2); row.update({f'E{lo}':float(mass[m].sum()/2),f'J{lo}':float(work[m].sum()),f'D{lo}':float(nu*(q*mass)[m].sum())})
        rows.append(row)
        if i<steps:
            b=rhs(a+dt*R/2); c=rhs(a+dt*b/2); d=rhs(a+dt*c); a=proj(a+dt*(R+2*b+2*c+d)/6)
    s=dict(case=case,n=n,nu=nu,dt=dt,T=T,seed=seed,E0=rows[0]['E'],E_end=rows[-1]['E'],Z0=rows[0]['Z'],Z_end=rows[-1]['Z'],Z_max=max(r['Z'] for r in rows),C_min=min(r['C'] for r in rows),C_max=max(r['C'] for r in rows),F=F,F_positive=positive,BKM_sample_integral=bkm,F_error=max(abs(r['F']-r['F_log']) for r in rows),C_turns=[r['t'] for p,r in zip(rows,rows[1:]) if p['C']>0>=r['C']],Pdot_turns=[r['t'] for p,r in zip(rows,rows[1:]) if p['Pdot']>0>=r['Pdot']],status='RESEARCH_ONLY')
    for key in ['div','E_error','Z_error','Pdot_residual']: s[key]=max(abs(r[key]) for r in rows)
    if case=='beltrami': s['analytic_Z_error']=max(abs(r['Z']/rows[0]['Z']-np.exp(-2*nu*r['t'])) for r in rows)
    out.mkdir(parents=True,exist_ok=True)
    with (out/'history.csv').open('w') as f: wr=csv.DictWriter(f,fieldnames=rows[0]); wr.writeheader(); wr.writerows(rows)
    (out/'summary.json').write_text(json.dumps(s,indent=2)); print(json.dumps(s),flush=True)
    assert s['E_error']<1e-9 and s['Z_error']<1e-8 and s['div']<1e-10
    if case=='beltrami': assert s['analytic_Z_error']<1e-8

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--n',type=int,default=24); p.add_argument('--nu',type=float,default=.02); p.add_argument('--case',choices=['tg','random','beltrami'],default='tg'); p.add_argument('--seed',type=int,default=17); p.add_argument('--dt',type=float,default=.01); p.add_argument('--T',type=float,default=.5); p.add_argument('--out',type=Path,default=Path('capture-out')); a=p.parse_args(); assert a.n>=12 and a.nu>0 and a.dt>0 and a.T>=a.dt
    run(a.n,a.nu,a.case,a.dt,a.T,a.out,a.seed)
