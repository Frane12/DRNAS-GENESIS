"""CAPTURE19: exact initial log-ratio curvature, full 3D jet audit, invariant-class recovery.
Finite initial-state tests and numerical integrations, not a regularity proof.
"""
import argparse,json,math,importlib.util
from fractions import Fraction as F
from pathlib import Path
import numpy as np
def load(name,path):
    s=importlib.util.spec_from_file_location(name,Path(__file__).resolve().parents[1]/path)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
ex=load('capture16','capture16/drift.py')
base=load('capture10','capture10/audit.py')
def exact(rho,nu=F(1,16)):
    l=8*nu/rho;U=ex.scale(ex.sin((0,1)),l)
    w=ex.scale(ex.add(ex.sin((1,0)),ex.scale(ex.mul(ex.cos((1,0)),ex.sin((0,1))),-1)),l)
    U1=ex.scale(ex.lap(U),nu);U2=ex.scale(ex.lap(U1),nu)
    w1=ex.add(ex.scale(ex.mul(U,ex.deriv(w,0)),-1),ex.scale(ex.lap(w),nu))
    w2=ex.add(ex.add(ex.scale(ex.mul(U1,ex.deriv(w,0)),-1),ex.scale(ex.mul(U,ex.deriv(w1,0)),-1)),ex.scale(ex.lap(w1),nu))
    u=[U,U1,U2];v=[w,w1,w2];A=[ex.deriv(x,1) for x in u];B=[ex.deriv(x,0) for x in v];C=[ex.deriv(x,1) for x in v]
    p=[];d=[]
    for j in range(3):
        p.append(-sum(F(math.factorial(j),math.factorial(i)*math.factorial(k)*math.factorial(j-i-k))*ex.prod(A[i],B[k],C[j-i-k]) for i in range(j+1) for k in range(j-i+1)))
        d.append(nu*sum(math.comb(j,i)*(ex.prod(ex.lap(u[i]),ex.lap(u[j-i]))+ex.prod(ex.lap(v[i]),ex.lap(v[j-i]))) for i in range(j+1)))
    g=d[1]/d[0]-p[1]/p[0]; cd=d[2]/d[0]-(d[1]/d[0])**2; cp=p[2]/p[0]-(p[1]/p[0])**2
    assert d[0]/p[0]==rho and g==nu-l/2
    assert cd-cp==(43*l*l+24*l*nu+16*nu*nu)/16
    return dict(rho=str(rho),lambda_=str(l),nu=str(nu),logrho_dot=str(g),logrho_ddot=str(cd-cp),logD_ddot=str(cd),logP_ddot=str(cp))

def jet(n,seed,rho):
    k,q,safe=base.grid(n);nu=1/16
    def proj(a):return base.project(a,k,safe)
    def nl(a,b):return proj(base.fft(base.cross(base.inv(a),base.inv(base.curl(b,k)))))
    def strain(a):
        g=base.inv(1j*a[:,None]*k[None]);return (g+g.swapaxes(0,1))/2
    def tri(a,s,b):return float(np.mean(np.einsum('i...,ij...,j...->...',a,s,b)))
    rng=np.random.default_rng(seed)
    x=np.array(np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij'))
    v=np.zeros((3,n,n,n))
    # Dense initial Fourier support, limited to component wavenumbers <=2.
    for i in range(-2,3):
        for j in range(-2,3):
            for h in range(-2,3):
                if (i,j,h)<=(0,0,0):continue
                phase=i*x[0]+j*x[1]+h*x[2]
                v+=rng.normal(size=3)[:,None,None,None]*np.cos(phase)+rng.normal(size=3)[:,None,None,None]*np.sin(phase)
    a=proj(base.fft(v))*(np.max(abs(k),axis=0)<=2);a[:,0,0,0]=0
    a/=math.sqrt(base.inner(a,a))
    wh=base.curl(a,k);p=tri(base.inv(wh),strain(a),base.inv(wh));d=nu*base.inner(q*wh,wh)
    if abs(p)<1e-5:return None
    a*=d/(rho*p)
    # No Galerkin cutoff for the initial time jets. Supports: a<=2, F<=4, G<=6.
    Fh=nl(a,a)-nu*q*a;Gh=nl(Fh,a)+nl(a,Fh)-nu*q*Fh
    wh,fh,gh=[base.curl(z,k) for z in (a,Fh,Gh)]
    w,w1,w2=[base.inv(z) for z in (wh,fh,gh)]
    S,S1,S2=[strain(z) for z in (a,Fh,Gh)]
    P=tri(w,S,w);P1=2*tri(w1,S,w)+tri(w,S1,w)
    P2=2*tri(w2,S,w)+2*tri(w1,S,w1)+4*tri(w1,S1,w)+tri(w,S2,w)
    D=nu*base.inner(q*wh,wh);D1=2*nu*base.inner(q*wh,fh);D2=2*nu*(base.inner(q*fh,fh)+base.inner(q*wh,gh))
    Z=base.inner(wh,wh)/2
    assert abs(D/P-rho)<1e-9
    g=D1/D-P1/P;dcurv=D2/D-(D1/D)**2;pcurv=P2/P-(P1/P)**2
    return dict(seed=seed,n=n,rho=D/P,Z=Z,E=base.inner(a,a)/2,logrho_dot=g,logrho_ddot=dcurv-pcurv,
                logD_ddot=dcurv,logP_ddot=pcurv,scaled_curvature=(dcurv-pcurv)/Z,
                scaled_drift=g/math.sqrt(Z),P=P,D=D)

def invariant(rho,n,dt,T):
    nu=1/16;lam=8*nu/rho
    y=2*np.pi*np.arange(n)/n;k=np.fft.fftfreq(n,1/n);keep=abs(k)<n/3
    c=np.fft.fft(lam*(-np.sin(y)-1j),norm='forward')*keep
    def inv(c):return np.fft.ifft(c,norm='forward')
    def rhs(t,c):
        U=lam*np.exp(-nu*t)*np.sin(y)
        return (-1j*np.fft.fft(U*inv(c),norm='forward')-nu*(k*k+1)*c)*keep
    def diag(t,c):
        amp=lam*np.exp(-nu*t);U=amp*np.sin(y);Uy=amp*np.cos(y)
        c1=rhs(t,c);c2=rhs(t,c1)+1j*nu*np.fft.fft(U*inv(c),norm='forward')*keep
        v=[inv(z) for z in (c,c1,c2)];vy=[inv(1j*k*z) for z in (c,c1,c2)]
        vl=[inv(-(1+k*k)*z) for z in (c,c1,c2)]
        p=[];d=[]
        for j in range(3):
            p.append(.5*sum(math.factorial(j)/(math.factorial(i)*math.factorial(h)*math.factorial(j-i-h))*float(np.mean(((-nu)**i)*Uy*(v[h].imag*vy[j-i-h].real-v[h].real*vy[j-i-h].imag))) for i in range(j+1) for h in range(j-i+1)))
            d.append(nu*((-2*nu)**j*amp*amp/2+.5*sum(math.comb(j,i)*float(np.vdot(vl[i],vl[j-i]).real/n) for i in range(j+1))))
        Z=.5*(amp*amp/2+.5*float(np.mean(abs(v[0])**2+abs(vy[0])**2)))
        P,D=p[0],d[0]
        if P<=D:return dict(t=t,Z=Z,rho=D/P if P>0 else None,growth=False)
        gd=d[1]/D-p[1]/P;cd=d[2]/D-(d[1]/D)**2;cp=p[2]/P-(p[1]/P)**2
        return dict(t=t,Z=Z,rho=D/P,growth=True,logrho_dot=gd,logrho_ddot=cd-cp,logD_ddot=cd,logP_ddot=cp)
    steps=round(T/dt);dt=T/steps;rows=[]
    for i in range(steps+1):
        t=i*dt;rows.append(diag(t,c))
        if i<steps:
            a=rhs(t,c);b=rhs(t+dt/2,c+dt*a/2);e=rhs(t+dt/2,c+dt*b/2);f=rhs(t+dt,c+dt*e)
            c=(c+dt*(a+2*b+2*e+f)/6)*keep
    a=rows[0];assert abs(a['rho']-rho)<1e-12
    assert abs(a['logrho_ddot']-(43*lam*lam+24*lam*nu+16*nu*nu)/16)<1e-9
    active=[x for x in rows if x['growth']]
    pre=[x for x in active if x['logrho_dot']<0]
    turns=[]
    for a,b in zip(rows,rows[1:]):
        if not (a['growth'] and b['growth']):continue
        if a['logrho_dot']<0<=b['logrho_dot']:
            f=-a['logrho_dot']/(b['logrho_dot']-a['logrho_dot'])
            turns.append({k:a[k]+f*(b[k]-a[k]) for k in ('t','rho','Z','logrho_ddot','logD_ddot','logP_ddot')})
    return dict(rho0=rho,n=n,dt=dt,T=T,Z0=rows[0]['Z'],Zmax=max(x['Z'] for x in rows),
                growth_nodes=len(active),depletion_nodes=len(pre),depletion_negative_curvature=int(sum(x['logrho_ddot']<0 for x in pre)),
                min_depletion_curvature=min([x['logrho_ddot'] for x in pre],default=None),turns=turns,rows=rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['exact','jets','invariant'],required=True);p.add_argument('--seed-start',type=int,default=0);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    out=[]
    if a.mode=='exact':
        out=[exact(r) for r in (F(1,8),F(1,4),F(1,2),F(2,3))]
        for o in out:print('EXACT '+json.dumps(o),flush=True)
    if a.mode=='jets':
        for seed in range(a.seed_start,a.seed_start+12):
            for rho in (.125,.5,.667):
                o=jet(24,seed,rho)
                if o is None:continue
                v=jet(32,seed,rho)
                assert v is not None
                for k in ('scaled_curvature','scaled_drift'):
                    assert abs(o[k]-v[k])<1e-8*(1+abs(o[k]))
                o['refinement_scaled_curvature_error']=abs(o['scaled_curvature']-v['scaled_curvature'])
                out.append(o);print('JET '+json.dumps(o),flush=True)
        print('JET_SUMMARY '+json.dumps(dict(count=len(out),negative_curvature=sum(o['logrho_ddot']<0 for o in out),
                   depletion_negative_curvature=sum(o['logrho_dot']<0 and o['logrho_ddot']<0 for o in out))),flush=True)
    if a.mode=='invariant':
        for rho in (.125,.25,.5,2/3):
            for n,dt in ((64,.0025),(128,.00125)):
                o=invariant(rho,n,dt,4.);out.append(o)
                print('INVARIANT '+json.dumps({k:v for k,v in o.items() if k!='rows'},default=lambda x:x.item(),allow_nan=False),flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/'summary.json').write_text(json.dumps(out,indent=2,default=lambda x:x.item(),allow_nan=False))
if __name__=='__main__':main()
