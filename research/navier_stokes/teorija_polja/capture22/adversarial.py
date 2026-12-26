"""CAPTURE22: adversarial tests of log(D/P) curvature normalized by (P/2Z)^2.
Finite tests only; no universal worst case claimed.
Full initial time jets have support <=3K, with exact spectral padding in arithmetic.
Evolved-state continuum jets are evaluated on Galerkin states; not continuum trajectories.
"""
import argparse,json,math,importlib.util
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]/'capture20'/'evolved.py'
s=importlib.util.spec_from_file_location('evolved',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);b=m.base
def shape(n,K,kind,seed):
    k,q,safe=b.grid(n);mask=np.max(abs(k),axis=0)<=K
    rng=np.random.default_rng(seed)
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    if kind=='tg':
        v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
        v+=.2*rng.normal(size=3)[:,None,None,None]*np.sin(2*x+3*y-z)
        a=b.fft(v)
    elif kind=='tubes':
        d=.45
        f=lambda x,y,shift:np.exp(12*(np.cos(x-shift)+np.cos(y)-2))
        A=np.array([.6*(f(y,z,d)-f(y,z,-d))*(1+.35*np.sin(x)),.7*(f(z,x,d)-f(z,x,-d))*(1+.35*np.cos(y)),(f(x,y,d)-f(x,y,-d))*(1+.35*np.sin(z))])
        a=b.curl(b.fft(A),k)
    elif kind=='sheet':
        v=np.array([np.tanh(6*np.sin(y))*(1+.3*np.cos(z)),np.tanh(6*np.sin(z))*(1+.3*np.sin(x)),np.tanh(6*np.sin(x))*(1+.3*np.cos(y))])
        a=b.fft(v)
    elif kind=='beltrami':
        v=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
        a=b.fft(v)+10**rng.uniform(-4,-1)*b.fft(rng.normal(size=v.shape))/(1+q)
    elif kind=='passive':
        v=np.array([np.sin(y),0*y,10**rng.uniform(0,3)*(np.sin(x)-np.cos(x)*np.sin(y))])
        a=b.fft(v)+10**rng.uniform(-3,0)*b.fft(rng.normal(size=v.shape))/(1+q)
    elif kind=='multiscale':
        a=b.fft(rng.normal(size=(3,n,n,n)))*np.where(q<5,1.,10**rng.uniform(-3,0)/(1+q)**rng.uniform(0,1.5))
    else:
        a=b.fft(rng.normal(size=(3,n,n,n)))/(1+q)**rng.uniform(0,2.5)
    a=b.project(a,k,safe)*mask;a[:,0,0,0]=0
    return a/math.sqrt(b.inner(a,a))
def transfer(a,n):
    old=a.shape[-1];k=np.fft.fftfreq(old,1/old).astype(int)
    use=np.flatnonzero(abs(k)<n/2)
    src=np.ix_(use,use,use);dst=np.ix_(*[k[use]%n]*3)
    v=np.zeros((3,n,n,n),complex);v[(slice(None),)+dst]=a[(slice(None),)+src];return v
def metric(a,nu,rho=None):
    n=a.shape[-1];k,q,safe=b.grid(n)
    if rho is not None:
        w=b.inv(b.curl(a,k));h=b.inv(1j*a[:,None]*k[None]);S=(h+h.swapaxes(0,1))/2
        P=float(np.mean(np.einsum('i...,ij...,j...->...',w,S,w)));D=nu*b.inner(q*b.curl(a,k),b.curl(a,k))
        if abs(P)<1e-10:return None,None
        a=a*(D/(rho*P))
    d=m.jet(a,k,q,safe,nu)
    if 'C' not in d:return None,a
    L=d['P']/(2*d['Z']);d['CL']=d['C']/L**2;d['L']=L
    d['normalized_drift']=d['drift']/L
    # In production time d sigma=L dt, derivative of h=(log rho)'/L.
    Ldot_over_L=d['P1']/d['P']-(d['P']-d['D'])/d['Z']
    d['h_sigma']=d['CL']-d['normalized_drift']*Ldot_over_L/L
    return d,a
def stats(rows):
    a=[x for x in rows if x.get('drift',0)<0]
    return dict(count=len(a),negative=sum(x['CL']<0 for x in a),below_two=sum(x['CL']<2 for x in a),
        below_ten=sum(x['CL']<10 for x in a),min_CL=min([x['CL'] for x in a],default=None),
        min_h_sigma=min([x['h_sigma'] for x in a],default=None))
def search(kind,seed,K,steps,out):
    n=6*K+2;nu=1/16;rng=np.random.default_rng(seed);k,q,safe=b.grid(n);mask=np.max(abs(k),axis=0)<=K
    rows=[];best=None;score=math.inf
    for i in range(steps):
        if best is None or i%16==0:
            a=shape(n,K,kind,seed*100000+i)
        else:
            perturb=b.project(b.fft(rng.normal(size=best.shape)),k,safe)*mask/(1+q)**rng.uniform(0,2)
            perturb/=math.sqrt(b.inner(perturb,perturb))
            a=best+rng.choice([.005,.02,.08,.2,.6])*perturb
            a[:,0,0,0]=0;a/=math.sqrt(b.inner(a,a))
        rho=[.03,.125,.25,.5,.75,.9,.98][i%7]
        d,v=metric(a,nu,rho)
        if d is None:continue
        d.update(i=i,kind=kind,seed=seed,rho_target=rho);rows.append(d)
        if d['drift']<0 and d['CL']<score:
            # independent grid for every new extremum, same polynomial.
            vr=transfer(v,n+8);f,_=metric(vr,nu)
            assert f is not None and abs(d['CL']-f['CL'])<=1e-7*max(1.,abs(d['CL']))
            d['refinement_CL_error']=abs(d['CL']-f['CL'])
            score=d['CL'];best=a.copy()
            np.savez_compressed(out/'best.npz',a=v,nu=nu,rho=rho)
            print('NEW_MIN '+json.dumps(d,default=lambda x:x.item()),flush=True)
    return dict(mode='search',kind=kind,K=K,n=n,seed=seed,nu=nu,attempts=steps,**stats(rows),rows=rows)
def evolve(kind,n,K,nu,seed,T,sample,out):
    # Generate identical band-limited starting data for all matched resolutions.
    a=transfer(shape(8*K+8,K,kind,seed),n)
    k,q,safe=b.grid(n);keep=np.max(abs(k),axis=0)<n/3
    assert K<n/3
    a*=keep
    edge=np.max(abs(k),axis=0)>=.8*(math.ceil(n/3)-1)
    def proj(a):return b.project(a,k,safe)*keep
    def rhs(a):return proj(b.fft(b.cross(b.inv(a),b.inv(b.curl(a,k)))))-nu*q*a
    pad=m.Padded(n);t=0.;rows=[];next_sample=0.;steps=0;best=math.inf;dt_min=math.inf
    while True:
        if t>=next_sample-1e-10 or t>=T-1e-10:
            f=pad(a,nu);g=m.jet(a,k,q,safe,nu,keep)
            if 'C' in f:
                L=f['P']/(2*f['Z']);f['L']=L;f['CL']=f['C']/L**2
                f['normalized_drift']=f['drift']/L
                f['h_sigma']=f['CL']-f['normalized_drift']*(f['P1']/f['P']-(f['P']-f['D'])/f['Z'])/L
                assert abs(f['P']-g['P'])<1e-8*(1+abs(f['P']))
                assert abs(f['D1']-g['D1'])<1e-8*(1+abs(f['D1']))
                f['curvature_defect']=abs(f['C']-g['C'])/max(1.,abs(f['C']),abs(g['C']))
                f['drift_defect']=abs(f['drift']-g['drift'])/max(1.,abs(f['drift']),abs(g['drift']))
                wh=b.curl(a,k);f['tail_D']=nu*float((q*(abs(wh)**2).sum(0))[edge].sum())/f['D']
                f['screen']=bool(f['curvature_defect']<=.05 and f['drift_defect']<=.05 and f['tail_D']<=.01)
                f['t']=t;rows.append(f)
                if f['drift']<0 and f['CL']<best:
                    best=f['CL'];np.savez_compressed(out/'best.npz',a=a,nu=nu,t=t)
                    print('EVOLVED_MIN '+json.dumps(f,default=lambda x:x.item()),flush=True)
            next_sample=min(T,next_sample+sample)
        if t>=T-1e-10:break
        u=b.inv(a);speed=float(np.max(np.sqrt((u*u).sum(0))))
        dt=min(.005,.25*(2*np.pi/n)/max(speed,1e-12),.5/(nu*max(q[keep])),T-t,max(next_sample-t,1e-12))
        dt_min=min(dt_min,dt)
        f=rhs(a);g=rhs(a+dt*f/2);h=rhs(a+dt*g/2);j=rhs(a+dt*h)
        a=proj(a+dt*(f+2*g+2*h+j)/6);t+=dt;steps+=1
        assert np.isfinite(a).all() and steps<100000
    return dict(mode='evolve',kind=kind,n=n,K=K,nu=nu,seed=seed,T=T,steps=steps,dt_min=dt_min,
                **stats(rows),screened=stats([x for x in rows if x['screen']]),rows=rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['search','evolve'],required=True);p.add_argument('--kind',required=True)
    p.add_argument('--n',type=int,default=48);p.add_argument('--K',type=int,default=4);p.add_argument('--nu',type=float,default=.00125)
    p.add_argument('--seed',type=int,default=19);p.add_argument('--steps',type=int,default=160);p.add_argument('--T',type=float,default=2.);p.add_argument('--sample',type=float,default=.1);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    o=search(a.kind,a.seed,a.K,a.steps,a.out) if a.mode=='search' else evolve(a.kind,a.n,a.K,a.nu,a.seed,a.T,a.sample,a.out)
    o['capture_version']=22;o['status']='FINITE_ADVERSARIAL_TEST_ONLY'
    (a.out/'summary.json').write_text(json.dumps(o,indent=2,default=lambda x:x.item(),allow_nan=False))
    print(json.dumps({k:v for k,v in o.items() if k!='rows'},default=lambda x:x.item(),allow_nan=False),flush=True)
if __name__=='__main__':main()
