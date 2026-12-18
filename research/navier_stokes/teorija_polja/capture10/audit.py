"""CAPTURE10: padded continuum-at-Galerkin-state audit; not continuum DNS proof."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np

def grid(n):
    k=np.array(np.meshgrid(*[np.fft.fftfreq(n,1/n)]*3,indexing='ij'))
    q=(k*k).sum(0)
    return k,q,np.where(q,q,1)
def fft(a): return np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
def inv(a): return np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def curl(a,k): return 1j*cross(k,a)
def project(a,k,safe): return a-k*(k*a).sum(0)/safe
def inner(a,b): return float(np.real(np.vdot(a,b)))

class Audit:
    def __init__(self,n):
        self.n=n; self.m=3*n//2
        assert n%2==0 and self.m>4*(math.ceil(n/3)-1)
        self.k,self.q,self.safe=grid(self.m)
        self.idx=np.ix_(*[np.fft.fftfreq(n,1/n).astype(int)%self.m]*3)
    def pad(self,a):
        b=np.zeros((3,self.m,self.m,self.m),complex)
        b[(slice(None),)+self.idx]=a
        return b
    def eval(self,a,R,N,nu):
        k,q,safe=self.k,self.q,self.safe
        b=self.pad(a); rb=self.pad(R); nb=self.pad(N)
        u=inv(b); wh=curl(b,k); w=inv(wh)
        grad=inv(1j*b[:,None]*k[None]); S=(grad+grad.swapaxes(0,1))/2
        sw=np.einsum('ij...,j...->i...',S,w)
        P=float(np.mean((w*sw).sum(0))); stretch=float(np.mean((sw*sw).sum(0)))
        ph=fft(np.einsum('ij...,ji...->...',grad,grad))/safe; ph[0,0,0]=0
        # pressure local signed contribution, independently of the RHS.
        pressure_local=np.zeros_like(w[0])
        for i in range(3):
            for j in range(i,3):
                pressure_local+=(1 if i==j else 2)*w[i]*w[j]*inv(k[i]*k[j]*ph)
        pressure=float(pressure_local.mean())
        pressure_pos=float(np.maximum(pressure_local,0).mean())
        pressure_neg=float(np.minimum(pressure_local,0).mean())
        del grad,S,pressure_local,ph
        full=project(fft(cross(u,w)),k,safe); del u
        # Frechet derivative of P along any Fourier-space vector v:
        # 2 <curl v, S w> + <w_i w_j, partial_j v_i>.
        # Construct its Fourier dual without storing nine extra complex arrays.
        dual=2*curl(fft(sw),k)
        for i in range(3):
            for j in range(3):
                dual[i]-=1j*k[j]*fft(w[i]*w[j])
        visc=inner(dual,-nu*q*b)
        pd_gal=inner(dual,rb)
        pd_full=inner(dual,full-nu*q*b)
        omitted=inner(dual,full-nb)
        projected_delta=full[(slice(None),)+self.idx]-N
        # Only modes retained by the base Galerkin mask are compared.
        nk=np.array(np.meshgrid(*[np.fft.fftfreq(self.n,1/self.n)]*3,indexing='ij'))
        keep=np.max(abs(nk),axis=0)<self.n/3
        retain_error=float(np.max(abs(projected_delta[:,keep])))
        continuum=stretch+pressure+visc
        return dict(P=P,stretch=stretch,pressure=pressure,pressure_positive=pressure_pos,pressure_negative=pressure_neg,
                    visc=visc,Pdot_full=pd_full,Pdot_galerkin=pd_gal,omitted_Pdot=omitted,
                    continuum_identity_error=abs(pd_full-continuum),
                    projection_ledger_error=abs(pd_gal+omitted-pd_full),
                    retained_rhs_error=retain_error,old_gap=pd_gal-continuum,
                    Lambda=continuum/stretch if stretch>1e-14 else None)

def records(rows,r):
    keys=('t','tau','Z','P','stretch','pressure','pressure_positive','pressure_negative','visc','Pdot_full','Pdot_galerkin','omitted_Pdot')
    def at(a,b,f):
        x={k:a[k]+f*(b[k]-a[k]) for k in keys}
        x['Z']=math.exp(math.log(a['Z'])+f*math.log(b['Z']/a['Z']))
        return x
    start={k:rows[0][k] for k in keys}; points=[start]; target=start['Z']*r; out=[]
    for a,b in zip(rows,rows[1:]):
        if b['Z']>a['Z']:
            while a['Z']<target<=b['Z']:
                f=math.log(target/a['Z'])/math.log(b['Z']/a['Z'])
                end=at(a,b,f);end['Z']=target;points.append(end)
                denom=2*target**2
                def tr(key,absolute=False):
                    return sum((y['t']-x['t'])*(abs(x[key])+abs(y[key]) if absolute else x[key]+y[key])/2/denom for x,y in zip(points,points[1:]))
                e={k:tr(k) for k in keys[4:]}
                e.update(index=len(out),Z_start=start['Z'],Z_end=target,t_start=start['t'],t_end=end['t'],clock=end['tau']-start['tau'],
                         renewal=(end['P']-start['P'])/denom,omitted_absolute=tr('omitted_Pdot',True))
                e['renewal_error']=abs(e['Pdot_galerkin']-e['renewal'])
                e['continuum_split_error']=abs(e['Pdot_full']-e['stretch']-e['pressure']-e['visc'])
                e['projection_split_error']=abs(e['Pdot_galerkin']+e['omitted_Pdot']-e['Pdot_full'])
                e['Lambda_integrated']=e['Pdot_full']/e['stretch'] if e['stretch']>1e-14 else None
                e['projection_fraction']=e['omitted_absolute']/e['stretch'] if e['stretch']>1e-14 else None
                out.append(e);start=end;points=[end];target*=r
        points.append({k:b[k] for k in keys})
    return dict(count=len(out),records=out,factor=r)

def run(n,nu,case,dt,T,sample,seed,out):
    k,q,safe=grid(n); keep=np.max(abs(k),axis=0)<n/3
    def proj(a): return project(a,k,safe)*keep
    def nl(a):return proj(fft(cross(inv(a),inv(curl(a,k)))))
    def rhs(a): return nl(a)-nu*q*a
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    if case=='tg': v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    elif case=='beltrami': v=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
    elif case=='recovery':
        assert 2<=seed<n/3
        v=np.array([np.sin(y),0*y,np.sin(x)-np.cos(x)*np.sin(y)+seed**(-2.5)*np.sin(seed*y)])
    elif case=='mixed': v=np.array([np.sin(z)+np.cos(y)+.8*np.sin(3*y)*np.cos(2*z),np.sin(x)+np.cos(z)+.8*np.sin(3*z)*np.cos(2*x),np.sin(y)+np.cos(x)+.8*np.sin(3*x)*np.cos(2*y)])
    else:
        rng=np.random.default_rng(seed);v=np.zeros((3,n,n,n))
        for _ in range(32):
            m=rng.integers(-3,4,3); phase=rng.uniform(0,2*np.pi);amp=rng.normal(size=3)
            if np.any(m):v+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    a=proj(fft(v));a[:,0,0,0]=0
    if case!='recovery':a/=np.sqrt(np.sum(abs(a)**2))
    E0=inner(a,a)/2; Z0=inner(curl(a,k),curl(a,k))/2
    audit=Audit(n);steps=round(T/dt);dt=T/steps;stride=max(1,round(sample/dt))
    rows=[];zmax=Z0
    for i in range(steps+1):
        N=nl(a);R=N-nu*q*a
        wh=curl(a,k);Z=inner(wh,wh)/2;zmax=max(zmax,Z)
        if i%stride==0 or i==steps:
            E=inner(a,a)/2; D=nu*float(np.sum(q*abs(wh)**2));d=audit.eval(a,R,N,nu)
            d.update(t=i*dt,E=E,Z=Z,D=D,tau=(E0-E)/(2*nu),C=(d['P']-D)/(2*Z),
                     E_balance_error=abs(inner(a,R)+2*nu*Z),Z_balance_error=abs(inner(wh,curl(R,k))-(d['P']-D)))
            rows.append(d)
            assert d['continuum_identity_error']<1e-8*(1+abs(d['Pdot_full'])), d
            assert d['projection_ledger_error']<1e-8*(1+abs(d['Pdot_full'])),d
            assert d['retained_rhs_error']<1e-8 and d['Z_balance_error']<1e-8 and d['E_balance_error']<1e-8,d
        if i<steps:
            b=rhs(a+dt*R/2);c=rhs(a+dt*b/2);d=rhs(a+dt*c);a=proj(a+dt*(R+2*b+2*c+d)/6)
    if case=='beltrami':
        assert max(abs(r['Z']/Z0-math.exp(-2*nu*r['t'])) for r in rows)<1e-8
        assert max(abs(r['Pdot_full']) for r in rows)<1e-8
    if case=='recovery':
        assert abs(rows[0]['Pdot_full']-(5/16-nu))<1e-8
    s=dict(capture_version=10,case=case,n=n,padded_n=audit.m,nu=nu,seed=seed,dt=dt,sample_stride=stride,T=T,E0=E0,Z0=Z0,Zmax=zmax,sampled_Zmax=max(r['Z'] for r in rows),
           samples=len(rows),status='RESEARCH_ONLY',series={name:records(rows,f) for name,f in [('doubling',2.),('sqrt2',math.sqrt(2.)),('quarter_octave',2.**.25)]})
    for key in ('continuum_identity_error','projection_ledger_error','retained_rhs_error','E_balance_error','Z_balance_error','old_gap'):
        s['max_'+key]=max(abs(r[key]) for r in rows)
    out.mkdir(parents=True,exist_ok=True)
    with (out/'history.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
    (out/'summary.json').write_text(json.dumps(s,indent=2,allow_nan=False))
    print(json.dumps(s,allow_nan=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=32);p.add_argument('--nu',type=float,default=.005)
    p.add_argument('--case',choices=['tg','mixed','random','beltrami','recovery'],default='tg')
    p.add_argument('--seed',type=int,default=17);p.add_argument('--dt',type=float,default=.005)
    p.add_argument('--T',type=float,default=4);p.add_argument('--sample',type=float,default=.025)
    p.add_argument('--out',type=Path,default=Path('capture-out'));a=p.parse_args()
    run(a.n,a.nu,a.case,a.dt,a.T,a.sample,a.seed,a.out)
