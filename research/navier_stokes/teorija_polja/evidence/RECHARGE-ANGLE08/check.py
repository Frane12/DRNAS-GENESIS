"""RECHARGE-ANGLE08: sampled same-field spectral ledger, not continuum certificate."""
import json, sys, hashlib, math
from pathlib import Path
import numpy as np
from scipy import fft
AX=(-3,-2,-1)
def ft(x): return fft.rfftn(x,axes=AX,norm='forward')
def iv(x): return fft.irfftn(x,axes=AX,norm='forward')
def cross(a,b): return np.cross(a,b,axis=0)
def dot(a,b): return np.sum(a*b,axis=0)
class Grid:
    def __init__(self,N,M,nu):
        self.N=N;self.M=M;self.nu=nu
        k=np.rint(fft.fftfreq(N)*N);self.k=np.array(np.meshgrid(k,k,np.arange(N//2+1),indexing='ij'))
        self.x=dot(self.k,self.k);self.mask=(np.max(abs(self.k),axis=0)<=M)&(self.x>0)
        self.weight=np.ones((1,1,N//2+1))*2;self.weight[...,0]=self.weight[...,-1]=1
        self.indices=np.ix_(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(M+1))
    def proj(self,u):return (u-self.k*dot(self.k,u)/np.maximum(1,self.x))*self.mask
    def ip(self,a,b):return float(np.sum(self.weight*dot(a.conj(),b).real))
    def Nl(self,u):return self.proj(ft(cross(iv(u),iv(1j*cross(self.k,u)))))
    def step(self,u,h):
        f=lambda v:self.Nl(v)-self.nu*self.x*v
        a=f(u);b=f(u+h*a/2);c=f(u+h*b/2);d=f(u+h*c)
        return self.proj(u+h*(a+2*b+2*c+d)/6)
    def lift(self,v):
        u=np.zeros(self.k.shape,complex);u[(slice(None),)+self.indices]=v;return u
    def initial(self,seed,energy):
        rng=np.random.default_rng(seed);u=np.zeros(self.k.shape,complex)
        for k in [(1,1,0),(1,0,1),(0,1,1),(2,0,0),(0,2,0),(0,0,2),(1,1,1)]:
            v=rng.normal(size=3)+1j*rng.normal(size=3);v-=np.array(k)*np.dot(k,v)/np.dot(k,k)
            u[(slice(None),)+k]=v
            if k[2]==0:u[(slice(None),)+tuple(-i for i in k)]=v.conj()
        u=self.proj(u);return u*math.sqrt(2*energy/self.ip(u,u))

def exact():
    # Finite-dimensional lift, arbitrary monotone weights, heat-only comparator.
    rng=np.random.default_rng(809);n=0;worst=0.
    for _ in range(3000):
        x=np.sort(rng.uniform(.25,30,12));w=np.clip((x-1)/3,0,1);s=rng.normal(size=(3,12));t=rng.normal(size=(3,12));h=s*np.exp(-rng.uniform(0,3)*x)
        sq=lambda v:float(np.sum(v*v)); q=lambda v:sq(v*np.sqrt(w))/sq(v)
        qs,qh,qt=q(s),q(h),q(t);assert qh<=qs+1e-12
        lower=(math.sqrt(sq(t)*qt)-math.sqrt(sq(h)*qh))**2+(math.sqrt(sq(t)*(1-qt))-math.sqrt(sq(h)*(1-qh)))**2
        assert lower<=sq(t-h)+1e-12
        if qt>=qs:
            ang=math.asin(math.sqrt(qt))-math.asin(math.sqrt(qs));assert sq(t)*math.sin(ang)**2<=lower+1e-12;n+=1
        worst=max(worst,qh-qs,lower-sq(t-h))
    return dict(floating_panels=3000,angular_applicable=n,max_positive_defect=worst)

def run(g,frames,label,ks=(2,3,4,8)):
    x=g.x;nu=g.nu;bands=[x<4,(x>=4)&(x<16),x>=16];masks=[x>=K*K/4 for K in ks];W=[np.clip((x-K*K)/(3*K*K),0,1) for K in ks]
    tracks=[[] for K in ks];active=[None]*len(ks);events=[];rows=[];E0=None;maxdef=0.;rho=1/16;r=1/4;d=31/32
    for t,u in frames:
        v=iv(u);N=g.Nl(u);E=g.ip(u,u)/2;Y=g.ip(u,x*u)
        if E0 is None:E0=E
        adv=[];ub=[u*b for b in bands];eb=np.array([g.ip(a,a)/2 for a in ub]);yb=np.array([g.ip(a,x*a) for a in ub])
        for a in ub:adv.append(-g.proj(ft(sum(v[j]*iv(1j*g.k[j]*a) for j in range(3)))))
        T=np.array([[g.ip(a,b) for b in adv] for a in ub]);defect=max(float(np.max(abs(T+T.T))),float(np.max(abs(T.sum(axis=1)-np.array([g.ip(a,N) for a in ub])))),math.sqrt(max(0,g.ip(N-sum(adv),N-sum(adv)))),abs(g.ip(u,N)))
        maxdef=max(maxdef,defect);rows.append(dict(t=t,E=E,Y=Y,critical_stress=g.ip(N,N/np.sqrt(np.maximum(x,1))),eb=eb.tolist(),yb=yb.tolist(),T=T.tolist()))
        for j,K in enumerate(ks):
            b=u*masks[j];n=N*masks[j];w=W[j];B=g.ip(b,b)/2;F=g.ip(u,w*u)/2;JB=g.ip(b,n);JF=g.ip(w*u,N);DB=g.ip(b,x*b);DF=g.ip(w*u,x*u);Z=F-rho*B
            q=F/B if B>1e-12*E0 else None;pr=JF-rho*JB-nu*(DF-rho*DB)+d*nu*K*K*Z
            A2=g.ip(n,n/np.maximum(x,1)); rec=dict(t=t,B=B,F=F,q=q,JB=JB,JF=JF,DB=DB,DF=DF,Z=Z,Pr=pr,A2=A2,E=E)
            tracks[j].append(rec)
            if q is None:active[j]=None;continue
            if q<=rho:
                active[j]=dict(start=rec.copy(),b=b.copy(),mem=np.zeros_like(b),last_n=n.copy(),last=rec.copy(),stress=0.,inflow=0.,back=0.,visc=0.)
                continue
            a=active[j]
            if a is None:continue
            h=t-a['last']['t'];decay=np.exp(-nu*x*h)
            a['mem']=decay*a['mem']+h/2*(decay*a['last_n']+n)
            for key,func in [('stress',lambda z:z['A2']),('inflow',lambda z:max(z['JB'],0)),('back',lambda z:max(-z['JB'],0)),('visc',lambda z:nu*z['DB'])]:a[key]+=h/2*(func(a['last'])+func(rec))
            a['last']=rec.copy();a['last_n']=n.copy()
            if q>=r:
                s=a['start'];tau=t-s['t'];heat=a['b']*np.exp(-nu*x*tau);Q=b-heat;Q2=g.ip(Q,Q);Bh=g.ip(heat,heat)/2;Fh=g.ip(heat,w*heat)/2;qh=Fh/Bh if Bh>0 else 0.
                geom=2*B*math.sin(math.asin(math.sqrt(r))-math.asin(math.sqrt(rho)))**2
                sharp=(math.sqrt(2*F)-math.sqrt(2*Fh))**2+(math.sqrt(max(0,2*(B-F)))-math.sqrt(max(0,2*(Bh-Fh))))**2
                den=-np.expm1(-2*nu*x*tau);weighted=2*nu*g.ip(Q,Q/np.where(den>0,den,1))
                memerr=math.sqrt(max(0,g.ip(Q-a['mem'],Q-a['mem'])));bal=B-s['B']-(a['inflow']-a['back']-a['visc'])
                # Endpoint geometric inequalities are independent of time quadrature.
                assert qh<=s['q']+1e-10 and Q2+1e-10>=sharp and sharp+1e-10>=geom
                events.append(dict(K=K,s=s['t'],t=t,clock=nu*K*K*tau,qs=s['q'],qt=q,qheat=qh,Bs=s['B'],Bt=B,Fs=s['F'],Ft=F,critical=K*B/nu**2,energy_loss=s['E']-E,Q2=Q2,angular_lower=geom,sharp_lower=sharp,weighted_stress_lower=weighted,stress_quad=a['stress'],stress_ratio=a['stress']/weighted if weighted else None,duhamel_error=memerr,band_in=a['inflow'],band_back=a['back'],band_visc=a['visc'],band_residual=bal,stress_margin=a['stress']-weighted))
                active[j]=None
    ts=np.array([z['t'] for z in rows]);tr=lambda a:np.trapezoid(a,ts,axis=0)
    E=np.array([z['E'] for z in rows]);Y=np.array([z['Y'] for z in rows]);eb=np.array([z['eb'] for z in rows]);yb=np.array([z['yb'] for z in rows]);T=np.array([z['T'] for z in rows]);pos=tr(np.maximum(T,0));neg=tr(np.maximum(-T,0));diss=nu*tr(yb);res=eb[-1]-eb[0]-(pos-neg).sum(axis=1)+diss
    stats=[]
    for K,rr in zip(ks,tracks):
        Bstar=max(z['B'] for z in rr);mx=0.;windows=0
        for b in range(1,len(rr)):
            if rr[b]['Z']<0:continue
            for a in range(b-1,-1,-1):
                h=rr[b]['t']-rr[a]['t']
                if h>1/(nu*K*K)+1e-12 or rr[a]['Z']<0:break
                mx=max(mx,rr[b]['Z']-math.exp(-d*nu*K*K*h)*rr[a]['Z']);windows+=1
        stats.append(dict(K=K,maxq=max((z['q'] for z in rr if z['q'] is not None),default=None),Bstar=Bstar,unresolved=sum(z['q'] is None for z in rr),sampled_windows=windows,S_sampled=mx/Bstar if Bstar else None))
    crit=float(tr([z['critical_stress'] for z in rows]));dyadic=[e for e in events if e['K'] in (2,4,8)];dyadic_cost=sum(e['K']*e['stress_quad'] for e in dyadic);dyadic_floor=sum(2*nu*e['K']*e['angular_lower'] for e in dyadic)
    assert dyadic_cost<=4*crit+1e-10
    return dict(case=label,N=g.N,nu=nu,samples=len(rows),critical_stress_quad=crit,dyadic_stress_quad=dyadic_cost,dyadic_stress_floor=dyadic_floor,E0=float(E[0]),Eend=float(E[-1]),energy_loss=float(E[0]-E[-1]),dissipation=float(nu*tr(Y)),energy_residual=float(E[-1]-E[0]+nu*tr(Y)),band_initial=eb[0].tolist(),band_final=eb[-1].tolist(),band_dissipation=diss.tolist(),positive_transfer=pos.tolist(),reverse_transfer=neg.tolist(),band_residual=res.tolist(),max_operator_defect=maxdef,events=events,scales=stats,rows=rows,tracks=tracks)

def local():
    out=[]
    for seed,energy,nu,N,dt in [(801,4,.01,24,.01),(801,4,.01,32,.01),(801,4,.01,24,.005),(802,2,.04,24,.01)]:
        g=Grid(N,(N-1)//3,nu);u=g.initial(seed,energy);steps=round(.8/dt);stride=round(.02/dt)
        def frames():
            nonlocal u
            for i in range(steps+1):
                if i%stride==0:yield i*dt,u.copy()
                if i<steps:u=g.step(u,dt)
        out.append(run(g,frames(),f'{seed}-{N}-{dt}'));print('CASE',out[-1]['case'],[(e['K'],e['s'],e['t']) for e in out[-1]['events']],flush=True)
    # Deliberately targeted 3D perturbation of a shear-advection family; not blind holdout.
    for N,dt in [(24,.005),(32,.005),(24,.0025)]:
        nu=.005;g=Grid(N,(N-1)//3,nu);xx,yy,zz=np.meshgrid(*([2*np.pi*np.arange(N)/N]*3),indexing='ij')
        u=g.proj(ft(np.array([2*np.sin(2*yy),.2*np.sin(2*zz),4*np.cos(2*xx)])))
        steps=round(.7/dt);stride=round(.01/dt)
        def frames():
            nonlocal u
            for i in range(steps+1):
                if i%stride==0:yield i*dt,u.copy()
                if i<steps:u=g.step(u,dt)
        out.append(run(g,frames(),f'shear3d-{N}-{dt}'));print('CASE',out[-1]['case'],[(e['K'],e['s'],e['t']) for e in out[-1]['events']],flush=True)
    return out

def archive(root):
    out=[]
    for path in sorted(Path(root).glob('*/meta.json')):
        z=json.loads(path.read_text());f=path.parent/'states.npy';h=hashlib.sha256()
        with f.open('rb') as stream:
            for chunk in iter(lambda:stream.read(1<<20),b''):h.update(chunk)
        assert h.hexdigest()==z['hash'];g=Grid(z['N'],z['M'],z['nu']);states=np.load(f,mmap_mode='r');assert len(states)==len(z['trace'])
        def frames():
            for i,row in enumerate(z['trace']):
                u=g.lift(states[i]);assert abs(g.ip(u,u)/2-row[1])<1e-10;yield row[0],u
        out.append(run(g,frames(),z['case']));print('ARCHIVE',z['case'],len(out[-1]['events']),flush=True)
    assert len(out)==3
    return out
if __name__=='__main__':
    mode=sys.argv[1];r=local() if mode=='local' else archive(sys.argv[3]);out=dict(scope='sampled T3 Galerkin; no continuum certificate; overlapping K not additive',exact=exact(),paths=r,global_R3='OPEN');Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('RECHARGE_FINAL',json.dumps(dict(exact=out['exact'],cases=[{k:v for k,v in x.items() if k not in ('rows','tracks','positive_transfer','reverse_transfer')} for x in r])))
