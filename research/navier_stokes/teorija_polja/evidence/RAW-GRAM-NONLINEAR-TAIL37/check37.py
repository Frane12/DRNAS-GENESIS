"""Full retained periodic NS: transport commutators and nonlinear tail audit.
R3 analytic statements are separate from this Galerkin replay.
"""
import json,sys,math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
for p in [ROOT.parent/'RAW-GRAM-MOVING-CLOCK36',ROOT/'parent',ROOT.parent/'terminal36']:
    if p.exists():sys.path.insert(0,str(p))
from check36 import MovingClock,NS,NU,M,B,U,initial34,helic
T=.01; DLOW=1.; TAILS=[2.,4.,6.,8.]
CASES=[(24,.005,'multiscale'),(32,.005,'multiscale'),(24,.0025,'multiscale'),(40,.005,'broad'),(48,.005,'broad'),(40,.0025,'broad')]
def norm(a):return float(np.linalg.norm(a.ravel()))
def ip(a,b):return float(np.vdot(a,b).real)
def l1(a):return float(np.sum(np.sqrt(np.sum(abs(a)**2,axis=0))))
def adv(m,l,u):
    p=m.phys(l)
    return -m.proj(m.fft(sum(p[j]*m.phys(1j*m.k[j]*u) for j in range(3))))
def translation(m,u,c):return -1j*np.einsum('j,jxyz->xyz',c,m.k)*u

def gauge(m,u,N,cut):
    # Least squares over real c for ||P_>cut(N - T_c u)||_2.
    mask=m.r>cut
    dirs=np.stack([translation(m,u,np.eye(3)[i])*mask for i in range(3)]).reshape(3,-1)
    f=(N*mask).ravel();G=(dirs.conj()@dirs.T).real;rhs=(dirs.conj()@f).real
    c=np.linalg.lstsq(G,rhs,rcond=1e-12)[0];res=N-translation(m,u,c)
    assert norm(res*mask)<=norm(N*mask)+1e-10
    return res,c

class Audit(MovingClock):
    def applyW(self,u,g,output):
        x=np.zeros_like(u);h=helic(self.m,u)[:,:,self.mask]
        x[:,self.mask]=np.sum(h*g[:,None,:],axis=0)
        return x*output
    def transport_channels(self,u,l):
        # Exact algebra with the actual retained projector. E includes its mask defect.
        m=self.m;T=lambda a:adv(m,l,a);h=T(u)
        hu=helic(m,u)[:,:,self.mask];hh=helic(m,h)[:,:,self.mask]
        g=self.weight(np.sum(abs(hu)**2,axis=1));dg=self.weight(2*np.sum((hu.conj()*hh).real,axis=1))
        out=np.zeros(4)
        for P,O,sgn in [(self.input,1,1.),(self.uv,self.uv,-1.)]:
            a=P*u;Na=m.N(a);wu=self.applyW(u,g,O);Ta=T(a);Wtu=self.applyW(h,g,O)
            terms=[ip(self.applyW(u,dg,O),Na),ip(Wtu-T(wu),Na),ip(wu,self.dn(a,P*h-Ta)),ip(wu,self.dn(a,Ta)-T(Na))]
            out+=sgn*np.array(terms)
        actual=self.eval(u,h)[1];return out,actual,abs(actual-out.sum())
    def tail_audit(self,u,N,l,v,Tv,D,H):
        m=self.m;ans=[]
        for c in TAILS:
            out=m.r>c; near=u*(m.r>c-DLOW);w=u*(m.r>c/2);z=v-w
            # c>=2d, so z has support d<r<=c/2 and cannot self-force above c.
            q1=adv(m,l,near)*out;q2=adv(m,near,l)*out;q3=(adv(m,v,w)+adv(m,w,z))*out
            err=max(norm(q1-Tv*out),norm(q2-D*out),norm(q3-H*out),norm(q1+q2+q3-N*out))
            cap=[l1(l)*norm(m.r*near),l1(m.r*l)*norm(near),l1(v)*norm(m.r*w)+l1(w)*norm(m.r*z)]
            vals=[norm(x) for x in (q1,q2,q3)]
            assert err<1e-10 and all(a<=b+1e-10 for a,b in zip(vals,cap))
            ans.append(dict(c=c,actual=norm(N*out),channels=vals,caps=cap,split_error=err))
        return ans

def run(n,dt,kind):
    m=NS(n);u=initial34(m,kind);a=Audit(m);steps=round(T/dt);dt=T/steps
    nodes,weights=np.polynomial.legendre.leggauss(3);keys=['F','C','transport','deformation','highhigh','transport_frozen','heat_comm','spectator_comm','test_comm','cut_comm','intrinsic_comm','cap','gauge_cap','best_cap'];led=np.zeros(len(keys));rows=[]
    err=dict(force_split=0.,constant=0.,direction_split=0.,transport_comm=0.,heat_split=0.,skew=0.,tail_split=0.,clock_ledger=0.,edge=0.,gauge_invariance=0.);stage_count=0;tail_checks=0;nodes_count=0
    def stage(u,t,endpoint=False):
        nonlocal stage_count,tail_checks,nodes_count
        N=m.N(u);l=u*(m.r<=DLOW);v=u-l;Tl=adv(m,l,u);Dl=adv(m,v,l);H=m.N(v);d=norm(N-Tl-Dl-H);err['force_split']=max(err['force_split'],d);assert d<1e-10
        err['skew']=max(err['skew'],abs(ip(u,Tl)));assert abs(ip(u,Tl))<1e-10
        r,c=gauge(m,u,N,B/2);boost=translation(m,u,np.array([1.,-2.,.5]));resboost,cb=gauge(m,u,N+boost,B/2);err['gauge_invariance']=max(err['gauge_invariance'],norm(resboost-r));assert norm(resboost-r)<1e-9
        tau=max(T-t,0.);base,bt=a.band_caps(u,N);cap,_=a.moving_caps(tau,base,bt);gbase,gbt=a.band_caps(u,r);gcap,_=a.moving_caps(tau,gbase,gbt);best=min(cap,gcap)
        total=np.zeros(11);total[0]=a.eval(u);phi=0.
        if tau>0:
            for hq,wq in zip((nodes+1)*tau/2,weights*tau/2):
                heat=np.exp(-NU*hq*m.s);z=heat*u;hf=heat*N
                f,df,_,_=a.eval(z,hf);phi+=wq*f
                parts=[a.eval(z,heat*f0)[1] for f0 in (Tl,Dl,H)]
                d=abs(df-sum(parts));err['direction_split']=max(err['direction_split'],d);assert d<1e-9
                const=a.eval(z,translation(m,z,np.array([1.,-2.,.5])))[1];err['constant']=max(err['constant'],abs(const));assert abs(const)<1e-9
                gdf=a.eval(z,heat*r)[1];err['gauge_invariance']=max(err['gauge_invariance'],abs(df-gdf));assert abs(df-gdf)<1e-9
                frozen=adv(m,l,z);heatcom=heat*Tl-frozen;hc=a.eval(z,heatcom)[1]
                terms,actual,defect=a.transport_channels(z,l);err['transport_comm']=max(err['transport_comm'],defect);assert defect<1e-9
                hs=abs(parts[0]-actual-hc);err['heat_split']=max(err['heat_split'],hs);assert hs<1e-9
                total[1:]+=wq*np.r_[df,parts,actual,hc,terms];nodes_count+=1
        assert abs(total[1])<=best+1e-10*max(1.,best)
        e=np.sum(abs(u)**2,axis=0);err['edge']=max(err['edge'],float(np.sum(e*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(e*m.s**2),1e-300)))
        stage_count+=1
        tails=a.tail_audit(u,N,l,v,Tl,Dl,H) if endpoint else []
        tail_checks+=len(tails);err['tail_split']=max([err['tail_split']]+[x['split_error'] for x in tails])
        return N-NU*m.s*u,np.r_[total,cap,gcap,best],phi,dict(t=t,gauge=c.tolist(),Nnorm=norm(N*(m.r>B/2)),gauge_norm=norm(r*(m.r>B/2)),tail=tails,boosted_norm=norm((N+boost)*(m.r>B/2)),boosted_gauge_norm=norm(resboost*(m.r>B/2)))
    for j in range(steps+1):
        t=j*dt;A,ra,phi,d=stage(u,t,True)
        if j==0:p0=phi
        de=abs(led[0]-(p0-phi+led[1]));err['clock_ledger']=max(err['clock_ledger'],de);rows.append(dict(**d,Phi=phi,rates=dict(zip(keys,ra.tolist())),integrals=dict(zip(keys,led.tolist())),ledger_error=de))
        if j==steps:break
        b,rb,_,_=stage(u+dt*A/2,t+dt/2);c,rc,_,_=stage(u+dt*b/2,t+dt/2);d,rd,_,_=stage(u+dt*c,t+dt)
        led+=dt*(ra+2*rb+2*rc+rd)/6;u=m.proj(u+dt*(A+2*b+2*c+d)/6)
    assert err['clock_ledger']<1e-6
    return dict(n=n,dt=dt,kind=kind,T=T,stages=stage_count,heat_nodes=nodes_count,tail_checks=tail_checks,defects=err,initial_Phi=p0,integrals=dict(zip(keys,led.tolist())),rows=rows)
if __name__=='__main__':
    ids=range(len(CASES)) if len(sys.argv)==1 else map(int,sys.argv[1:])
    for i in ids:
        d=run(*CASES[i]);(ROOT/f'part{i}.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps({k:v for k,v in d.items() if k!='rows'}),flush=True)
