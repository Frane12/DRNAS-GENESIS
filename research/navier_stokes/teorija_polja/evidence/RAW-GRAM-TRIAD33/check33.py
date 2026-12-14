"""Averaged Gram weight and closed helical triads. Periodic Galerkin checks only."""
import itertools,json,math,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
# Local archive: extract parent_archive.zip to parent/. Repository: unchanged siblings.
for p in [ROOT.parent/'RAW-MOMENT-GRAM31',ROOT.parent/'RAW-CURL-DEFECT30',ROOT.parent/'RAW-TERMINAL-FORCE27',ROOT.parent/'RAW-GRAM-EXCHANGE32',ROOT/'parent']:
    sys.path.insert(0,str(p))
try:
    from check32 import initial, NS, NU, curl
except ImportError:
    from check32_parent import initial, NS, NU, curl
from itertools import product
T=.05; PANELS=[(1.,2.),(1.,3.)]
SIGNS=np.array(list(product([-1,1],repeat=3)))
CASES=[(24,.005,k) for k in ('generic','two_signed','multiscale')]+[(32,.005,k) for k in ('generic','two_signed','multiscale')]+[(32,.0025,k) for k in ('generic','multiscale')]

def theta(r,B):return np.clip((r-B)/B,0,1)
def helic(m,u):
    cu=curl(m,u)*np.divide(1,m.r,out=np.zeros_like(m.r),where=m.r>0)
    return np.stack([(u-cu)/2,(u+cu)/2])

def geometry_check():
    rng=np.random.default_rng(41633);n=20000
    p=rng.normal(size=(n,3))*10**rng.uniform(-3,3,(n,1));q=rng.normal(size=(n,3))*10**rng.uniform(-3,3,(n,1));r=-p-q
    vv=np.stack([p,q,r],axis=1);rad=np.linalg.norm(vv,axis=2);idx=np.argsort(rad,axis=1);vv=np.take_along_axis(vv,idx[:,:,None],axis=1);rad=np.take_along_axis(rad,idx,axis=1)
    P,Q,R=rad.T;ph=vv/rad[:,:,None]
    # Stable normal from shortest and longest, oriented as p cross q.
    raw=np.cross(ph[:,2],ph[:,0]);nn=raw/np.linalg.norm(raw,axis=1)[:,None];e=np.cross(nn[:,None,:],ph);area=np.linalg.norm(raw,axis=1)*P*R
    B=R*10**rng.uniform(-1.5,.4,n);b=R[:,None]*rng.uniform(-3,3,(n,6));mu=rng.uniform(.01,2,(n,6));mu/=mu.sum(axis=1)[:,None];mb=np.sum(mu*(abs(b)>B[:,None]),axis=1);db=np.sum(mu*b*b*(abs(b)>B[:,None]),axis=1);W=(np.sqrt(mb)*R+np.sqrt(db))**2
    max_tri=0.;max_formula=0.;max_avg=0.;max_vand=0.;repeat=0
    for sig in SIGNS:
        x=rad*sig[None,:];h=(e+1j*sig[None,:,None]*nn[:,None,:])/np.sqrt(2)
        triple=np.sum(h[:,0]*np.cross(h[:,1],h[:,2]),axis=1)
        pred=1j*area/(2*np.sqrt(2)*P*Q*R)*x.sum(axis=1)
        max_formula=max(max_formula,float(np.max(abs(triple-pred))));assert max_formula<1e-8
        a,c,d=x.T;vand=(c-a)*(d-a)*(d-c)
        coeff=abs(vand*triple);rat=coeff/(P*Q*R);max_vand=max(max_vand,float(max(rat)));assert max(rat)<4*np.sqrt(2)+1e-8
        g=np.sum((x[:,:,None]-b[:,None,:])**2*theta(np.minimum(abs(x[:,:,None]),abs(b[:,None,:])),B[:,None,None])*mu[:,None,:],axis=2)
        delta=g[:,0]*(d-c)+g[:,1]*(a-d)+g[:,2]*(c-a)
        rat=abs(delta*triple)/np.maximum(P*W,1e-300);max_avg=max(max_avg,float(max(rat)));assert np.max(rat)<=9+1e-8
        # All three outside the transition: averaged weight quadratic.
        ma=np.sum(mu*theta(abs(b),B[:,None]),axis=1);sel=P>=2*B
        if np.any(sel):
            max_tri=max(max_tri,float(np.max(abs(delta[sel]-ma[sel]*vand[sel])/np.maximum(R[sel]**3,1e-300))));assert max_tri<1e-10
        # Repeated signed value => zero cyclic coefficient for ANY scalar weight.
        xx=x.copy();xx[:,1]=xx[:,0];aa,cc,dd=xx.T
        gg=np.sum((xx[:,:,None]-b[:,None,:])**2*theta(np.minimum(abs(xx[:,:,None]),abs(b[:,None,:])),B[:,None,None])*mu[:,None,:],axis=2)
        zz=gg[:,0]*(dd-cc)+gg[:,1]*(aa-dd)+gg[:,2]*(cc-aa);assert np.max(abs(zz))<1e-12;repeat+=len(zz)
    return dict(pairs=n,helicity_triples=n*8,repeated_value_controls=repeat,max_unit_triple_error=max_formula,max_interior_kernel_over_PQR=max_vand,max_averaged_kernel_over_PW=max_avg,max_quadratic_reduction_scaled_error=max_tri)

class Avg:
    def __init__(self,m):
        self.m=m;self.mask=m.mask&(m.r>0);self.r=m.r[self.mask];self.s=m.s[self.mask];self.k=m.k[:,self.mask].T.astype(int);self.rad, self.bin=np.unique(self.r,return_inverse=True);self.sign=np.array([-1,1]);self.x=self.sign[:,None]*self.r[None,:];self.xrad=self.sign[:,None]*self.rad[None,:]
        self.data=[]
        for M,B in PANELS:
            ends=np.unique(np.r_[B,self.rad[(self.rad>B)&(self.rad<2*B)],2*B]);mid=(ends[:-1]+ends[1:])/2;w=np.diff(ends)/B;h=self.rad[None,:]>mid[:,None]
            self.data.append((M,B,mid,w,h,theta(np.minimum(self.rad[:,None],self.rad[None,:]),B)))
    def snap(self,u,N):
        m=self.m;hp=helic(m,u)[:,:,self.mask];hn=helic(m,N)[:,:,self.mask];e=np.sum(abs(hp)**2,axis=1);binned=np.stack([np.bincount(self.bin,weights=e[i],minlength=len(self.rad)) for i in range(2)])
        w0=binned.sum(axis=0);w1=(binned*self.xrad).sum(axis=0);w2=(binned*self.xrad**2).sum(axis=0)
        nprod=np.sum((hp.conj()*hn).real,axis=1);rows=[];defect=0.
        for M,B,mid,w,h,theta_min in self.data:
            mL=h@w0;hL=h@w1;dL=h@w2;Y=mL*dL-hL*hL
            # Independent cut average and pairwise theta formula.
            gl=(mL[:,None,None]*self.xrad[None,:,:]**2-2*hL[:,None,None]*self.xrad[None,:,:]+dL[:,None,None])*h[:,None,:]
            direct=np.einsum('j,jkl->kl',w,gl)
            formula=self.xrad**2*(theta_min@w0)[None,:]-2*self.xrad*(theta_min@w1)[None,:]+(theta_min@w2)[None,:]
            er=float(np.max(abs(formula-direct)));defect=max(defect,er);assert er<1e-10
            g=formula[:,self.bin];f=u*(m.r>M);nm=m.N(f);nh=helic(m,nm)[:,:,self.mask];npH=np.sum((hp.conj()*nh).real,axis=1)
            S=float(np.sum(g*nprod));Remainder=float(np.sum(g*npH));lowprod=nprod-npH;lp=np.stack([np.bincount(self.bin,weights=lowprod[i],minlength=len(self.rad)) for i in range(2)])
            lowcuts=np.einsum('jkl,kl->j',gl,lp);lowavg=float(w@lowcuts);lowabs=float(w@abs(lowcuts));assert abs(S-Remainder-lowavg)<1e-10
            visc=NU*float(np.sum(g*e*self.s));y=float(w@Y)
            # Independently signed source at each fixed cut; average.
            nbin=np.stack([np.bincount(self.bin,weights=nprod[i],minlength=len(self.rad)) for i in range(2)])
            percut=np.einsum('jkl,kl->j',gl,nbin);assert abs(float(w@percut)-S)<1e-10
            rows.append(dict(M=M,B=B,Y=y,S=S,remaining=Remainder,low_signed=lowavg,low_abs=lowabs,viscous=visc,Ydot=2*(S-visc),cut_min=float(min(percut)),cut_max=float(max(percut)),cut_weight_defect=er))
        return rows,defect

def run(n,dt,kind):
    m=NS(n);u=initial(m,kind);a=Avg(m);steps=round(T/dt);dt=T/steps;out=[];led=np.zeros((len(PANELS),5));maxerr=0.;maxedge=0.;maxweight=0.;maxdiv=0.;fields=[]
    def stage(u):
        nonlocal maxweight,maxedge,maxdiv
        N=m.N(u);r,e=a.snap(u,N);maxweight=max(maxweight,e);ee=np.sum(abs(u)**2,axis=0);maxedge=max(maxedge,float(np.sum(ee*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(ee*m.s**2),1e-300)));maxdiv=max(maxdiv,float(np.max(abs(np.sum(m.k*u,axis=0)))))
        rate=np.array([[z['Ydot'],z['S'],z['remaining'],z['low_abs'],z['viscous']] for z in r]);return N-NU*m.s*u,r,rate
    for j in range(steps+1):
        A,r,ra=stage(u)
        if j==0:y0=np.array([z['Y'] for z in r]);fields.append(u.copy())
        err=float(max(abs(np.array([z['Y'] for z in r])-y0-led[:,0])));maxerr=max(maxerr,err)
        out.append(dict(t=j*dt,rows=r,ledger=led.tolist()))
        if j==steps:fields.append(u.copy());break
        B,_,rb=stage(u+dt*A/2);C,_,rc=stage(u+dt*B/2);D,_,rd=stage(u+dt*C);led+=dt*(ra+2*rb+2*rc+rd)/6;u=m.proj(u+dt*(A+2*B+2*C+D)/6)
    assert maxerr<1e-5
    return dict(n=n,dt=dt,kind=kind,stage_evaluations=4*steps+1,panel_checks=2*(4*steps+1),weight_defect=maxweight,Y_ledger=maxerr,Q_edge=maxedge,div=maxdiv,rows=out),fields

# Full closed triad replay of a diagnostic Fourier polynomial with |k_i|<=4.
# Evolution grids remain 24/32; diagnostic truncation is NOT the full field.
def triad_replay(u,n):
    m=NS(n);cut=m.mask&(m.r>0)&(np.max(abs(m.k),axis=0)<=4);w=u*cut
    hp=helic(m,w)[:,:,cut].transpose(0,2,1);ks=m.k[:,cut].T.astype(int);rr=np.linalg.norm(ks,axis=1);nm=len(ks);look={tuple(k):i for i,k in enumerate(ks)}
    # Unique closed triples, including both sign-reflected triples. Repeated indices are collinear and give zero.
    tr=[]
    for i in range(nm):
        targets=-ks[i]-ks[i+1:]
        for j,k in enumerate(targets,start=i+1):
            l=look.get(tuple(k),-1)
            if l>j:tr.append((i,j,l))
    tr=np.array(tr,dtype=np.int32);ii,jj,kk=tr.T;rad=rr[tr];B=2.;M=1.;V=w*(m.r>M);N=m.N(V);mavg=Avg(m);d,_=mavg.snap(w,m.N(w));fft_avg=d[0]['remaining']
    # fixed L and average weights built independently by direct sums over signed spectral atoms.
    xx=np.stack([-rr,rr]);mu=np.sum(abs(hp)**2,axis=2);atoms=xx.ravel();mass=mu.ravel();L=2.5
    gt=np.sum((xx[:,:,None]-atoms[None,None,:])**2*theta(np.minimum(abs(xx[:,:,None]),abs(atoms[None,None,:])),B)*mass[None,None,:],axis=2)
    gf=(xx**2*np.sum(mass[abs(atoms)>L])-2*xx*np.sum((mass*atoms)[abs(atoms)>L])+np.sum((mass*atoms**2)[abs(atoms)>L]))*(rr>L)
    fft_fixed=float(np.sum(gf*np.sum((hp.conj()*helic(m,N)[:,:,cut].transpose(0,2,1)).real,axis=2)))
    # For each helical triple use exact cyclic factor. Unordered triples account for six permutations.
    act=np.min(rad,axis=1)>M;tr=tr[act];ii,jj,kk=tr.T;rad=rr[tr];nh=np.sum(rad>L,axis=1);interior=np.min(rad,axis=1)>2*B
    sums=np.zeros((2,4));absums=np.zeros((2,4));rawabs=np.zeros(2);maxV=0.;repeat=0
    for sg in product([0,1],repeat=3):
        a,b,c=sg; x,y,z=xx[a,ii],xx[b,jj],xx[c,kk];T0=np.sum(hp[a,ii]*np.cross(hp[b,jj],hp[c,kk]),axis=1).real;vand=(y-x)*(z-x)*(z-y)
        for widx,weight in enumerate([gf,gt]):
            w1,w2,w3=weight[a,ii],weight[b,jj],weight[c,kk];parts=np.array([w1*(z-y),w2*(x-z),w3*(y-x)]);delta=parts.sum(axis=0);v=delta*T0;rawabs[widx]+=float(np.sum(np.sum(abs(parts),axis=0)*abs(T0)))
            cats=nh if widx==0 else np.where(interior,3, np.sum(rad>B,axis=1).clip(0,2));
            for k in range(4):
                flag=cats==k;sums[widx,k]+=float(np.sum(v[flag]));absums[widx,k]+=float(np.sum(abs(v[flag])))
            if widx==0:
                flag=nh==3;ma=float(np.sum(mass[abs(atoms)>L]));maxV=max(maxV,float(np.max(abs(delta[flag]-ma*vand[flag]),initial=0.)))
            else:
                ma=float(np.sum(mass*theta(abs(atoms),B)));maxV=max(maxV,float(np.max(abs(delta[interior]-ma*vand[interior]),initial=0.)))
            equal=(x==y)|(y==z)|(x==z);repeat+=int(equal.sum());assert np.max(abs(delta[equal]),initial=0.)<1e-10
    got=sums.sum(axis=1);expected=np.array([fft_fixed,fft_avg]);err=float(max(abs(got-expected)));assert err<1e-10,(got,expected)
    assert maxV<1e-10
    return dict(n=n,diagnostic_max_component=4,retained_modes=nm,triples=int(len(tr)),helicity_cases=int(len(tr)*8),repeated_signed_checks=repeat,fixed_L=L,B=B,M=M,fft_fixed=fft_fixed,fft_avg=fft_avg,triad_fixed=float(got[0]),triad_avg=float(got[1]),max_fft_defect=err,max_vandermonde_defect=maxV,fixed_channels=sums[0].tolist(),averaged_channels=sums[1].tolist(),fixed_abs_channels=absums[0].tolist(),avg_abs_channels=absums[1].tolist(),raw_uncycled_abs=rawabs.tolist(),fixed_cyclic_abs_over_uncycled=float(absums[0].sum()/max(rawabs[0],1e-300)),avg_cyclic_abs_over_uncycled=float(absums[1].sum()/max(rawabs[1],1e-300)),fixed_signed_over_cyclic_abs=float(abs(got[0])/max(absums[0].sum(),1e-300)),avg_signed_over_cyclic_abs=float(abs(got[1])/max(absums[1].sum(),1e-300)))

if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='geometry':
        result=geometry_check();(ROOT/'geometry.json').write_text(json.dumps(result,indent=2));print(result,flush=True);sys.exit()
    ids=range(len(CASES)) if len(sys.argv)==1 else map(int,sys.argv[1:]);
    for i in ids:
        d,fields=run(*CASES[i]);(ROOT/f'part{i}.json').write_text(json.dumps(d,indent=2));print({k:v for k,v in d.items() if k!='rows'},flush=True)
        if i in (3,4,5):
            # replay initial and final for three 32^3 runs, projected only for diagnostics
            z=[triad_replay(u,d['n']) for u in fields];(ROOT/f'triads{i}.json').write_text(json.dumps(z,indent=2));print('triads',i,z,flush=True)
