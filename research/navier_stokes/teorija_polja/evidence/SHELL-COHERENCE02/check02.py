"""SHELL-COHERENCE02: full nonlinear log-shell curvature on existing NS09 states.
No DNS, interval enclosure, or universal regularity claim. Periodic volume means.
"""
from fractions import Fraction as F
from random import Random
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
from scipy import fft

HASH={
 '96-80':'3db5cfbb3ff8c3aa03af24964eaeee335bf26db0456df74b183db486b0e65060',
 '96-160':'b7c3f79a8280985acc9ee9a9709696d8ad1b93b2fec8ca283a9d6bcf39cbc6df',
 '128-80':'34c507117537debb92bd2caf628b3235b94a30ab756b05c62df2e617893ba98e'}
TRIPLET=(98,130,218)

def exact():
    rng=Random(26121402); checks=0
    for _ in range(2500):
        x=sorted(rng.sample(range(1,500),8)); r=F(rng.randrange(1,500)*2+1,2)
        ds=[F(rng.randrange(1,40),rng.randrange(1,20)) for k in x]
        alpha=[F(rng.randrange(-40,41),rng.randrange(1,20)) for k in x]
        D=sum(ds); mu=sum(d*a for d,a in zip(ds,alpha))/D
        z=[1/(F(k)-r) for k in x]; zb=sum(d*t for d,t in zip(ds,z))/D
        V=sum(d*(a-mu)**2 for d,a in zip(ds,alpha))
        Q=sum(d*(t-zb)**2 for d,t in zip(ds,z)); B=sum(d*(a-mu)*(t-zb) for d,a,t in zip(ds,alpha,z))
        assert Q>0; checks+=1
        R=sum(d*((a-mu)-B/Q*(t-zb))**2 for d,a,t in zip(ds,alpha,z))
        assert V==R+B*B/Q and R>=0; checks+=1
        a,b,c=x[:3]; cc=[F(c-b,c-a),F(-1),F(b-a,c-a)]
        assert sum(cc)==sum(t*k for t,k in zip(cc,x[:3]))==0; checks+=1
        moment=sum(t*(k-r)*al for t,k,al in zip(cc,x[:3],alpha[:3]))
        H=sum(t*t*(k-r)**2/d for t,k,d in zip(cc,x[:3],ds[:3]))
        assert moment*moment<=H*R; checks+=1
        # Any common coherent coefficient, plus an arbitrary inverse-root
        # correction, yields an affine logarithmic rate and zero curvature.
        al=[F(7,3)+F(5,2)*t for t in z]
        assert sum(t*(k-r)*v for t,k,v in zip(cc,x[:3],al[:3]))==0; checks+=1
    return checks

class Grid:
    def __init__(self,n):
        q=np.rint(fft.fftfreq(n,1/n)); self.k=np.array(np.meshgrid(q,q,np.arange(n//2+1),indexing='ij'))
        self.x=(self.k*self.k).sum(axis=0).astype(np.int32); self.mask=np.max(abs(self.k),axis=0)<n/3
        self.wt=np.ones(n//2+1);self.wt[1:-1]=2
    def inv(self,v):return fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
    def hat(self,u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward',workers=1)
    def proj(self,v):return (v-self.k*((self.k*v).sum(axis=0)/np.maximum(self.x,1)))*self.mask
    def N(self,v):return self.proj(self.hat(np.cross(self.inv(v),self.inv(1j*np.cross(self.k,v,axis=0)),axis=0)))
    def adv(self,v):
        u=self.inv(v)
        return -self.proj(self.hat(sum(u[i]*self.inv(1j*self.k[i]*v) for i in range(3))))
    def shell(self,a,b):return np.bincount(self.x.ravel(),weights=((a.conj()*b).real.sum(axis=0)*self.wt).ravel())

def diagnostic(g,u,nu,old):
    K=8; U=g.shell(u,u); x=np.arange(len(U),dtype=float)
    wgt=lambda k:np.clip((x/k**2-1)/3,0.,1.)
    B,A,C=[float(U@wgt(k)/2) for k in (K/2,K,2*K)]
    c=nu**2/(16*K); M=B+c; w=A/(A+c/2); s=C/(A+c/2); P=A/M*s; d=s*(1-w)
    q=1. if P==0 else 1+3*P/d if P<=d else 4+12*(P-d)/w
    root=q*K*K; G=w*wgt(2*K)+d*wgt(K)-P*wgt(K/2)
    m=(x-root)*G; assert m.min()>-1e-10; m=np.maximum(m,0.)
    N=g.N(u); alt=g.adv(u); op=float(np.sqrt(g.shell(N-alt,N-alt).sum()))
    assert op<1e-9 and abs(g.shell(u,N).sum())<1e-10
    T=g.shell(u,N)
    # Full-u source, not a surrogate; cutoff b used only for the paired check.
    lo=0
    while 64*(lo+1)**5<K**4:lo+=1
    b=u*(g.x>lo); Tb=g.shell(b,g.N(b))
    DD=nu*m*U/M; JJ=G*T/M; Jb=G*Tb/M
    sel=DD>0; D=float(DD.sum()); J=float(JJ.sum()); assert D>0
    assert np.all(x[sel]!=root)
    a=np.sqrt(DD[sel]); y=JJ[sel]/(2*a); z=a/(x[sel]-root)
    mu=J/(2*D); y0=y-mu*a; z0=z-a*np.dot(a,z)/D
    Q=float(np.dot(z0,z0)); cov=float(np.dot(y0,z0)); V=float(y0@y0)
    projection=cov*cov/Q if Q>0 else 0.
    R=float(np.dot(y0-cov/Q*z0,y0-cov/Q*z0)) if Q>0 else V
    assert abs(V-R-projection)<1e-10*max(1.,V)
    Vb=float(np.sum((Jb[sel]/(2*a)-Jb.sum()/(2*D)*a)**2))
    old_errors=[abs(P-old['P']),abs(D-old['D']),abs(float(Jb.sum())-old['J']),abs(Vb-old['radial'])]
    old_relative=[e/max(1.,abs(old[k])) for e,k in zip(old_errors,("P","D","J","radial"))]
    assert max(old_relative)<1e-8,(old_errors,old_relative)
    # Predeclared three integer squared radii, chosen from NS10's identified
    # high-contribution shells; this is exploratory, not a holdout.
    idx=np.array(TRIPLET); aa,bb,cc=idx
    coeff=np.array([(cc-bb)/(cc-aa),-1.,(bb-aa)/(cc-aa)])
    assert min(U[idx])>1e-15 and min(DD[idx])>1e-15
    L=float(coeff@np.log(U[idx])); rate=2*T[idx]/U[idx]-2*nu*idx
    Ldot=float(coeff@rate)
    H=float(np.sum(coeff**2*(idx-root)**2/DD[idx])); lower=Ldot**2/(16*nu**2*H)
    assert lower<=R+1e-10
    return dict(P=P,root=root,D=D,J=J,radial=V,affine_irreducible=R,free_intercept_credit=projection,
                irreducible_fraction=R/V if V else 0.,triplet=list(TRIPLET),U=U[idx].tolist(),log_curvature=L,
                log_curvature_rate=Ldot,triplet_H=H,triplet_lower=lower,triplet_fraction=lower/V if V else 0.,
                full_vs_high_shell_work_max=float(np.max(abs(JJ-Jb))),operator_defect=op,
                prior_replay_defect=max(old_errors),prior_replay_relative=max(old_relative),projection_defect=abs(V-R-projection))

def main(root,out):
    rows=[]; pairs=[]
    for tag,digest in HASH.items():
        path=root/f'ns09-{tag}.zip'
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            old=json.loads(z.read('spatial09.json'))
            names=sorted(n for n in z.namelist() if n.endswith('.npz')); assert len(names)==3
            rr=[]
            for name in names:
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    u=dat['v'];n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);dt=float(dat['dt'])
                g=Grid(n); assert np.max(abs(u-g.proj(u)))<1e-10
                ref=[v for v in old['rows'] if abs(v['t']-t)<1e-12];assert len(ref)==1
                row=diagnostic(g,u,nu,ref[0]);row.update(tag=tag,n=n,dt=dt,t=t);rr.append(row);rows.append(row)
                print('COHERENCE02_FIELD',json.dumps(row,allow_nan=False),flush=True)
            rr.sort(key=lambda r:r['t']);ts=np.array([v['t'] for v in rr]); assert np.allclose(ts,[.4,.45,.5])
            # Three-point Simpson approximation only, not a rigorous time integral.
            integ=lambda key:float((ts[-1]-ts[0])/6*sum(a*v[key] for a,v in zip([1,4,1],rr)))
            endpoint=rr[-1]['log_curvature']-rr[0]['log_curvature']; integral=integ('log_curvature_rate')
            estimated_R=integ('affine_irreducible'); estimated_H=integ('triplet_H')
            endpoint_proxy=endpoint**2/(16*nu**2*estimated_H)
            pairs.append(dict(tag=tag,endpoint_change=endpoint,simpson_log_rate=integral,quadrature_difference=endpoint-integral,
                        simpson_radial=integ('radial'),simpson_irreducible=estimated_R,
                        simpson_H=estimated_H,endpoint_lower_proxy=endpoint_proxy,
                        scope='three stored samples; endpoint exact for stored fields, Simpson integral proxy not a certificate'))
    result=dict(exact_checks=exact(),fields=rows,endpoint_pairs=pairs,global_R3='OPEN',scope='frozen periodic states; no new DNS or uniform bound')
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('COHERENCE02_FINAL',json.dumps({k:v for k,v in result.items() if k!='fields'},allow_nan=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.root,a.out)
