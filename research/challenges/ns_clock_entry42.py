#!/usr/bin/env python3
"""CLOCK-ENTRY42: matching periodic diagnostic and conditional R3 residual arithmetic."""
import argparse,json,math
from fractions import Fraction as Q
from pathlib import Path
NU=Q(1,4); SIG=Q(27,20); AMP=8
SCOPE='T3_PERIODIZATION_OF_CLOCK38_SAMPLED_ONLY'
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d): p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n')
def slab(y,h,M,R,nu=NU):
    req(nu>0 and min(y,h,M,R)>=0,'invalid residual data')
    a=2*nu+2*M*M/nu; b=2*R*R/nu
    if a*h>=1: return None
    Y=(y+b*h)/(1-a*h)
    return Y if Y<(5*nu/2)**2 else None

def exact(out,native=False):
    import ns_clock_exposure41 as bridge
    out.mkdir(parents=True,exist_ok=False)
    cases=[(Q(0),Q(1,16),Q(0),Q(1,100)),(Q(1,100),Q(1,32),Q(1),Q(1,10)),(Q(0),Q(2),Q(0),Q(0)),(Q(25,64),Q(0),Q(0),Q(0)),(Q(0),Q(1,16),Q(0),Q(10))]
    rows=[]
    for i,(y,h,M,R) in enumerate(cases):
        Y=slab(y,h,M,R); expected=i<2
        req((Y is not None)==expected,'residual fixture')
        if Y is not None:
            a=2*NU+2*M*M/NU; b=2*R*R/NU
            req(Y>=y and Y-y==h*(a*Y+b),'implicit upper replay')
        rows.append(dict(kind='residual_slab',i=i,y=str(y),h=str(h),M=str(M),R=str(R),upper=None if Y is None else str(Y),accepted=expected))
    for u,w,e in [(4,4,Q(1,10)),(20,20,Q(0))]:
        z=bridge.endpoint_upper(Q(u),Q(w),e,e);rows.append(dict(kind='conditional_endpoint',upper=str(z),accepted=z<1))
    dump(out/'candidates.json',dict(scope='SYNTHETIC_R3_BOUND_ARITHMETIC_ONLY',rows=rows))
    decisions={}
    if native:
        import ns_sat_r3_cover07 as core
        for name,pred,want in [('accepted_slab',lambda r:r['kind']=='residual_slab' and r['accepted'],'SAT'),('rejected_slab',lambda r:r['kind']=='residual_slab' and not r['accepted'],'SAT'),('strict_endpoint',lambda r:r['kind']=='conditional_endpoint' and r['accepted'],'SAT'),('accepted_slab_violation',lambda r:r['kind']=='residual_slab' and r['accepted'] and (Q(r['upper'])>=(5*NU/2)**2 or Q(r['upper'])<Q(r['y'])),'UNSAT')]:
            decisions[name]=core.native(out,name,rows,{i+1 for i,r in enumerate(rows) if pred(r)},want)
    result=dict(scope='SYNTHETIC_R3_BOUND_ARITHMETIC_ONLY',cases=len(rows),native_decisions=decisions,actual_R3_residual_bound='UNKNOWN',actual_R3_gate_entry='UNKNOWN',universal_regularity='UNKNOWN',registered_nhc_certificate=False)
    dump(out/'summary.json',result);print('NS_ENTRY42_EXACT',json.dumps(result),flush=True)

def numeric(out,n,L,T,dtmax):
    import numpy as np
    from scipy.fft import fftn,ifftn,fftfreq
    out.mkdir(parents=True,exist_ok=False)
    req(n%2==0 and n>=24 and L>0 and T>0 and dtmax>0,'configuration')
    nu=float(NU);sigma=float(SIG);axes=(1,2,3)
    m=np.rint(fftfreq(n)*n); k=np.array(np.meshgrid(*(m*2*np.pi/L,)*3,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0)
    mask=np.logical_and.reduce([np.abs(x)<n/3 for x in np.meshgrid(m,m,m,indexing='ij')]);km=np.sqrt(k2[mask].max());vol=L**3;K=2**22*np.pi**2*nu**4/27
    def cross(a,b): return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def curl(a): return 1j*cross(k,a)
    def fft(a): return fftn(a,axes=axes,norm='forward',workers=2)
    def ifft(a): return ifftn(a,axes=axes,norm='forward',workers=2).real
    def project(a): return (a-k*np.sum(k*a,axis=0)*inv)*mask
    A=np.zeros((3,n,n,n),complex);factor=(2*np.pi)**1.5*sigma**3/vol
    for i,q,kind,c in [(0,(0,1,0),'sin',-1),(0,(1,0,-1),'cos',1/4),(1,(1,1,0),'cos',-1),(1,(0,1,1),'sin',1/5),(2,(1,0,0),'sin',-1),(2,(1,0,1),'cos',3/10)]:
        for s in (-1,1):
            amp=c/2 if kind=='cos' else s*c/(2j)
            A[i]+=factor*amp*np.exp(-sigma*sigma/2*np.sum((k-np.array(q)[:,None,None,None]*s)**2,axis=0))
    u=AMP*curl(A)*mask
    req(np.max(np.abs(np.sum(k*u,axis=0)))<1e-10,'initial divergence')
    def rhs(a): return project(fft(cross(ifft(a),ifft(curl(a)))))-nu*k2*a
    def sample(t,a):
        w=curl(a);ww=ifft(w);grad=np.array([ifft(1j*k[j]*a) for j in range(3)])
        E=vol*.5*np.sum(np.abs(a)**2);Z=vol*.5*np.sum(np.abs(w)**2);D=vol*np.sum(k2*np.sum(np.abs(w)**2,axis=0));P=vol*np.mean(np.einsum('ixyz,jixyz,jxyz->xyz',ww,grad,ww))
        S=(grad+grad.swapaxes(0,1))/2;Pd=-4*vol*np.mean(S[0,0]*(S[1,1]*S[2,2]-S[1,2]*S[2,1])-S[0,1]*(S[1,0]*S[2,2]-S[1,2]*S[2,0])+S[0,2]*(S[1,0]*S[2,1]-S[1,1]*S[2,0]))
        req(abs(P-Pd)<=1e-7*max(1.,abs(P),abs(Pd)),'periodic production replay')
        d=sum(np.sum(ifft(1j*k[j]*w)**2,axis=0) for j in range(3));w2=np.sum(ww*ww,axis=0);prod=np.einsum('ixyz,jixyz,jxyz->xyz',ww,grad,ww);C=2*(prod-nu*d);V=np.divide(np.maximum(C,0),w2,out=np.zeros_like(w2),where=w2>0)
        req(abs(vol*np.mean(C)/2-(P-nu*D))<1e-8*max(1.,abs(P),nu*D),'weighted signed replay')
        near=mask & (np.max(np.abs(k),axis=0)>=.8*(n/3)*2*np.pi/L);tail=float(np.sum(np.abs(w[:,near])**2)/max(1e-300,np.sum(np.abs(w)**2)))
        ans=dict(t=float(t),E=float(E),Z=float(Z),D=float(D),P=float(P),ratio=float(E*Z/K),stretch_ratio=float(P/(nu*D)),signed_log_F_rate=float((P-nu*D)/Z-2*nu*Z/E),Vfull_weighted_mean=float(np.sum(w2*V)/np.sum(w2)),near_cutoff_enstrophy_fraction=tail,max_divergence_coeff=float(np.max(np.abs(np.sum(k*a,axis=0)))))
        req(all(math.isfinite(x) for x in ans.values()),'nonfinite sample');return ans
    t=0.;samples=[sample(t,u)];print('NS_ENTRY42_SAMPLE',json.dumps(samples[-1]),flush=True);crossing=None;steps=0
    targets=sorted({j/10 for j in range(1,int(T*10)+1) if j/10<T}|{T});maxspeed=0.
    for target in targets:
        while t<target-1e-12:
            v=ifft(u);speed=float(np.max(np.sqrt(np.sum(v*v,axis=0))));maxspeed=max(speed,maxspeed)
            h=min(dtmax,.5/(nu*km*km),.4/(km*max(speed,1e-10)),target-t)
            a=rhs(u);b=rhs(u+h*a/2);c=rhs(u+h*b/2);d=rhs(u+h*c);u=project(u+h*(a+2*b+2*c+d)/6);t+=h;steps+=1
            req(steps<1000000,'step cap')
        t=target;r=sample(t,u);samples.append(r);print('NS_ENTRY42_SAMPLE',json.dumps(r),flush=True)
        if r['ratio']<1 and crossing is None:
            crossing=[samples[-2]['t'],t];np.savez_compressed(out/'first_sample_below_gate.npz',u=u,n=n,L=L,t=t,nu=nu,amplitude=AMP)
    np.savez_compressed(out/'final_periodic_modes.npz',u=u,n=n,L=L,t=t,nu=nu,amplitude=AMP)
    dump(out/'samples.json',samples)
    ans=dict(scope=SCOPE,n=n,L=L,T=T,dtmax=dtmax,steps=steps,initial=samples[0],final=samples[-1],min_sampled_ratio=min(x['ratio'] for x in samples),first_sampled_crossing=crossing,max_near_cutoff_enstrophy_fraction=max(x['near_cutoff_enstrophy_fraction'] for x in samples),maxspeed=maxspeed,actual_R3_residual_bound='UNKNOWN',actual_R3_smooth_prefix='UNKNOWN',actual_R3_gate_entry='UNKNOWN',universal_regularity='UNKNOWN',registered_nhc_certificate=False)
    dump(out/'summary.json',ans);print('NS_ENTRY42_NUMERIC',json.dumps(ans),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--exact',action='store_true');p.add_argument('--native',action='store_true');p.add_argument('--n',type=int,default=32);p.add_argument('--L',type=float,default=12);p.add_argument('--T',type=float,default=2.4);p.add_argument('--dtmax',type=float,default=.008);a=p.parse_args()
    if a.exact:exact(a.out,a.native)
    else:numeric(a.out,a.n,a.L,a.T,a.dtmax)
if __name__=='__main__':main()
