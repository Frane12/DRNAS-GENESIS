#!/usr/bin/env python3
"""Whole-space signed matrix + diffusion via a positive Fourier weight.
Numerical proposals only; exact coefficient convolution, spatial enclosure
and integer PSD checks certify the resulting sufficient bounds."""
import argparse,json,math
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import numpy as np
import ns_global_system_03 as base
import ns_global_system_04 as prior
import ns_global_system_05 as signed
import ns_global_system_06 as mat

Q,R,T=base.Q,signed.R,signed.T
DEBITS=(F(1,2),F(1))
I12=mat.I12

def beta_coeff(psi):
    # psi_hat = integer/Q, real even. Beta=Delta psi+|grad psi|^2.
    assert all(p!=(0,0,0) and abs(a)<=2**50 and psi.get(tuple(-x for x in p))==a for p,a in psi.items())
    assert all(max(map(abs,p))<=3 for p in psi)
    b=defaultdict(int)
    for p,a in psi.items():
        b[p]-=sum(x*x for x in p)*a*Q
    for p,a in psi.items():
        for q,c in psi.items():
            k=tuple(x+y for x,y in zip(p,q))
            b[k]-=sum(x*y for x,y in zip(p,q))*a*c
    return {p:a for p,a in b.items() if a}

def beta_grid(psi,N):
    b=beta_coeff(psi)
    if not b:return np.zeros(N**3,dtype=np.int64),F(0),F(0)
    K=max(1,max(max(map(abs,p)) for p in b))
    M=2*K+1
    raw=[b.get(p,0)//(Q*Q//R) for p in base.modes(K)]
    assert max(map(abs,raw))<2**55
    coeff=np.array(raw,dtype=np.int64).reshape(1,M,M,M)
    v=signed.idft_fixed(coeff,*signed.roots(N,K)).reshape(-1)//(R//T)
    L=F(sum(abs(a) for a in b.values()),Q*Q)
    J=F(sum(sum(x*x for x in p)*abs(a) for p,a in b.items()),Q*Q)
    entry=mat.errors(L,M)
    space=F(1,8)*F(44,7*N)**2*J
    return v,entry,space

def propose_psi(potential,N,d):
    # Noncertifying Poisson-preconditioned proposals. Only the exact audit
    # of the chosen rational Fourier polynomial can accept a bound.
    V=potential.reshape(N,N,N)
    k=np.rint(np.array(np.meshgrid(*([np.fft.fftfreq(N)*N]*3),indexing="ij"))).astype(int)
    k2=np.sum(k*k,axis=0); kn=np.max(abs(k),axis=0)
    inv=np.zeros_like(k2,dtype=float);np.divide(1,k2,out=inv,where=k2!=0)
    vf=np.fft.fftn(V,norm="forward").real
    def invfft(h):return np.fft.ifftn(h,norm="forward").real
    cell=(44/(7*N))**2/8
    best=(float(np.max(V)),None)
    def score(coeff):
        lap=invfft(-k2*coeff)
        grad2=sum(invfft(1j*k[j]*coeff)**2 for j in range(3))
        bf=-k2*coeff+np.fft.fftn(grad2,norm="forward")
        # Candidate score includes estimate of the continuum interpolation loss.
        curv=float(np.sum(k2*np.abs(bf)))
        return float(np.max(V+float(d)*(lap+grad2)))+float(d)*cell*curv
    for P in (1,2,3):
        chi=vf*inv*(kn<=P)
        chi[0,0,0]=0
        for a in (1/32,1/16,1/8,1/4,3/8,1/2,3/4,1,1.5,2):
            c=a*chi
            s=score(c)
            if s<best[0]:best=(s,c.copy())
    # Optional residual-flattening steps in the chosen degree-3 space.
    for _ in range(2):
        if best[1] is None:break
        c=best[1];lap=invfft(-k2*c)
        grad2=sum(invfft(1j*k[j]*c)**2 for j in range(3))
        residual=V+float(d)*(lap+grad2)
        corr=np.fft.fftn(residual,norm="forward").real*inv*(kn<=3)
        corr[0,0,0]=0
        for a in (1/32,1/16,1/8,1/4):
            candidate=c+a*corr
            s=score(candidate)
            if s<best[0]:best=(s,candidate.copy())
    if best[1] is None:return {}
    c=best[1];out={}
    for p in base.modes(3):
        q=tuple(-x for x in p)
        if p>=q:continue
        v=int(round(Q*(c[tuple(x%N for x in p)]+c[tuple(x%N for x in q)])/2))
        if v:out[p]=out[q]=v
    if sum(map(abs,out.values()))>2**50:return {}
    return out

def coupled_diffusive(c,ks,K,N,table,lam,witness=None):
    root=math.isqrt(lam);D=2*root*T;M=2*K+1
    Ssum,Hsum,Js,Jh=mat.sums(c,ks)
    if Ssum==0 and Hsum==0:
        return F(0),F(0),{d:-d for d in DEBITS},dict(zero=True,signed_strain="0"),dict(zero=True)
    S,H,a=mat.derivative_grid(c,ks,K,N,table)
    A=mat.assemble(S,H,root)
    if witness is None:tau,eta=mat.choose_null(A,D)
    else:
        tau,eta=int(witness["tau"]),int(witness["eta"])
        assert tau==16 and eta in (-16,-8,-4,0,4,8,16)
    A-=D*(tau*mat.TRACE+eta*mat.NULL)
    grid,points,fallback=mat.matrix_upper(A,D)
    es,eh=mat.errors(Ssum,M),mat.errors(Hsum,M)
    spatial=F(1,8)*F(44,7*N)**2*(2*Js+Jh/(2*root))
    error=6*es+3*eh/root+spatial
    scalar=signed.negative_eigen_bound(a)
    sb=Ssum if scalar is None else min(Ssum,scalar+3*es+F(1,8)*F(44,7*N)**2*Js)
    old=signed.joint(sb,Hsum,lam)
    gamma=min(grid+error,old)
    # Exact matrix plus scalar Fourier shift. Floating eigensolves are only
    # used to choose a witness; the integer PSD verifier is the acceptance gate.
    potential=None
    if witness is None:
        potential=np.concatenate([np.linalg.eigvalsh(A[i:i+2048].astype(float)/D)[:,-1]
                                  for i in range(0,len(A),2048)])
    bounds={};reports={};wout={"tau":tau,"eta":eta,"weights":{}}
    for d in DEBITS:
        if witness is None:psi=propose_psi(potential,N,d)
        else:
            psi={tuple(row[0]):int(row[1]) for row in witness["weights"][str(d)]}
        wout["weights"][str(d)]=[[list(p),str(v)] for p,v in sorted(psi.items())]
        rec=dict(baseline=str(gamma-d),candidate=None,points=0,fallback=0,weight_modes=len(psi))
        bound=gamma-d
        if psi:
            bg,be,bs=beta_grid(psi,N)
            mult=F(D,T)*d
            assert mult.denominator==1
            # Multiplication and addition fit signed int64; matrix_upper has
            # its own stronger 2^28 envelope for the shifted matrix.
            size=int(np.max(np.abs(bg)))*int(mult)+int(np.max(np.abs(A)))
            if size<2**28:
                shift=bg*int(mult)
                B=A+shift[:,None,None]*I12
                g,p,f=mat.matrix_upper(B,D)
                candidate=g+error+d*(be+bs)
                bound=min(bound,candidate)
                rec.update(candidate=str(candidate),points=p,fallback=f,
                           beta_entry_error=str(be),beta_space_error=str(bs))
        bounds[d]=bound
        rec.update(bound=str(bound),extra_beyond_poincare=str(gamma-d-bound))
        reports[str(d)]=rec
    info=dict(gamma=str(gamma),scalar_bound=str(old),signed_strain=str(sb),
              baseline_matrix_points=points,baseline_fallback_points=fallback,
              baseline_error=str(error),debits=reports)
    return gamma,old,bounds,info,wout

def net_anchor(gamma,bounds,d):
    # Convex interpolation of quadratic-form bounds at d=0 and d=dstar,
    # then Poincare for any unused diffusion. No diffusion counted twice.
    ans=gamma-d
    for star,b in bounds.items():
        alpha=min(F(1),d/star)
        ans=min(ans,(1-alpha)*gamma+alpha*b-(d-alpha*star))
    return ans

def exp_bound(z):
    if z>=0:return prior.exp_up(z)
    return prior.ceilq((1-z/16)**(-16))

def choose(x,m,h,base0,gamma,diff,higher,bounds,const):
    best=None
    caps=(F(1,16),F(1,10),F(1,8),F(1,5),F(1,4),F(1,3),F(1,2),F(3,4),F(1),F(3,2),F(2),F(3),F(4))
    for M,(A2,B) in const.items():
        for cap in caps:
            if x>=cap or B*cap>=1:continue
            s=1-B*cap
            d=s if M==0 else s/2
            extra=F(0) if M==0 else A2*cap*cap/(4*d)
            oldnet=base0-d
            net=min(oldnet,net_anchor(gamma,bounds,d)+diff)
            a=net+extra
            pe=h*max(F(0),a)+higher
            ee=h*a+higher
            if pe>=1:continue
            ep=exp_bound(pe);eeup=exp_bound(ee)
            peak=prior.ceilq((x+m)*ep)
            if peak>=cap:continue
            endpoint=prior.ceilq(x*eeup+m*ep)
            candidate=(endpoint,peak,M,cap,d,extra,net,oldnet,pe,ee)
            if best is None or candidate<best:best=candidate
    return best

def checks(K,N,ks,table,lam):
    mat.check(K,N,ks,table,lam)
    # Exact nontrivial analytic scalar control: V=16 cos x, psi=2 cos x.
    # V+Delta psi+|grad psi|^2=14 cos x+4 sin^2 x <=14,
    # since 14-f=(1-cos x)(10-4 cos x)>=0. Beats V_max-1=15.
    psi={(1,0,0):Q,(-1,0,0):Q}
    b=beta_coeff(psi)
    assert b=={(1,0,0):-Q*Q,(-1,0,0):-Q*Q,
               (0,0,0):2*Q*Q,(2,0,0):-Q*Q,(-2,0,0):-Q*Q}
    bg,err,space=beta_grid(psi,N)
    assert abs(F(int(bg[0]),T)+2)<=err
    assert abs(F(int(bg[(N//4)*N*N]),T)-4)<=err
    assert net_anchor(F(16),{F(1):F(14)},F(1,2))==15
    assert net_anchor(F(16),{F(1):F(14)},F(1))==14
    assert exp_bound(F(-1,2))>=F(3,5)
    # Exact factor negative control already in mat.check.
    z=np.zeros_like(base.initial(K,"shear"))
    g,_,b,_,_=coupled_diffusive(z,ks,K,N,table,lam)
    assert g==0 and all(v==-d for d,v in b.items())

def run(K,H,scale,steps,lam,N,stride,helper,out,replay):
    assert 1<=K<=12 and lam in (4,16,64) and 1<=H<=16384
    assert N in (24,32,48) and 1<=stride<=32
    out.mkdir(parents=True,exist_ok=True)
    ks=base.modes(K);table=signed.roots(N,K)
    checks(K,N,ks,table,lam);prior.verify_helper(helper,lam)
    const=prior.constants(lam);B=base.initial(K,scale)
    x=F(0);rows=[];reached=0;failure=None
    tail=base.rms_bound(B,ks)<F(1,5)
    anchors=improved=points=fallbacks=0
    oldgrowth=newgrowth=savings=totalmass=F(0)
    itr=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else base.propose(K,H,scale,steps)
    for i,c in enumerate(itr):
        assert np.array_equal(c[0],B)
        if not replay:np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        m,ss=prior.mass_residual(c,K,H,lam,helper)
        if i%stride==0:
            anchor=c[0].copy()
            wp=out/f"weight_{i:04d}.json"
            witness=json.loads(wp.read_text()) if replay else None
            gamma,old,bounds,rec,wout=coupled_diffusive(anchor,ks,K,N,table,lam,witness)
            if not replay:wp.write_text(json.dumps(wout,indent=2))
            rec["anchor_index"]=i
            anchors+=1
            improved+=int(any(b<gamma-d for d,b in bounds.items()))
            points+=rec.get("baseline_matrix_points",0)
            fallbacks+=rec.get("baseline_fallback_points",0)
            for entry in rec.get("debits",{}).values():
                points+=entry["points"];fallbacks+=entry["fallback"]
            print("NS_GLOBAL_SYSTEM_07_ANCHOR "+json.dumps(dict(i=i,t=float(F(i,H)),gamma=float(gamma),
                    debits={str(d):float(b) for d,b in bounds.items()},
                    extra_saving={str(d):float(gamma-d-b) for d,b in bounds.items()})),flush=True)
        S,H0,_,_=mat.sums(c[0],ks)
        ds,dh,_,_=mat.sums(c[0]-anchor,ks)
        diff=signed.joint(ds,dh,lam)
        sa=F(rec.get("signed_strain","0"))
        base0=min(signed.joint(S,H0,lam),gamma+diff,signed.joint(min(S,sa+ds),H0,lam))
        higher=sum((signed.joint(*mat.sums(c[j],ks)[:2],lam)/F(H*(j+1)) for j in range(1,4)),F(0))
        ch=choose(x,m,F(1,H),base0,gamma,diff,higher,bounds,const)
        if ch is None:
            failure=dict(interval=i,reason="NO_ADAPTIVE_CAP_CLOSED",x=str(x),m=str(m),base0=str(base0));break
        end,peak,M,cap,d,extra,net,oldnet,pe,ee=ch
        B1=np.sum(c,axis=0,dtype=np.int64);U1=base.rms_bound(B1,ks)
        row=dict(i=i,t1=str(F(i+1,H)),x=str(x),m=str(m),end=str(end),peak=str(peak),split=M,
                 cap=str(cap),d=str(d),extra_rate=str(extra),net_rate=str(net),old_net_rate=str(oldnet),
                 peak_exp=str(pe),end_exp=str(ee),reference_H1=str(U1),anchor=rec,
                 residual_weighted_norm_squared_integer=[str(s) for s in ss])
        rows.append(row);reached=i+1;B=B1;x=end
        oldgrowth+=(oldnet+extra)/H+higher;newgrowth+=ee;savings+=(oldnet-net)/H;totalmass+=m
        print("NS_GLOBAL_SYSTEM_07_STEP "+json.dumps(dict(i=i,t=float(F(i+1,H)),end=float(end),
                  peak=float(peak),d=float(d),m=float(m),net=float(net),old_net=float(oldnet),
                  cap=float(cap),split=M,reference_H1=float(U1))),flush=True)
        if U1+x<F(1,5):tail=True
        if tail and scale=="1":break
    report=dict(schema="NS_GLOBAL_SYSTEM_07",K=K,H=H,scale=scale,lambda_weight=lam,N=N,stride=stride,
        requested_steps=steps,closed_steps=reached,reached=str(F(reached,H)),error_bound_float=float(x),
        integrated_old_net_exponent=float(oldgrowth),integrated_new_net_exponent=float(newgrowth),
        integrated_extra_spectral_saving=float(savings),integrated_residual_mass=float(totalmass),
        anchors=anchors,improved_anchors=improved,exact_factor_points=points,gershgorin_points=fallbacks,
        failure=failure,small_H1_tail_proved=tail,
        datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if tail else "UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Exact full matrix plus diffusion ground-state quadratic-form bounds; conditional H1 continuation for this datum only; independent review required.",rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_07_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("K","H","steps","lam","N","stride"):p.add_argument("--"+n,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--replay",action="store_true")
    a=p.parse_args();run(a.K,a.H,a.scale,a.steps,a.lam,a.N,a.stride,a.helper,a.out,a.replay)
