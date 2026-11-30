#!/usr/bin/env python3
"""DB09: exact signed Taylor bridge + independent numerical harmonic/strain ledger.
Periodic, mean-zero, unforced, dimensionless viscosity one. Never a universal proof.
"""
import argparse,json,math,time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from ns_db08_taylor import Taylor,step as old_step
from ns_db06_restart import D,up
from ns_fb_unified import NS,cross
from ns_damping_pressure import Padded,diag as pressure_diag

def exp_upper(a,n=6):
    assert 0<=a<1
    t=s=F(1)
    for m in range(1,n+1):
        t=t*a/m;s+=t
    return s+(t*a/(n+1))/(1-a/(n+2))

def moment_upper(a,j,n=6):
    # Integral from 0 to 1 of theta^j exp(a(1-theta)), beta-series.
    assert 0<=a<1 and j>=0
    t=s=F(1,j+1)
    for m in range(1,n+1):
        t=t*a/(j+m+1);s+=t
    return s+(t*a/(j+n+2))/(1-a/(j+n+3))

def certified_step(y,V,R,h):
    # DB08 comparison D+ y + (1-y/2) z <= V sqrt(yz)+R, z>=y.
    # On a cap c<2, q=max_{w>=1}(V*w-(1-c/2)*w*w).
    # Replace coarse geometric exp bound by a rational beta-series bound.
    candidates=[]
    for delta in map(F,("1/1000","1/200","1/100","1/50","1/20","1/10")):
        cap=y+delta;d=1-cap/2
        if d<=0:continue
        q=max(F(0),V-d if V<=2*d else V*V/(4*d))
        a=h*q
        if a>=1:continue
        I=h*sum(v*moment_upper(a,j) for j,v in enumerate(R))
        Y=up(exp_upper(a)*y+I)
        if Y<cap:
            assert y<=Y<cap<2
            candidates.append((Y,cap,q,I))
    return min(candidates) if candidates else None

def exact_controls():
    assert exp_upper(F(0))==1 and moment_upper(F(0),4)==F(1,5)
    for a in map(F,("1/100","1/10","1/2","9/10")):
        assert exp_upper(a)<=1/(1-a)
        for j in range(13):
            assert F(1,j+1)<=moment_upper(a,j)<=1/((j+1)*(1-a))
    # A pure nonnegative source with q=0 integrates exactly.
    v=certified_step(F(0),F(0),[F(1,100),F(1,50)],F(1,64))
    assert v is not None and v[0]==F(1,3200)
    print("DB09_RATIONAL_CONTROL PASS",flush=True)

def harmonic_ledger(s,h):
    # u_i dot (u_j cross omega) is antisymmetric in i,j.
    # Bands are radial; weighted enstrophy transfer is independently evaluated.
    bands=[(s.a>0)&(s.a<=1),(s.a>1)&(s.a<=4),(s.a>4)&(s.a<=16),s.a>16]
    hh=[h*b for b in bands];w=s.real(s.curl(h))
    bh=[s.proj(s.fft(cross(s.real(v),w))) for v in hh]
    B=sum(bh);T=np.array([[s.dot(v,b) for b in bh] for v in hh])
    Q=np.array([[s.dot(s.a*v,b) for b in bh] for v in hh])
    _,budget,_=s.rhs(h);P=float(budget[1]);Diss=float(budget[2])
    net=Q.sum(axis=1);plus=float(np.maximum(net,0).sum());minus=float(np.maximum(-net,0).sum())
    scale=max(1.,np.max(abs(T)),np.max(abs(Q)),abs(P),Diss)
    anti=float(np.max(abs(T+T.T))/scale)
    closure=abs(float(Q.sum())-P)/scale
    spec=float(np.max(abs(B-(s.rhs(h)[0]+s.nu*s.a*h))))/max(1.,float(np.max(abs(B))))
    assert anti<1e-8 and closure<1e-8 and spec<1e-8,(anti,closure,spec)
    return dict(energy_transfer=T.tolist(),enstrophy_transfer=Q.tolist(),shell_production=net.tolist(),
      flux_to_high=[float(T[i:, :i].sum()) for i in (1,2,3)],positive=plus,negative=minus,
      cancellation=1-abs(plus-minus)/(plus+minus) if plus+minus>1e-20 else 0.,
      anti_error=anti,production_closure=closure,spectral_closure=spec,
      P=P,D=Diss,P_over_D=P/Diss if Diss>0 else None)

def diagnostics(s,pad,h,t):
    b=s.diag(h,t);p=pressure_diag(s,pad,h,t);l=harmonic_ledger(s,h)
    eps=2*s.nu*b["Z"];eta=(s.nu**3/eps)**.25 if eps>0 else None
    b.update(ledger=l,pressure_region=p["region"]["pressure"],pressure_identity=p["identity_error"],
       projection_rms=p["region_projection_rms"],eta_diagnostic=eta,kcut_eta=s.cut*eta if eta is not None else None,
       omega_viscous_scale=math.sqrt(s.nu/b["M"]))
    return b

def from_reference(s,b,K):
    h=np.zeros((3,*s.a.shape),complex);i=np.arange(-K,K+1)%s.n;z=np.arange(K+1)
    h[(slice(None),)+np.ix_(i,i,z)]=1j*b[:,:,:,K:]/D
    return s.proj(h)

def exact_run(a):
    exact_controls()
    orders=sorted(set(map(int,a.orders.split(","))));assert all(2<=p<=6 for p in orders)
    methods={p:Taylor(a.K,p) for p in orders}
    for v in methods.values():v.control()
    s=methods[orders[0]].s;b=s.initial(F(a.ratio),a.case);y=t=F(0)
    diag_s=NS(max(24,3*a.K+4),1.);pad=Padded(diag_s)
    samples=[diagnostics(diag_s,pad,from_reference(diag_s,b,a.K),0.)]
    best=s.norms(b,D,True);status="STRICT_ENTRY" if best<2 else "BOUND_INCONCLUSIVE"
    H=a.H;reject=0;trace=[];next_sample=F(1,8)
    while t<F(a.T) and status!="STRICT_ENTRY" and len(trace)<a.maxsteps:
        while t+F(1,H)>F(a.T):H*=2
        accepted=False
        for _ in range(6):
            h=F(1,H);options=[]
            for p in orders:
                m=methods[p]
                try:
                    cs,end=m.candidate(b,H);V,rows=m.residual(cs,H)
                except ArithmeticError:continue
                R=[v for v,n in rows];new=certified_step(y,V,R,h)
                if new is not None:
                    options.append((new[0],p,end,V,R,new))
                    # Cheap low order is sufficient only for a very small local defect.
                    if h*sum(v/(j+1) for j,v in enumerate(R))<=F(1,10**8):break
            if not options:
                H*=2;reject+=1;continue
            Y,p,end,V,R,new=min(options,key=lambda q:(q[0],q[1]));_,cap,q,I=new
            old=old_step(y,V,R,h);t+=h;x=s.norms(end,D,True)+Y
            row=dict(t=str(t),h=str(h),order=p,old_error=str(y),error=str(Y),cap=str(cap),q=str(q),
                integrated_weighted_defect=str(I),residual_integral=str(h*sum(v/(j+1) for j,v in enumerate(R))),
                db08_same_slab_upper=str(old[0]) if old else None,total_Xminus=str(x))
            trace.append(row);y=Y;b=end;best=min(best,x);accepted=True
            if t>=next_sample or x<2:
                samples.append(diagnostics(diag_s,pad,from_reference(diag_s,b,a.K),float(t)))
                while next_sample<=t:next_sample+=F(1,8)
            if len(trace)%8==0 or x<2:print("DB09_EXACT_STEP",json.dumps(row),flush=True)
            if x<2:status="STRICT_ENTRY"
            if H>a.H and len(trace)%8==0:H//=2
            break
        if not accepted:break
    hist={str(p):sum(x["order"]==p for x in trace) for p in orders}
    summary=dict(case=a.case,ratio=a.ratio,K=a.K,orders=orders,H=a.H,status=status,time=str(t),
        best_upper=str(best),best_decimal=float(best),error=str(y),accepted=len(trace),rejected=reject,
        order_histogram=hist,universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        reference_physics_scope="Diagnostics of the polynomial reference at sampled endpoints; not enclosed true-solution extrema.")
    return dict(summary=summary,trace=trace,reference_physics=samples)

def physics_run(n,ratio,case,T,factor):
    s=NS(n,1.);pad=Padded(s);h=s.initial(case,17)*ratio;t=0.;steps=0;budget=np.zeros(4)
    rows=[diagnostics(s,pad,h,t)];q0=rows[0];errE=errZ=0.
    for target in np.linspace(0,T,round(T*8)+1)[1:]:
        while t<target-1e-12:
            a,ba,u=s.rhs(h)
            dt=min(target-t,factor*min(.025,.5/max(1,3*s.cut*s.cut),.35/(max(u,1e-12)*math.sqrt(3)*s.cut)))
            if dt<=0 or steps>=40000:raise RuntimeError("step budget")
            b,bb,_=s.rhs(h+dt*a/2);c,bc,_=s.rhs(h+dt*b/2);d,bd,_=s.rhs(h+dt*c)
            h=s.proj(h+dt*(a+2*b+2*c+d)/6);budget+=dt*(ba+2*bb+2*bc+bd)/6;t+=dt;steps+=1
        q=diagnostics(s,pad,h,float(target));rows.append(q)
        errE=max(errE,abs(q["E"]-q0["E"]+budget[0])/q0["E"])
        errZ=max(errZ,abs(q["Z"]-q0["Z"]-budget[1]+budget[2])/max(q0["Z"],q["Z"]))
        if round(target*8)%8==0:print("DB09_PHYS_PROGRESS",json.dumps({k:q[k] for k in ("t","M","g","P","D","tail","pressure_region","kcut_eta")}),flush=True)
    ts=np.array([q["t"] for q in rows]);ms=np.array([q["M"] for q in rows]);gs=np.array([q["g"] for q in rows])
    ps=np.array([q["P"]-q["D"] for q in rows]);i=int(ms.argmax())
    summary=dict(N=n,case=case,ratio=ratio,factor=factor,steps=steps,peak_M=float(ms[i]),peak_t=float(ts[i]),
        end_M=float(ms[-1]),BKM_sampled=float(np.trapezoid(ms,ts)),
        positive_g_then_negative=bool(any(gs[j]<0 and np.any(gs[:j]>0) for j in range(len(gs)))),
        positive_PminusD_then_negative=bool(any(ps[j]<0 and np.any(ps[:j]>0) for j in range(len(ps)))),
        pressure_integral=float(np.trapezoid([q["pressure_region"] for q in rows],ts)),
        shell_negative_integral=float(np.trapezoid([q["ledger"]["negative"] for q in rows],ts)),
        max_shell_cancellation=max(q["ledger"]["cancellation"] for q in rows),
        flux_sign_reversals=[bool(min(q["ledger"]["flux_to_high"][j] for q in rows)<-1e-10 and max(q["ledger"]["flux_to_high"][j] for q in rows)>1e-10) for j in range(3)],
        max_tail=max(q["tail"] for q in rows),min_kcut_eta=min(q["kcut_eta"] for q in rows),
        E_balance=errE,Z_balance=errZ,max_pressure_identity=max(q["pressure_identity"] for q in rows),
        max_projection_rms=max(q["projection_rms"] for q in rows),
        universal_regularity="UNKNOWN",scope="Finite numerical Galerkin solution; no physical blow-up threshold asserted.")
    summary["audit_pass"]=bool(errE<1e-3 and errZ<1e-3 and summary["max_pressure_identity"]<1e-8 and
        max(q["div_relative"] for q in rows)<1e-10 and max(q["production_error"] for q in rows)<1e-8)
    assert summary["audit_pass"],summary
    return dict(summary=summary,trace=rows)

def paired_physics(a):
    r=float(F(a.ratio));n=a.N
    # Matched continuum data; separate spatial and temporal refinement.
    runs=[physics_run(n,r,a.case,float(F(a.T)),1.),
          physics_run(n+12,r,a.case,float(F(a.T)),1.),
          physics_run(n,r,a.case,float(F(a.T)),.5)]
    def diff(x,y):
        return {k:abs(x["summary"][k]-y["summary"][k])/max(1e-12,abs(y["summary"][k])) for k in ("peak_M","end_M","BKM_sampled")}
    sp=diff(runs[0],runs[1]);tm=diff(runs[0],runs[2])
    status="NUMERICALLY_RESOLVED_ON_TESTED_GRIDS" if max(sp.values())<.01 and max(tm.values())<.01 and runs[1]["summary"]["max_tail"]<.01 else "UNKNOWN_REFINEMENT_REQUIRED"
    return dict(summary=dict(status=status,spatial=sp,temporal=tm,runs=[x["summary"] for x in runs],universal_regularity="UNKNOWN"),runs=runs)

def main():
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=("exact","physics"),required=True)
    p.add_argument("--case",choices=("cyclic","shear","tg","coherent","phase"),default="cyclic")
    p.add_argument("--ratio",required=True);p.add_argument("--K",type=int,default=4);p.add_argument("--orders",default="4")
    p.add_argument("--H",type=int,default=64);p.add_argument("--N",type=int,default=24)
    p.add_argument("--T",default="3");p.add_argument("--maxsteps",type=int,default=384)
    p.add_argument("--out",type=Path,default=Path("ns_db09.json"));a=p.parse_args()
    if a.mode=="exact":
        assert a.case in ("cyclic","shear") and a.H>=32 and a.H&(a.H-1)==0 and F(a.T).denominator==1
        result=exact_run(a)
    else:result=paired_physics(a)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print("DB09_SUMMARY",json.dumps(result["summary"],allow_nan=False),flush=True)

if __name__=="__main__":main()
