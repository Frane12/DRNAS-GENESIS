#!/usr/bin/env python3
"""OSC-07/08: adversarial phase alignment and fixed-energy concentration.
Unforced original incompressible 3D periodic NS; numerical tests only.
Spatial and temporal refinements are separated; no certificate registration.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn

MODES=[
 ((0,1,0),(16,0,0)),((0,0,1),(1,0,0)),((1,0,0),(0,0,16)),
 ((1,1,0),(0,0,-16)),((1,0,1),(6,3,-6)),((0,1,1),(4,8,-8)),
 ((1,1,1),(5,-5,0)),((1,-1,0),(5,5,4))]
TARGET_E=769/4
AX=(1,2,3)

def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def inner(a,b): return float(np.sum((a.conj()*b).real))
def json_scalar(obj):
    if isinstance(obj, np.generic): return obj.item()
    raise TypeError(f"Unsupported JSON type: {type(obj).__name__}")
def dump(path,obj): path.write_text(json.dumps(obj,indent=2,allow_nan=False,default=json_scalar))
def emit(tag,obj): print(tag+" "+json.dumps(obj,allow_nan=False,default=json_scalar),flush=True)

class NS:
    def __init__(self,N,nu=1.):
        self.N=N; self.nu=nu
        k=np.rint(np.fft.fftfreq(N)*N).astype(int)
        self.K=np.array(np.meshgrid(k,k,k,indexing="ij"))
        self.A=np.sum(self.K*self.K,axis=0)
        self.cut=(N-1)//3
        self.shell=np.max(abs(self.K),axis=0)
        self.mask=self.shell<=self.cut
        self.tail=(self.shell>2*self.cut/3)&self.mask
        self.inv=np.divide(1.,self.A,out=np.zeros_like(self.A,dtype=float),where=self.A!=0)
    def proj(self,h):
        h=(h-self.K*(np.sum(self.K*h,axis=0)*self.inv))*self.mask
        h[:,0,0,0]=0
        return h
    def fields(self,h):
        return ifftn(h,axes=AX,norm="forward").real,ifftn(1j*cross(self.K,h),axes=AX,norm="forward").real
    def nonlinear(self,h):
        u,w=self.fields(h)
        return self.proj(fftn(cross(u,w),axes=AX,norm="forward"))
    def normalize(self,h,E):
        h=self.proj(h)
        return h*math.sqrt(2*E/inner(h,h))
    def phase(self,phases,amp,original=False):
        h=np.zeros((3,self.N,self.N,self.N),dtype=complex)
        for (k,a),p in zip(MODES[:4] if original else MODES,phases):
            assert np.dot(k,a)==0
            c=np.asarray(a)*np.exp(1j*p)/(2j)
            h[(slice(None),)+tuple(x%self.N for x in k)]=c
            h[(slice(None),)+tuple(-x%self.N for x in k)]=c.conj()
        return self.normalize(h,TARGET_E*amp**2)
    def compact(self,lam,amp,sign=1):
        # On the normalized torus, curl_y(chi(y) A(y)) at y=lambda*x.
        # chi=exp(-s/(1-s)), s=|y|^2/R^2<1, zero outside.
        # The analytic unprojected field is smooth and solenoidal.
        x=(np.arange(self.N)*2*np.pi/self.N-np.pi)*lam
        y=np.array(np.meshgrid(x,x,x,indexing="ij"))
        R=2.8
        s=np.sum(y*y,axis=0)/R**2
        inside=s<1
        d=np.where(inside,1-s,1.)
        chi=np.where(inside,np.exp(-np.where(inside,s,0.)/d),0.)
        grad=(-2*chi/(R**2*d*d))*y
        U=np.zeros_like(y); V=np.zeros_like(y)
        for k,a in MODES[:4]:
            k=np.asarray(k); a=np.asarray(a)
            theta=np.einsum("i,ijkl->jkl",k,y)
            U+=a[:,None,None,None]*np.sin(theta)
            V+=(np.cross(k,a)/np.dot(k,k))[:,None,None,None]*np.cos(theta)
        raw=chi*U+cross(grad,V)
        f=fftn(raw,axes=AX,norm="forward")
        h=self.proj(f)
        Er=inner(f,f); Zr=inner(f,self.A*f)
        # Discrete projection changes unresolved tails: expose both losses.
        info=dict(E_retained=inner(h,h)/Er,Z_retained=inner(h,self.A*h)/Zr,
                  raw_divergence_relative=float(np.linalg.norm(np.sum(self.K*f,axis=0))/math.sqrt(Zr)),
                  raw_mean_relative=float(np.linalg.norm(f[:,0,0,0])/math.sqrt(Er)))
        return sign*self.normalize(h,TARGET_E*amp**2),info
    def rate(self,h,diagnose=False):
        B=self.nonlinear(h)
        r=B-self.nu*self.A*h
        E=inner(h,h)/2; Z=inner(h,self.A*h)/2
        P=inner(self.A*h,B); D=self.nu*inner(self.A*h,self.A*h)
        skew=inner(h,B)
        m=Z/E
        mdot=(P-D)/E+2*self.nu*m*m
        # Independently evaluate normalized concentration identity.
        v=h/math.sqrt(2*E); av=(self.A-m)*v
        mdot2=2*inner(av,B/math.sqrt(2*E))-2*self.nu*inner(av,av)
        assert abs(mdot-mdot2)<2e-8*max(1.,abs(mdot),abs(mdot2))
        assert abs(skew)<1e-9*max(1.,math.sqrt(2*E*inner(B,B)))
        # Signed energy, enstrophy, m and log-m rates.
        budget=np.array([2*self.nu*Z,P,D,mdot,max(mdot,0),max(-mdot,0),
                         mdot/m,max(mdot/m,0)])
        if not diagnose: return r,budget
        u,w=self.fields(h)
        wmax=float(np.sqrt(np.sum(w*w,axis=0)).max())
        umax=float(np.sqrt(np.sum(u*u,axis=0)).max())
        high=inner(h,self.A*h*self.tail)/(2*Z)
        return r,budget,dict(E=E,Z=Z,m=m,P=P,D=D,mdot=mdot,
            coefficient=mdot/(Z*m),wmax=wmax,umax=umax,Z_tail_fraction=high,
            divergence_relative=float(np.linalg.norm(np.sum(self.K*h,axis=0))/math.sqrt(2*Z)))
    def physical_stretch(self,h):
        # Independent local strain form, integral of omega_i omega_j d_j u_i.
        _,w=self.fields(h)
        p=0.
        for i in range(3):
            for j in range(3):
                du=ifftn(1j*self.K[j]*h[i],norm="forward").real
                p+=float(np.mean(w[i]*w[j]*du))
        return p

def integrate(s,h,T,dtmax):
    h=h.copy()
    _,_,q0=s.rate(h,True)
    p0=s.physical_stretch(h)
    assert abs(p0-q0["P"])<2e-8*max(1.,abs(q0["P"]),q0["D"])
    q=q0; t=0.; budget=np.zeros(8); trace=[]; bkm=0.; steps=0
    peak={k:q[k] for k in ("Z","m","wmax","Z_tail_fraction","coefficient")}
    max_Eerr=max_Zerr=max_merr=max_logerr=0.
    prefix=0.; first_growth=None; prev_w=q["wmax"]
    def row():
        return dict(t=t,**q,cumulative_m=float(budget[3]),
                    positive_m=float(budget[4]),negative_m=float(budget[5]),
                    signed_log_m=float(budget[6]),positive_log_m=float(budget[7]),bkm=bkm)
    trace.append(row())
    while t<T-1e-14*T:
        # Adaptive explicit RK4, stable diffusion and advective CFL caps.
        dt=min(dtmax,T-t,.65/(s.nu*max(1,3*s.cut*s.cut)),
               .35/(max(1,q["umax"])*max(1,math.sqrt(3)*s.cut)))
        if dt<=0 or steps>=20000: raise RuntimeError("step budget exhausted")
        a,ba=s.rate(h)
        b,bb=s.rate(h+dt*a/2)
        c,bc=s.rate(h+dt*b/2)
        d,bd=s.rate(h+dt*c)
        h=s.proj(h+dt*(a+2*b+2*c+d)/6)
        budget+=dt*(ba+2*bb+2*bc+bd)/6
        t+=dt; steps+=1
        _,_,q=s.rate(h,True)
        if not all(math.isfinite(v) for v in q.values()): raise RuntimeError("nonfinite trajectory")
        bkm+=dt*(prev_w+q["wmax"])/2; prev_w=q["wmax"]
        max_Eerr=max(max_Eerr,abs(q["E"]-q0["E"]+budget[0])/q0["E"])
        max_Zerr=max(max_Zerr,abs(q["Z"]-q0["Z"]-budget[1]+budget[2])/max(q0["Z"],peak["Z"]))
        max_merr=max(max_merr,abs(q["m"]-q0["m"]-budget[3])/q0["m"])
        max_logerr=max(max_logerr,abs(math.log(q["m"]/q0["m"])-budget[6]))
        tau=(q0["E"]-q["E"])/(2*s.nu)
        if tau>1e-14: prefix=max(prefix,math.log(q["m"]/q0["m"])/tau)
        if q["Z"]>q0["Z"]*(1+1e-7) and first_growth is None: first_growth=t
        for k in peak: peak[k]=max(peak[k],q[k])
        trace.append(row())
    report=dict(N=s.N,nu=s.nu,T=T,dtmax=dtmax,steps=steps,initial=q0,final=q,
        initial_physical_stretch=p0,peak=peak,
        Z_peak_ratio=peak["Z"]/q0["Z"],m_peak_ratio=peak["m"]/q0["m"],
        w_peak_ratio=peak["wmax"]/q0["wmax"],first_growth=first_growth,
        cumulative_stretch=float(budget[1]),cumulative_dissipation=float(budget[2]),
        cumulative_m=float(budget[3]),positive_m=float(budget[4]),negative_m=float(budget[5]),
        signed_log_m=float(budget[6]),positive_log_m=float(budget[7]),BKM_sampled=bkm,
        max_sampled_signed_prefix_coefficient=prefix,
        balance=dict(E_relative=max_Eerr,Z_relative=max_Zerr,m_relative=max_merr,log_m=max_logerr),
        numerical_budget_pass=bool(max(max_Eerr,max_Zerr,max_merr,max_logerr)<1e-3))
    return report,trace

def control():
    s=NS(12); h=np.zeros((3,12,12,12),complex)
    h[0,0,1,0]=-.5j; h[0,0,-1,0]=.5j
    q,_=integrate(s,h,.1,.005)
    assert abs(q["final"]["E"]-.25*math.exp(-.2))<1e-8
    assert abs(q["final"]["m"]-1)<1e-10
    assert q["numerical_budget_pass"]
    return q

def compare(a,b):
    x={"Z_peak":a["peak"]["Z"],"m_peak":a["peak"]["m"],
       "w_peak":a["peak"]["wmax"],"Z_end":a["final"]["Z"],
       "m_end":a["final"]["m"],"BKM":a["BKM_sampled"]}
    y={"Z_peak":b["peak"]["Z"],"m_peak":b["peak"]["m"],
       "w_peak":b["peak"]["wmax"],"Z_end":b["final"]["Z"],
       "m_end":b["final"]["m"],"BKM":b["BKM_sampled"]}
    return {k:abs(x[k]-y[k])/max(abs(y[k]),1e-14) for k in x}

def record(out,name,s,h,T,dt):
    r,tr=integrate(s,h,T,dt)
    dump(out/(name+"_trace.json"),tr)
    emit("NS_OSC0708_ROW",dict(case=name,**r))
    return r

def osc07(out,amp,seed):
    # All screened candidates share identical modal energies and wavevectors.
    rng=np.random.default_rng(seed); small=NS(12)
    cases=[("matched_zero",np.zeros(len(MODES)))]
    cases += [("phase_%03d"%i,rng.uniform(0,2*np.pi,len(MODES))) for i in range(64)]
    score=[]
    for name,p in cases:
        _,_,q=small.rate(small.phase(p,amp),True)
        score.append(dict(name=name,phase=p.tolist(),initial=q))
    q0=score[0]["initial"]
    for row in score:
        assert abs(row["initial"]["E"]/q0["E"]-1)<1e-12
        assert abs(row["initial"]["Z"]/q0["Z"]-1)<1e-12
        assert abs(row["initial"]["D"]/q0["D"]-1)<1e-12
    ranked=sorted(score,key=lambda r:r["initial"]["P"])
    # Independent held-out phases not used in the initial ranking.
    held=rng.uniform(0,2*np.pi,len(MODES))
    chosen=[score[0],ranked[-1],ranked[-2],ranked[0],
            dict(name="held_out",phase=held.tolist())]
    selected={r["name"]:r for r in chosen}
    T=.4/amp; dt=.002/amp
    rows={}
    s=NS(24)
    for name,r in selected.items():
        rows[name]=record(out,name+"_coarse",s,s.phase(r["phase"],amp),T,dt)
    original=record(out,"original_osc02",s,s.phase([0]*4,amp,True),T,dt)
    # Select independently by evolved local-vorticity and enstrophy peaks.
    dynamic={max(rows,key=lambda k:rows[k]["w_peak_ratio"]),
             max(rows,key=lambda k:rows[k]["Z_peak_ratio"]),
             "matched_zero"}
    refinements={}
    for name in sorted(dynamic):
        p=selected[name]["phase"]
        rt=record(out,name+"_time",s,s.phase(p,amp),T,dt/2)
        fine=NS(36)
        rf=record(out,name+"_space",fine,fine.phase(p,amp),T,dt/2)
        refinements[name]=dict(time=compare(rows[name],rt),space=compare(rt,rf),
                               fine=rf,temporal=rt)
    return dict(campaign="OSC-07",amp=amp,seed=seed,screen=score,
        original=original,coarse=rows,refinements=refinements,
        agreement_2pct=all(v<=.02 for r in refinements.values()
                           for k in ("time","space") for v in r[k].values()),
        budget_checks=all(r["numerical_budget_pass"] for r in
            [original,*rows.values(),*[r[k] for r in refinements.values() for k in ("fine","temporal")]]),
        scope="Fixed spectrum phase screen and finite evolved tests; no global optimization.")

def osc08(out,lam,amp):
    # Each lambda has identical physical initial kinetic energy after truncation.
    # Initial-only finer grids reveal the large derivative sensitivity of tails.
    snapshots=[]
    for points in (16,24,32):
        s=NS(points*lam)
        h,info=s.compact(lam,amp)
        _,_,q=s.rate(h,True)
        # +/- orientation flips cubic stretching, not E,Z or dissipation.
        qminus=s.rate(-h,True)[2]
        assert abs(q["P"]+qminus["P"])<1e-8*max(1.,abs(q["P"]))
        assert abs(q["E"]/(TARGET_E*amp**2)-1)<1e-12
        snap=dict(N=s.N,lambda_=lam,**info,**q,
                  P_over_lambda_4_5=q["P"]/lam**4.5,D_over_lambda_4=q["D"]/lam**4,
                  Z_over_lambda_2=q["Z"]/lam**2,
                  reversed_initial_coefficient=qminus["coefficient"])
        snapshots.append(snap); emit("NS_OSC08_INITIAL",snap)
        del s,h
    # Short, matched rescaled advective horizon; not long-time settling.
    T=.12/lam**2.5
    dt=T/48
    low=NS(16*lam); h,_=low.compact(lam,amp)
    # Evolve stretching sign and opposite-sign control; both fixed E.
    sign=1 if snapshots[-1]["P"]>=0 else -1
    coarse=record(out,"concentrated_coarse",low,sign*h,T,dt)
    temporal=record(out,"concentrated_time",low,sign*h,T,dt/2)
    reverse=record(out,"reverse_control",low,-sign*h,T,dt/2)
    del low,h
    fine=NS(24*lam); h,_=fine.compact(lam,amp)
    spatial=record(out,"concentrated_space",fine,sign*h,T,dt/2)
    difft=compare(coarse,temporal); diffs=compare(temporal,spatial)
    return dict(campaign="OSC-08",lambda_=lam,amp=amp,fixed_E=TARGET_E*amp**2,
        snapshots=snapshots,coarse=coarse,temporal=temporal,spatial=spatial,
        reverse=reverse,chosen_stretch_sign=sign,time_difference=difft,space_difference=diffs,
        agreement_2pct=all(v<=.02 for v in [*difft.values(),*diffs.values()]),
        budget_checks=all(r["numerical_budget_pass"] for r in (coarse,temporal,spatial,reverse)),
        scope="Fixed-energy compact analytic curl, sampled spectral projections and short numerical evolution. Initial scaling is not a blow-up trajectory.")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--campaign",choices=("07","08"),required=True)
    p.add_argument("--amp",type=float,required=True)
    p.add_argument("--seed",type=int,default=17)
    p.add_argument("--lambda",dest="lam",type=int,choices=(1,2,3,4),default=1)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); assert a.amp>0
    a.out.mkdir(parents=True,exist_ok=True)
    c=control(); emit("NS_OSC0708_CONTROL",c)
    r=osc07(a.out,a.amp,a.seed) if a.campaign=="07" else osc08(a.out,a.lam,a.amp)
    r.update(control=c,universal_regularity="UNKNOWN",registered_nhc_certificate=False,
             missing_lemma="Continuum a priori uniform bound independent of Fourier cutoff and future smoothness.")
    dump(a.out/"summary.json",r)
    # Compact summary, raw trajectories and screen in artifact.
    emit("NS_OSC0708_SUMMARY",{k:v for k,v in r.items() if k not in ("screen","coarse","control","original","refinements","temporal","spatial","reverse")})
if __name__=="__main__":main()
