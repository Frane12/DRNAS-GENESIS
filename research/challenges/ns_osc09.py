#!/usr/bin/env python3
"""OSC09: fixed forcing, low-viscosity post-release stress tests.
Finite periodic Galerkin approximations only; no continuum certificate.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn
AX=(1,2,3)

def dot(a,b): return float(np.sum((a.conj()*b).real))
def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def json_scalar(x):
    if isinstance(x,np.generic): return x.item()
    raise TypeError("Unsupported JSON type: "+type(x).__name__)
def save(p,x): p.write_text(json.dumps(x,indent=2,allow_nan=False,default=json_scalar))
def emit(tag,x): print(tag+" "+json.dumps(x,allow_nan=False,default=json_scalar),flush=True)

class NS:
    def __init__(self,N,nu):
        self.N=N; self.nu=nu; self.cut=(N-1)//3
        k=np.rint(np.fft.fftfreq(N)*N).astype(int)
        self.K=np.array(np.meshgrid(k,k,k,indexing="ij"))
        self.A=np.sum(self.K*self.K,axis=0)
        self.inv=np.divide(1.,self.A,out=np.zeros_like(self.A,dtype=float),where=self.A!=0)
        shell=np.max(abs(self.K),axis=0)
        self.mask=shell<=self.cut
        self.tail=(shell>2*self.cut/3)&self.mask
        x=2*np.pi*np.arange(N)/N
        X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
        self.F1=self.proj(fftn(np.array([np.sin(Y),0*X,np.sin(X)]),axes=AX,norm="forward"))
        self.F2=self.proj(fftn(np.array([np.sin(Z),0*X,-np.sin(X+Y)]),axes=AX,norm="forward"))
        assert abs(dot(self.F1,self.F1)-1)<1e-12
        assert abs(dot(self.F2,self.F2)-1)<1e-12
        assert abs(dot(self.F1,self.F2))<1e-12
    def proj(self,h):
        h=(h-self.K*(np.sum(self.K*h,axis=0)*self.inv))*self.mask
        h[:,0,0,0]=0
        return h
    def initial(self,family):
        h=np.zeros_like(self.F1)
        if family=="rest": return h
        # Identical deterministic low-mode Fourier data on every spatial grid.
        rng=np.random.default_rng(907)
        for i in range(-2,3):
            for j in range(-2,3):
                for k in range(-2,3):
                    q=(i,j,k)
                    if q<=(0,0,0): continue
                    a=rng.normal(size=3)+1j*rng.normal(size=3)
                    a=a/(1+i*i+j*j+k*k)
                    h[(slice(None),)+tuple(x%self.N for x in q)]=a
                    h[(slice(None),)+tuple(-x%self.N for x in q)]=a.conj()
        h=self.proj(h)
        return h*math.sqrt(16/dot(h,h))  # E=8
    def evaluate(self,t,h,on,phase,diagnose=False):
        u=ifftn(h,axes=AX,norm="forward").real
        w=ifftn(1j*cross(self.K,h),axes=AX,norm="forward").real
        B=self.proj(fftn(cross(u,w),axes=AX,norm="forward"))
        F=32*(math.cos(math.pi*t)*self.F1+math.cos(math.pi*t+phase)*self.F2) if on else np.zeros_like(h)
        E=dot(h,h)/2; Z=dot(h,self.A*h)/2
        W=dot(h,F); V=dot(self.A*h,F); P=dot(self.A*h,B)
        D=self.nu*dot(self.A*h,self.A*h); r=B-self.nu*self.A*h+F
        assert abs(dot(h,B))<=1e-9*max(1.,math.sqrt(2*E*dot(B,B)))
        m=Z/E if E>1e-24 else 0.
        mdot=0.
        if E>1e-24 and not on:
            mdot=(P-D)/E+2*self.nu*m*m
            v=h/math.sqrt(2*E); av=(self.A-m)*v
            check=2*dot(av,B/math.sqrt(2*E))-2*self.nu*dot(av,av)
            assert abs(mdot-check)<1e-7*max(1.,abs(mdot),abs(check))
        b=np.array([W,2*self.nu*Z,P,D,V,dot(F,F),mdot,max(mdot,0),max(-mdot,0)])
        if not diagnose: return r,b
        q=dict(E=E,Z=Z,m=m,P=P,D=D,W=W,V=V,mdot=mdot,
               wmax=float(np.sqrt(np.sum(w*w,axis=0)).max()),
               umax=float(np.sqrt(np.sum(u*u,axis=0)).max()),
               Z_tail_fraction=dot(h,self.A*h*self.tail)/(2*Z) if Z>1e-24 else 0.,
               div_rel=float(np.linalg.norm(np.sum(self.K*h,axis=0))/math.sqrt(2*Z)) if Z>1e-24 else 0.)
        return r,b,q

def run(N,nu,family,phase_deg,scale,out,name):
    s=NS(N,nu); phase=math.radians(phase_deg); h=s.initial(family)
    t=0.; Ton=2.; T=3.5; steps=0; budget=np.zeros(9)
    _,_,q=s.evaluate(t,h,True,phase,True)
    initial=q.copy(); off=None; trace=[dict(t=t,**q)]
    peaks={k:q[k] for k in ("E","Z","m","wmax","Z_tail_fraction")}
    post={}; bkm=0.; ee=ze=me=0.; status="COMPLETE"
    while t<T-1e-12:
        on=t<Ton-1e-12
        target=Ton if on else T
        dt=min(target-t,scale*.004,scale*.65/(nu*max(1,3*s.cut*s.cut)),
               scale*.35/(max(1,q["umax"])*max(1,math.sqrt(3)*s.cut)))
        if dt<=0 or steps>=7000:
            status="STEP_LIMIT"; break
        a,ba=s.evaluate(t,h,on,phase)
        b,bb=s.evaluate(t+dt/2,h+dt*a/2,on,phase)
        c,bc=s.evaluate(t+dt/2,h+dt*b/2,on,phase)
        d,bd=s.evaluate(t+dt,h+dt*c,on,phase)
        h=s.proj(h+dt*(a+2*b+2*c+d)/6)
        budget+=dt*(ba+2*bb+2*bc+bd)/6
        t+=dt; steps+=1
        if abs(t-target)<1e-12: t=target
        old=q; _,_,q=s.evaluate(t,h,t<Ton,phase,True)
        if not all(math.isfinite(x) for x in q.values()): raise RuntimeError("nonfinite")
        for k in peaks: peaks[k]=max(peaks[k],q[k])
        ee=max(ee,abs(q["E"]-initial["E"]-budget[0]+budget[1])/max(1.,peaks["E"],abs(budget[0])))
        ze=max(ze,abs(q["Z"]-initial["Z"]-budget[2]+budget[3]-budget[4])/max(1.,peaks["Z"]))
        if t==Ton and off is None:
            off=q.copy()
            post={k:q[k] for k in ("Z","m","wmax","Z_tail_fraction")}
        if not on and off is not None:
            for k in post: post[k]=max(post[k],q[k])
            bkm+=dt*(old["wmax"]+q["wmax"])/2
            me=max(me,abs(q["m"]-off["m"]-budget[6])/max(1.,off["m"],post["m"]))
        if steps%10==0 or t in (Ton,T):
            trace.append(dict(t=t,**q,BKM_post=bkm))
        if steps%250==0:
            emit("OSC09_PROGRESS",dict(case=name,steps=steps,t=t,Z=q["Z"],tail=q["Z_tail_fraction"]))
    save(out/(name+"_trace.json"),trace)
    ratios={k:post[k]/max(off[k],1e-24) for k in ("Z","m","wmax")} if off else {}
    r=dict(case=name,N=N,nu=nu,family=family,phase=phase_deg,scale=scale,steps=steps,
           time_reached=t,status=status,initial=initial,off=off,final=q,peak=peaks,
           post_peak=post,post_ratios=ratios,BKM_post_sampled=bkm,
           post_m_net=float(budget[6]),post_m_gain=float(budget[7]),post_m_loss=float(budget[8]),
           force_norm_integral=float(budget[5]),balance=dict(E=ee,Z=ze,m=me),
           resolved_tail_1pct=bool(peaks["Z_tail_fraction"]<=.01),
           budget_pass=bool(max(ee,ze,me)<=1e-4))
    if status=="COMPLETE":
        r["force_norm_pass"]=bool(abs(budget[5]-2048)/2048<1e-6)
    else: r["force_norm_pass"]=False
    save(out/(name+".json"),r); emit("OSC09_ROW",r)
    return r

def compare(a,b):
    if a["status"]!="COMPLETE" or b["status"]!="COMPLETE": return None
    aa={**a["post_ratios"],"Z_end":a["final"]["Z"],"m_end":a["final"]["m"],"BKM":a["BKM_post_sampled"]}
    bb={**b["post_ratios"],"Z_end":b["final"]["Z"],"m_end":b["final"]["m"],"BKM":b["BKM_post_sampled"]}
    return {k:abs(aa[k]-bb[k])/max(abs(bb[k]),1e-14) for k in aa}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--nu",type=float,required=True,choices=(1.,.1,.01,.001))
    p.add_argument("--family",choices=("rest","seeded"),required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--smoke",action="store_true")
    a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
    # Analytic unforced shear control: E decays as exp(-2 nu t); no stretching.
    s=NS(12,a.nu); h=np.zeros_like(s.F1); h[0,0,1,0]=-.5j; h[0,0,-1,0]=.5j
    r,_,q=s.evaluate(0,h,False,0,True)
    assert abs(q["E"]-.25)<1e-12 and abs(q["P"])<1e-12
    assert np.max(abs(r+a.nu*h))<1e-12
    for _ in range(10):
        f=lambda x:s.evaluate(0,x,False,0)[0]
        k1=f(h); k2=f(h+.005*k1); k3=f(h+.005*k2); k4=f(h+.01*k3)
        h=s.proj(h+.01*(k1+2*k2+2*k3+k4)/6)
    assert abs(dot(h,h)/2-.25*math.exp(-.2*a.nu))<1e-9
    if a.smoke:
        x=run(12,a.nu,a.family,112.5,1,a.out,"smoke")
        assert x["budget_pass"] and x["force_norm_pass"]
        return
    phases=(112.5,180.)
    rows=[run(16,a.nu,a.family,z,1,a.out,"screen_"+str(z)) for z in phases]
    def risk(x):
        return (x["status"]!="COMPLETE",x["peak"]["Z_tail_fraction"],
                max(x["post_ratios"].values(),default=0))
    critical=max(rows,key=risk)["phase"]
    # Preserve both phase screens; refine the most underresolved / dangerous one.
    a24=run(24,a.nu,a.family,critical,1,a.out,"N24")
    b24=run(24,a.nu,a.family,critical,.5,a.out,"N24_halfdt")
    b32=run(32,a.nu,a.family,critical,.5,a.out,"N32_halfdt")
    time=compare(a24,b24); space=compare(b24,b32)
    allrows=rows+[a24,b24,b32]
    budgets=all(x["budget_pass"] and x["force_norm_pass"] for x in allrows)
    agreement=bool(time is not None and space is not None and max(time.values())<=.02 and max(space.values())<=.02)
    tail=bool(b32["resolved_tail_1pct"])
    result=dict(nu=a.nu,family=a.family,selected_phase=critical,rows=allrows,
                time_difference=time,space_difference=space,budget_checks=budgets,
                agreement_2pct=agreement,fine_tail_1pct=tail,
                diagnostic="RESOLVED_BY_TEST_HEURISTICS" if budgets and agreement and tail else "UNDERRESOLVED_OR_INCOMPLETE",
                universal_regularity="UNKNOWN",registered_nhc_certificate=False,
                missing_lemma="Continuum continuation bound independent of Fourier cutoff, not finite simulated trajectories.")
    save(a.out/"summary.json",result)
    emit("OSC09_SUMMARY",{k:v for k,v in result.items() if k!="rows"})
if __name__=="__main__": main()
