#!/usr/bin/env python3
"""NS-MHD-HARM: test oscillatory triads, exact/near resonance and broken symmetry.
Finite periodic incompressible MHD with nu=eta; no claim of continuum bounds."""
import argparse,json,math
from pathlib import Path
import numpy as np
import ns_mhd as m
BASE=m.MHD
DIRS={"axial":[0,0,1],"diag":[1,1,1],"tilt":[20,20,23],"near":[1,1,2]}
def scales(case):
    a=np.ones(3) if case=="cyclic" else np.array([1.,.75,1.25])
    return a*math.sqrt(3/np.dot(a,a))
def picard(case,direction,B):
    # First nonlinear term in the inviscid interaction representation, not a trajectory.
    d=np.array(direction,dtype=float);b=B*d/np.linalg.norm(d)
    modes={}
    for k,j in (((0,0,1),0),((1,0,0),1),((0,1,0),2)):
        a=np.eye(3)[j]*scales(case)[j]/(2j)
        modes[k]=a;modes[tuple(-x for x in k)]=a.conj()
    def norm(h):return math.sqrt(sum(float(np.vdot(x,x).real) for x in h.values()))
    zero=sum(abs(np.dot(b,p))<1e-12 for p in modes)
    out={}
    for T in (.25,1.,2.,4.,6.):
        result={};res={}
        for p,a in modes.items():
            for q,c in modes.items():
                k=np.asarray(p)+q
                if not np.any(k):continue
                k0=tuple(k);v=-1j*np.dot(a,q)*c
                v-=k*np.dot(k,v)/np.dot(k,k)
                w=np.dot(b,p)
                # Integral of exp(-2 i omega_p t); sinc is normalized by pi.
                f=T*np.exp(-1j*w*T)*np.sinc(w*T/np.pi)
                result[k0]=result.get(k0,0)+f*v
                if abs(w)<1e-12:res[k0]=res.get(k0,0)+T*v
        out[str(T)]=dict(norm=norm(result),resonant_norm=norm(res))
    return dict(initial_zero_modes=int(zero),windows=out)
class Harmonic(BASE):
    def __init__(self,n,nu,eta,guide,axis):
        super().__init__(n,nu,eta,guide,axis)
        if isinstance(axis,str):
            axis=[0,0,1] if axis=="z" else [1,1,1]
        d=np.asarray(axis,dtype=float)
        self.freq=sum(float(self.guide[j,0,0,0])*k for j,k in enumerate(self.k))
        self.zero=(sum(d[j]*k for j,k in enumerate(self.k))==0)&self.mask
        self.slow=(~self.zero)&(abs(self.freq)<=abs(guide)*.25)&self.mask
        self.fast=self.mask&~self.zero&~self.slow
        self.t=0.
    def initial(self,case,seed):
        if case in ("cyclic","asymmetric"):
            h,g=super().initial("cyclic",seed)
            h=h*scales(case)[:,None,None,None]
            return h,g
        return super().initial(case,seed)
    def rhs(self,h,g,diagnose=False):
        if not diagnose:return super().rhs(h,g,False)
        q=super().rhs(h,g,True)
        dh,dg,_,_=super().rhs(h,g,False)
        sums=np.zeros(4);flux=np.zeros(4);parts_err=0.;identity_err=0.
        high=self.a>4
        den=self.dot(h,h)+self.dot(g,g)
        zero=(self.dot(h,h*self.zero)+self.dot(g,g*self.zero))/den
        slow=(self.dot(h,h*self.slow)+self.dot(g,g*self.slow))/den
        for sign in (-1,1):
            z=h+sign*g;op=h-sign*g
            dz=dh+sign*dg
            direct=dz-sign*1j*self.freq*z+self.nu*self.a*z
            # Advecting opposite-sign Elsasser field split by guide-field frequency.
            parts=[]
            grad=[self.real(1j*k*z) for k in self.k]
            for mask in (self.zero,self.slow,self.fast):
                v=self.real(op*mask)
                a=-self.proj(self.fft(sum(v[j]*grad[j] for j in range(3))))
                parts.append(a)
            full=sum(parts)
            err=full-direct
            scale=max(1.,math.sqrt(self.dot(direct,direct)))
            identity_err=max(identity_err,math.sqrt(self.dot(err,err))/scale)
            parts_err=max(parts_err,abs(self.dot(z,full))/max(1.,self.dot(z,z)))
            for i,v in enumerate([*parts,full]):
                sums[i]+=self.dot(v,v)
                flux[i]+=.5*self.dot(z*high,v)
        fractions=[];freqs=[]
        for j,k in enumerate(self.k):
            mask=(self.a==1)&(abs(k)==1)
            u=self.dot(h,h*mask);b=self.dot(g,g*mask)
            fractions.append(u/max(u+b,1e-30))
            freqs.append(abs(float(self.guide[j,0,0,0])))
        q.update(zero_energy_fraction=float(zero),slow_energy_fraction=float(slow),
          triad_norms={k:float(math.sqrt(max(0.,v))) for k,v in zip(("exact","near","fast","total"),sums)},
          high_energy_transfer={k:float(v) for k,v in zip(("exact","near","fast","total"),flux)},
          interference=float(sums[3]-sum(sums[:3])),
          fundamental_kinetic_fractions=fractions,
          fundamental_fraction_std=float(np.std(fractions)),
          fundamental_frequencies=freqs,triad_identity_error=identity_err,triad_skew_error=parts_err)
        return q
def augment(r):
    s=r["summary"];q=r["trace"];t=np.array([v["t"] for v in q])
    def integral(x):return float(np.trapezoid(x,t))
    s.update(triad_integrals={k:integral([v["triad_norms"][k] for v in q]) for k in ("exact","near","fast","total")},
      high_transfer_integrals={k:integral([v["high_energy_transfer"][k] for v in q]) for k in ("exact","near","fast","total")},
      interference_integral=integral([v["interference"] for v in q]),
      peak_zero_energy=max(v["zero_energy_fraction"] for v in q),
      peak_slow_energy=max(v["slow_energy_fraction"] for v in q),
      fundamental_dephasing=integral([v["fundamental_fraction_std"] for v in q])/s["T"],
      peak_current=max(v["Mcurrent"] for v in q),
      max_triad_identity_error=max(v["triad_identity_error"] for v in q),
      max_triad_skew_error=max(v["triad_skew_error"] for v in q))
    s["audit_pass"]=bool(s["audit_pass"] and s["max_triad_identity_error"]<1e-9 and s["max_triad_skew_error"]<1e-9)
    return r
def compare(a,b):
    d=m.compare(a,b)
    x,y=a["summary"],b["summary"]
    for k in ("peak_zero_energy","peak_slow_energy","fundamental_dephasing"):
        d[k]=abs(x[k]-y[k])
    for key in ("triad_integrals","high_transfer_integrals"):
        for k in x[key]:
            d[key+"_"+k]=abs(x[key][k]-y[key][k])/max(1.,abs(y[key][k]))
    for k in ("peak_current",):
        d[k]=abs(x[k]-y[k])/max(1.,abs(y[k]))
    return d
def dump(p,obj):p.write_text(json.dumps(obj,indent=2,allow_nan=False))
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",choices=("cyclic","asymmetric"),required=True)
    p.add_argument("--direction",choices=DIRS,required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    ctrl=m.control();dump(a.out/"control.json",ctrl)
    m.MHD=Harmonic
    d=DIRS[a.direction];prediction=picard(a.case,d,2.)
    dump(a.out/"picard.json",prediction)
    rows={}
    for label,n,factor in (("coarse",48,1.),("fine",64,1.),("half",48,.5)):
        r=augment(m.run(n,.02,.02,a.case,2.,d,0.,4.,factor))
        dump(a.out/(label+".json"),r);rows[label]=r
        print("MHD_HARM_ROW",json.dumps(dict(label=label,**r["summary"]),allow_nan=False),flush=True)
    x,y,z=[rows[k]["summary"] for k in ("coarse","fine","half")]
    sp=compare(rows["coarse"],rows["fine"]);tm=compare(rows["coarse"],rows["half"])
    audit=all(q["audit_pass"] for q in (x,y,z))
    valid=bool(audit and max(sp.values())<=.02 and max(tm.values())<=.02 and max(y["max_tail_u"],y["max_tail_b"])<=.01 and z["steps"]/x["steps"]>=1.8 and z["maxdt"]/x["maxdt"]<=.55)
    summary=dict(case=a.case,direction=a.direction,vector=d,picard=prediction,fine=y,space=sp,time=tm,audit_pass=audit,
      convergence_status="NUMERICALLY_RESOLVED_ON_TESTED_GRIDS" if valid else "UNKNOWN_REFINEMENT_REQUIRED",
      universal_regularity="UNKNOWN",registered_nhc_certificate=False,
      scope="Fixed guide amplitude, two initial conditions; exact-resonance/near-resonance/fast partition of advecting modes, not a causal proof or universal optimum.")
    dump(a.out/"summary.json",summary)
    print("MHD_HARM_SUMMARY",json.dumps(summary,allow_nan=False),flush=True)
    if not audit:raise RuntimeError("energy or triad identity audit failed")
if __name__=="__main__":main()
