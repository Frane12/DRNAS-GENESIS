#!/usr/bin/env python3
"""Scoped cross-method necessary conditions; SAT relaxation is not PDE existence.
Exact elimination kernel derived from DYNAMICS05 at f86afcecf8e78d2ca6a94a0c43c78d0ea67b6798.
Native CORE gates each Boolean query and independently audits its certificate.
This research worker does not import unverified worker statuses as theorems.
"""
import argparse, json, hashlib, subprocess, sys
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[2]
NAMES=("e","el","eh","fl","fh","dl","dh","z","prod","dz","q","a","g","wp","wg","press","jp","im","logg","jdot")

def row(strict=False,**kw):
    return (tuple(F(kw.get(k,0)) for k in NAMES+("constant",)),strict)
def negate(r):
    a,s=r
    return (tuple(-x for x in a),not s)
def combine(r,s,l,m):
    (a,sa,pa),(b,sb,pb)=r,s
    assert l>0 and m>0
    return (tuple(l*x+m*y for x,y in zip(a,b)),sa or sb,tuple(l*x+m*y for x,y in zip(pa,pb)))
def contradiction(r):
    a,s,_=r
    return not any(a[:-1]) and (a[-1]<0 or (a[-1]==0 and s))
def audit_proof(inputs,proof):
    a,s,w=proof
    assert len(inputs)==len(w) and all(x>=0 for x in w)
    expected=tuple(sum((c*inp[0][j] for c,inp in zip(w,inputs)),F(0)) for j in range(len(NAMES)+1))
    strict=any(c>0 and inp[1] for c,inp in zip(w,inputs))
    assert a==expected and s==strict and contradiction(proof)
def satisfies(inp,x):
    a,s=inp
    v=sum(c*y for c,y in zip(a,x))+a[-1]
    return v>0 if s else v>=0
def fm(inputs):
    # Fourier–Motzkin elimination; every negative result carries a
    # nonnegative rational combination of the original strict/weak rows.
    m=len(inputs);active=[(a,s,tuple(F(i==j) for j in range(m))) for i,(a,s) in enumerate(inputs)]
    history=[]
    for j in range(len(NAMES)+1):
        for r in active:
            if contradiction(r):
                audit_proof(inputs,r)
                return None,r
        if j==len(NAMES):break
        history.append(active)
        pos=[r for r in active if r[0][j]>0];neg=[r for r in active if r[0][j]<0]
        zz=[r for r in active if not r[0][j]]
        zz.extend(combine(p,n,-n[0][j],p[0][j]) for p in pos for n in neg)
        uniq={}
        for r in zz:
            a,s,w=r
            scale=next((abs(c) for c in a if c),F(1))
            aa=tuple(c/scale for c in a)
            rr=(aa,s,tuple(c/scale for c in w))
            if aa not in uniq or s:uniq[aa]=rr
        active=list(uniq.values())
    # Reverse elimination reconstructs a rational point; strict bounds
    # use a midpoint, or a point one unit inside an unbounded interval.
    x=[F(0)]*len(NAMES)
    for j in reversed(range(len(NAMES))):
        low=[];high=[]
        for a,s,w in history[j]:
            if not a[j]:continue
            rest=a[-1]+sum(a[k]*x[k] for k in range(j+1,len(NAMES)))
            bound=-rest/a[j]
            (low if a[j]>0 else high).append((bound,s))
        l=max((v for v,s in low),default=None);h=min((v for v,s in high),default=None)
        if l is not None and h is not None:
            assert l<=h
            if l==h:assert not any(v==l and s for v,s in low+high)
            x[j]=(l+h)/2
        elif l is not None:x[j]=l+1
        elif h is not None:x[j]=h-1
    assert all(satisfies(r,x) for r in inputs)
    return x,None



def eq(**kw):
    r=row(**kw)
    return [r,(tuple(-x for x in r[0]),False)]

# Smooth, incompressible, unforced NS on T^3 or R^3 with sufficient decay;
# all integrals and integrations by parts justified. Energy partition is exhaustive
# (not a truncation): low and complementary high Fourier bands.
# e = derivative of kinetic energy, z = derivative of enstrophy.
# q = D_t |omega|^2/(2|omega|^2), a = omega^T S omega/|omega|^2,
# g = -nu omega dot Laplacian omega/|omega|^2 at a point with |omega|>0.
# wp = net pressure work; wg = net work of a conservative potential gradient
# (periodic potential or justified decay; not a new force in the NS equation).
# press = local pressure-Hessian contraction: no asserted sign implication.
BASE=(eq(e=1,el=-1,eh=-1)+eq(el=1,fl=-1,dl=1)+
      eq(eh=1,fh=-1,dh=1)+eq(fl=1,fh=1)+[row(dl=1),row(dh=1)]+
      eq(z=1,prod=-1,dz=1)+[row(dz=1)]+eq(q=1,a=-1,g=1)+
      eq(wp=1)+eq(wg=1))

def base(scope):
    if scope=="general": return BASE[:]
    if scope=="maximum": return BASE+[row(g=1)]
    # For a regular interval with M(t)=||omega||_infty>0 and attained maxima,
    # use a measurable integrable upper envelope A of normalized stretching
    # at maximizers, with log M(t)/M(0) <= integral A. jp/im are integrals
    # of positive/negative parts of A. No uniform bound on either assumed.
    if scope=="temporal": return BASE+[row(jp=1),row(im=1),row(jp=1,im=-1,logg=-1)]
    # R^3 only: finite first moment, all boundary terms vanish, no forcing.
    # jdot is one component of derivative of total angular momentum.
    if scope=="angular": return BASE+eq(jdot=1)
    raise ValueError(scope)

ATOMS={
 "energy_rises":row(True,e=1),
 "energy_falls":row(True,e=-1),
 "enstrophy_rises":row(True,z=1),
 "global_stretch_covered":row(dz=1,prod=-1),
 "local_growth":row(True,q=1),
 "local_stretch_positive":row(True,a=1),
 "local_stretch_covered":row(g=1,a=-1),
 "local_damping_nonnegative":row(g=1),
 "high_band_grows":row(True,eh=1),
 "high_transfer_covered":row(dh=1,fh=-1),
 "net_transfer_positive":row(True,fl=1,fh=1),
 "net_transfer_negative":row(True,fl=-1,fh=-1),
 "pressure_work_positive":row(True,wp=1),
 "gravity_work_positive":row(True,wg=1),
 "pressure_contraction_negative":row(True,press=-1),
 "signed_integral_covered":row(im=1,jp=-1),
 "peak_log_growth_positive":row(True,logg=1),
 "angular_rate_positive":row(True,jdot=1),
}
# Expected labels are regression assertions, not input to the solver.
# UNSAT means incompatible with the encoded necessary conditions.
# SAT_RELAXATION means only an exact rational scalar assignment exists.
QUERIES=[
 ("general","energy_creation",{"energy_rises":True},"UNSAT"),
 ("general","nonlinear_transfer_creation",{"net_transfer_positive":True},"UNSAT"),
 ("general","nonlinear_transfer_destruction",{"net_transfer_negative":True},"UNSAT"),
 ("general","pressure_net_creation",{"pressure_work_positive":True},"UNSAT"),
 ("general","potential_gravity_net_creation",{"gravity_work_positive":True},"UNSAT"),
 ("general","global_dissipation_covers_stretch",{"global_stretch_covered":True,"enstrophy_rises":True},"UNSAT"),
 ("general","local_damping_covers_stretch",{"local_stretch_covered":True,"local_growth":True},"UNSAT"),
 ("general","high_dissipation_covers_transfer",{"high_transfer_covered":True,"high_band_grows":True},"UNSAT"),
 ("general","energy_decay_local_growth",{"energy_falls":True,"local_growth":True},"SAT_RELAXATION"),
 ("general","energy_decay_enstrophy_growth",{"energy_falls":True,"enstrophy_rises":True},"SAT_RELAXATION"),
 ("general","energy_decay_high_band_growth",{"energy_falls":True,"high_band_grows":True},"SAT_RELAXATION"),
 ("general","negative_pressure_local_growth",{"pressure_contraction_negative":True,"local_growth":True},"SAT_RELAXATION"),
 ("general","nonmaximum_growth_without_positive_stretch",{"local_stretch_positive":False,"local_growth":True},"SAT_RELAXATION"),
 ("maximum","maximum_growth_without_positive_stretch",{"local_stretch_positive":False,"local_growth":True},"UNSAT"),
 ("maximum","maximum_negative_damping",{"local_damping_nonnegative":False},"UNSAT"),
 ("maximum","energy_decay_maximum_growth",{"energy_falls":True,"local_growth":True},"SAT_RELAXATION"),
 ("temporal","covered_signed_stretch_peak_growth",{"signed_integral_covered":True,"peak_log_growth_positive":True},"UNSAT"),
 ("temporal","energy_decay_peak_growth",{"energy_falls":True,"peak_log_growth_positive":True},"SAT_RELAXATION"),
 ("angular","torque_free_angular_creation",{"angular_rate_positive":True},"UNSAT"),
 ("angular","zero_angular_rate_local_growth",{"angular_rate_positive":False,"local_growth":True},"SAT_RELAXATION"),
]
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,obj):
    p.write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--seconds",type=float,default=10)
    args=parser.parse_args()
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    results=[]
    for scope,name,query,expected in QUERIES:
        b=base(scope); keys=list(query)
        # One Boolean variable per signed assumption, each set true.
        signed=[ATOMS[k] if query[k] else negate(ATOMS[k]) for k in keys]
        inputs=b+signed
        model,proof=fm(inputs)
        clauses=[[i+1] for i in range(len(keys))]
        if proof is not None:
            audit_proof(inputs,proof)
            a,strict,w=proof
            support=[i for i in range(len(keys)) if w[len(b)+i]>0]
            assert support, "base alone inconsistent"
            kept=list(range(len(b)))+[len(b)+i for i in support]
            audit_proof([inputs[i] for i in kept],(a,strict,tuple(w[i] for i in kept)))
            clauses.append([-(i+1) for i in support])
            theory={"weights":[str(v) for v in w],"result":[str(v) for v in a],"strict":strict,
                    "support":support,"inputs":[{"row":[str(x) for x in r],"strict":s} for r,s in inputs]}
            label="UNSAT"
        else:
            assert all(satisfies(r,model) for r in inputs)
            theory={"model":{k:str(v) for k,v in zip(NAMES,model)}}
            label="SAT_RELAXATION"
        src=out/(name+".cnf");cert=out/(name+".cert")
        src.write_text("p cnf %d %d\n"%(len(keys),len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses))
        dump(out/(name+".theory.json"),theory)
        run=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
             "--seconds",str(args.seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=args.seconds+25)
        raw=json.loads(run.stdout)
        want="UNSAT" if label=="UNSAT" else "SAT"
        if run.returncode!=0 or raw.get("status")!=want or not cert.is_file():
            raise RuntimeError((name,raw,run.stderr))
        assert label==expected,(name,label,expected)
        if want=="SAT":
            tokens=cert.read_text().split();assert tokens[0]=="v"
            assert all(i+1 in {int(x) for x in tokens[1:] if x!="v"} for i in range(len(keys)))
        record={"query":name,"scope":scope,"assumptions":query,"verdict":label,
                "cnf_sha256":digest(src),"certificate_sha256":digest(cert),
                "theory_sha256":digest(out/(name+".theory.json")),
                "native":{k:raw.get(k) for k in ("status","solve_s","audit_s","certificate")}}
        results.append(record);print("NS_CROSS_ROW",json.dumps(record),flush=True)
    summary={"results":results,"unsat":sum(r["verdict"]=="UNSAT" for r in results),
             "sat_relaxation":sum(r["verdict"]=="SAT_RELAXATION" for r in results),
             "universal_regularity":"UNKNOWN","registered_nhc_certificate":False,
             "scope":"conditional real necessary conditions; no continuum existence or cross-worker proof promotion"}
    dump(out/"summary.json",summary)
    print("NS_CROSS_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="results"}),flush=True)
if __name__=="__main__":main()
