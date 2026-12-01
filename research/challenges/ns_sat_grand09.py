#!/usr/bin/env python3
"""GRAND09: nested multiscale whole-space pressure projections.
Exact rational compact polynomial trials; no boundary condition on true pressure.
"""
import argparse,itertools,json,sys
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
from pathlib import Path
import ns_sat_grand08 as v8

v7,p,geo,core,lg,require,dump,nl=v8.v7,v8.p,v8.geo,v8.core,v8.lg,v8.require,v8.dump,v8.nl
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_MULTISCALE_PRESSURE_CONTRACTION_INITIAL_NU1"
SOURCE="597d7c2c2c0175435463f6e1bf76d5eb8919a3ed"
IJ=p.IJ
D=lambda i,j:tuple(int(k==i)+int(k==j) for k in range(3))
LAP=tuple(D(i,i) for i in range(3))
LOCAL=tuple((1,*m) for m in itertools.product(range(3),repeat=3))
OUTER=tuple((s,*m) for s in (2,4) for m in itertools.product(range(3),repeat=3))
EXTRA=tuple((1,*m) for m in itertools.product(range(4),repeat=3) if 3 in m)
BASIS=LOCAL+OUTER+EXTRA
LEVELS=(27,81,118)

@lru_cache(None)
def poly_at(s,m,d,scale):
    return tuple(Q(a)*Q(scale,s)**k/Q(s)**d for k,a in enumerate(geo.poly(m,d)))

@lru_cache(None)
def moment(keys):
    # All factors are supported in [-s,s]; integrate on their common support.
    # Work in t=x/min(s), then independently in the original x variable.
    if sum(m-d for s,m,d in keys)%2:return Q(0)
    a=min(s for s,m,d in keys)
    f=(Q(1),);g=(Q(1),)
    for s,m,d in keys:
        f=geo.mul(f,poly_at(s,m,d,a));g=geo.mul(g,poly_at(s,m,d,1))
    v=a*sum((Q(2,c+1)*z for c,z in enumerate(f) if c%2==0 and z),Q(0))
    w=sum((Q(2,c+1)*z*a**(c+1) for c,z in enumerate(g) if c%2==0 and z),Q(0))
    require(v==w,"mixed-support moment replay")
    if all(s==a for s,m,d in keys):
        require(v==Q(a)**(1-sum(d for s,m,d in keys))*
                geo.moment(tuple(sorted((m,d) for s,m,d in keys))),"same-scale moment replay")
    return v

def parity(b):
    return tuple(m%2 for m in b[1:])

def trial_inner(a,da,b,db):
    return prod(moment(tuple(sorted(((a[0],a[k+1],da[k]),(b[0],b[k+1],db[k]))))) for k in range(3))

@lru_cache(None)
def gram():
    require(len(BASIS)==118 and len(set(BASIS))==118,"basis drift")
    n=len(BASIS);G=[[Q(0)]*n for _ in range(n)]
    for i,a in enumerate(BASIS):
        for j in range(i+1):
            b=BASIS[j]
            if parity(a)!=parity(b):continue
            val=sum((trial_inner(a,da,b,db) for da in LAP for db in LAP),Q(0))
            check=sum((trial_inner(a,D(k,l),b,D(k,l)) for k,l in IJ),Q(0))
            require(val==check,"whole-space Hessian/Laplacian Gram replay")
            G[i][j]=G[j][i]=val
    old=v7.basis()[3]
    require(all(G[i][j]==old[i][j] for i in range(27) for j in range(27)),"GRAND07 Gram regression")
    require(all(G[i][i]>0 for i in range(n)),"zero trial norm")
    return G

def against(F,a,da):
    z=Q(0)
    for key,c in F.items():
        val=Q(c)
        for k,axis in enumerate(key):
            factors=tuple(sorted(tuple((1,m,d) for m,d in axis)+((a[0],a[k+1],da[k]),)))
            val*=moment(factors)
            if not val:break
        z+=val
    return z

def project(G,rhs,h,base,n):
    # Parity blocks are orthogonal; compact trials independent by restricting
    # a polynomial combination to the outermost support's open annulus.
    c=[Q(0)]*n;d=[Q(0)]*n
    for bits in itertools.product(range(2),repeat=3):
        ii=[i for i in range(n) if parity(BASIS[i])==bits]
        if not ii:continue
        M=[[G[i][j] for j in ii] for i in ii]
        x=v7.solve(M,[rhs[i] for i in ii]);y=v7.solve(M,[h[i] for i in ii])
        for i,a,b in zip(ii,x,y):c[i]=a;d[i]=b
    return receipt(G,rhs,h,c,d,base,n)

def receipt(G,rhs,h,c,d,base,n):
    require(len(c)==len(d)==n and n in LEVELS,"projection size")
    for i in range(n):
        require(v7.dot(G[i][:n],c)==rhs[i] and v7.dot(G[i][:n],d)==h[i],"block Gram replay")
    X=Q(base["source_norm2"]);F2=Q(base["F2"])
    residual=X-v7.dot(c,rhs[:n]);dual2=Q(3,2)*v7.dot(d,h[:n])
    pair=v7.dot(c,h[:n])
    require(0<=residual<=X and 0<=dual2<=F2,"projection norm bounds")
    rad=Q(2,3)*residual*(F2-dual2)
    root,e=nl.root_cap(rad);nl.check_root(rad,root,e)
    center=Q(base["pressure_iso"])-pair
    return dict(n=n,coeff=list(map(str,c)),dual=list(map(str,d)),residual2=str(residual),
        dual2=str(dual2),pair=str(pair),rad=str(rad),root=str(root),root_exponent=e,
        lower=str(center-root),upper=str(center+root))

def profile(spec):
    base=v8.physical(spec);G=gram();v8.verify_base(base,v7.basis()[3])
    u=geo.field(spec);w=list(map(p.lift,geo.curl(u)))
    A=[[p.lift(geo.deriv(u[i],j)) for j in range(3)] for i in range(3)]
    R=p.traceprod(A,A);B=p.add(*[(p.mul(x,x),1) for x in w])
    F=[[p.add((p.mul(w[i],w[j]),1),(B,-Q(1,3) if i==j else Q(0))) for j in range(3)] for i in range(3)]
    require(p.inner(R,R)==Q(base["source_norm2"]) and
            sum((p.inner(F[i][j],F[i][j]) for i,j in IJ),Q(0))==Q(base["F2"]),"source and dual norm replay")
    rhs=[];h=[]
    for a in BASIS:
        rhs.append(-sum((against(R,a,da) for da in LAP),Q(0)))
        h.append(sum((against(F[i][j],a,D(i,j)) for i,j in IJ),Q(0)))
    require(rhs[:27]==list(map(Q,base["rhs"])) and h[:27]==list(map(Q,base["h"])),"GRAND08 source projection regression")
    stages=[project(G,rhs,h,base,n) for n in LEVELS]
    require(Q(stages[0]["pair"])==Q(base["pressure_dev_pair"]) and
            Q(stages[0]["root"])==Q(base["pressure_radius"]),"GRAND08 interval regression")
    for old,new in zip(stages,stages[1:]):
        require(Q(new["residual2"])<=Q(old["residual2"]) and Q(new["dual2"])>=Q(old["dual2"]),
                "nested projection norms")
    lo=max(Q(s["lower"]) for s in stages);hi=min(Q(s["upper"]) for s in stages)
    require(lo<=hi,"inconsistent certified pressure intervals")
    return dict(base=base,rhs=list(map(str,rhs)),h=list(map(str,h)),stages=stages,
                lower=str(lo),upper=str(hi))

def audit(a):
    base=a["base"];G=gram();rhs=list(map(Q,a["rhs"]));h=list(map(Q,a["h"]))
    require(len(rhs)==len(h)==len(G),"projection data size")
    v8.verify_base(base,v7.basis()[3])
    require([s["n"] for s in a["stages"]]==list(LEVELS),"nested basis catalog")
    require(rhs[:27]==list(map(Q,base["rhs"])) and h[:27]==list(map(Q,base["h"])),"archived baseline moments")
    for s in a["stages"]:
        want=receipt(G,rhs,h,list(map(Q,s["coeff"])),list(map(Q,s["dual"])),base,s["n"])
        require(want==s,"pressure projection receipt altered")
    for x,y in zip(a["stages"],a["stages"][1:]):
        require(Q(y["residual2"])<=Q(x["residual2"]) and Q(y["dual2"])>=Q(x["dual2"]),"nested norm replay")
    lo=max(Q(s["lower"]) for s in a["stages"]);hi=min(Q(s["upper"]) for s in a["stages"])
    require(lo<=hi and Q(a["lower"])==lo and Q(a["upper"])==hi,"intersection replay")
    return lo,hi

def refined(a):
    lo,hi=audit(a);b=dict(a["base"])
    b["pressure_dev_pair"]=str(Q(b["pressure_iso"])-(lo+hi)/2)
    b["pressure_radius"]=str((hi-lo)/2)
    return b

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    _,_,_,cases,_=p.prev.panel();profiles=p.parent.SPECS+p.FRESH
    for i,spec in enumerate(p.FRESH,len(p.parent.SPECS)):
        stats=p.parent.moments(spec)
        for q,s in itertools.product((1,4,16,128,512),(-1,1)):
            cases.append(p.fresh_jet(i,stats,q,s,"FRESH_STRESS" if q>=128 else "FRESH"))
    require(len(cases)==112,"frozen GRAND08 panel")
    gram();print("NS_GRAND09_GRAM",len(BASIS),flush=True)
    evidence=[]
    for i,spec in enumerate(profiles):
        z=profile(spec);audit(z);evidence.append(z)
        print("NS_GRAND09_PROFILE",i,flush=True)
    before=[v8.row(c,evidence[c["profile"]]["base"]) for c in cases]
    bases=[refined(a) for a in evidence]
    rows=[v8.row(c,bases[c["profile"]]) for c in cases]
    require(sum(r["growth_sign"]=="POSITIVE" for r in before)==44 and
            all(r["pressure_sign"]=="UNKNOWN" for r in before) and
            all(r["curvature_sign"]=="UNKNOWN" for r in before if r["growth_sign"]=="POSITIVE"),
            "GRAND08 result regression")
    for old,new in zip(before,rows):
        require(old["growth_sign"]==new["growth_sign"] and all(
            Q(old[k+"_lower"])<=Q(new[k+"_lower"])<=Q(new[k+"_upper"])<=Q(old[k+"_upper"])
            for k in ("pressure","Z_ddot")),"pressure and curvature nesting")
        require(all(old[k]=="UNKNOWN" or old[k]==new[k] for k in ("pressure_sign","curvature_sign")),"sign reversal")
    dump(out/"candidates.json",dict(scope=SCOPE,source_parent=SOURCE,source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)),grand08_sha256=lg.sha(Path(v8.__file__)),basis=BASIS,
        profiles=profiles,cases=cases,projection_evidence=evidence,old_rows=before,rows=rows))
    data=json.loads((out/"candidates.json").read_text())
    require(data["projection_evidence"]==evidence and data["cases"]==cases and
            data["old_rows"]==before and data["rows"]==rows,"archive replay")
    for c,r in zip(data["cases"],data["rows"]):v8.replay(c,bases[c["profile"]],r)
    tests={
        "pressure_positive":lambda r:r["pressure_sign"]=="POSITIVE",
        "pressure_negative":lambda r:r["pressure_sign"]=="NEGATIVE",
        "pressure_unknown":lambda r:r["pressure_sign"]=="UNKNOWN",
        "growth_acceleration":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="POSITIVE",
        "growth_deceleration":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="NEGATIVE",
        "growth_curvature_unknown":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="UNKNOWN",
        "negative_control":lambda r:False}
    pools={k:{i+1 for i,r in enumerate(rows) if f(r)} for k,f in tests.items()}
    receipts={k:core.native(out,k,rows,v,"SAT" if v else "UNSAT") for k,v in pools.items()}
    tamper=0
    z=evidence[0]
    for key in ("lower","upper","pair","residual2","dual2"):
        bad=json.loads(json.dumps(z));s=bad["stages"][-1];s[key]=str(Q(s[key])+1)
        try:audit(bad)
        except ValueError:tamper+=1
        else:raise ValueError("altered projection accepted")
    ratios=[]
    for o,r in zip(before,rows):
        w=Q(o["pressure_upper"])-Q(o["pressure_lower"])
        if w:ratios.append((Q(r["pressure_upper"])-Q(r["pressure_lower"]))/w)
    summary=dict(scope=SCOPE,cases=len(rows),profiles=len(profiles),basis_levels=list(LEVELS),
        counts={k:len(v) for k,v in pools.items()},growth_cases=44,
        narrowed_pressure=sum(Q(r["pressure_upper"])-Q(r["pressure_lower"])<
            Q(o["pressure_upper"])-Q(o["pressure_lower"]) for o,r in zip(before,rows)),
        width_ratio_mean=str(sum(ratios)/len(ratios)) if ratios else "0",
        profile_diagnostics=[dict(residual_ratios=[str(Q(s["residual2"])/Q(a["base"]["source_norm2"])) for s in a["stages"]],
            dual_capture=[str(Q(s["dual2"])/Q(a["base"]["F2"])) for s in a["stages"]]) for a in evidence],
        tamper_controls=tamper,native_sat=sum(v["status"]=="SAT" for v in receipts.values()),
        native_unsat=sum(v["status"]=="UNSAT" for v in receipts.values()),decisions=receipts,
        scope_limit="Exact compact initial jets and rigorous whole-space pressure contraction intervals; no time enclosure",
        open_obligation="Bound signed integrated enstrophy growth on actual arbitrary-data smooth R3 prefixes",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary);print("NS_GRAND09_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
