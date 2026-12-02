#!/usr/bin/env python3
"""TURNOVER34: exact moment fixtures and source-pinned extended periodic runs."""
import argparse, copy, hashlib, json, math, subprocess
from fractions import Fraction as Q
from pathlib import Path
SCOPE="SYNTHETIC_SPECTRAL_MOMENTS_ONLY"
BLOB="693b5d4440ccbff56c81f6344dd3d8672a8e714a"
MODES=(
    ((1,1),(4,1)),
    ((1,2),(4,3),(9,1)),
    ((4,1),(16,2),(64,1)),
    ((9,3),),
)
NUS=(Q(1),Q(1,100))
def require(ok,msg):
    if not ok: raise ValueError(msg)
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n")
def row(i,nu,j):
    modes=MODES[i]
    E=sum(Q(e) for k,e in modes); Z=sum(Q(k*e) for k,e in modes)
    D=2*sum(Q(k*k*e) for k,e in modes);q=Z/E;V=D/(2*E)-q*q
    P=(Q(0),2*nu*E*V,2*nu*E*V+nu*E*q*q,nu*D,2*nu*D)[j]
    zd=P-nu*D;qd=P/E-2*nu*V
    return dict(scope=SCOPE,i=i,nu=str(nu),j=j,E=str(E),Z=str(Z),D=str(D),
                q=str(q),V=str(V),P=str(P),Zdot=str(zd),qdot=str(qd))
def replay(r):
    require(r["scope"]==SCOPE,"foreign scope")
    i,j,nu=r["i"],r["j"],Q(r["nu"])
    require(type(i) is int and 0<=i<len(MODES) and type(j) is int and 0<=j<5 and nu in NUS,"source drift")
    modes=MODES[i]; E=Q(sum(e for k,e in modes))
    probs=[(Q(k),Q(e)/E) for k,e in modes];q=sum(k*p for k,p in probs)
    V=sum(p*s*(k-l)**2 for k,p in probs for l,s in probs)/2
    Z=E*q;D=2*E*sum(k*k*p for k,p in probs)
    P=(Q(0),2*nu*E*V,nu*E*(2*V+q*q),nu*D,2*nu*D)[j]
    Ed=-2*nu*Z; Zd=P-nu*D; qd=(Zd*E-Z*Ed)/E**2
    want=dict(scope=SCOPE,i=i,nu=str(nu),j=j,E=str(E),Z=str(Z),D=str(D),
              q=str(q),V=str(V),P=str(P),Zdot=str(Zd),qdot=str(qd))
    require(r==want and V>=0 and q>0 and Zd==E*(qd-2*nu*q*q),"moment replay")
def exact(out):
    rows=[row(i,nu,j) for i in range(len(MODES)) for nu in NUS for j in range(5)]
    path=out/"candidates.json";dump(path,dict(scope=SCOPE,rows=rows));rows=json.loads(path.read_text())["rows"]
    for r in rows:replay(r)
    for field,val in (("scope","PDE"),("i",-1),("V","-1"),("D","999"),("qdot","999"),("P","999")):
        bad=copy.deepcopy(rows[2]);bad[field]=val
        try:replay(bad)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests=(
        ("variance_negative",lambda r:Q(r["V"])<0,"UNSAT"),
        ("nonincreasing_q_nonnegative_Zdot",lambda r:Q(r["qdot"])<=0 and Q(r["Zdot"])>=0,"UNSAT"),
        ("growing_Z",lambda r:Q(r["Zdot"])>0,"SAT"),
        ("decreasing_Z_increasing_q",lambda r:Q(r["Zdot"])<0 and Q(r["qdot"])>0,"SAT"),
        ("turnover_nonpositive_qdot",lambda r:Q(r["Zdot"])==0 and Q(r["qdot"])<=0,"UNSAT"),
    )
    import ns_sat_r3_cover07 as core
    decisions={}
    for name,pred,want in tests:
        pool={i+1 for i,r in enumerate(rows) if pred(r)}
        require(("SAT" if pool else "UNSAT")==want,"pool drift")
        decisions[name]=core.native(out,name,rows,pool,want)
    result=dict(scope=SCOPE,catalog=len(rows),tamper_rejected=6,decisions=decisions,
        actual_PDE_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_TURNOVER34_EXACT",json.dumps(result),flush=True)

def numeric(out,n):
    import ns_ramp_flux33 as parent
    require(n in (96,128),"unexpected grid")
    blob=subprocess.check_output(["git","hash-object",parent.__file__],text=True).strip()
    require(blob==BLOB,"source kernel changed")
    raw=out/"raw";raw.mkdir()
    parent.numeric(raw,n,1,8.)
    s=json.loads((raw/"summary.json").read_text())
    samples=json.loads((raw/"samples.json").read_text())
    require(s["T"]==8 and s["n"]==n and len(samples)==257 and s["universal_regularity"]=="UNKNOWN","source scope")
    nu=s["nu"];rows=[];max_error=0.;min_V=math.inf
    for i,d in enumerate(samples):
        t,E,Z,P,loss=(d[k] for k in ("t","E","Z","P","D"))
        require(abs(t-i/32)<1e-10 and E>0 and Z>=0 and loss>=0,"invalid sample")
        q=Z/E;D=loss/nu;V=D/(2*E)-q*q
        qd=P/E-2*nu*V;zd=P-loss
        err=abs(qd-(zd+2*nu*q*Z)/E)/max(1,abs(qd))
        max_error=max(max_error,err);min_V=min(min_V,V)
        require(err<1e-9 and V>=-1e-9,"sample moment drift")
        rows.append(dict(t=t,E=E,Z=Z,q=q,V=V,P=P,viscous_loss=loss,Zdot=zd,qdot=qd,
                         production_over_loss=P/loss if loss>0 else None,
                         sufficient_decay=(P/E<=2*nu*V),flux=d["flux"],H2=d["H2_integral"],tail=d["tail"]))
    after=[r for r in rows if r["t"]>s["peak_time"]]
    result=dict(scope="PERIODIC_GALERKIN_DIAGNOSTIC_ONLY",n=n,T=8,source_blob=blob,
                peak_Z=s["peak_Z"],peak_time=s["peak_time"],E_final=s["E_final"],Z_final=s["Z_final"],
                Z_at_6=rows[192]["Z"],first_sampled_crossing=s["first_sampled_crossing"],
                post_peak_positive_Zdot_samples=sum(r["Zdot"]>0 for r in after),
                post_peak_negative_Zdot_samples=sum(r["Zdot"]<0 for r in after),
                decreasing_Z_increasing_q_samples=sum(r["Zdot"]<0 and r["qdot"]>0 for r in rows),
                sufficient_decay_samples=sum(r["sufficient_decay"] for r in rows),
                max_sampled_tail=s["max_near_dealias_tail"],max_moment_error=max_error,min_V=min_V,
                flux_at_6=rows[192]["flux"],flux_at_8=rows[-1]["flux"],
                H2_at_6=rows[192]["H2"],H2_at_8=rows[-1]["H2"],positive_jumps=s["positive_jumps"],
                max_energy_error=s["max_energy_error"],max_storage_error=s["max_storage_error"],
                actual_PDE_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"moments.json",rows);dump(out/"summary.json",result)
    print("NS_TURNOVER34_NUMERIC",json.dumps(result),flush=True)
def collect(root,out):
    a,b=[json.loads((root/("ns-turnover34-%d"%n)/"summary.json").read_text()) for n in (96,128)]
    for s,n in ((a,96),(b,128)):
        require(s["n"]==n and s["T"]==8 and s["source_blob"]==BLOB and s["universal_regularity"]=="UNKNOWN","foreign summary")
    keys=("peak_Z","Z_at_6","Z_final","E_final","flux_at_8","H2_at_8")
    differences={k:abs(a[k]-b[k])/max(1e-14,abs(b[k])) for k in keys}
    ca,cb=a["first_sampled_crossing"],b["first_sampled_crossing"]
    gates=dict(crossing=bool(ca and cb and abs(sum(ca)/2-sum(cb)/2)<=.125),
               spatial=max(differences.values())<=.05,high_tail=max(a["max_sampled_tail"],b["max_sampled_tail"])<=.05)
    result=dict(scope="FINITE_PERIODIC_REFINEMENT_ONLY",gates=gates,qualified_sampled_crossing=all(gates.values()),
                differences=differences,rows=[a,b],actual_PDE_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_TURNOVER34_COLLECT",json.dumps(result),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("exact","numeric","collect"),required=True)
    p.add_argument("--n",type=int,default=96);p.add_argument("--root",type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    if a.mode=="exact":exact(a.out)
    elif a.mode=="numeric":numeric(a.out,a.n)
    else:require(a.root is not None,"missing artifact root");collect(a.root,a.out)
if __name__=="__main__":main()
