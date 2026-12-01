#!/usr/bin/env python3
"""GRAND05: bounded state-dependent storage; exact whole-space initial jets."""
import argparse,copy,itertools,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_grand04 as parent

g,geo,core,lg,require,dump=parent.g,parent.geo,parent.core,parent.lg,parent.require,parent.dump
SCOPE="R3_COMPACT_C3_STATE_DEPENDENT_STORAGE_INITIAL_NU1"
SOURCE="4cef789dd1f7d600416df0aa29207d68bf182b4c"
GROUPS=("TRAIN","HOLDOUT","STRESS")
KEYS=("a","b","c","d","e")
ROOT=Path(__file__).resolve().parents[2]

def catalog():
    # Keep every GRAND04 fixed pair, then add nonconstant state weights.
    # c couples f,h; d and e bend the respective bounded storage.
    rows=[(a,b,Q(0),Q(0),Q(0)) for a,b in itertools.product(parent.COEFF,repeat=2)]
    for a,b in itertools.product(map(Q,(-2,0,2)),repeat=2):
        for j,s in itertools.product(range(3),map(Q,(-2,2))):
            z=[Q(0)]*3;z[j]=s;rows.append((a,b,*z))
    rows.extend(tuple(map(Q,z)) for z in ((1,1,-2,2,2),(-1,-1,2,-2,-2),
                                          (0,0,2,-2,2),(0,0,-2,2,-2)))
    require(len(rows)==83 and len(set(rows))==len(rows),"coefficient catalog drift")
    return rows

def point_gradient(spec,x):
    u=geo.field(spec)
    return [[g.evaluate(geo.deriv(u[i],j),x) for j in range(3)] for i in range(3)]

def pressure_source(A,w):
    # For div u=0, -Delta p=tr((grad u)^2)=|S|^2-|omega|^2/2.
    require(sum(A[i][i] for i in range(3))==0,"non-solenoidal jet")
    require(tuple(w)==tuple(A[(i+2)%3][(i+1)%3]-A[(i+1)%3][(i+2)%3]
                            for i in range(3)),"curl/gradient mismatch")
    trace=sum((A[i][j]*A[j][i] for i,j in itertools.product(range(3),repeat=2)),Q(0))
    strain=sum(((A[i][j]+A[j][i])**2/4 for i,j in itertools.product(range(3),repeat=2)),Q(0))
    require(trace==strain-parent.dot(w,w)/2,"pressure source identity")
    return dict(grad_u=[list(map(str,row)) for row in A],minus_laplacian_p=str(trace),strain_squared=str(strain))

def audit_pressure(case,grads):
    for k,(raw,stored) in enumerate(zip(grads,case["pressure_source"])):
        scale=Q(g.AMP)*case["sign"]*case["q"]**5
        A=[list(map(Q,row)) for row in stored["grad_u"]]
        require(A==[[scale*x for x in row] for row in raw],"source gradient drift")
        w=list(map(Q,case["omega"][k]))
        require(sum(A[i][i] for i in range(3))==0,"divergence")
        # Independent diagonal/off-diagonal expansion.
        tr=sum((A[i][i]**2 for i in range(3)),Q(0))+2*sum(
              (A[i][j]*A[j][i] for i in range(3) for j in range(i+1,3)),Q(0))
        ss=sum((A[i][i]**2 for i in range(3)),Q(0))+sum(
              ((A[i][j]+A[j][i])**2/2 for i in range(3) for j in range(i+1,3)),Q(0))
        require(Q(stored["minus_laplacian_p"])==tr==ss-sum(v*v for v in w)/2 and
                Q(stored["strain_squared"])==ss,"pressure audit")
    require(len(case["pressure_source"])==len(grads)==2,"missing pressure source")

def panel():
    bases={(i,l):g.scan(s,l) for i,s in enumerate(parent.SPECS) for l in g.LEVELS}
    stats=[parent.moments(s) for s in parent.SPECS]
    source,source_rows,survivors=parent.source_panel(bases,stats)
    parts={(i,l):tuple(parent.local_parts(parent.SPECS[i],x) for x in bases[i,l][1:3])
           for i,l in bases}
    grads={(i,l):tuple(point_gradient(parent.SPECS[i],x) for x in bases[i,l][1:3])
           for i,l in bases}
    cases=[]
    def add(i,l,q,sign,group):
        c=parent.jet(i,l,q,sign,group,bases[i,l],stats[i],parts[i,l])
        scale=Q(g.AMP)*sign*q**5
        c["pressure_source"]=[pressure_source([[scale*x for x in row] for row in A],
                                   tuple(map(Q,w))) for A,w in zip(grads[i,l],c["omega"])]
        cases.append(c)
    for c in source:
        for sign in (-1,1):
            add(c["profile"],Q(c["level"]),c["q"],sign,c["group"])
    for l,q,sign in itertools.product(g.LEVELS,(2,16,128),(-1,1)):
        add(3,l,q,sign,"STRESS" if q==128 else "HOLDOUT")
    require([sum(c["group"]==k for c in cases) for k in GROUPS]==[32,36,24],"parent split drift")
    # Integral compatibility of the Poisson source (no pressure inversion).
    for spec in parent.SPECS:
        u=geo.field(spec);A=[[geo.deriv(u[i],j) for j in range(3)] for i in range(3)]
        require(sum((geo.integ(A[i][j],A[j][i]) for i,j in itertools.product(range(3),repeat=2)),Q(0))==0,
                "integrated pressure source")
    return source,source_rows,survivors,cases,grads

def features(cases,choice):
    p,m,B=choice;result=[]
    for c in cases:
        f,ft=map(Q,(c["f"],c["f_dot"]));h,ht=parent.geom(c,p,B)
        z=Q(c["Z"]);zd=Q(c["Z_dot"])
        require(0<=f<=1 and 0<=h<=1 and z>0,"invalid bounded state")
        result.append((f,h,ft,ht,z,zd,c["group"]))
    return result

def independent_features(cases,choice):
    p,m,B=choice;result=[]
    for c in cases:
        E,Z,D,P,N,W=map(Q,(c["E"],c["Z"],c["D"],c["P"],c["N"],c["W"]))
        Ed=-2*Z;Zd=P-D;Dd=N-2*W
        den=E*D;f=2*Z*Z/den;ft=(4*Z*Zd*den-2*Z*Z*(Ed*D+E*Dd))/den**2
        a,b=[list(map(Q,x)) for x in c["omega"]]
        at,bt=[list(map(Q,x)) for x in c["omega_dot"]]
        aa,bb,ab=parent.dot(a,a),parent.dot(b,b),parent.dot(a,b)
        aa1,bb1,ab1=2*parent.dot(a,at),2*parent.dot(b,bt),parent.dot(at,b)+parent.dot(a,bt)
        den=(1+aa)*(1+bb);num=aa*bb-ab*ab
        theta=num/den;thetat=(aa1*bb+aa*bb1-2*ab*ab1-theta*(aa1*(1+bb)+(1+aa)*bb1))/den
        dist=Q(c["distance"]);C=theta**2/dist**2;Ct=2*theta*thetat/dist**2
        U=D/(2*Z);Ut=(Dd*Z-D*Zd)/(2*Z**2)
        V=B*U**p;Vt=B*p*U**(p-1)*Ut
        h=C/(C+V);ht=(Ct*V-C*Vt)/(C+V)**2
        require(f==Q(c["f"]) and ft==Q(c["f_dot"]) and
                theta==Q(c["theta"]) and thetat==Q(c["theta_dot"]) and
                0<=f<=1 and 0<=h<=1,"independent jet replay")
        result.append((f,h,ft,ht,Z,Zd,c["group"]))
    return result

def cap(coeff):
    a,b,c,d,e=coeff
    # Width, not magnitude: each basis lies in [0,1] or [0,1/4].
    return abs(a)+abs(b)+abs(c)+(abs(d)+abs(e))/4

def make_row(choice,coeff,fs):
    p,m,B=choice;a,b,c,d,e=coeff
    scores=[];changed=0;witness=None
    for i,(f,h,ft,ht,Z,Zd,group) in enumerate(fs):
        alpha=a+c*h+d*(1-f);beta=b+e*(1-h)
        at=c*ht-d*ft;bt=-e*ht
        static=alpha*ft+beta*ht
        full=static+at*f+bt*h
        value=max(Q(0),(Zd/(1+Z)-full)/Z)
        scores.append(value)
        if full!=static:
            changed+=1
            if witness is None:witness=dict(index=i+1,full=str(full),omitted=str(static),
                                             alpha_dot=str(at),beta_dot=str(bt))
    return dict(power=p,multiplier=m,B=str(B),coefficients=dict(zip(KEYS,map(str,coeff))),
                scores=list(map(str,scores)),peaks={k:str(max(v for v,f in zip(scores,fs) if f[-1]==k)) for k in GROUPS},
                storage_oscillation_cap=str(cap(coeff)),chain_rule_nonzero_cases=changed,chain_rule_witness=witness)

def replay_row(r,choice,coeff,fs):
    p,m,B=choice;a,b,c,d,e=coeff
    require((r["power"],r["multiplier"],Q(r["B"]))==(p,m,B) and
            r["coefficients"]==dict(zip(KEYS,map(str,coeff))),"candidate identity")
    vals=[];witness=None;n=0
    for i,(f,h,ft,ht,Z,Zd,group) in enumerate(fs):
        # Independent expansion of d/dt[a f+b h+c f h+d f(1-f)+e h(1-h)].
        full=(a+c*h+d*(1-2*f))*ft+(b+c*f+e*(1-2*h))*ht
        omit=(a+c*h+d*(1-f))*ft+(b+e*(1-h))*ht
        vals.append(max(Q(0),Zd/(Z*(1+Z))-full/Z))
        if full!=omit:
            n+=1
            if witness is None:witness=dict(index=i+1,full=str(full),omitted=str(omit),
                        alpha_dot=str(c*ht-d*ft),beta_dot=str(-e*ht))
        phi=a*f+b*h+c*f*h+d*f*(1-f)+e*h*(1-h)
        require(abs(phi)<=cap(coeff),"storage magnitude")
    require(r["scores"]==list(map(str,vals)) and
            r["peaks"]=={k:str(max(v for v,f in zip(vals,fs) if f[-1]==k)) for k in GROUPS}
            and Q(r["storage_oscillation_cap"])==cap(coeff)
            and r["chain_rule_nonzero_cases"]==n and r["chain_rule_witness"]==witness,"dynamic storage replay")

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    source,source_rows,choices,cases,grads=panel()
    cat=catalog();specs=list(itertools.product(choices,cat))
    fs={choice:features(cases,choice) for choice in choices}
    afs={choice:independent_features(cases,choice) for choice in choices}
    require(fs==afs,"feature replay drift")
    rows=[make_row(ch,co,fs[ch]) for ch,co in specs]
    payload=dict(scope=SCOPE,source_parent=SOURCE,source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)),grand04_sha256=lg.sha(Path(parent.__file__)),
        grand03_sha256=lg.sha(Path(g.__file__)),grand03_cases=source,grand03_bounds=source_rows,cases=cases,rows=rows)
    dump(out/"candidates.json",payload)
    data=json.loads((out/"candidates.json").read_text());require(data==payload,"archive identity")
    cases=data["cases"];rows=data["rows"]
    for c in cases:audit_pressure(c,grads[c["profile"],Q(c["level"])])
    afs={choice:independent_features(cases,choice) for choice in choices}
    for r,(ch,co) in zip(rows,specs):replay_row(r,ch,co,afs[ch])
    fixed={i+1 for i,(ch,co) in enumerate(specs) if not any(co[2:])}
    dynamic=set(range(1,len(rows)+1))-fixed
    require(len(fixed)==200 and len(dynamic)==464,"candidate count")
    for i in sorted(fixed):
        ch,co=specs[i-1];r=rows[i-1]
        old=parent.row(cases,ch,co[0],co[1]);parent.replay_row(old,cases)
        require(r["scores"]==old["scores"] and r["peaks"]==old["peaks"] and
                r["storage_oscillation_cap"]==old["storage_oscillation_cap"],"fixed GRAND04 regression")
    groups={
        "BASELINE":{i for i in fixed if not any(specs[i-1][1])},
        "FIXED":fixed,
        "DYNAMIC_UNCOUPLED":{i for i in dynamic if specs[i-1][1][2]==0},
        "DYNAMIC_COUPLED":{i for i in dynamic if specs[i-1][1][2]!=0},
        "ALL":fixed|dynamic,
    }
    receipts={};result={}
    for name,pool in groups.items():
        key=lambda j:(Q(rows[j-1]["peaks"]["TRAIN"]),Q(rows[j-1]["storage_oscillation_cap"]),j)
        best=min(pool,key=key);r=rows[best-1];k=Q(r["peaks"]["TRAIN"])
        receipts[name+"_best"]=core.native(out,name+"_best",rows,{best},"SAT")
        better={j for j in pool if Q(rows[j-1]["peaks"]["TRAIN"])<k}
        receipts[name+"_strictly_better"]=core.native(out,name+"_strictly_better",rows,better,"UNSAT")
        bad={j+1 for j,c in enumerate(cases) if c["group"]!="TRAIN" and Q(r["scores"][j])>k}
        receipts[name+"_out_of_train_violation"]=core.native(out,name+"_out_of_train_violation",cases,bad,"SAT" if bad else "UNSAT")
        result[name]=dict(selected=best,coefficients=r["coefficients"],power=r["power"],multiplier=r["multiplier"],
            training_kappa=r["peaks"]["TRAIN"],holdout_kappa=r["peaks"]["HOLDOUT"],stress_kappa=r["peaks"]["STRESS"],
            holdout_violations=sum(cases[j-1]["group"]=="HOLDOUT" for j in bad),
            stress_violations=sum(cases[j-1]["group"]=="STRESS" for j in bad),
            storage_oscillation_cap=r["storage_oscillation_cap"],chain_rule_nonzero_cases=r["chain_rule_nonzero_cases"])
    base_cap=Q(result["BASELINE"]["training_kappa"])
    old=result["FIXED"]
    require((old["holdout_violations"],old["stress_violations"])==(10,12),"observed GRAND04 holdout regression")
    good={i+1 for i,r in enumerate(rows) if max(map(Q,r["peaks"].values()))<=base_cap}
    require(not good&fixed,"observed GRAND04 survivor regression")
    dgood=good&dynamic
    for name,pool in (("all_survivor",good),("dynamic_survivor",dgood),("negative_control",set())):
        receipts[name]=core.native(out,name,rows,pool,"SAT" if pool else "UNSAT")
    # Negative controls for actual omissions, not relaxed predicates.
    i=next(i for i,r in enumerate(rows) if r["chain_rule_witness"] is not None)
    ch,co=specs[i];r=rows[i];bad=copy.deepcopy(r)
    bad["chain_rule_witness"]["full"]=bad["chain_rule_witness"]["omitted"]
    nbad=0
    for b in (bad,dict(r,storage_oscillation_cap="-1"),
              dict(r,scores=[str(Q(r["scores"][0])+1)]+r["scores"][1:]),
              dict(r,coefficients=dict(r["coefficients"],c=str(Q(r["coefficients"]["c"])+1)))):
        try:replay_row(b,ch,co,afs[ch])
        except ValueError:nbad+=1
        else:raise ValueError("tampered dynamic storage accepted")
    c=copy.deepcopy(cases[0]);c["pressure_source"][0]["minus_laplacian_p"]=str(Q(c["pressure_source"][0]["minus_laplacian_p"])+1)
    try:audit_pressure(c,grads[c["profile"],Q(c["level"])])
    except ValueError:nbad+=1
    else:raise ValueError("tampered pressure source accepted")
    summary=dict(scope=SCOPE,cases=len(cases),candidates=len(rows),fixed_candidates=len(fixed),dynamic_candidates=len(dynamic),
        train_cases=32,holdout_cases=36,stress_cases=24,ablation=result,baseline_training_cap=str(base_cap),
        all_finite_survivors=len(good),dynamic_survivors=len(dgood),
        dynamic_chain_rule_active=sum(rows[i-1]["chain_rule_nonzero_cases"]>0 for i in dynamic),
        pressure_source_point_checks=2*len(cases),pressure_source_integral_checks=len(parent.SPECS),
        native_sat=sum(v["status"]=="SAT" for v in receipts.values()),
        native_unsat=sum(v["status"]=="UNSAT" for v in receipts.values()),
        tamper_controls=nbad,arithmetic_replay=True,decisions=receipts,
        scope_limit="Exact initial jets; no pressure Hessian inversion or time evolution enclosure",
        open_obligation="Uniform signed continuum energy clock along actual smooth prefixes; arbitrary R3 data; independent analytic audit",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_GRAND05_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
