#!/usr/bin/env python3
"""GRAND06: rational spectral storage and global pressure-Hessian interval."""
import argparse,copy,itertools,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_grand05 as prev
import ns_sat_nonlinear_reference23 as nl

parent=prev.parent
g,geo,core,lg,require,dump=prev.g,prev.geo,prev.core,prev.lg,prev.require,prev.dump
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_RATIONAL_STORAGE_PRESSURE_INTERVAL_INITIAL_NU1"
SOURCE="12a2826281aace2e3673e235ff77e840491de203"
GROUPS=("TRAIN","HOLDOUT","STRESS","FRESH","FRESH_STRESS")
FRESH=(
    ((0,(1,1,1),2),(1,(2,0,1),-1),(2,(0,1,2),1)),
    ((0,(0,2,1),1),(1,(1,0,2),2),(2,(2,1,0),-1)),
)
IJ=tuple(itertools.product(range(3),repeat=2))

# Sparse products of tensor factors. Each key contains all 1D factors
# on each coordinate; geo.moment integrates the complete product.
def lift(p):
    return {tuple((x,) for x in k):Q(v) for k,v in p.items()}
def add(*terms):
    out={}
    for p,s in terms:
        for k,v in p.items():out[k]=out.get(k,Q(0))+s*v
    return {k:v for k,v in out.items() if v}
def mul(a,b):
    out={}
    for k,v in a.items():
        for l,w in b.items():
            t=tuple(tuple(sorted(x+y)) for x,y in zip(k,l))
            out[t]=out.get(t,Q(0))+v*w
    return {k:v for k,v in out.items() if v}
def integ(p):
    result=Q(0)
    for k,v in p.items():
        for axis in k:
            v*=geo.moment(axis)
            if not v:break
        result+=v
    return result
def inner(a,b):
    result=Q(0)
    for k,v in a.items():
        for l,w in b.items():
            x=v*w
            for z,t in zip(k,l):
                x*=geo.moment(tuple(sorted(z+t)))
                if not x:break
            result+=x
    return result
def frob(a,b):
    return add(*[(mul(a[i][j],b[i][j]),1) for i,j in IJ])
def traceprod(a,b):
    return add(*[(mul(a[i][j],b[j][i]),1) for i,j in IJ])
def supcap(p):
    # Coefficient absolute sum bounds each factor on [-1,1].
    result=Q(0)
    for key,v in p.items():
        c=abs(v)
        for m,d in key:c*=sum(abs(x) for x in geo.poly(m,d))
        result+=c
    return result

def pressure_moments(spec):
    u=geo.field(spec);raw=[[geo.deriv(u[i],j) for j in range(3)] for i in range(3)]
    A=[[lift(p) for p in row] for row in raw]
    require(not add(*[(A[i][i],1) for i in range(3)]),"divergence")
    R=traceprod(A,A);B=frob(A,A)
    # Independent trace/strain/curl polynomial identity before integration.
    S=[[add((A[i][j],Q(1,2)),(A[j][i],Q(1,2))) for j in range(3)] for i in range(3)]
    W=[lift(p) for p in geo.curl(u)]
    require(R==add((frob(S,S),1),*[(mul(x,x),-Q(1,2)) for x in W]),"pressure Poisson identity")
    require(integ(R)==0,"integrated Poisson compatibility")
    Q0=inner(R,R);B0=inner(B,B);C0=inner(R,B)
    require(0<=Q0<=B0 and B0>0 and C0*C0<=Q0*B0,"pressure moments")
    # Independent quadratic norm check via exact tensor-product integration.
    require(Q0==integ(mul(R,R)) and B0==integ(mul(B,B)) and C0==integ(mul(R,B)),
            "moment replay")
    A2=[[add(*[(mul(A[i][k],A[k][j]),1) for k in range(3)]) for j in range(3)] for i in range(3)]
    L=[[lift(parent.lap(raw[i][j])) for j in range(3)] for i in range(3)]
    qn=-4*inner(R,traceprod(A,A2));bn=-4*inner(B,frob(A,A2))
    qd=4*inner(R,traceprod(A,L));bd=4*inner(B,frob(A,L))
    # Independent diffusion replay by exact integration by parts:
    # int R tr(A Delta A) = -sum_l int [2 tr(A A_l)^2+R tr(A_l^2)].
    # The same expression holds for B with Frobenius products.
    qd2=bd2=Q(0)
    for k in range(3):
        Ak=[[lift(geo.deriv(raw[i][j],k)) for j in range(3)] for i in range(3)]
        x=traceprod(A,Ak);y=frob(A,Ak)
        qd2-=4*(2*inner(x,x)+inner(R,traceprod(Ak,Ak)))
        bd2-=4*(2*inner(y,y)+inner(B,frob(Ak,Ak)))
    require(qd==qd2 and bd==bd2,"diffusion integration-by-parts replay")
    M=sum((supcap(p) for row in raw for p in row),Q(0))
    require(M>0,"zero gradient cap")
    return dict(Q=str(Q0),B=str(B0),C=str(C0),qn=str(qn),bn=str(bn),qd=str(qd),bd=str(bd),M=str(M))

def pressure_jet(base,q,sign):
    Q0,B0,C0,qn,bn,qd,bd,M=map(Q,(base[k] for k in ("Q","B","C","qn","bn","qd","bd","M")))
    A=Q(g.AMP);scale=A**4*q**14
    X,Y,C=Q0*scale,B0*scale,C0*scale
    Xd=sign*A**5*q**19*qn+A**4*q**18*qd
    Yd=sign*A**5*q**19*bn+A**4*q**18*bd
    M*=A*q**5
    # Deviatoric Hessian has L2 norm squared = 2/3 int R^2.
    combo=Y*Y*X+X*X*Y-2*X*Y*C
    rad=Q(2,3)*X*combo
    root,e=nl.root_cap(rad)
    denom=(X+Y)**2
    r=X/(X+Y);center=(Y*Xd-X*Yd)/denom;width=4*M*root/denom
    return dict(Q=str(X),B=str(Y),C=str(C),Q_local_dot=str(Xd),B_local_dot=str(Yd),
        gradient_sup_cap=str(M),root=str(root),root_exponent=e,
        r=str(r),center=str(center),width=str(width))

def audit_pressure(row,base,q,sign):
    A=Q(g.AMP);X,Y,C,xd,yd,M=map(Q,(row[k] for k in
        ("Q","B","C","Q_local_dot","B_local_dot","gradient_sup_cap")))
    require(tuple(x/(A**4*q**14) for x in (X,Y,C))==
        tuple(Q(base[k]) for k in ("Q","B","C")),"pressure scale")
    require(xd/(A**4*q**18)==Q(base["qd"])+sign*A*q*Q(base["qn"]) and
        yd/(A**4*q**18)==Q(base["bd"])+sign*A*q*Q(base["bn"]) and
        M/(A*q**5)==Q(base["M"]),"pressure derivative scale")
    r=Q(row["r"]);root=Q(row["root"]);den=X+Y
    # Expand squared norm of Y R-X |grad u|^2 independently.
    rad=Q(2,3)*X*(X*Y*(X+Y-2*C))
    nl.check_root(rad,root,row["root_exponent"])
    require(0<=r<=Q(1,2) and r*den==X and
        Q(row["center"])==((1-r)*xd-r*yd)/den and
        Q(row["width"])*den*den==4*M*root,"pressure interval")
    return r,Q(row["center"]),Q(row["width"])

def fresh_jet(i,stats,q,sign,group):
    E,Z,P,D,N,W=stats;A=Q(g.AMP)
    E*=A**2;Z*=A**2*q**4;P*=sign*A**3*q**9
    D*=A**2*q**8;N*=sign*A**3*q**13;W*=A**2*q**12
    Ed=-2*Z;Zd=P-D;Dd=N-2*W
    f=2*Z*Z/(E*D);ft=f*(2*Zd/Z-Ed/E-Dd/D)
    return dict(scope=SCOPE,profile=i,q=q,sign=sign,group=group,E=str(E),Z=str(Z),
        P=str(P),D=str(D),N=str(N),W=str(W),f=str(f),f_dot=str(ft),Z_dot=str(Zd))

def feature(c,base):
    E,Z,P,D,N,W=map(Q,(c[k] for k in ("E","Z","P","D","N","W")))
    Zd=P-D;den=E*D;f=2*Z*Z/den
    ft=(4*Z*Zd*den-2*Z*Z*((-2*Z)*D+E*(N-2*W)))/den**2
    require(0<f<=1 and f==Q(c["f"]) and ft==Q(c["f_dot"]) and
        Zd==Q(c["Z_dot"]),"spectral replay")
    r,ct,w=audit_pressure(c["pressure_interval"],base,c["q"],c["sign"])
    return f,ft,r,ct,w,Z,Zd,c["group"]

def catalog():
    rows=[(1,Q(1),Q(0),Q(0),Q(0))]
    for k,s,a,(b,c) in itertools.product((1,2,3,4,8),map(Q,("1/4","1/2","1","2","4")),
                    map(Q,(1,2,4)),((0,0),(1,0),(-1,0),(0,1),(0,-1))):
        rows.append((k,s,a,Q(b),Q(c)))
    require(len(rows)==376 and len(set(rows))==len(rows),"catalog drift")
    return rows

def scores(spec,fs):
    k,s,a,b,c=spec;lo=[];hi=[]
    for f,ft,r,rt,w,Z,Zd,group in fs:
        x=f**k;den=s+(1-s)*x
        h=x/den;ht=s*k*f**(k-1)*ft/den**2
        center=(a+c*r)*ht+(b+c*h)*rt
        spread=abs(b+c*h)*w
        z=(Zd/(1+Z)-center)/Z
        lo.append(max(Q(0),z-spread/Z));hi.append(max(Q(0),z+spread/Z))
    return lo,hi

def make_row(spec,fs):
    k,s,a,b,c=spec;lo,hi=scores(spec,fs)
    return dict(power=k,shape=str(s),a=str(a),b=str(b),c=str(c),
        storage_cap=str(abs(a)+abs(b)+abs(c)),lower=list(map(str,lo)),upper=list(map(str,hi)),
        peaks={group:str(max(v for v,f in zip(hi,fs) if f[-1]==group)) for group in GROUPS})

def replay(row,spec,fs):
    k,s,a,b,c=spec
    require((row["power"],Q(row["shape"]),Q(row["a"]),Q(row["b"]),Q(row["c"]))==spec and
        Q(row["storage_cap"])==abs(a)+abs(b)+abs(c),"candidate identity")
    lo=[];hi=[]
    for f,ft,r,rt,w,Z,Zd,group in fs:
        x=f**k;xt=k*f**(k-1)*ft
        den=x+s*(1-x);dent=(1-s)*xt
        h=x/den;ht=(xt*den-x*dent)/den**2
        require(0<=h<=1 and 0<=r<=Q(1,2),"bounded state")
        # Evaluate both signed endpoints of the full product rule.
        z=[]
        for rdot in (rt-w,rt+w):
            deriv=a*ht+b*rdot+c*(ht*r+h*rdot)
            z.append(max(Q(0),(Zd/(1+Z)-deriv)/Z))
        lo.append(min(z));hi.append(max(z))
    require(row["lower"]==list(map(str,lo)) and row["upper"]==list(map(str,hi)) and
        row["peaks"]=={k:str(max(v for v,f in zip(hi,fs) if f[-1]==k)) for k in GROUPS},"interval replay")

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    _,_,choices,cases,_=prev.panel();old_cases=list(cases)
    all_specs=parent.SPECS+FRESH
    require(len(set(all_specs))==len(all_specs),"duplicate profile")
    for i,spec in enumerate(FRESH,len(parent.SPECS)):
        stats=parent.moments(spec)
        for q,sign in itertools.product((1,4,16,128,512),(-1,1)):
            cases.append(fresh_jet(i,stats,q,sign,"FRESH_STRESS" if q>=128 else "FRESH"))
    require([sum(c["group"]==k for c in cases) for k in GROUPS]==[32,36,24,12,8],"panel split")
    pressure=[]
    for i,s in enumerate(all_specs):
        pressure.append(pressure_moments(s));print("NS_GRAND06_PRESSURE_PROFILE",i,flush=True)
    for c in cases:
        c["pressure_interval"]=pressure_jet(pressure[c["profile"]],c["q"],c["sign"])
    fs=[feature(c,pressure[c["profile"]]) for c in cases]
    specs=catalog();rows=[make_row(s,fs) for s in specs]
    payload=dict(scope=SCOPE,source_parent=SOURCE,source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)),grand05_sha256=lg.sha(Path(prev.__file__)),
        profiles=all_specs,pressure_moments=pressure,cases=cases,rows=rows)
    dump(out/"candidates.json",payload);data=json.loads((out/"candidates.json").read_text())
    require(data["scope"]==SCOPE and data["cases"]==cases and data["rows"]==rows and
        data["pressure_moments"]==pressure,"archive drift")
    fs=[feature(c,data["pressure_moments"][c["profile"]]) for c in data["cases"]]
    for r,s in zip(data["rows"],specs):replay(r,s,fs)
    # Exact same-data regression against GRAND05 winning Phi=2f^2.
    idx=specs.index((2,Q(1),Q(2),Q(0),Q(0)))
    old=prev.make_row(choices[0],tuple(map(Q,(2,0,0,-2,0))),prev.features(old_cases,choices[0]))
    require(rows[idx]["upper"][:92]==old["scores"] and rows[idx]["lower"][:92]==old["scores"],
        "GRAND05 winning score regression")
    groups={
        "BASELINE":{1},
        "GRAND05_WINNER":{idx+1},
        "POWER":{i+1 for i,(k,s,a,b,c) in enumerate(specs) if s==1 and b==0 and c==0},
        "RATIONAL":{i+1 for i,(k,s,a,b,c) in enumerate(specs) if b==0 and c==0},
        "PRESSURE":{i+1 for i,(k,s,a,b,c) in enumerate(specs) if b or c},
        "ALL":set(range(1,len(rows)+1)),
    }
    receipts={};result={}
    for name,pool in groups.items():
        key=lambda j:(Q(rows[j-1]["peaks"]["TRAIN"]),Q(rows[j-1]["storage_cap"]),j)
        best=min(pool,key=key);r=rows[best-1];cap=Q(r["peaks"]["TRAIN"])
        receipts[name+"_best"]=core.native(out,name+"_best",rows,{best},"SAT")
        better={j for j in pool if Q(rows[j-1]["peaks"]["TRAIN"])<cap}
        receipts[name+"_strictly_better"]=core.native(out,name+"_strictly_better",rows,better,"UNSAT")
        certain={j+1 for j,c in enumerate(cases) if c["group"]!="TRAIN" and Q(r["lower"][j])>cap}
        unresolved={j+1 for j,c in enumerate(cases) if c["group"]!="TRAIN" and Q(r["lower"][j])<=cap<Q(r["upper"][j])}
        receipts[name+"_certain_violation"]=core.native(out,name+"_certain_violation",cases,certain,"SAT" if certain else "UNSAT")
        receipts[name+"_unresolved_interval"]=core.native(out,name+"_unresolved_interval",cases,unresolved,"SAT" if unresolved else "UNSAT")
        result[name]=dict(selected=best,power=r["power"],shape=r["shape"],a=r["a"],b=r["b"],c=r["c"],
            storage_cap=r["storage_cap"],peaks=r["peaks"],
            certain_violations={k:sum(cases[j-1]["group"]==k for j in certain) for k in GROUPS[1:]},
            unresolved_intervals={k:sum(cases[j-1]["group"]==k for j in unresolved) for k in GROUPS[1:]})
    cap=Q(result["BASELINE"]["peaks"]["TRAIN"])
    certified={i+1 for i,r in enumerate(rows) if max(map(Q,r["peaks"].values()))<=cap}
    possible={i+1 for i,r in enumerate(rows) if max(map(Q,r["lower"]))<=cap}
    require(certified<=possible,"interval ordering")
    for name,pool in (("certified_all_panel",certified),("not_refuted_all_panel",possible),
                    ("negative_control",set())):
        receipts[name]=core.native(out,name,rows,pool,"SAT" if pool else "UNSAT")
    tamper=0;i=next(i for i,s in enumerate(specs) if s[3] or s[4]);r=rows[i]
    for bad in (dict(r,upper=[str(Q(r["upper"][0])+1)]+r["upper"][1:]),
                dict(r,lower=["-1"]+r["lower"][1:]),dict(r,storage_cap="-1"),dict(r,b="123")):
        try:replay(bad,specs[i],fs)
        except ValueError:tamper+=1
        else:raise ValueError("tampered score accepted")
    c=cases[0];r=c["pressure_interval"]
    for bad in (dict(r,width=str(Q(r["width"])+1)),dict(r,Q_local_dot=str(Q(r["Q_local_dot"])+1))):
        try:audit_pressure(bad,pressure[c["profile"]],c["q"],c["sign"])
        except ValueError:tamper+=1
        else:raise ValueError("tampered pressure interval accepted")
    summary=dict(scope=SCOPE,cases=len(cases),profiles=len(all_specs),fresh_cases=20,candidates=len(rows),
        pressure_candidates=len(groups["PRESSURE"]),ablation=result,baseline_training_cap=str(cap),
        certified_all_panel=len(certified),not_refuted_all_panel=len(possible),
        pressure_moment_profiles=len(pressure),pressure_interval_checks=len(cases),
        tamper_controls=tamper,native_sat=sum(v["status"]=="SAT" for v in receipts.values()),
        native_unsat=sum(v["status"]=="UNSAT" for v in receipts.values()),decisions=receipts,
        scope_limit="Exact initial spectral jets and rigorous conditional pressure derivative intervals; no actual time enclosure",
        open_obligation="Bound signed continuum clock on every smooth prefix for arbitrary R3 data; independent analytical review",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary);print("NS_GRAND06_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
