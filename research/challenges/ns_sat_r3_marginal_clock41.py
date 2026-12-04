#!/usr/bin/env python3
"""R3 marginal heat-clock improvement, finite rational audit; conditional only."""
import argparse, copy, json, sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import ns_sat_r3_common_rate27 as parent
import ns_sat_r3_axial_residual39 as axial
import ns_sat_r3_taylor_clock35 as taylor
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_SINGLE_PACKET_MARGINAL_HEAT_CLOCK_FULL_RESIDUAL"
N=8
CASES=tuple((Q(n),Q(m),"parent") for n,m in parent.CASES)+((Q(3,2),Q(5),"holdout"),(Q(2),Q(3),"holdout"))
def need(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d): p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def factor(n):
    v=[(1+Q(i,4*n))**2 for i in range(n)]
    return sum((2/(a+b) for a in v for b in v),Q(0))/n**2
def audit_factor(n):
    need(type(n) is int and n in (1,2,4,8),"partition")
    s=[(4*n+i)**2 for i in range(n)]
    return (sum(Q(1,a) for a in s)+sum(Q(4,s[i]+s[j]) for i in range(n) for j in range(i+1,n)))*16
C=factor(N)
def radius(target,s):return (target+s)/2 if s>target else Q(0)
@lru_cache(maxsize=8192)
def bounds(nu,M,i,j):
    b,a,_,_,F,_,K,_,B,_,_,W,target=parent.terms(nu,M,j,i)
    d=Q(1,2**(2*j));A=1+d
    F2=M*M*A*d*(5+Q(28,5)*(2*j-3))/(2*nu)
    Fn=min(F,F2)
    h=5*K/8
    Wa=Fn*min(Q(2,3)+1/(3*(1+h+h*h/2)),(1-Q(1,B))/K)
    _,_,_,B0=taylor.cap(K,B)
    # Stronger baseline: BOTH inherited corrections already combined.
    s0=max(b/B-W,b/B-Wa,b/B0-Fn*(1-1/B0)/K)
    K1=C*K
    k,r,z,B1=taylor.cap(K1,B)
    s1=max(s0,b/B1-Fn*(1-1/B1)/K1)
    return dict(b=b,a=a,K=K,Fnew=Fn,B=B,B0=B0,K1=K1,k=k,r=r,z=z,B1=B1,
                target=target,old_sup=s0,new_sup=s1)
def row(nu,M,i,j,mode):
    d=bounds(nu,M,i,j);r=dict(scope=SCOPE,nu=str(nu),M=str(M),index=i,j=j,mode=mode,
        axial=axial.row(nu,M,i,j,"CLOCK"),taylor=taylor.row(nu,M,i,j,"CLOCK"),
        factor=str(C),bins=N)
    for k,v in d.items():r[k]=str(v) if isinstance(v,Q) else v
    for label in ("old","new"):
        r[label+"_radius"]=str(radius(d["target"],d[label+"_sup"]))
        r[label+"_ok"]=d[label+"_sup"]>d["target"]
    return r
def cap_replay(K,B,k,r,z):
    L=taylor.L;R=taylor.R
    need(2*sum((Q(1,(2*n+1)*3**(2*n+1)) for n in range(7)),Q(0))>L,"log lower")
    need(type(k) is int and k>=0 and k*L<=K<(k+1)*L,"range reduction")
    need(0<=r<1 and (R*r).denominator==1 and r-Q(1,R)<K-k*L<=r,"argument rounding")
    p=Q(1)
    for n in range(6,0,-1):p=1+r*p/n
    p+=r**7/(630*(8-r))
    need(type(z) is int and z-1<R*p<=z,"cap rounding")
    return min(Q(B),Q(z*2**k,R))
def audit(x,nu,M,i,j,mode):
    need(x["scope"]==SCOPE and Q(x["nu"])==nu and Q(x["M"])==M and x["index"]==i
        and x["j"]==j and type(j) is int and 4<=j<=2048 and x["mode"]==mode,"source")
    ax=x["axial"];ty=x["taylor"]
    axial.audit(ax,nu,M,i,j,"CLOCK");taylor.audit(ty,nu,M,i,j,"CLOCK")
    p=ax["parent"];need(p==ty["old_source"],"parent identity")
    b,a,K,target,Fn,Wa=map(Q,(p["b"],p["a"],p["K"],p["target"],ax["Fnew"],ax["weight"]))
    B=2**p["exponent"];B0=Q(ty["B1"])
    n=x["bins"];c=audit_factor(n)
    need(n==N and c==Q(x["factor"]) and 0<c<1,"marginal factor")
    K1=c*K
    B1=cap_replay(K1,B,x["k"],Q(x["r"]),x["z"])
    s0=max(Q(ax["old_sup"]),Q(ax["new_sup"]),(b*K-Fn*(B0-1))/(B0*K))
    snew=(b*K1-Fn*(B1-1))/(B1*K1)
    s1=max(s0,snew)
    expected=dict(b=b,a=a,K=K,Fnew=Fn,B=Q(B),B0=B0,K1=K1,B1=B1,target=target,old_sup=s0,new_sup=s1)
    need(all(Q(x[k])==v for k,v in expected.items()),"full bound or baseline")
    need(nu-b-a>0 and s1>=s0 and K1<K and B1<=B0,"comparison/reserve")
    for label,s in (("old",s0),("new",s1)):
        e=Q(x[label+"_radius"]);ok=s>target
        need(x[label+"_ok"] is ok and ((2*e==target+s and target<e<s) if ok else e==0),"strict radius")
        if ok:
            valid=(B*(e+Fn*Wa)<b or B0*e+(B0-1)*Fn/K<b)
            if label=="new":valid=valid or B1*e+(B1-1)*Fn/K1<b
            need(valid,"no strict full-residual bound")
    return x["old_ok"],x["new_ok"]
def first(nu,M,i,label):
    for j in range(4,2049):
        d=bounds(nu,M,i,j)
        if d[label+"_sup"]>d["target"]:return j
    raise ValueError("finite search exhausted")
def case(out,nu,M,panel):
    out.mkdir()
    ds=[]
    for i in range(len(core.GRID)):
        j=first(nu,M,i,"old");k=first(nu,M,i,"new")
        need(k<=j,"lost width")
        ds.extend(((i,j,"PAIRED"),(i,k,"WIDTH")))
    rows=[row(nu,M,*d) for d in ds];path=out/"candidates.json"
    files=(Path(__file__),Path(parent.__file__),Path(axial.__file__),Path(taylor.__file__),Path(core.__file__))
    dump(path,dict(scope=SCOPE,source_revision=lg.git_head(ROOT),dependencies={p.name:lg.sha(p) for p in files},rows=rows))
    data=json.loads(path.read_text());need(data["rows"]==rows,"archive identity");rows=data["rows"]
    old=set();new=set();gain=set();wide=set()
    for v,(x,d) in enumerate(zip(rows,ds),1):
        a,b=audit(x,nu,M,*d);i,j,mode=d
        if mode=="PAIRED":
            need(a and b,"paired admission");old.add(v);new.add(v)
            if Q(x["new_radius"])>Q(x["old_radius"]):gain.add(v)
        else:
            need(b,"width admission")
            if j<ds[v-2][1]:wide.add(v)
        label="old" if mode=="PAIRED" else "new"
        for k in range(4,j):
            # Reconstruct the rejected prefix with the independent verifier.
            z=row(nu,M,i,k,mode)
            oks=audit(z,nu,M,i,k,mode)
            need(not oks[0 if label=="old" else 1],"nonminimal width")
    decisions={};selected={}
    for label,pool in (("old",old),("new",new)):
        key=label+"_radius";best=max(pool,key=lambda n:(Q(rows[n-1][key]),-n))
        selected[label]=best
        decisions[label]=core.native(out,label,rows,{best},"SAT")
        better={n for n in pool if Q(rows[n-1][key])>Q(rows[best-1][key])}
        decisions[label+"_strictly_better"]=core.native(out,label+"_strictly_better",rows,better,"UNSAT")
    for label,pool in (("gain",gain),("wider",wide),("empty",set())):
        decisions[label]=core.native(out,label,rows,pool,"SAT" if pool else "UNSAT")
    bad=0;good=rows[0]
    for key,value in (("scope","T3"),("bins",4),("factor","1"),("K1","0"),("Fnew","0"),
        ("B1","1"),("new_radius",good["new_sup"]),("new_ok",False),("axial",dict(good["axial"],Fnew="0"))):
        z=copy.deepcopy(good);z[key]=value
        try:audit(z,nu,M,*ds[0])
        except (ValueError,TypeError,KeyError,ZeroDivisionError):bad+=1
        else:raise ValueError("tamper accepted: "+key)
    oldr=Q(rows[selected["old"]-1]["old_radius"]);newr=Q(rows[selected["new"]-1]["new_radius"])
    result=dict(scope=SCOPE,nu=str(nu),M=str(M),panel=panel,candidates=len(rows),
        old_radius=str(oldr),new_radius=str(newr),paired_gain=len(gain),wider_witnesses=len(wide),
        ratio=str(newr/oldr),max_j_reduction=max(ds[k][1]-ds[k+1][1] for k in range(0,len(ds),2)),
        tamper_rejected=bad,decisions=decisions,registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",result)
    print("NS_R3_MARGINAL41_CASE",json.dumps({k:v for k,v in result.items() if k not in ("old_radius","new_radius","decisions","ratio")}),flush=True)
    return result
def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    out=p.parse_args().out;out.mkdir(parents=True,exist_ok=False)
    fs=[factor(n) for n in (1,2,4,8)]
    need(fs==[audit_factor(n) for n in (1,2,4,8)] and fs[0]==1 and all(a>b>0 for a,b in zip(fs,fs[1:])),"partition controls")
    rs=[case(out/("case-%d"%i),nu,M,panel) for i,(nu,M,panel) in enumerate(CASES)]
    result=dict(scope=SCOPE,factor=str(C),partition_controls=4,cases=len(rs),
        candidates=sum(x["candidates"] for x in rs),paired_gains=sum(x["paired_gain"] for x in rs),
        wider_witnesses=sum(x["wider_witnesses"] for x in rs),tamper_rejected=sum(x["tamper_rejected"] for x in rs),
        max_j_reduction=max(x["max_j_reduction"] for x in rs),results=rs,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",result)
    print("NS_R3_MARGINAL41_SUMMARY",json.dumps({k:v for k,v in result.items() if k!="results"}),flush=True)
if __name__=="__main__":main()
