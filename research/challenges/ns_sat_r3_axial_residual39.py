#!/usr/bin/env python3
"""R3 full-residual axial sign split; exact rational finite audit."""
import argparse,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_r3_common_rate27 as parent
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_SINGLE_PACKET_AXIAL_SIGN_FULL_RESIDUAL"
def need(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,x): p.write_text(json.dumps(x,sort_keys=True,indent=2)+"\n")
def row(nu,M,i,j,mode):
    b,a,F0,F1,F,J,K,k,B,W,WC,WB,ep=parent.terms(nu,M,j,i)
    d=Q(1,2**(2*j));A=1+d
    F2=M*M*A*d*(5+Q(28,5)*(2*j-3))/(2*nu)
    Fn=min(F,F2)
    h=5*K/8
    w=min(Q(2,3)+1/(3*(1+h+h*h/2)),(1-Q(1,B))/K)
    s0=b/B-WB;s1=b/B-Fn*w
    e0=(ep+s0)/2 if s0>ep else Q(0)
    e1=(ep+s1)/2 if s1>ep else Q(0)
    return dict(scope=SCOPE,nu=str(nu),M=str(M),index=i,j=j,mode=mode,
        parent=parent.record(nu,M,i,j,"CLOCK"),F2=str(F2),Fnew=str(Fn),
        weight=str(w),old_sup=str(s0),new_sup=str(s1),old_radius=str(e0),
        new_radius=str(e1),old_ok=s0>ep,new_ok=s1>ep)
def audit(x,nu,M,i,j,mode):
    need(x["scope"]==SCOPE and Q(x["nu"])==nu and Q(x["M"])==M and
        x["index"]==i and x["j"]==j and x["mode"]==mode,"source")
    p=x["parent"];parent.audit(p,nu,M,i,j,"CLOCK")
    b,a,F,K,ep,WB=map(Q,(p["b"],p["a"],p["F"],p["K"],p["target"],p["weighted_best"]))
    B=2**p["exponent"];q=2**j
    need(Q(25,36)<Q(7,10) and j>=4,"log/width")
    F2=M*M*Q((q*q+1)*(56*j-59),10*q**4)/nu
    Fn=min(F,F2);h=5*K/8
    w=min((2*h*h+4*h+6)/(3*(h*h+2*h+2)),Q(B-1,B)/K)
    s0=b/B-WB;s1=b/B-Fn*w
    need(tuple(Q(x[k]) for k in ("F2","Fnew","weight","old_sup","new_sup"))==(F2,Fn,w,s0,s1),"bound")
    need(s1>=s0 and nu-b-a>0,"comparison/reserve")
    for s,k in ((s0,"old"),(s1,"new")):
        e=Q(x[k+"_radius"]);ok=s>ep
        need(x[k+"_ok"] is ok and ((2*e==ep+s and ep<e<s) if ok else e==0),"strict radius")
        if ok: need(B*(e+(WB if k=="old" else Fn*w))<b,"margin")
    return x["old_ok"],x["new_ok"]
def run_case(out,nu,M):
    out.mkdir(parents=True,exist_ok=False)
    ds=[]
    for i in range(len(core.GRID)):
        j=parent.first(nu,M,i,"CLOCK")
        ds.append((i,j,"PAIRED"))
        k=next(k for k in range(4,j+1) if row(nu,M,i,k,"WIDTH")["new_ok"])
        ds.append((i,k,"WIDTH"))
    rows=[row(nu,M,*d) for d in ds]
    path=out/"candidates.json"
    dump(path,dict(scope=SCOPE,source_revision=lg.git_head(ROOT),consumer_sha256=lg.sha(Path(__file__)),
        parent_sha256=lg.sha(Path(parent.__file__)),rows=rows))
    frozen=json.loads(path.read_text());need(frozen["rows"]==rows,"archive identity");rows=frozen["rows"]
    old=set();new=set();gain=set();wide=set()
    for n,(x,d) in enumerate(zip(rows,ds),1):
        a,b=audit(x,nu,M,*d);i,j,mode=d
        if mode=="PAIRED":
            need(a and b,"lost admission");old.add(n);new.add(n)
            if Q(x["new_radius"])>Q(x["old_radius"]):gain.add(n)
        else:
            need(b,"new support")
            for k in range(4,j):
                z=row(nu,M,i,k,"WIDTH")
                need(not audit(z,nu,M,i,k,"WIDTH")[1],"nonminimal width")
            if j<ds[n-2][1]:wide.add(n)
    decisions={};selected={}
    for name,pool in (("old",old),("new",new)):
        key=name+"_radius";best=max(pool,key=lambda n:(Q(rows[n-1][key]),-n))
        selected[name]=best
        decisions[name]=core.native(out,name,rows,{best},"SAT")
        better={n for n in pool if Q(rows[n-1][key])>Q(rows[best-1][key])}
        decisions[name+"_strictly_better"]=core.native(out,name+"_strictly_better",rows,better,"UNSAT")
    for name,pool in (("gain",gain),("wider",wide),("empty",set())):
        decisions[name]=core.native(out,name,rows,pool,"SAT" if pool else "UNSAT")
    good=rows[0];bad=0
    for key,value in (("scope","T3"),("j",good["j"]+1),("F2","0"),("Fnew","0"),
        ("weight","0"),("new_radius",good["new_sup"]),("new_ok",False)):
        try:audit(dict(good,**{key:value}),nu,M,*ds[0])
        except ValueError:bad+=1
        else:raise ValueError("tamper accepted "+key)
    oldr=Q(rows[selected["old"]-1]["old_radius"]);newr=Q(rows[selected["new"]-1]["new_radius"])
    ratios=[Q(rows[n-1]["Fnew"])/Q(rows[n-1]["parent"]["F"]) for n in old]
    result=dict(scope=SCOPE,nu=str(nu),M=str(M),candidates=len(rows),
        old_radius=str(oldr),new_radius=str(newr),ratio=str(newr/oldr),
        residual_ratio_min=str(min(ratios)),residual_ratio_max=str(max(ratios)),
        paired_gains=len(gain),wider_witnesses=len(wide),tamper_rejected=bad,
        decisions=decisions,registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",result);print("NS_R3_AXIAL_RESIDUAL39_CASE",json.dumps(result),flush=True)
    return result
def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    out=p.parse_args().out;out.mkdir(parents=True,exist_ok=False)
    rs=[run_case(out/("case-%d"%i),Q(nu),Q(M)) for i,(nu,M) in enumerate(parent.CASES)]
    summary=dict(scope=SCOPE,cases=len(rs),candidates=sum(x["candidates"] for x in rs),
        paired_gains=sum(x["paired_gains"] for x in rs),wider_witnesses=sum(x["wider_witnesses"] for x in rs),
        tamper_rejected=sum(x["tamper_rejected"] for x in rs),results=rs,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_R3_AXIAL_RESIDUAL39_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="results"}),flush=True)
if __name__=="__main__":main()
