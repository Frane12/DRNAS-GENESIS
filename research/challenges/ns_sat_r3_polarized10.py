#!/usr/bin/env python3
"""ORCH10: R3 polarized packet geometry and weighted Duhamel comparison."""
import argparse,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_r3_cover07 as core
import ns_sat_r3_multipacket08 as geo
import ns_sat_r3_dyadic09 as prev

SCOPE="R3_UNFORCED_SOLENOIDAL_POLARIZED_DUHAMEL"
SOURCE="c28d17d5640b6e4877ae14cdf04ebd724987ac59"
MULT=(Q(1,2),Q(1),Q(2),Q(3))

def build(name,j,gap,param):
    p=prev.make(name,j,gap,param); b=Q(p["parent"]["b"]);a=Q(p["parent"]["a"])
    axes=p["parent"]["axes"];n=len(axes);d=Q(1,2**(2*j));A=1+d
    L=[2**(gap*i) for i in range(n)]
    rates=[L[i]**2+L[k]**2 for i in range(n) for k in range(n)]
    J=[Q(e["J"]) for e in p["parent"]["entries"]]
    options=[]
    for i in range(n):
        for pol in range(3):
            if pol==axes[i]:continue
            entries=[]
            for k in range(n):
                h=i*n+k;old=Q(p["entries"][h]["F"])
                if axes[i]!=axes[k]:
                    T=J[h]/A**2
                    dot=(2+d*d if pol==axes[k] else d+d*d)*L[k]
                    denom=max(L[i],L[k])-d*min(L[i],L[k])
                    f=min(old,T*A*min(A,dot/denom))
                else:f=old
                H=Q(5,8)*sum(J[z] for z in range(n*n) if rates[z]>=rates[h])/a
                D=1+H+H*H/2
                weight=Q(2,3)+Q(1,3)/D
                entries.append(dict(i=i,k=k,F=str(f),H=str(H),weight=str(weight),weighted=str(f*weight)))
            options.append(dict(i=i,pol=pol,entries=entries,weighted=str(sum(Q(e["weighted"]) for e in entries))))
    selected=[min((o for o in options if o["i"]==i),key=lambda o:(Q(o["weighted"]),o["pol"])) for i in range(n)]
    F=sum(Q(e["F"]) for o in selected for e in o["entries"])
    W=sum(Q(o["weighted"]) for o in selected)
    B=2**p["power"];old_eps=Q(p["epsilon"])
    eps=max((m*old_eps for m in MULT if B*(m*old_eps+W)<b),default=Q(0))
    return dict(scope=SCOPE,source=SOURCE,parent=p,options=options,polarizations=[o["pol"] for o in selected],
                F=str(F),W=str(W),epsilon=str(eps),margin=str(b-B*(eps+W)),
                at_old_radius=B*(old_eps+W)<b,geometry_only_at_old_radius=B*(old_eps+F)<b,
                admissible=eps>0 and b+a<1)

def replay(row,name,j,gap,param):
    if (row["scope"],row["source"])!=(SCOPE,SOURCE):raise ValueError("foreign scope/source")
    p=row["parent"];prev.replay(p,name,j,gap,param)
    axes=p["parent"]["axes"];m=list(map(Q,p["parent"]["amplitudes"]));n=len(m)
    q=2**(2*j);A=Q(q+1,q);a=Q(p["parent"]["a"]);b=Q(p["parent"]["b"])
    # Independent normalized-scale arithmetic. All ordered pairs contribute.
    rates=[2**(2*gap*i)+2**(2*gap*k) for i in range(n) for k in range(n)]
    J=[m[i]*m[k]*A*A/(Q(2**(gap*abs(i-k)))+Q(1,2**(gap*abs(i-k)))) for i in range(n) for k in range(n)]
    pos=0;F=W=Q(0);pols=[]
    if len(row["options"])!=2*n:raise ValueError("missing polarization")
    for i in range(n):
        alternatives=[]
        for pol in range(3):
            if pol==axes[i]:continue
            o=row["options"][pos];pos+=1
            if (o["i"],o["pol"],len(o["entries"]))!=(i,pol,n):raise ValueError("polarization ledger")
            fs=ws=Q(0)
            for k,e in enumerate(o["entries"]):
                h=i*n+k;f=Q(p["entries"][h]["F"])
                R=2**(gap*abs(i-k));r=Q(1) if k>=i else Q(1,R)
                if axes[i]!=axes[k]:
                    # normalized cross-axis denominator >=1-1/(qR)
                    z=Q(2*q*q+1,q*q) if pol==axes[k] else Q(q+1,q*q)
                    f=min(f,J[h]*min(Q(1),z*r/(A*(1-Q(1,q*R)))))
                H=Q(5,8)/a*sum(v for rate,v in zip(rates,J) if rate>=rates[h])
                den=2+2*H+H*H
                weight=(2*den+2)/(3*den)
                if (e["i"],e["k"],Q(e["F"]),Q(e["H"]),Q(e["weight"]),Q(e["weighted"]))!=(i,k,f,H,weight,f*weight):
                    raise ValueError("ordered residual or Duhamel weight")
                fs+=f;ws+=f*weight
            if Q(o["weighted"])!=ws:raise ValueError("outgoing sum")
            alternatives.append((ws,pol,fs))
        w,pol,f=min(alternatives);pols.append(pol);F+=f;W+=w
    B=2**p["power"];old_eps=Q(p["epsilon"])
    # e in (8/3,3) from positive series and geometric tail; the
    # stored rational weight is an upper comparison, not a sampled integral.
    if not Q(65,24)>Q(8,3) or not Q(5,2)+Q(1,4)<3:raise ValueError("exp bounds")
    accepted=[z*old_eps for z in MULT if z*old_eps < b/B-W]
    eps=max(accepted,default=Q(0));margin=b-B*(eps+W)
    if (row["polarizations"],Q(row["F"]),Q(row["W"]),Q(row["epsilon"]),Q(row["margin"]))!=(pols,F,W,eps,margin):
        raise ValueError("full residual/radius")
    if F>Q(p["F"]) or W>F:raise ValueError("bound regression")
    if row["at_old_radius"] is not (old_eps<b/B-W) or row["geometry_only_at_old_radius"] is not (old_eps<b/B-F):
        raise ValueError("admission comparison")
    if row["admissible"] is not (eps>0 and a+b<1):raise ValueError("admission")
    if p["admissible"] and eps<old_eps:raise ValueError("lost valid old radius")
    return row["admissible"]

def run(out,name):
    out.mkdir(parents=True,exist_ok=False)
    grid=[(j,g,p) for j,g in prev.SUPPORT for p in geo.PARAMS]
    rows=[build(name,*v) for v in grid]
    core.dump(out/"candidates.json",dict(source=SOURCE,scope=SCOPE,case=name,rows=rows))
    rows=json.loads((out/"candidates.json").read_text())["rows"]
    valid={i+1 for i,(r,v) in enumerate(zip(rows,grid)) if replay(r,name,*v)}
    base={i+1 for i,r in enumerate(rows) if r["parent"]["admissible"]}
    if not base or not base<=valid:raise RuntimeError("baseline regression")
    def score(i):return (Q(rows[i-1]["epsilon"]),-grid[i-1][1],-grid[i-1][0])
    def oldscore(i):return (Q(rows[i-1]["parent"]["epsilon"]),-grid[i-1][1],-grid[i-1][0])
    receipts=[]
    def select(tag,pool,rank):
        r=core.native(out,tag+"_select",rows,pool,"SAT");receipts.append(r);chosen=r["selected"]
        for step in range(len(rows)):
            better={i for i in pool if rank(i)>rank(chosen)}
            if not better:
                receipts.append(core.native(out,tag+"_optimal",rows,better,"UNSAT"));return chosen
            order=sorted(better,key=rank);tier={i for i in better if rank(i)>=rank(order[len(order)//2])}
            r=core.native(out,tag+"_improve_%02d"%step,rows,tier,"SAT");receipts.append(r);chosen=r["selected"]
        raise RuntimeError("finite search")
    baseline=max(base,key=oldscore);best=select("radius",valid,score);oldrad=oldscore(baseline)[0]
    widest=select("width",{i for i in valid if score(i)[0]>=oldrad},
                  lambda i:(-grid[i-1][0],-grid[i-1][1],score(i)[0]))
    overlap={i for i in valid if grid[i-1][1]==0}
    o=core.native(out,"overlap",rows,overlap,"SAT" if overlap else "UNSAT");receipts.append(o)
    r=rows[best-1];op=r["options"][0];e=op["entries"][0]
    bad_options=[dict(op,entries=[dict(e,weight="0")]+op["entries"][1:])]+r["options"][1:]
    for bad in (dict(r,scope="T3"),dict(r,options=r["options"][:-1]),
                dict(r,options=bad_options),dict(r,W="0"),
                dict(r,polarizations=r["parent"]["parent"]["axes"]),dict(r,admissible=False)):
        try:replay(bad,name,*grid[best-1])
        except ValueError:pass
        else:raise RuntimeError("tamper accepted")
    p=r["parent"];b=Q(p["parent"]["b"]);B=2**p["power"];w=Q(r["W"]);boundary=b/B-w
    if boundary<=0 or (boundary+w)*B!=b or (boundary+w)*B<b:raise RuntimeError("strict boundary")
    def brief(i,old=False):
        z=rows[i-1];j,g,p=grid[i-1]
        return dict(j=j,gap=g,param=p,epsilon=z["parent"]["epsilon"] if old else z["epsilon"],
                    polarizations=None if old else z["polarizations"])
    summary=dict(case=name,scope=SCOPE,catalog=len(rows),baseline_admissible=len(base),
        geometry_only=sum(z["geometry_only_at_old_radius"] for z in rows),
        weighted_at_old_radius=sum(z["at_old_radius"] for z in rows),admissible=len(valid),
        baseline=brief(baseline,True),best=brief(best),widest=brief(widest),
        radius_ratio=str(score(best)[0]/oldrad),overlap=o["status"],
        native_sat=sum(z["status"]=="SAT" for z in receipts),native_unsat=sum(z["status"]=="UNSAT" for z in receipts),
        arithmetic_replay=True,tamper_controls=6,registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    core.dump(out/"summary.json",dict(summary,decisions=receipts));print("NS_ORCH10_R3",json.dumps(summary),flush=True)
    return summary

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--group",choices=tuple(geo.GROUPS),required=True);a=p.parse_args()
    rows=[run(a.out/name,name) for name in geo.GROUPS[a.group]]
    core.dump(a.out/"summary.json",dict(cases=rows,universal_regularity="UNKNOWN",registered_nhc_certificate=False))
    print("NS_ORCH10_SUMMARY",json.dumps(dict(group=a.group,cases=len(rows),universal_regularity="UNKNOWN")),flush=True)

if __name__=="__main__":main()
