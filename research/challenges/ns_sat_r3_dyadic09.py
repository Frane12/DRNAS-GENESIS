#!/usr/bin/env python3
"""ORCH09: dyadic near-zero residual bounds, exact rational paired audit."""
import argparse,json,sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import ns_sat_r3_cover07 as core
import ns_sat_r3_multipacket08 as parent

SCOPE="R3_UNFORCED_SOLENOIDAL_SCHWARTZ_MULTIPACKET_DYADIC"
SOURCE="f2d9a58c5ee231c755d379a82413217174acf71a"
EXTRA=((8,0),(12,0),(16,0),(24,0),(48,0),(64,0),(96,0),(128,0),(256,0),
       (8,16),(12,16),(16,16),(24,32),(32,64),(48,64),(48,128),
       (64,128),(96,128),(96,256),(128,256),(192,256),(256,512))
SUPPORT=tuple(sorted(set(parent.SUPPORT+EXTRA)))

def make(name,j,gap,param):
    p=parent.build(name,j,gap,param)
    d=Q(1,2**(2*j));A=1+d
    m=list(map(Q,p["amplitudes"]));axes=p["axes"]
    entries=[]
    for e in p["entries"]:
        i,k=e["i"],e["k"];old=Q(e["F"])
        if axes[i]==axes[k]:
            R=2**(abs(i-k)*gap)
            T=m[i]*m[k]*Q(R,1+R*R)
            r=Q(1) if k>=i else Q(1,R)
            # Inner |s|<=delta, 2j shells to 1, all outer |s|>=1.
            dyadic=T*A*d*(4*A+(24*j+3)*r)
            new=min(old,dyadic)
        else:
            dyadic=None;new=old
        entries.append(dict(i=i,k=k,F=str(new),dyadic=None if dyadic is None else str(dyadic)))
    F=sum(Q(e["F"]) for e in entries);J=Q(p["J"]);a=Q(p["a"]);b=Q(p["b"])
    # Positive atanh series certifies ln2 > 69/100.
    assert 2*(Q(1,3)+Q(1,81)+Q(1,1215))>Q(69,100)
    power=ceil(100*J/(69*a));B=2**power
    eps=b/(4*B);margin=b-B*(eps+F)
    return dict(scope=SCOPE,source=SOURCE,parent=p,entries=entries,F=str(F),J=str(J),
        power=power,epsilon=str(eps),margin=str(margin),
        dyadic_only_admissible=b-2**p["power"]*(Q(p["epsilon"])+F)>0,
        admissible=(margin>0))

def replay(row,name,j,gap,param):
    if (row["scope"],row["source"])!=(SCOPE,SOURCE):raise ValueError("foreign scope/source")
    p=row["parent"];parent.independent(p,name,j,gap,param)
    m=list(map(Q,p["amplitudes"]));axes=p["axes"];n=len(m)
    if len(row["entries"])!=n*n:raise ValueError("missing pair")
    q=2**(2*j);A=Q(q+1,q);F=Q(0)
    for i in range(n):
        for k in range(n):
            pos=i*n+k;e=row["entries"][pos];old=Q(p["entries"][pos]["F"])
            if (e["i"],e["k"])!=(i,k):raise ValueError("pair mismatch")
            if axes[i]==axes[k]:
                # Reconstruct the partition in integer units of delta.
                # Marginal density <=2 in normalized axial coordinate.
                # Inner probability <=4/q. Each signed-shell union
                # has length 2*2^ell/q, so probability <=4*2^ell/q.
                # Dot/output bound on it is <=3*r/2^ell.
                scales=2**(abs(i-k)*gap)
                r=Q(1,scales) if k<i else Q(1)
                # Independent geometric telescoping of all shell lengths.
                width_sum=(2**(2*j)-1)
                if width_sum+1!=q:raise ValueError("partition gap")
                # Each of 2j products is (4*2^ell/q)*(3*r/2^ell).
                # Check endpoints then use exact cancellation for all ell.
                shell=Q(4,q)*3*r
                if Q(4*(q//2),q)*Q(6,q)*r!=shell:raise ValueError("shell product")
                avg=Q(4,q)*A+(2*j)*shell+Q(3,q)*r
                T=m[i]*m[k]/(scales+Q(1,scales))
                dyadic=T*A*avg;expected=min(old,dyadic)
                if Q(e["dyadic"])!=dyadic:raise ValueError("dyadic ledger")
            else:
                expected=old
                if e["dyadic"] is not None:raise ValueError("foreign geometry")
            if Q(e["F"])!=expected:raise ValueError("pair bound")
            F+=expected
    J=Q(p["J"]);a=Q(p["a"]);b=Q(p["b"]);k=row["power"]
    if (Q(row["F"]),Q(row["J"]))!=(F,J):raise ValueError("full residual")
    if type(k) is not int or not 1<=k<=10000 or not 69*a*(k-1)<100*J<=69*a*k:
        raise ValueError("exponent")
    if k>p["power"]:raise ValueError("exponent worsened")
    B=2**k;eps=Q(row["epsilon"]);margin=b-B*(eps+F)
    if a+b>=1 or 4*B*eps!=b or Q(row["margin"])!=margin:
        raise ValueError("bootstrap")
    dyadic_ok=b-2**p["power"]*(Q(p["epsilon"])+F)>0
    if row["dyadic_only_admissible"] is not dyadic_ok or row["admissible"] is not (margin>0):
        raise ValueError("admission bit")
    if p["admissible"] and not margin>0:raise ValueError("lost old admissible candidate")
    return margin>0

def run(out,name):
    out.mkdir(parents=True,exist_ok=False)
    grid=[(j,g,p) for j,g in SUPPORT for p in parent.PARAMS]
    rows=[make(name,*v) for v in grid]
    core.dump(out/"candidates.json",dict(source=SOURCE,scope=SCOPE,case=name,rows=rows))
    rows=json.loads((out/"candidates.json").read_text())["rows"]
    valid={i+1 for i,(r,v) in enumerate(zip(rows,grid)) if replay(r,name,*v)}
    base={i+1 for i,r in enumerate(rows) if grid[i][:2] in parent.SUPPORT and r["parent"]["admissible"]}
    if not base or not valid:raise RuntimeError("parent regression")
    score=lambda v:(Q(rows[v-1]["epsilon"]),-grid[v-1][1],-grid[v-1][0])
    oldscore=lambda v:(Q(rows[v-1]["parent"]["epsilon"]),-grid[v-1][1],-grid[v-1][0])
    baseline=max(base,key=oldscore);oldrad=oldscore(baseline)[0]
    # CORE picks from the catalog, then searches better tiers; never
    # promote a Python score or an UNSAT outside this finite universe.
    def optimize(tag,eligible,rank):
        receipts=[];r=core.native(out,tag+"_select",rows,eligible,"SAT")
        receipts.append(r);chosen=r["selected"]
        for step in range(len(rows)):
            better={v for v in eligible if rank(v)>rank(chosen)}
            if not better:
                receipts.append(core.native(out,tag+"_optimal",rows,better,"UNSAT"))
                return chosen,receipts
            order=sorted(better,key=rank)
            tier={v for v in better if rank(v)>=rank(order[len(order)//2])}
            r=core.native(out,tag+"_improve_%02d"%step,rows,tier,"SAT")
            receipts.append(r);chosen=r["selected"]
        raise RuntimeError("finite search did not terminate")
    best,decisions=optimize("radius",valid,score)
    wide={v for v in valid if score(v)[0]>=oldrad}
    widthscore=lambda v:(-grid[v-1][0],-grid[v-1][1],score(v)[0])
    widest,wdec=optimize("width",wide,widthscore);decisions+=wdec
    overlap={v for v in valid if grid[v-1][1]==0}
    o=core.native(out,"overlap",rows,overlap,"SAT" if overlap else "UNSAT");decisions.append(o)
    # Negative controls for omission, foreign domain, weakened power,
    # false verdict and illicit replacement of the full residual.
    row=rows[best-1]
    for bad in (dict(row,scope="T3"),dict(row,entries=row["entries"][:-1]),
                dict(row,power=row["power"]-1),dict(row,admissible=False),
                dict(row,F="0")):
        try:replay(bad,name,*grid[best-1])
        except ValueError:pass
        else:raise RuntimeError("tamper accepted")
    B=2**row["power"];b=Q(row["parent"]["b"]);f=Q(row["F"])
    eq=b/B-f
    if eq<=0 or (eq+f)*B!=b or (eq+f)*B<b:raise RuntimeError("strict boundary")
    def brief(v,old=False):
        r=rows[v-1];p=r["parent"];j,g,param=grid[v-1];rr=p if old else r
        return dict(j=j,gap=g,param=param,epsilon=rr["epsilon"],power=rr["power"])
    summary=dict(case=name,scope=SCOPE,catalog=len(rows),baseline_catalog=len(parent.SUPPORT)*len(parent.PARAMS),
        baseline_admissible=len(base),same_grid_dyadic_only=sum(r["dyadic_only_admissible"] for r,v in zip(rows,grid) if v[:2] in parent.SUPPORT),
        same_grid_joint=sum(r["admissible"] for r,v in zip(rows,grid) if v[:2] in parent.SUPPORT),
        admissible=len(valid),baseline=brief(baseline,True),best=brief(best),widest=brief(widest),
        radius_ratio=str(score(best)[0]/oldrad),width_ratio=str(Q(2)**(2*(grid[baseline-1][0]-grid[widest-1][0]))),
        overlap=o["status"],native_sat=sum(r["status"]=="SAT" for r in decisions),
        native_unsat=sum(r["status"]=="UNSAT" for r in decisions),arithmetic_replay=True,
        tamper_controls=5,universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    if score(best)[0]<oldrad:raise RuntimeError("radius regression")
    core.dump(out/"summary.json",dict(summary,decisions=decisions))
    print("NS_ORCH09_R3",json.dumps(summary),flush=True)
    return summary

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(20000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--group",choices=tuple(parent.GROUPS),required=True);a=p.parse_args()
    rows=[run(a.out/name,name) for name in parent.GROUPS[a.group]]
    core.dump(a.out/"summary.json",dict(cases=rows,universal_regularity="UNKNOWN",registered_nhc_certificate=False))
    print("NS_ORCH09_SUMMARY",json.dumps(dict(group=a.group,cases=len(rows),universal_regularity="UNKNOWN")),flush=True)

if __name__=="__main__":main()
