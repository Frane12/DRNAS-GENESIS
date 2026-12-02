#!/usr/bin/env python3
"""ORCH08: whole-space multi-packet full interaction bounds; finite SAT catalog."""
import argparse,json,sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import ns_sat_r3_cover07 as old

SCOPE="R3_UNFORCED_SOLENOIDAL_SCHWARTZ_MULTIPACKET"
PARENT="b9910bcd955b49c27adba655fbf45a1b0a6aa962"
# (gamma exponent, scale separation exponent), not a discretization of R3.
SUPPORT=((4,0),(32,0),(12,4),(16,8),(32,16),(32,32),(64,32),
         (64,64),(128,64),(128,128),(256,128),(256,256),(512,256),(512,512))
PARAMS=(1,3,5,7) # existing rational Young/cap catalog
CASES={
    "small-cross":(("1/8","1/8"),(0,1)),
    "pair-parallel":(("4","4"),(0,0)),
    "pair-cross":(("4","4"),(0,1)),
    "pair-strong":(("8","8"),(0,1)),
    "triple-cross":(("2","2","2"),(0,1,2)),
    "triple-strong":(("4","4","4"),(0,1,2)),
}
GROUPS={"pair":("pair-parallel","pair-cross","pair-strong"),
        "triple":("triple-cross","triple-strong"),
        "control":("small-cross",)}

def build(name,j,gap,param):
    raw,axes=CASES[name];m=list(map(Q,raw));nu=Q(1)
    g=Q(1,2**j);d=g*g;A=1+d
    L=[2**(gap*i) for i in range(len(m))]
    M=[a*l for a,l in zip(m,L)]
    entries=[]
    for i in range(len(m)):
        for k in range(len(m)):
            time=M[i]*M[k]/(nu*(L[i]**2+L[k]**2))
            J=time*A*A
            if i==k:
                F=time*A*(4*g*A+3*d/g)
                general=F
            else:
                sep=max(L[i],L[k])>=8*min(L[i],L[k])
                fac=min(A,6*A*Q(L[k],max(L[i],L[k]))) if sep else A
                general=time*A*fac
                if sep and axes[i]==axes[k]:
                    fac=min(fac,6*d*Q(L[k],max(L[i],L[k])))
                F=time*A*fac
            entries.append(dict(i=i,k=k,F=str(F),J=str(J),generic_F=str(general)))
    F=sum(Q(r["F"]) for r in entries);J=sum(Q(r["J"]) for r in entries)
    b,a=(nu*z for z in old.GRID[param])
    power=ceil(3*J/(2*a));B=2**power
    eps=b/(4*B)
    margin=b-B*(eps+F)
    # Disjoint annuli when gap>=3, hence lower bound on critical norm.
    lower=sum(m)/3-eps if gap>=3 else None
    return dict(scope=SCOPE,case=name,amplitudes=list(raw),axes=list(axes),nu=str(nu),
        j=j,gap=gap,param=param,entries=entries,F=str(F),J=str(J),
        generic_F=str(sum(Q(r["generic_F"]) for r in entries)),
        b=str(b),a=str(a),power=power,epsilon=str(eps),margin=str(margin),
        critical_lower=None if lower is None else str(lower),
        admissible=(margin>0 and nu-b-a>0))

def independent(row,name,j,gap,param):
    """Independent normalized-ratio calculation, checking every directed pair."""
    raw,axes=CASES[name];m=list(map(Q,raw));n=len(m)
    if (row["scope"],row["case"],row["amplitudes"],row["axes"],row["nu"],
        row["j"],row["gap"],row["param"])!=(SCOPE,name,list(raw),list(axes),"1",j,gap,param):
        raise ValueError("foreign input or catalog")
    q=2**j;A=Q(q*q+1,q*q);d=Q(1,q*q)
    if len(row["entries"])!=n*n:raise ValueError("missing interaction")
    F=J=G=Q(0)
    for i in range(n):
        for k in range(n):
            pair=row["entries"][i*n+k]
            r=2**(abs(i-k)*gap)
            T=m[i]*m[k]*Q(r,1+r*r)
            jv=T*A*A
            if i==k:
                fv=m[i]**2*Q((q*q+1)*(7*q*q+4),2*q**5)
                gv=fv
            else:
                ratio=Q(1) if k>=i else Q(1,r)
                fac=A*min(Q(1),6*ratio) if r>=8 else A
                gv=T*A*fac
                if r>=8 and axes[i]==axes[k]:fac=min(fac,6*d*ratio)
                fv=T*A*fac
            if (pair["i"],pair["k"],Q(pair["F"]),Q(pair["J"]),Q(pair["generic_F"]))!=(i,k,fv,jv,gv):
                raise ValueError("interaction ledger mismatch")
            F+=fv;J+=jv;G+=gv
    if (Q(row["F"]),Q(row["J"]),Q(row["generic_F"]))!=(F,J,G):
        raise ValueError("sum mismatch")
    b,a=old.GRID[param];power=row["power"]
    if (Q(row["b"]),Q(row["a"]))!=(b,a) or a+b>=1 or not 0<=power<=10000:
        raise ValueError("Young parameters")
    if not 2*a*(power-1)<3*J<=2*a*power:
        raise ValueError("exponent not outward")
    B=2**power;eps=Q(row["epsilon"]);margin=b-B*(eps+F)
    if 4*B*eps!=b or Q(row["margin"])!=margin:
        raise ValueError("radius or margin mismatch")
    lower=None if gap<3 else sum(m)/3-eps
    if row["critical_lower"]!=(None if lower is None else str(lower)):
        raise ValueError("critical norm lower bound")
    if row["admissible"] is not (margin>0):
        raise ValueError("admissibility mismatch")
    return margin>0

def run(out,name):
    out.mkdir(parents=True,exist_ok=False)
    grid=[(j,g,p) for j,g in SUPPORT for p in PARAMS]
    rows=[build(name,*v) for v in grid]
    old.dump(out/"candidates.json",dict(parent=PARENT,scope=SCOPE,case=name,rows=rows))
    rows=json.loads((out/"candidates.json").read_text())["rows"]
    valid={i+1 for i,(r,v) in enumerate(zip(rows,grid)) if independent(r,name,*v)}
    score=lambda v:(Q(rows[v-1]["epsilon"]),-rows[v-1]["gap"],-rows[v-1]["j"])
    decisions=[]
    first=old.native(out,"select",rows,valid,"SAT" if valid else "UNSAT");decisions.append(first)
    if valid:
        chosen=first["selected"]
        # Bounded improvement: ask native CORE to select from the upper half
        # of strictly better independently audited scores, retaining ties.
        for step in range(len(rows)):
            better={v for v in valid if score(v)>score(chosen)}
            if not better:
                decisions.append(old.native(out,"strictly_better",rows,better,"UNSAT"))
                break
            order=sorted(better,key=score)
            tier={v for v in better if score(v)>=score(order[len(order)//2])}
            receipt=old.native(out,"improve_%02d"%step,rows,tier,"SAT")
            decisions.append(receipt);chosen=receipt["selected"]
        else:raise RuntimeError("finite search did not terminate")
        winner=rows[chosen-1]
    else:winner=None
    # Ask separately whether any UNSEPARATED packet reference passes.
    overlap={v for v in valid if rows[v-1]["gap"]==0}
    control=old.native(out,"overlap",rows,overlap,"SAT" if overlap else "UNSAT")
    decisions.append(control)
    if name!="small-cross" and overlap:raise RuntimeError("unexpected broad overlap control")
    # Independent negative evidence: deleting a cross interaction, falsifying
    # the total, substituting T3, or claiming the opposite admission bit.
    idx=chosen-1 if winner is not None else 0
    base=rows[idx]
    for bad in (dict(base,entries=base["entries"][:-1]),
                dict(base,F=str(sum(Q(r["F"]) for r in base["entries"] if r["i"]==r["k"]))),
                dict(base,scope="T3"),dict(base,admissible=not base["admissible"])):
        try:independent(bad,name,*grid[idx])
        except ValueError:pass
        else:raise RuntimeError("tamper accepted")
    # Strict equality is not admitted.
    if winner is not None:
        b=Q(winner["b"]);B=2**winner["power"];f=Q(winner["F"])
        equality=b/B-f
        assert equality>=0 and (equality+f)*B==b and not (equality+f)*B<b
    summary=dict(case=name,scope=SCOPE,catalog=len(rows),admissible=len(valid),
        winner=winner,decisions=decisions,overlap_control=control["status"],
        arithmetic_replay=True,tamper_controls=4,
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    old.dump(out/"summary.json",summary)
    compact=dict(case=name,catalog=len(rows),admissible=len(valid),overlap_control=control["status"],
        native_sat=sum(r["status"]=="SAT" for r in decisions),
        native_unsat=sum(r["status"]=="UNSAT" for r in decisions),arithmetic_replay=True,
        universal_regularity="UNKNOWN")
    if winner:
        compact.update(j=winner["j"],gap=winner["gap"],epsilon=winner["epsilon"],
            critical_lower=winner["critical_lower"],power=winner["power"],
            cross_F_upper=str(sum(Q(r["F"]) for r in winner["entries"] if r["i"]!=r["k"])))
        # Omit giant rational numerators from console; retain complete artifacts.
        compact["cross_F_upper"]=float(Q(compact["cross_F_upper"]))
    print("NS_ORCH08_R3",json.dumps(compact),flush=True)
    return compact

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(20000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--group",choices=tuple(GROUPS),required=True);a=p.parse_args()
    rows=[run(a.out/name,name) for name in GROUPS[a.group]]
    old.dump(a.out/"summary.json",dict(cases=rows,universal_regularity="UNKNOWN",
        registered_nhc_certificate=False))
    print("NS_ORCH08_SUMMARY",json.dumps(dict(group=a.group,cases=len(rows),
        universal_regularity="UNKNOWN")),flush=True)

if __name__=="__main__":main()
