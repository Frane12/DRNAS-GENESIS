"""H12-CLOSURE57: one preregistered fixed-budget support variant.
Use frozen exact reference source, original rank47 artifact and original H12 input.
Targeted comparison only: never a full donor certificate or R3 claim.
"""
import argparse, hashlib, json, sys
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F

RANK_SHA="bcaf91f87b3e17e804910de081482b2421784ac519428d83582441ce30ddd2a7"
BASE=3200
BUDGET=6144
KEEP=1024
ADD=(BUDGET-BASE)//2-KEEP

def choose(old, late, keep=KEEP, add=ADD):
    first=list(map(tuple,old[:keep]))
    assert len(first)==keep==len(set(first))
    kept=set(first)
    ordered=sorted((k for k in late if late[k]>0 and k not in kept),
                   key=lambda k:(-late[k],k))
    assert len(ordered)>=add
    result=first+ordered[:add]
    assert len(result)==len(set(result))==keep+add
    return result

def selftest():
    old=[(1,0,0),(2,0,0),(3,0,0)]
    late={(1,0,0):100,(2,0,0):7,(3,0,0):7,(4,0,0):8,(5,0,0):0}
    assert choose(old,late,1,2)==[(1,0,0),(4,0,0),(2,0,0)]
    assert choose(old,dict(reversed(list(late.items()))),1,2)==choose(old,late,1,2)
    assert ADD==448 and KEEP+ADD==1472 and BASE+2*(KEEP+ADD)==BUDGET
    print("CLOSURE57_SELFTEST_PASS",flush=True)

def run(pinned, original, out):
    out.mkdir(parents=True,exist_ok=True)
    raw=original.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==RANK_SHA
    old=json.loads(raw)
    focus=pinned/"research/navier_stokes/teorija_polja/evidence/RAW-H12-FOCUS47"
    sys.path.insert(0,str(focus))
    import focus47 as m
    m.enable47()
    assert old["case"]==m.case and F(old["h"])==m.h
    assert set(map(tuple,old["base"]))==m.BASE47
    assert len(old["pairs"])==1472
    early={x["j"]:x for x in old["rows"]}
    assert sorted(early)==list(range(35,47))
    # Reconstruct the original 3200-mode reference; no 96^3 DNS, no repeat
    # of the old 6144-mode certificate. Only this reconstruction provides
    # modal residuals on the later cells, absent from the archived scalar traces.
    v=m.field
    replay=m.Cubic(m.BASE47)
    rank=defaultdict(int)
    rows=[]
    for j in range(1,67):
        if j<35:
            _,v=replay.cell(v)
            continue
        p,raw,end=m.prev.polynomial(v,m.BASE47,m.h,m.nu)
        assert p[0]==v
        fa=m.prev.resbox(p,raw,m.h,m.nu)
        r1=m.rt(sum(m.q2(k)*x*x for k,x in fa.items()))
        outside=0
        for k,r in fa.items():
            if k in m.BASE47 or k<m.prev.neg(k) or max(map(abs,k))>=64:
                continue
            val=r*m.Q
            assert val.denominator==1
            q=m.q2(k)*val.numerator**2
            outside+=2*q
            if j>=47:rank[k]+=q
        row=dict(j=j,r1=r1,outputs=len(fa),
                 outside_eligible=F(outside,m.Q*m.Q),
                 start=m.digest(v),end=m.digest(end))
        if j<=46:
            parent=early[j]
            assert row["start"]==parent["start"] and row["end"]==parent["end"]
            assert row["r1"]==F(parent["r1"])
        rows.append(row)
        v=end
        print("CLOSURE57_RANK_CELL",j,float(r1),len(fa),flush=True)
    pairs=choose(old["pairs"],rank)
    oldset=set(map(tuple,old["pairs"]))
    newset=set(pairs)
    changed=len(newset-oldset)
    obj=dict(case=m.case,h=m.h,base=sorted(m.BASE47),pairs=pairs,rows=rows,
             criterion="keep top 1024 original pairs; add 448 by exact late 47..66 sum |k|^2 residual envelope^2 excluding kept pairs",
             source_rank_sha256=RANK_SHA,changed_pairs=changed)
    newrank=out/"rank57.json"
    digest=m.write47(newrank,obj)
    print("CLOSURE57_RANK_RESULT",digest,"changed_pairs",changed,flush=True)
    if changed==0:
        (out/"decision57.json").write_text(json.dumps({"decision":"NO_NEW_SUPPORT_NO_DUPLICATE","full_H12":"OPEN"}))
        return
    m.RANK=newrank
    # Same 6144 budget, same 16 comparison parts and no reset.
    m.compare47(BUDGET,1,16)
    result=focus/f"focus47-{BUDGET}-1-16.json.out"
    raw=result.read_bytes()
    (out/"candidate57.json").write_bytes(raw)
    report=json.loads(raw)
    assert report["case"]==m.case and report["budget"]==BUDGET and report["parts"]==16
    through=F(report["through"])
    baseline=F(1053,16)
    d=dict(scope="targeted comparison on same H12 input, not independent holdout; no donor scores or full certificate",
           changed_pairs=changed,budget=BUDGET,parts=16,baseline_same_parts=str(baseline),
           prior_local_refined_prefix="66",through=str(through),negative=report["negative"],
           improved_same_parts=through>baseline,exceeds_prior_local_refined_prefix=through>66,
           full_H12="OPEN",global_R3="OPEN",
           candidate_sha256=hashlib.sha256(raw).hexdigest(),rank_sha256=digest)
    (out/"decision57.json").write_text(json.dumps(d,indent=2)+"\n")
    print("CLOSURE57_DECISION",json.dumps(d),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--selftest",action="store_true")
    p.add_argument("--pinned",type=Path)
    p.add_argument("--original",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    selftest()
    if not a.selftest:
        assert a.pinned and a.original and a.out
        run(a.pinned.resolve(),a.original.resolve(),a.out.resolve())
