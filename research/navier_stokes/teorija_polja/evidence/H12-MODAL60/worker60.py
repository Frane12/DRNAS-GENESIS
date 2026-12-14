"""H12-MODAL60: one fixed-budget candidate ranked on the actual CLOSURE57 reference.
Ranking is heuristic; recompute the candidate and all residual output modes from
the frozen initial condition. Preserve late modal data for future audits.
Not a full donor certificate, independent holdout, or R3 proof.
"""
import argparse, gzip, hashlib, json, sys, zipfile
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

ZIP="c83d987e9063c2d7ca142640b3782b9ea06a0394c3e158a2fb4338709bf633b2"
RAW="828428122060cbafd256b20656ce7a51a333259a79ae10dd37d5a1147c53c676"
RANK="47e8d247e27915145f6d970ea09b5e978c946be72243793c9fdff23d775d7665"
SWAPS=96
BUDGET=6144

def sha(b):return hashlib.sha256(b).hexdigest()

def select(pairs,retained,omitted,n):
    assert len(set(pairs))==len(pairs) and set(pairs)==set(retained)
    assert not set(pairs).intersection(omitted)
    drop=set(sorted(pairs,key=lambda k:(retained[k],k))[:n])
    add=sorted((k for k in omitted if omitted[k]>0),key=lambda k:(-omitted[k],k))[:n]
    assert len(add)==n
    result=[k for k in pairs if k not in drop]+add
    assert len(result)==len(set(result))==len(pairs)
    assert len(set(result)-set(pairs))==n
    return result,sorted(drop),add

def selftest():
    p=[(1,0,0),(2,0,0),(3,0,0)]
    r={p[0]:2,p[1]:1,p[2]:3}
    o={(4,0,0):5,(5,0,0):10}
    assert select(p,r,o,1)==([p[0],p[2],(5,0,0)],[p[1]],[(5,0,0)])
    print("MODAL60_SELFTEST_PASS",flush=True)

def read_archive(path):
    assert sha(path.read_bytes())==ZIP
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        def read(name):
            names=[k for k in z.namelist() if Path(k).name==name]
            assert len(names)==1
            return z.read(names[0])
        a,b=read("candidate57.json"),read("rank57.json")
        assert sha(a)==RAW and sha(b)==RANK
        return json.loads(a),json.loads(b)

def run(pinned,archive,out):
    out.mkdir(parents=True,exist_ok=True)
    ref,ranking=read_archive(archive)
    focus=pinned/"research/navier_stokes/teorija_polja/evidence/RAW-H12-FOCUS47"
    sys.path.insert(0,str(focus))
    import focus47 as m
    m.enable47()
    assert ref["case"]==ranking["case"]==m.case and F(ref["h"])==m.h
    assert ref["parts"]==16 and ref["budget"]==BUDGET and F(ref["through"])==F(273,4)
    assert len(ref["rows"])==69
    assert set(map(tuple,ranking["base"]))==m.BASE47
    pairs=list(map(tuple,ranking["pairs"]))
    assert len(pairs)==1472 and len(set(pairs))==len(pairs)
    S=m.BASE47|{q for k in pairs for q in (k,m.prev.neg(k))}
    assert S==set(map(tuple,ref["support"])) and len(S)==BUDGET
    assert set(m.field)<=m.BASE47
    retained={k:0 for k in pairs}
    omitted=defaultdict(int)
    rankrows=[]
    v=m.field
    for j in range(1,70):
        parent=ref["rows"][j-1]
        assert parent["j"]==j and m.digest(v)==parent["start"]
        # The sparse Cubic kernel has a 4096-mode guard. Do not raise it.
        # Use the already successful pinned full-output exact kernel instead.
        p,raw,end=m.prev.polynomial(v,S,m.h,m.nu)
        assert p[0]==v and m.digest(end)==parent["end"]
        assert all(set(w)<=S for w in p)
        # Removal score: integral proxy over every reconstructed cell, based
        # on an upper l1 envelope of each retained cubic coefficient vector.
        # This is a ranking score, not a bound for the new trajectory.
        for k in pairs:
            a=sum(sum(abs(x) for x in w.get(k,m.prev.Z6)) for w in p)
            retained[k]+=m.q2(k)*a*a
        if j>=60:
            fa=m.prev.resbox(p,raw,m.h,m.nu)
            r1=m.rt(sum(m.q2(k)*x*x for k,x in fa.items()))
            assert r1==F(parent["cell"]["r1"])
            envelope=[]
            for k,r in sorted(fa.items()):
                val=r*m.Q
                assert val.denominator==1
                e=val.numerator
                envelope.append([k,e])
                if k not in S and k>m.prev.neg(k) and max(map(abs,k))<64:
                    omitted[k]+=m.q2(k)*e*e
            # Reusable original late coefficients and exact residual caps.
            payload=dict(j=j,start=parent["start"],end=parent["end"],
                         scale=str(m.Q),polynomial=[sorted(w.items()) for w in p],
                         residual_envelope_integer=envelope)
            with gzip.open(out/f"old-cell-{j:03}.json.gz","wt",encoding="utf-8") as f:
                json.dump(payload,f,separators=(",",":"),default=str)
            rankrows.append(dict(j=j,r1=r1,outputs=len(fa),start=parent["start"],end=parent["end"]))
            print("MODAL60_LATE_REPLAY",j,float(r1),len(fa),flush=True)
        if j<60 and j%5==0:print("MODAL60_PREFIX_HASH",j,parent["end"],flush=True)
        v=end
    assert len(rankrows)==10
    new,drop,add=select(pairs,retained,omitted,SWAPS)
    obj=dict(case=m.case,h=m.h,base=sorted(m.BASE47),pairs=new,rows=rankrows,
             criterion="remove 96 lowest retained coefficient-envelope scores across cells 1..69; add 96 highest omitted gradient-residual scores on actual CLOSURE57 cells 60..69",
             source_candidate_sha256=RAW,source_rank_sha256=RANK,
             removed_pairs=drop,added_pairs=add,
             retained_scores=sorted(retained.items()),omitted_scores=sorted(omitted.items()))
    newrank=out/"rank60.json"
    d=m.write47(newrank,obj)
    print("MODAL60_RANK_RESULT",d,"changed_pairs",SWAPS,flush=True)
    m.RANK=newrank
    m.compare47(BUDGET,1,16)
    raw=(focus/"focus47-6144-1-16.json.out").read_bytes()
    (out/"candidate60.json").write_bytes(raw)
    result=json.loads(raw)
    assert result["case"]==m.case and result["budget"]==BUDGET and result["parts"]==16
    through=F(result["through"])
    report=dict(scope="targeted same H12 input, no full donor certification",
                budget=BUDGET,parts=16,changed_pairs=SWAPS,
                baseline_16="273/4",baseline_256="17529/256",
                through=str(through),negative=result["negative"],
                improved_same_parts=through>F(273,4),
                exceeds_best_refined=through>F(17529,256),
                candidate_sha256=sha(raw),rank_sha256=d,full_H12="OPEN",global_R3="OPEN")
    (out/"decision60.json").write_text(json.dumps(report,indent=2)+"\n")
    print("MODAL60_DECISION",json.dumps(report),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--selftest",action="store_true")
    p.add_argument("--pinned",type=Path)
    p.add_argument("--archive",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    selftest()
    if not a.selftest:
        assert a.pinned and a.archive and a.out
        run(a.pinned.resolve(),a.archive.resolve(),a.out.resolve())
