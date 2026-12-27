#!/usr/bin/env python3
"""Schema adapter only; arithmetic remains frozen in a2f1f1cc/bafb45f6.
Canonical field hashes checked before reference computation; no candidate results read.
"""
from pathlib import Path
import argparse,hashlib,json,math,gc
from INDEPENDENT_REFERENCE_PANEL_ADAPTER import run_field
def canonical(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("manifest");p.add_argument("output");p.add_argument("--shard",type=int,required=True);p.add_argument("--shards",type=int,default=32);a=p.parse_args()
    buf=Path(a.manifest).read_bytes();src=json.loads(buf)
    cases=src.get("fields",src.get("candidates",src.get("seeds",src.get("cases"))))
    assert len(cases)==512
    nus_global=[float(x) for x in src.get("viscosities",[1e-2,1e-4,1e-6,1e-8,0.])]
    rows=[]
    for i,c in enumerate(cases):
        if i%a.shards!=a.shard:continue
        orig=c["modes"];key=canonical(orig);assert c.get("field_sha",key)==key
        modes=([dict(k=k,re=[z[0] for z in v],im=[z[1] for z in v]) for k,v in orig] if orig and isinstance(orig[0],list) else orig)
        K=max(max(abs(int(x)) for x in m["k"]) for m in modes);g0=max(32,int(math.ceil((6*K+1)/8))*8);g1=max(48,int(math.ceil(1.5*g0/8))*8);g2=max(64,2*g0)
        rec=dict(index=i,field_sha=key,K=K)
        try:
            if g2>160:raise RuntimeError("predeclared independent third-grid resource limit")
            rec["rows"]=run_field(dict(id=c.get("id"),modes=modes,epsilon=c.get("epsilon",1/16)),[g0,g1,g2],nus_global)
            rec["status"]="evaluated"
        except Exception as e:
            rec.update(status="unresolved",reason=repr(e))
        rows.append(rec);print("INDEPENDENT_BLIND512",i,key,rec["status"],rec.get("reason",""),flush=True);gc.collect()
    json.dump(dict(fixture_sha256=hashlib.sha256(buf).hexdigest(),shard=a.shard,shards=a.shards,rows=rows),open(a.output,"w"),indent=2,allow_nan=False)
