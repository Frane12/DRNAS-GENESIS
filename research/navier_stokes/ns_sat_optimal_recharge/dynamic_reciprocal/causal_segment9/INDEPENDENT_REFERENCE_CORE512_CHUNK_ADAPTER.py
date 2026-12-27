#!/usr/bin/env python3
"""Read only frozen CORE exact fields. Hash exact_modes, not float preview.
Arithmetic remains frozen in a2f1f1cc/bafb45f6; resource cap only.
"""
import json,argparse,hashlib,math,gc
from pathlib import Path
from fractions import Fraction
from INDEPENDENT_REFERENCE_PANEL_ADAPTER import run_field
def canonical(x):return hashlib.sha256(json.dumps(x,separators=(',',':'),sort_keys=True).encode()).hexdigest()
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("manifest");p.add_argument("output");p.add_argument("--chunk",type=int,required=True);p.add_argument("--subshard",type=int,required=True);p.add_argument("--subshards",type=int,default=4);a=p.parse_args()
    buf=Path(a.manifest).read_bytes();src=json.loads(buf);cases=src["fields"];assert len(cases)==64
    nus_global=[.01,.0001,.000001,1e-8,0.]
    rows=[]
    for i,c in enumerate(cases):
        if i%a.subshards!=a.subshard:continue
        exact=c["exact_modes"];key=canonical(exact);assert c["field_sha"]==key
        modes=[dict(k=k,re=[float(Fraction(z[0])) for z in v],im=[float(Fraction(z[1])) for z in v]) for k,v in exact]
        K=max(max(abs(int(x)) for x in m["k"]) for m in modes);g0=max(32,int(math.ceil((6*K+1)/8))*8);g1=max(48,int(math.ceil(1.5*g0/8))*8);g2=max(64,2*g0)
        rec=dict(index=64*a.chunk+i,field_sha=key,K=K)
        try:
            if g2>160:raise RuntimeError("predeclared independent third-grid resource limit")
            rec["rows"]=run_field(dict(id=c.get("id"),modes=modes,epsilon=c.get("epsilon",1/16)),[g0,g1,g2],nus_global)
            rec["status"]="evaluated"
        except Exception as e:
            rec.update(status="unresolved",reason=repr(e))
        rows.append(rec);print("INDEPENDENT_BLIND512",64*a.chunk+i,key,rec["status"],rec.get("reason",""),flush=True);gc.collect()
    json.dump(dict(fixture_sha256=hashlib.sha256(buf).hexdigest(),chunk=a.chunk,subshard=a.subshard,subshards=a.subshards,rows=rows),open(a.output,"w"),indent=2,allow_nan=False)
