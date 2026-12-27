#!/usr/bin/env python3
"""Read all previously verified P4 signed source shards, with original row hashes,
extract true moment bounds for independent compact-prefix TV envelope. No replay."""
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
def dec(x):
 if isinstance(x,dict):
  if set(x)=={"exact","preview"}:return F(x["exact"])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def read(path,name):return dec(json.loads(next(Path(path).rglob(name)).read_text()))
def enc(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,list):return [enc(v) for v in x]
 return x
old=read("old","p4_signed_chunk_reducer.json")
pairs=[("mid",2048),("prev",2059),("latest",2070),("fresh",2080),("newest",2090),("last",2100),("final9",2109),("oldappend",2118),("priorchain",2127),("prior2136",2136),("prior2145",2145),("prior2153",2153),("prior2161",2161),("prior2169",2169),("prior2177",2177),("prior2185",2185),("prior2192",2192),("prior2199",2199),("prior2206",2206),("prior2213",2213),("signed",2220)]
chain=read("signed","p4_interval_chain_2220.json")
assert len(chain["rows"])==2220
assert chain["checkpoint_payload"]=="939b88c1dd609ac2d211e7f03d2dd44394c351af6dab6c78b012f38615d43ca4"
rows=list(old["slabs"]);assert len(rows)==1884
for d,end in pairs:
 r=read(d,f"p4_signed_append{end}.json")
 assert r["verified_prefix_rows"]==len(rows) and r["chain_terminal"]==chain["rows"][end-1]["row_hash"]
 rows+=r["appended_rows"];assert len(rows)==end
out=[]
for ix,(r,c) in enumerate(zip(rows,chain["rows"])):
 assert F(r["start"])==F(ix,10000) and F(r["end"])==F(ix+1,10000)
 assert r["dependency"]==c["row_hash"] and r["segment"]==c["segment"]
 U,Z,A,B=[list(map(F,r[k])) for k in ("U","Z","A","B")]
 assert all(v[0]<=v[1] for v in [U,Z,A,B]) and Z[0]>0 and A[1]>0 and B[1]>0
 out.append(dict(index=ix,dependency=c["row_hash"],U=U,Z=Z,A=A,B=B))
assert len(out)==2220
print("CORE_P4_ACTUAL_MOMENT_SHARDS_PASS",len(out),flush=True)
json.dump(enc(dict(scope="original all2220 signed actual moment bounds; not new numerical replay",checkpoint_payload=chain["checkpoint_payload"],chain_terminal=chain["terminal_hash"],rows=out)),open(sys.argv[1],"w"),sort_keys=True)
