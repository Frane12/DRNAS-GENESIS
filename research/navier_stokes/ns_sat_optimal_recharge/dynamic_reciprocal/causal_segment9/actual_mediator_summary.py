"""Read-only actual mediator tensor reducer, no recomputation."""
import json
from pathlib import Path
import numpy as np
out={}
for t in (6,8):
 r=json.loads(next(Path("t"+str(t)).rglob("mediator_quartic_actual.json")).read_text());J=np.array(r["mediator_tensor"]);Jp=np.array(r["mediator_derivative"]);names=("receiver_derivative","advector_derivative","donor_derivative","normalization_derivative");terms=[np.array(r[k]) for k in names]
 assert np.max(abs(sum(terms)-Jp))<1e-8
 edges=[]
 for i in range(6):
  for j in range(i+1,6):
   per=[dict(k=m,J=float(J[i,j,m]),Jprime=float(Jp[i,j,m]),terms={name:float(z[i,j,m]) for name,z in zip(names,terms)}) for m in range(6)]
   edges.append(dict(receiver=i,donor=j,net=float(J[i,j].sum()),netprime=float(Jp[i,j].sum()),mediators=per,dominant=max(per,key=lambda x:abs(x["J"])),dominant_derivative=max(per,key=lambda x:abs(x["Jprime"]))))
 out[str(t)]=dict(source_sha=r["source_sha"],edges=edges,dominant_edges=sorted(edges,key=lambda x:abs(x["net"]),reverse=True)[:6],dominant_edge_derivative=sorted(edges,key=lambda x:abs(x["netprime"]),reverse=True)[:6])
Path("actual_mediator_summary.json").write_text(json.dumps(out,indent=2));print("ACTUAL_MEDIATOR_SUMMARY",json.dumps({k:{z:v[z] for z in ("source_sha","dominant_edges","dominant_edge_derivative")} for k,v in out.items()}),flush=True)
