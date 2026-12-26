"""Verify the three actual accepted terminal fields and preserve each own anchor."""
import argparse,json,math,shutil,os
from pathlib import Path
import numpy as np
import compact_evolve as C
from choose_anchor import field_compare
EXPECTED={"N384-primary":(384,20,"f5fd3a084407b3c1c29329d29c55ec344672859af6c5d0b488e66d4523291b28"),"N384-half":(384,40,"62280ffde226607c2da0313bd0c9d30d347586728dd295d9cd301e209f23f764"),"N448-spatial":(448,20,"46e8c7ad514645cbac671e34e7222a7acebdc30560759f352de1832d86015fd1")}
def map_compare(small,big):
 gs=C.Compact(384,"compare_small",1);gb=C.Compact(448,"compare_big",1);us=gs.vector("u");ub=gb.vector("u");gs.load(small,us);gb.load(big,ub)
 K=gb.cut;offset={};j=0
 for x in range(-K,K+1):
  ymax=math.isqrt(K*K-x*x)
  for y in range(-ymax,ymax+1):
   offset[(x,y)]=j;j+=math.isqrt(K*K-x*x-y*y)+1
 assert j==gb.size
 err=ref=extra=0.;maximum=0.;j=0;K=gs.cut
 for x in range(-K,K+1):
  ymax=math.isqrt(K*K-x*x)
  for y in range(-ymax,ymax+1):
   r=math.isqrt(K*K-x*x-y*y)+1;k=offset[(x,y)];sl=slice(j,j+r)
   a=us[:,sl];b=ub[:,k:k+r];w=gs.weight[sl]*gs.q[sl]**2;df=a-b
   err+=float(np.sum(abs(df)**2*w));ref+=float(np.sum(abs(a)**2*w));maximum=max(maximum,float(np.max(abs(df),initial=0)));j+=r
 assert j==gs.size
 for sl in gb.chunks():
  mask=gb.q[sl]>gs.cut**2;v=ub[:,sl];w=gb.weight[sl]*gb.q[sl]**2
  extra+=float(np.sum(abs(v[:,mask])**2*w[mask]))
 C.drop(us,flush=True);C.drop(ub,flush=True)
 return dict(homogeneous_H2_field_relative=math.sqrt((err+extra)/max(ref,1e-300)),common_H2_relative=math.sqrt(err/max(ref,1e-300)),extra_spatial_H2_relative=math.sqrt(extra/max(ref,1e-300)),max_common_complex_difference=maximum)
def main():
 out=Path("verified");out.mkdir(exist_ok=True);data={}
 for tag,(n,step,expected) in EXPECTED.items():
  root=Path("parents")/tag;term=json.loads(next(root.rglob("terminal.json")).read_text())
  assert term["reason"]=="target" and term["accepted_steps"]==step and abs(term["time"]-.08635)<1e-13 and term["n"]==n
  f=next(root.rglob(f"state_{step:06d}.npz"));j=f.with_suffix(".json");meta=json.loads(j.read_text())
  assert C.sha(f)==meta["checkpoint_sha256"]==expected and abs(meta["row"]["t"]-.08635)<1e-13 and meta["row"]["tail"]<=.00005
  data[tag]=(f,j,meta,term)
 p=data["N384-primary"];h=data["N384-half"];s=data["N448-spatial"]
 cmp1=field_compare(p[0],h[0],384);cmp2=map_compare(p[0],s[0])
 assert max(cmp1["homogeneous_H2_field_relative"],cmp2["homogeneous_H2_field_relative"])<1e-6
 scalar={}
 for tag,x in data.items():
  scalar[tag]={k:abs(x[2]["row"][k]-p[2]["row"][k])/max(abs(p[2]["row"][k]),1e-14) for k in ("E","Z","D","H")}
  assert max(scalar[tag].values())<5e-7
  dest=out/tag;dest.mkdir(exist_ok=True);shutil.copyfile(x[0],dest/"anchor.npz");shutil.copyfile(x[1],dest/"anchor.json")
 report=dict(ready=True,scope="actual own terminal fields compared, no reset, each next branch uses its own SHA",anchor_time=.08635,primary_half=cmp1,primary_spatial=cmp2,scalar_relative=scalar,anchors={tag:dict(sha=x[2]["checkpoint_sha256"],n=x[2]["n"],tail=x[2]["row"]["tail"],accepted_steps=x[3]["accepted_steps"],own_source_anchor_sha=x[2]["anchor_sha256"]) for tag,x in data.items()})
 (out/"matched_terminal.json").write_text(json.dumps(report,indent=2));print("MATCHED_TERMINAL",json.dumps(report),flush=True)
 with open(os.environ["GITHUB_OUTPUT"],"a") as f:f.write("ready=true\n")
if __name__=="__main__":main()
