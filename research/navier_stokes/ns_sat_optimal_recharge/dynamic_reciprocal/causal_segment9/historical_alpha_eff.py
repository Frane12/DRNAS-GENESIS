"""Read-only numerical alpha_eff audit, no PDE or interpolation."""
import json,math,subprocess,os,zipfile,io,hashlib
from pathlib import Path
pins=[["eq",17930300083,51993328905,"e86f819be8c0b5574de7e7cfd7ddc98603aa61bdf6f82a8cda9c356449904600","extreme_Q_rstar_signed_history.json"],["e95",17929796555,51993823220,"2868646553b103c5cd6ed127e69d53eabef2e8bb9fe535256a659034a2a8e112","matched_signed_08695.json"],["e05",17931332587,51997707459,"a5d1237c34ffd27b9e8d095683b3655a9a11964a27726553df4b9025b8ede49e","matched_signed_08705.json"],["e15",17933627676,52004961649,"f226a8bc6ee0b46bf587e9b1a0d47ae5590773771761d4b0fc3f1ad5ba863b83","matched_signed_08715.json"],["t1",17929189337,51993823102,"b480e969f04dfb0ffc2cff3f0b4e73d52dbddd6507081d993dc3296c144791ae","triple_center_matched_post.json"],["t2",17930605539,51995087086,"5de493c071b8e6435382a1fa13e7a0c7595fabd19750bf8655e4bdbf4744424d","triple_center_matched_t2_post.json"],["t3",17930945556,51995826176,"df4d1827f88730737ee6f8e45da870b439a1a2a2481693d737a24eaa26a69f08","triple_center_matched_t3_post.json"],["t4",17930803587,51996636128,"d7d9062c654b81feb29afc658c0ccd25785fa558df97ea1b13b33a483139e812","triple_center_matched_t4_post.json"],["t5",17931805581,51997707572,"0bb0ca4976821f77c4d7aac6608a5cde9e38cc31ef37fda4fd032bd54d9fac3f","triple_center_matched_t5_post.json"],["t6",17931926383,51998804259,"5e7eb8c6538d7c17f55bdf55c689cd0d244e0898f568d99df4566803fa06d6d2","triple_center_matched_t6_post.json"],["t7",17931179175,51999819147,"0bbfd3debe28045b427acc13bdc75174fea5cbc60d24c64ffccfa87079e50c58","triple_center_matched_t7_post.json"],["t8",17932268452,52002154424,"c6e798d1ecd4c429486b01e2c53f295d3443ca2e04dd57dab5fbc3cd5736b9ef","triple_center_matched_t8_post.json"],["a1",17908320577,51937231316,"6a1e8d0a8f31b0392ea9964c2ecd3ce2ff0bceaf6209b924fd9eb6551702c5cd","dense_native_signed_steps.jsonl"],["a2",17908556290,51938490327,"5cf7fe7bb0a64cfd688211a0281a930038f871264626c937de563618f0164346","dense_native_signed_steps.jsonl"],["a3",17910045842,51939256803,"525754484718201dfaf62651172e55b104b6bf2a9c9043cd7822d4061f47dca1","dense_native_signed_steps.jsonl"],["a4",17913662110,51943443363,"c7169cc363ccecbe2c8f8997c6a06607770506aa38db2814021ede09fd0edb13","dense_native_signed_steps.jsonl"]]
def get(pin):
 key,i,r,sha,name=pin
 a=json.loads(subprocess.check_output(["gh","api",f"repos/{os.environ['GITHUB_REPOSITORY']}/actions/artifacts/{i}"]))
 assert a["digest"]=="sha256:"+sha and a["workflow_run"]["id"]==r and not a["expired"],key
 raw=subprocess.check_output(["gh","api",f"repos/{os.environ['GITHUB_REPOSITORY']}/actions/artifacts/{i}/zip"])
 assert hashlib.sha256(raw).hexdigest()==sha,key
 z=zipfile.ZipFile(io.BytesIO(raw))
 files=[s for s in z.namelist() if s.split("/")[-1]==name]
 assert len(files)==1,(key,z.namelist())
 s=z.read(files[0])
 return [json.loads(l) for l in s.splitlines() if l.strip()] if name.endswith(".jsonl") else json.loads(s)
def rec(x,src,nu=None):
 t=float(x["t"]);Z=float(x["Z"])
 def f(k):return float(x[k]) if x.get(k) is not None else None
 Y=f("H_old")
 if Y is None and src.startswith("a") and src.endswith("actual replay"):Y=f("H")
 if Y is None and f("P") is not None:
  diss=f("D_old")
  if diss is None and nu is not None and f("A") is not None:diss=nu*f("A")
  if diss is None:diss=f("D")
  if diss is not None:Y=f("P")-diss
 if Y is None:Y=f("H")
 assert Y is not None and Z>0,(src,t)
 Ap=f("Aprime");Yp=f("Hprime");kind="logged full diagnostic tangent"
 if Yp is None and f("Pprime") is not None and Ap is not None and nu is not None:Yp=f("Pprime")-nu*Ap;kind="native moment tangent"
 if Yp is None:kind=None
 alpha=Z*Yp/(2*Y*Y) if Yp is not None and Y>0 else None
 return dict(t=t,Z=Z,Y=Y,Yprime=Yp,alpha=alpha,derivative_kind=kind,source=src,Jrate=max(Y,0)**2/Z**3,Hnorm=Y/(2*Z**2),hash=x.get("hash"),P=f("P"),A=f("A"))
def path(rr):
 # Only identical times from adjacent same-lane segment joins are deduplicated.
 rr=sorted(rr,key=lambda x:x["t"]);out=[]
 for r in rr:
  if out and abs(r["t"]-out[-1]["t"])<1e-12:
   for k in ("Z","Y"):assert abs(r[k]-out[-1][k])<1e-5*max(1.,abs(r[k])),(r["source"],k,r["t"])
   if r["alpha"] is not None and out[-1]["alpha"] is None:out[-1]=r
  else:out.append(r)
 return out
def audit(rr):
 rr=path(rr);secs=[];a=[r for r in rr if r["alpha"] is not None];ev=[]
 for x,y in zip(a,a[1:]):
  if (x["alpha"]>1.5)!=(y["alpha"]>1.5):ev.append([x["t"],y["t"],x["alpha"],y["alpha"]])
 for x,y in zip(rr,rr[1:]):
  if min(x["Y"],y["Y"])<=0:continue
  dz=math.log(y["Z"]/x["Z"])
  if abs(dz)<1e-15:continue
  dy=math.log(y["Y"]/x["Y"]);al=dy/dz
  dj=math.log(y["Jrate"]/x["Jrate"]);dh=math.log(y["Hnorm"]/x["Hnorm"])
  assert abs(dj-(2*al-3)*dz)<1e-10 and abs(dh-(al-2)*dz)<1e-10
  secs.append(dict(a=x["t"],b=y["t"],alpha_secant=al,delta_logZ=dz,delta_logJ=dj,delta_logH=dh))
 sx=[r["alpha_secant"] for r in secs];aa=[r["alpha"] for r in a]
 s=dict(count=len(rr),positiveY=sum(x["Y"]>0 for x in rr),direct_count=len(a),direct_range=[min(aa),max(aa)] if aa else None,direct_sign_brackets=ev,first_direct_below=next((x for x in a if x["alpha"]<1.5),None),secant_count=len(secs),secant_range=[min(sx),max(sx)] if sx else None,first_secant_below=next((x for x in secs if x["alpha_secant"]<1.5),None),secant_threshold_transitions=[[x,y] for x,y in zip(secs,secs[1:]) if (x["alpha_secant"]>1.5)!=(y["alpha_secant"]>1.5)],first=rr[0],last=rr[-1])
 return dict(summary=s,rows=rr,secants=secs)
base=Path("research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment9/")
inv=json.loads((base/"EXTREME-RECORD-LINEAGE-COMPLETE-INVENTORY.json").read_text())
early=[rec(x,"original sparse accepted archival",1e-8) for x in inv["actualSavedRows"]]
early += [rec(x,"original logged full diagnostic Hprime",1e-8) for x in inv["early"]["unique"] if x.get("Hprime") not in (None,"")]
all_paths={"extreme_early_sparse":early}
for pin in pins:
 key=pin[0];j=get(pin)
 if key=="eq":
  for tag,rr in j["dense"].items():all_paths["extreme_"+tag]=[rec(x,key,1e-8) for x in rr]
 elif key.startswith("e"):
  for tag,rr in j["rows"].items():all_paths["extreme_"+tag].extend(rec(x,key,1e-8) for x in rr)
 elif key.startswith("t"):
  d=j.get("data",j.get("rows"))
  for tag,val in d.items():
   rr=val.get("rows") if isinstance(val,dict) else val
   if not rr:continue
   # Separate actual segment lanes; no artificial mixing after spatial changes.
   all_paths["triple_"+key+"_"+tag]=[rec(x,key+" "+tag,.042404606796688844) for x in rr]
 else:
  rr=[rec(x,key+" actual replay",.001) for x in j if "Z" in x and "t" in x]
  all_paths["axial_replayed_"+key]=rr
exp=json.loads((base.parent/"causal_segment7/native_prediction_events_expansion_axial.json").read_text())
for k,v in exp.items():all_paths[k]=[rec(x,k,.001) for x in v]
out={k:audit(v) for k,v in all_paths.items() if v}
Path("historical_alpha_eff.json").write_text(json.dumps(dict(scope="Floating numerical native diagnostics; direct tangent and log-secant distinct; no continuum certification, no missing-field interpolation or assumed crossing",pins=pins,paths=out),indent=2))
for k,v in out.items():print("ALPHA_AUDIT_RESULT",json.dumps(dict(path=k,**v["summary"])),flush=True)
