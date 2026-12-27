#!/usr/bin/env python3
"""Select a genuinely common, verified, adequately resolved earlier parent field."""
import argparse,hashlib,json,math,os,shutil,zipfile
from pathlib import Path
import numpy as np
from compact_evolve import sha,LAYOUT,mode_count

def terminal(folder):
 xs=list(folder.rglob("terminal.json"))
 if len(xs)==1:return json.loads(xs[0].read_text())
 return {"reason":"missing terminal (infrastructure/interruption, not physics)","rows":[]}
def states(folder,n):
 result={}
 for p in folder.rglob("state_*.json"):
  m=json.loads(p.read_text());f=p.with_suffix(".npz")
  if m.get("n")!=n or not f.is_file():continue
  t=float(m["row"]["t"]);key=round(t,12)
  if key in result:raise AssertionError("ambiguous saved parent time")
  result[key]=(p,m,f)
 return result
def terminal_time(term,st):
 if "time" in term:return float(term["time"])
 return max(st,default=-1.)
def allowed_reason(term):
 r=term.get("reason","")
 return r=="target" or r.endswith(" tail")
def rel(a,b):
 return abs(float(a)-float(b))/max(abs(float(a)),abs(float(b)),1e-14)
def read_header(f):
 ver=np.lib.format.read_magic(f)
 if ver==(1,0):return np.lib.format.read_array_header_1_0(f)
 if ver==(2,0):return np.lib.format.read_array_header_2_0(f)
 raise ValueError(f"unsupported npy header {ver}")
def read_bytes(f,n):
 chunks=[];remaining=n
 while remaining:
  x=f.read(remaining)
  if not x:raise EOFError("truncated source field")
  chunks.append(x);remaining-=len(x)
 return b"".join(chunks)
def q_compact(K):
 q=np.empty(mode_count(K),float);j=0
 for x in range(-K,K+1):
  ymax=math.isqrt(K*K-x*x)
  for y in range(-ymax,ymax+1):
   r=math.isqrt(K*K-x*x-y*y)+1
   z=np.arange(r);q[j:j+r]=x*x+y*y+z*z;j+=r
 return q
def field_compare(pa,pb,n):
 with zipfile.ZipFile(pa) as za,zipfile.ZipFile(pb) as zb:
  active="u_active.npy" in za.namelist()
  assert active==("u_active.npy" in zb.namelist())
  member="u_active.npy" if active else "u.npy"
  with za.open(member) as a,zb.open(member) as b:
   sa,fa,da=read_header(a);sb,fb,db=read_header(b)
   assert sa==sb and not fa and not fb and da==np.dtype(complex) and db==da
   error=ref=0.;maximum=0.
   if active:
    q=q_compact(n//3-1);m=len(q);assert sa==(3,m)
    # compact snapshots use rFFT reality weights 1 on z=0, 2 otherwise.
    w=np.full(m,2.);j=0;K=n//3-1
    for x in range(-K,K+1):
     ymax=math.isqrt(K*K-x*x)
     for y in range(-ymax,ymax+1):w[j]=1;j+=math.isqrt(K*K-x*x-y*y)+1
    for i in range(3):
     for j in range(0,m,262144):
      r=min(262144,m-j);u=np.frombuffer(read_bytes(a,r*16),complex);v=np.frombuffer(read_bytes(b,r*16),complex)
      ww=w[j:j+r]*q[j:j+r]**2;df=u-v
      error+=float(np.sum(ww*abs(df)**2));ref+=float(np.sum(ww*abs(u)**2));maximum=max(maximum,float(np.max(abs(df))))
   else:
    assert sa==(3,n,n,n);k=np.fft.fftfreq(n,1/n).round();qyz=k[:,None]**2+k[None,:]**2
    for c in range(3):
     for x in range(n):
      u=np.frombuffer(read_bytes(a,n*n*16),complex).reshape(n,n);v=np.frombuffer(read_bytes(b,n*n*16),complex).reshape(n,n)
      ww=(k[x]**2+qyz)**2;df=u-v
      error+=float(np.sum(ww*abs(df)**2));ref+=float(np.sum(ww*abs(u)**2));maximum=max(maximum,float(np.max(abs(df))))
 return dict(homogeneous_H2_field_relative=(error/max(ref,1e-300))**.5,max_complex_difference=maximum,layout=LAYOUT if active else "full-complex")
def main(p):
 out=Path(p.out);out.mkdir(parents=True,exist_ok=True)
 primary=Path(p.primary);half=Path(p.half);sp=states(primary,p.n);sh=states(half,p.n)
 tp=terminal(primary);th=terminal(half);endp=terminal_time(tp,sp);endh=terminal_time(th,sh)
 report=dict(ready=False,n=p.n,parent_primary_reason=tp.get("reason"),parent_half_reason=th.get("reason"),
             parent_primary_end=endp,parent_half_end=endh,tail_anchor_cap=p.tail,
             overlap_min=p.overlap,scalar_relative_cap=5e-7,field_H2_relative_cap=1e-6,
             splice="retain parent ledger only through selected t0; new segment local J/Jr/M from same t0; overlap is comparison, never sum duplicated interval")
 if p.require_tail_or_target and not(allowed_reason(tp) and allowed_reason(th)):
  report["reason"]="N512 withheld: N384 pair did not both reach target or physical-resolution tail stop"
 else:
  eligible=[]
  for t in sorted(set(sp)&set(sh),reverse=True):
   if t>min(endp,endh)-p.overlap+1e-12:continue
   if p.require_tail_or_target and t<=max(float(tp.get('anchor_time',t)),float(th.get('anchor_time',t)))+1e-12:continue
   mp=sp[t][1];mh=sh[t][1];rp=mp["row"];rh=mh["row"]
   if max(rp["tail"],rh["tail"])>p.tail:continue
   errs={k:rel(rp[k],rh[k]) for k in ("E","Z","D","H")}
   if max(errs.values())>5e-7:continue
   eligible.append((t,errs))
  report["eligible_common_times"]=[t for t,_ in eligible]
  for t,errs in eligible:
   jp,mp,fp=sp[t];jh,mh,fh=sh[t]
   hp=sha(fp);hh=sha(fh);assert hp==mp["checkpoint_sha256"] and hh==mh["checkpoint_sha256"],"parent SHA mismatch"
   fc=field_compare(fp,fh,p.n)
   if fc["homogeneous_H2_field_relative"]>1e-6:continue
   shutil.copyfile(fp,out/"anchor.npz");shutil.copyfile(jp,out/"anchor.json")
   report.update(ready=True,reason="verified common earlier parent anchor",anchor_time=t,
                 anchor_primary_sha256=hp,matched_half_sha256=hh,primary_metadata=mp,half_metadata=mh,
                 scalar_relative_errors=errs,field_comparison=fc)
   break
  if not report["ready"]:report["reason"]="no common saved earlier field meeting both tail, overlap and convergence controls"
 (out/"handoff.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
 gh=os.environ.get("GITHUB_OUTPUT")
 if gh:
  with open(gh,"a") as f:f.write(f"ready={'true' if report['ready'] else 'false'}\n")
 return report

if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--primary",required=True);p.add_argument("--half",required=True)
 p.add_argument("--out",required=True);p.add_argument("--n",type=int,required=True)
 p.add_argument("--tail",type=float,default=5e-5);p.add_argument("--overlap",type=float,default=.0003)
 p.add_argument("--require-tail-or-target",action="store_true");main(p.parse_args())
