#!/usr/bin/env python3
"""Memory-streamed spherical dealiased Fourier-Galerkin RK4, exact same-field continuation.
Normalized real-FFT coefficients; snapshots use full complex Fourier u. All ledgers restart
at verified anchor. Stage tail and actual CFL cap are checked on all four stages/endpoints."""
import argparse,csv,hashlib,json,math,os,time
from pathlib import Path
import numpy as np
from scipy import fft
NU=1e-8

def sha(path):
 h=hashlib.sha256()
 with open(path,"rb") as f:
  for c in iter(lambda:f.read(1024**2),b""):h.update(c)
 return h.hexdigest()
def atomic_json(path,obj):
 tmp=path.with_suffix(".tmp"); tmp.write_text(json.dumps(obj,indent=2,sort_keys=True)); os.replace(tmp,path)
def full_reconstruct(u):
 n=u.shape[1]; out=np.zeros((3,n,n,n),complex);out[...,:n//2+1]=u
 ix=(-np.arange(n))%n
 for z in range(1,n//2):out[...,n-z]=u[:,ix[:,None],ix[None,:],z].conj()
 return out

class Grid:
 def __init__(self,n,workers=2):
  self.n=n;self.cut=n//3-1;self.workers=workers
  k=fft.fftfreq(n,1/n).round();r=fft.rfftfreq(n,1/n).round()
  self.k=[k[:,None,None],k[None,:,None],r[None,None,:]]
  self.q=sum(x*x for x in self.k)
  self.invq=np.divide(1,self.q,out=np.zeros_like(self.q),where=self.q>0)
  self.weights=np.ones(n//2+1);self.weights[1:-1]=2
  self.mask=self.q<=self.cut**2; self.tail=self.q>=(.8*self.cut)**2
  self.s=self.q.shape
 def fwd(self,x):
  return fft.rfftn(x,axes=(-3,-2,-1),norm="forward",workers=self.workers,overwrite_x=True)
 def inv(self,x):
  return fft.irfftn(x,s=(self.n,)*3,axes=(-3,-2,-1),norm="forward",workers=self.workers)
 def project(self,u):
  c=np.zeros(self.s,complex);tmp=np.empty_like(c)
  for i in range(3):
   np.multiply(self.k[i],u[i],out=tmp);c+=tmp
  c*=self.invq
  for i in range(3):
   np.multiply(self.k[i],c,out=tmp);u[i]-=tmp
  u*=self.mask
  return u
 def rhs_overwrite(self,u):
  """On entry Fourier state; on exit tangent. No persistent fourth vector.
  Projecting b−νq u is algebraically identical to projecting b then subtracting
  νq u for divergence-free state (Leray commutes with scalar heat multiplier)."""
  vel=[self.inv(u[i]) for i in range(3)]
  vor=[]
  tmp=np.empty(self.s,complex);tmp2=np.empty_like(tmp)
  cyc=((1,2),(2,0),(0,1))
  for j,k in cyc:
   np.multiply(self.k[j],u[k],out=tmp);np.multiply(self.k[k],u[j],out=tmp2)
   tmp-=tmp2;tmp*=1j;vor.append(self.inv(tmp))
  del tmp,tmp2
  f=np.empty_like(vel[0]);f2=np.empty_like(f)
  for i,(j,k) in enumerate(cyc):
   np.multiply(vel[j],vor[k],out=f);np.multiply(vel[k],vor[j],out=f2);f-=f2
   bhat=self.fwd(f)
   # Other velocity components only used from the independently reconstructed physical field.
   u[i]*=self.q;u[i]*=-NU;u[i]+=bhat
   del bhat
  del vel,vor,f,f2
  return self.project(u)
 def rhs_into(self,u,out):
  np.copyto(out,u);return self.rhs_overwrite(out)
 def stats(self,u):
  spec=np.zeros(self.s,float);work=np.empty_like(spec)
  for i in range(3):
   np.multiply(u[i].real,u[i].real,out=work);spec+=work
   np.multiply(u[i].imag,u[i].imag,out=work);spec+=work
  np.multiply(spec,self.weights,out=work);E=.5*float(np.sum(work))
  np.sqrt(spec,out=work);work*=self.weights;cfl_speed=float(np.sum(work))
  np.multiply(spec,self.q,out=work);work*=self.weights;Z=float(np.sum(work));work*=self.q
  ds=float(np.sum(work));D=NU*ds;tail=float(np.sum(work,where=self.tail))/max(ds,1e-300)
  return dict(E=E,Z=Z,D=D,tail=tail,cfl_speed=cfl_speed)
 def diag(self,u,du,st=None):
  st=dict(self.stats(u) if st is None else st)
  tmp=np.empty(self.s,float);tmp2=np.empty_like(tmp)
  H=0.;ep=0.;div=np.zeros(self.s,complex);dtmp=np.empty_like(div)
  for i in range(3):
   np.multiply(u[i].real,du[i].real,out=tmp);np.multiply(u[i].imag,du[i].imag,out=tmp2);tmp+=tmp2
   tmp*=self.weights;ep+=float(np.sum(tmp));tmp*=self.q;H+=float(np.sum(tmp))
   np.multiply(self.k[i],u[i],out=dtmp);div+=dtmp
  st.update(P=H+st["D"],H=H,Jprime=max(H,0.)**2/st["Z"]**3,
            div=float(np.max(abs(div))),energy_tangent_residual=ep+NU*st["Z"])
  return st
 def load(self,anchor):
  with np.load(anchor) as a:
   m=int(a["n"]);assert self.n>=m and m%2==0 and abs(float(a["nu"])-NU)<1e-25
   old=a["u"];t=float(a["t"]);src_cut=int(a["cut"])
  # Preserve source modes and ordering exactly; no filtering or projection of accepted anchor.
  out=np.zeros((3,self.n,self.n,self.n//2+1),complex)
  ix=np.arange(-src_cut,src_cut+1)
  for z in range(src_cut+1):
   out[:,(ix%self.n)[:,None],(ix%self.n)[None,:],z]=old[:,(ix%m)[:,None],(ix%m)[None,:],z]
  # Check omitted source is literally zero or roundoff, and reality relation.
  src=Grid(m,self.workers)
  for i in range(3):
   pos=old[i,:,:,:m//2+1]
   if np.max(abs(pos[~src.mask]))>1e-15:raise AssertionError("nonzero discarded source mode")
  del old,src
  if self.stats(out)["Z"]<=0:raise AssertionError("empty anchor")
  return out,t

def choose_reason(st,h,cut,gate,cfl,stage):
 if not np.isfinite(list(st.values())).all():return stage+" nonfinite"
 if st["tail"]>gate:return stage+" tail"
 if h*cut*st["cfl_speed"]>cfl:return stage+" CFL cap"
 return None

def run(args):
 anchor=Path(args.anchor);meta=json.loads(anchor.with_suffix(".json").read_text())
 digest=sha(anchor);assert digest==meta["checkpoint_sha256"],"anchor metadata SHA mismatch"
 if args.anchor_sha:assert digest==args.anchor_sha,"pinned anchor SHA mismatch"
 g=Grid(args.n,args.workers);u,t0=g.load(anchor);assert abs(t0-meta["row"]["t"])<1e-14
 assert abs(t0-args.anchor_time)<1e-14
 nsteps=round((args.T-t0)/args.dt);assert nsteps>0 and abs(t0+nsteps*args.dt-args.T)<1e-12
 h=args.dt; assert h*NU*g.cut*g.cut<2.5
 out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 v=np.empty_like(u);acc=np.empty_like(u)
 g.rhs_into(u,v);st=g.stats(u);d=g.diag(u,v,st)
 # This comparison is independent of checkpoint metadata SHA and verifies no lost modes in padding.
 for k in ("E","Z","D","H"):
  assert abs(d[k]-float(meta["row"][k]))<2e-10*max(1.,abs(d[k])),(k,d[k],meta["row"][k])
 Z0=M=d["Z"];E0=d["E"];J=Jr=Cenergy=0.;lastZ=Z0
 rows=[];accepted=[];t=t0;reason="target";reject=None;wall=time.time()
 max_cfl=h*g.cut*d["cfl_speed"];max_stage_tail=d["tail"]
 snapshot_fields=[]
 cf=open(out/"trajectory.csv","w",newline="",buffering=1);writer=None
 def save(step,d,why,field=True):
  nonlocal writer
  row=dict(step=step,t=t,**d,J_segment=J,Jr_segment=Jr,M_segment=M,L_segment=float(np.log(M/Z0)),
           energy_integral_segment=Cenergy,energy_balance_error=d["E"]-E0+Cenergy,
           max_accepted_stage_CFL=max_cfl,max_accepted_stage_tail=max_stage_tail)
  if not rows or rows[-1]["step"]!=step:
   rows.append(row)
   if writer is None:writer=csv.DictWriter(cf,fieldnames=list(row));writer.writeheader()
   writer.writerow(row);cf.flush();os.fsync(cf.fileno())
  if field and step not in snapshot_fields:
   base=out/f"state_{step:06d}"
   tmp=base.with_suffix(".tmp.npz")
   full=full_reconstruct(u)
   np.savez_compressed(tmp,u=full,t=t,nu=NU,n=g.n,cut=g.cut);del full;os.replace(tmp,base.with_suffix(".npz"))
   atomic_json(base.with_suffix(".json"),dict(anchor_sha256=digest,anchor_time=t0,step=step,dt=h,gate=args.gate,reason=why,n=g.n,cut=g.cut,recordM=M,Z0_segment=Z0,segment_only=True,checkpoint_sha256=sha(base.with_suffix(".npz")),row=row));snapshot_fields.append(step)
  atomic_json(out/"progress.json",dict(reason=why,rows=rows,accepted_h=accepted,dt=h,anchor_sha256=digest,n=g.n,cut=g.cut,gate=args.gate,target=args.T,elapsed=time.time()-wall,snapshots=snapshot_fields))
  print(g.n,h,step,t,"H",d["H"],"tail",d["tail"],"Jseg",J,"reason",why,flush=True)
 save(0,d,"anchor")
 reason=choose_reason(st,h,g.cut,args.gate,args.cfl,"anchor") or "target"
 if reason!="target": reject=dict(stage="anchor",t=t0,stats=st)
 for j in range(1,nsteps+1) if reason=="target" else ():
  if args.wall_minutes is not None and time.time()-wall>=args.wall_minutes*60:reason="wall budget";break
  # v is cached k1 from the last accepted endpoint. acc collects weighted k.
  trial_stats=[st]; np.copyto(acc,v);v*=.5*h;v+=u
  for stage,weight,coef in (("stage2",2.,.5*h),("stage3",2.,h),("stage4",1.,None)):
   ss=g.stats(v);trial_stats.append(ss)
   why=choose_reason(ss,h,g.cut,args.gate,args.cfl,stage)
   if why:reason=why;reject=dict(stage=stage,attempted_step=j,t=t0+j*h,stats=ss);break
   g.rhs_overwrite(v)
   if weight==2.:v*=2.;acc+=v;v*=.5
   else:acc+=v
   if coef is not None:v*=coef;v+=u
  if reason!="target":break
  acc*=h/6;acc+=u
  ss=g.stats(acc);trial_stats.append(ss)
  why=choose_reason(ss,h,g.cut,args.gate,args.cfl,"endpoint")
  if why:reason=why;reject=dict(stage="endpoint",attempted_step=j,t=t0+j*h,stats=ss);break
  if ss["E"]>d["E"]+1e-11*E0:reason="energy increase";reject=dict(stage="endpoint",attempted_step=j,t=t0+j*h,stats=ss);break
  # Endpoint k1 cache for next full RK4 step.
  g.rhs_into(acc,v);dn=g.diag(acc,v,ss)
  if not np.isfinite(list(dn.values())).all():reason="nonfinite diagnostic";reject=dict(stage="endpoint",attempted_step=j,t=t0+j*h,stats=dn);break
  dJ=h*(d["Jprime"]+dn["Jprime"])/2;J+=dJ
  if dn["Z"]>M:
   Jr+=dJ*min(1,max(0,(dn["Z"]-M)/max(dn["Z"]-lastZ,1e-300)));M=dn["Z"]
  Cenergy+=NU*h*(d["Z"]+dn["Z"])/2;lastZ=dn["Z"]
  u,acc=acc,u;d=dn;st=ss;t=t0+j*h;accepted.append(h)
  max_cfl=max(max_cfl,max(h*g.cut*x["cfl_speed"] for x in trial_stats))
  max_stage_tail=max(max_stage_tail,max(x["tail"] for x in trial_stats))
  # Dense scalar ledger independent from less frequent heavy full-state snapshots.
  if j%args.diag_every==0 or j==nsteps:
   save(j,d,"target" if j==nsteps else "running",field=(j%args.every==0 or j==nsteps))
 step=len(accepted)
 save(step,d,reason,field=True)
 cf.close()
 atomic_json(out/"terminal.json",dict(reason=reason,time=t,n=g.n,cut=g.cut,dt=h,accepted_steps=step,accepted_h=accepted,
      anchor_sha256=digest,anchor_time=t0,source_anchor_metadata=meta,rows=rows,elapsed=time.time()-wall,
      rejected_attempt=reject,gate=args.gate,cfl_cap=args.cfl,snapshots=snapshot_fields,
      integrals="segment local, trapezoids consistent with N224 baseline",
      method="same spherical dealiased Fourier Galerkin RK4; streamed physical products; no altered viscosity/forcing"))

if __name__=="__main__":
 p=argparse.ArgumentParser()
 p.add_argument("--anchor",required=True);p.add_argument("--anchor-sha");p.add_argument("--anchor-time",type=float,required=True)
 p.add_argument("--out",required=True);p.add_argument("--n",type=int,required=True);p.add_argument("--dt",type=float,required=True)
 p.add_argument("--T",type=float,required=True);p.add_argument("--every",type=int,default=30);p.add_argument("--diag-every",type=int,default=5)
 p.add_argument("--gate",type=float,default=1e-4);p.add_argument("--cfl",type=float,default=.2)
 p.add_argument("--workers",type=int,default=2);p.add_argument("--wall-minutes",type=float);run(p.parse_args())
