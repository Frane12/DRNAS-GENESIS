#!/usr/bin/env python3
"""Lossless compact spherical Fourier Galerkin RK4, for high-resolution continuation.
All retained rFFT modes are represented exactly in deterministic signed lexicographic
order. Compact complex128 state and physical float64 components are disk-mapped.
No extra spectral cutoff, forcing, precision reduction or missing-mode reconstruction."""
import argparse,csv,gc,hashlib,json,math,mmap,os,resource,shutil,time
from pathlib import Path
import numpy as np
from scipy import fft
NU=1e-8
LAYOUT="sphere-rfft-lex-v1"
CHUNK=262144
GB=1024**3
class ResourceStop(RuntimeError):pass

def sha(path):
 h=hashlib.sha256()
 with open(path,"rb") as f:
  for c in iter(lambda:f.read(1024**2),b""):h.update(c)
 return h.hexdigest()
def atomic_json(path,obj):
 tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(obj,indent=2,sort_keys=True));os.replace(tmp,path)
def mem_limit():
 for p in ("/sys/fs/cgroup/memory.max","/sys/fs/cgroup/memory/memory.limit_in_bytes"):
  try:
   x=Path(p).read_text().strip()
   if x!="max" and int(x)<1<<60:return int(x)
  except (OSError,ValueError):pass
 return None
def mem_available():
 try:
  for ln in Path("/proc/meminfo").read_text().splitlines():
   if ln.startswith("MemAvailable:"):return int(ln.split()[1])*1024
 except OSError:pass
 return None
def cgroup_anon():
 try:
  for ln in Path("/sys/fs/cgroup/memory.stat").read_text().splitlines():
   if ln.startswith("anon "):return int(ln.split()[1])
 except OSError:pass
 return None
def drop(a,flush=False):
 """Release file-backed resident pages, never discard dirty accepted state."""
 if not isinstance(a,np.memmap):return
 if flush:a.flush()
 try:a._mmap.madvise(mmap.MADV_DONTNEED)
 except (AttributeError,OSError):pass
 try:
  fd=os.open(a.filename,os.O_RDONLY)
  try:os.posix_fadvise(fd,0,0,os.POSIX_FADV_DONTNEED)
  finally:os.close(fd)
 except (AttributeError,OSError,TypeError):pass

def mode_count(K):
 total=0
 for x in range(-K,K+1):
  ymax=math.isqrt(K*K-x*x)
  for y in range(-ymax,ymax+1):total+=math.isqrt(K*K-x*x-y*y)+1
 return total

class Compact:
 def __init__(self,n,work,workers=1):
  self.n=n;self.cut=n//3-1;self.work=Path(work);self.work.mkdir(parents=True,exist_ok=True)
  self.workers=workers;K=self.cut;self.size=mode_count(K);m=self.size
  self.k=np.empty((3,m),dtype=np.int16);self.q=np.empty(m,np.float64);self.weight=np.empty(m,np.float64)
  self.flat=np.empty(m,np.int32);j=0;zdim=n//2+1
  for x in range(-K,K+1):
   ymax=math.isqrt(K*K-x*x)
   for y in range(-ymax,ymax+1):
    zmax=math.isqrt(K*K-x*x-y*y);r=zmax+1;z=np.arange(r,dtype=np.int32);sl=slice(j,j+r)
    self.k[0,sl]=x;self.k[1,sl]=y;self.k[2,sl]=z
    self.q[sl]=x*x+y*y+z*z;self.weight[sl]=2.;self.weight[j]=1.
    self.flat[sl]=((x%n)*n+(y%n))*zdim+z;j+=r
  assert j==m and 3*K<n
  self.rshape=(n,n,zdim);self.pshape=(6,n,n,n);self.tail_threshold=(.8*K)**2
  self.phys=None
 def budget(self):
  # File-backed state/physical storage, one full scalar FFT at a time.
  real=self.n**3*8;spec=self.n*self.n*(self.n//2+1)*16
  modes=self.size;state_bytes=3*modes*16
  # Conservative allowance: input, output, two full-size scratch, retained mode
  # coordinates and two active complex components, plus 1.25 GiB margin.
  ram_required=4*max(real,spec)+modes*(6+8+8+4+32)+int(1.25*GB)
  disk_work=3*state_bytes+6*real
  disk_required=disk_work+3*state_bytes+2*GB
  avail=mem_available();limit=mem_limit()
  usable=min(x for x in (avail,limit) if x is not None) if any(x is not None for x in (avail,limit)) else 0
  free=shutil.disk_usage(self.work).free
  return dict(n=self.n,cut=self.cut,active_modes=modes,state_bytes=state_bytes,
              fft_scalar_bytes=max(real,spec),estimated_RAM_bytes=ram_required,
              available_RAM_bytes=avail,cgroup_limit_bytes=limit,usable_RAM_bytes=usable,
              estimated_disk_work_bytes=disk_work,required_initial_free_disk_bytes=disk_required,
              free_disk_bytes=free,allowed=usable>=ram_required and free>=disk_required)
 def vector(self,name):
  return np.memmap(self.work/(name+".bin"),dtype=np.complex128,mode="w+",shape=(3,self.size))
 def initialize_physical(self):
  if self.phys is None:self.phys=np.memmap(self.work/"physical.bin",dtype=np.float64,mode="w+",shape=self.pshape)
 def chunks(self):
  for j in range(0,self.size,CHUNK):yield slice(j,min(j+CHUNK,self.size))
 def stats(self,u):
  E=Z=ds=td=speed=0.
  for sl in self.chunks():
   spec=np.sum(u[:,sl].real**2+u[:,sl].imag**2,axis=0)
   q=self.q[sl];w=self.weight[sl]
   E+=.5*float(np.sum(spec*w));speed+=float(np.sum(np.sqrt(spec)*w))
   z=q*spec*w;Z+=float(np.sum(z));p=q*z;ds+=float(np.sum(p));td+=float(np.sum(p,where=q>=self.tail_threshold))
  return dict(E=E,Z=Z,D=NU*ds,tail=td/max(ds,1e-300),cfl_speed=speed)
 def diag(self,u,du,st=None):
  st=dict(self.stats(u) if st is None else st);H=ep=div=0.
  for sl in self.chunks():
   ip=np.sum((u[:,sl].conj()*du[:,sl]).real,axis=0)*self.weight[sl]
   ep+=float(np.sum(ip));H+=float(np.sum(ip*self.q[sl]))
   div=max(div,float(np.max(abs(np.sum(u[:,sl]*self.k[:,sl],axis=0)))))
  Z=st["Z"];A=st["D"]/NU;m=A/Z;B=P2=r2=inner=rLr=shifted=f2=0.
  for sl in self.chunks():
   k2=self.q[sl];w=self.weight[sl];uu=u[:,sl];N=du[:,sl]+NU*k2*uu
   absu=np.sum(abs(uu)**2,axis=0)*w;absN=np.sum(abs(N)**2,axis=0)*w;ip=np.sum((uu.conj()*N).real,axis=0)*w
   zz=k2-m;B+=float(np.sum(k2**3*absu));P2+=float(np.sum(k2**2*ip))
   r2+=float(np.sum(k2*zz**2*absu));rLr+=float(np.sum(k2**2*zz**2*absu))
   inner+=float(np.sum(k2*zz*ip));shifted+=float(np.sum(k2*zz**2*ip));f2+=float(np.sum(k2*absN))
  P=H+st["D"];CN=inner/A;V=r2/A;var=B/A-m;net=CN-NU*V;Ap=2*(P2-NU*B);Zp=2*H;mp=2*m*net
  assert abs(V-var)<1e-8*max(1.,abs(V),abs(var))
  assert abs(net-.5*(Ap/A-Zp/Z))<1e-8*max(1.,abs(net))
  mr=rLr/r2 if r2>0 else 0.;U=shifted/A;Vp=2*U-2*NU*rLr/A-(Ap/A)*V
  chi=inner/math.sqrt(f2*r2) if f2*r2>0 else 0.
  return dict(st,P=P,H=H,Jprime=max(H,0.)**2/st["Z"]**3,
              div=div,energy_tangent_residual=ep+NU*st["Z"],A=A,B=B,P2=P2,m=m,mprime=mp,C_N=CN,nuV=NU*V,V=V,Vprime=Vp,net=net,m_r=mr,skew=mr-m,shifted_U=U,rLr=rLr,inner=inner,r2=r2,chi_native=chi,f_native2=f2,zero_r=int(r2==0),A_prime=Ap,Z_prime=Zp)
 def project(self,u):
  for sl in self.chunks():
   k=self.k[:,sl];q=self.q[sl];v=u[:,sl]
   c=np.sum(k*v,axis=0);np.divide(c,q,out=c,where=q>0);c[q==0]=0
   v-=k*c
  return u
 def resource_guard(self):
  scalar=max(self.n**3*8,self.n*self.n*(self.n//2+1)*16)
  free=mem_available();limit=mem_limit();anon=cgroup_anon()
  if limit is not None and anon is not None:
   a=limit-anon;free=a if free is None else min(free,a)
  # File-backed mappings may be reclaimed; anonymous safety margin before FFT.
  if free is None or free<3*scalar+int(.75*GB):
   raise ResourceStop("insufficient measured RAM headroom before scalar FFT")
 def inv_active(self,values,dest):
  # Full scalar FFT only; never construct full vector cube.
  self.resource_guard()
  full=np.zeros(self.rshape,np.complex128)
  for sl in self.chunks():full.reshape(-1)[self.flat[sl]]=values[sl]
  val=fft.irfftn(full,s=(self.n,)*3,axes=(-3,-2,-1),norm="forward",workers=self.workers,overwrite_x=True)
  dest[:]=val;del val,full
  drop(self.phys,flush=True)
 def rhs_overwrite(self,u,other=()):
  self.initialize_physical()
  for a in other:drop(a,flush=True)
  cyc=((1,2),(2,0),(0,1))
  for i in range(3):self.inv_active(u[i],self.phys[i])
  for i,(j,k) in enumerate(cyc):
   comp=np.empty(self.size,complex)
   for sl in self.chunks():comp[sl]=1j*(self.k[j,sl]*u[k,sl]-self.k[k,sl]*u[j,sl])
   self.inv_active(comp,self.phys[3+i]);del comp
  drop(u,flush=True)
  for i,(j,k) in enumerate(cyc):
   self.resource_guard()
   # Real cross product in small slabs, one full scalar transform.
   f=np.empty((self.n,)*3,np.float64)
   slab=max(1,(32*1024**2)//(self.n*self.n*8))
   for x in range(0,self.n,slab):
    sl=slice(x,min(x+slab,self.n))
    np.multiply(self.phys[j,sl],self.phys[3+k,sl],out=f[sl])
    f[sl]-=self.phys[k,sl]*self.phys[3+j,sl]
   drop(self.phys)
   bh=fft.rfftn(f,axes=(-3,-2,-1),norm="forward",workers=self.workers,overwrite_x=True)
   del f
   # Leray(q commutes) applied to total tangent after component assembly.
   assert bh.flags.c_contiguous
   flat=bh.reshape(-1)
   for sl in self.chunks():
    u[i,sl]*=-NU*self.q[sl];u[i,sl]+=flat[self.flat[sl]]
   del flat,bh
   drop(u,flush=True)
  self.project(u);drop(u,flush=True)
  return u
 def rhs_into(self,u,out,other=()):
  np.copyto(out,u);return self.rhs_overwrite(out,(u,)+tuple(other))
 def load(self,anchor,out):
  with np.load(anchor) as a:
   m=int(a["n"]);cut=int(a["cut"]);t=float(a["t"])
   assert self.n>=m and self.cut>=cut and cut==m//3-1 and abs(float(a["nu"])-NU)<1e-25
   out[:]=0
   if "u_active" in a.files:
    assert str(a["layout"].item())==LAYOUT
    src=a["u_active"];assert src.shape==(3,mode_count(cut)) and src.dtype==np.complex128
    j=0
    for sl in self.chunks():
     keep=self.q[sl]<=cut*cut;count=int(np.sum(keep))
     out[:,sl][:,keep]=src[:,j:j+count];j+=count
    assert j==src.shape[1];del src
   else:
    # Parent full Fourier layout. Verify actual source outside retained sphere
    # and copy all active modes exactly in slabs (no projection).
    old=a["u"];assert old.shape==(3,m,m,m) and old.dtype==np.complex128
    for sl in self.chunks():
     keep=self.q[sl]<=cut*cut
     k=self.k[:,sl][:,keep].astype(np.int32)
     out[:,sl][:,keep]=old[:,k[0]%m,k[1]%m,k[2]]
    kf=fft.fftfreq(m,1/m).round().astype(np.int32);kr=np.arange(m//2+1)
    for x in range(m):
     bad=(kf[x]**2+kf[:,None]**2+kr[None,:]**2)>cut*cut
     if np.max(abs(old[:,x,:,:m//2+1][:,bad]),initial=0)>1e-15:
      raise AssertionError("nonzero omitted parent modes")
    del old
  drop(out,flush=True);return t
 def save(self,path,u,t,step):
  drop(u,flush=True);tmp=path.with_suffix(".tmp.npz")
  np.savez_compressed(tmp,u_active=u,layout=np.array(LAYOUT),t=t,step=step,nu=NU,n=self.n,cut=self.cut)
  os.replace(tmp,path)

def reason_for(st,h,cut,gate,cfl,stage):
 if not np.isfinite(list(st.values())).all():return stage+" nonfinite"
 if st["tail"]>gate:return stage+" tail"
 if h*cut*st["cfl_speed"]>cfl:return stage+" CFL cap"
 return None

def run(args):
 out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 anchor=Path(args.anchor);meta=json.loads(anchor.with_suffix(".json").read_text())
 digest=sha(anchor);assert digest==meta["checkpoint_sha256"],"source checkpoint SHA mismatch"
 if args.anchor_sha:assert digest==args.anchor_sha
 g=Compact(args.n,args.work,args.workers);budget=g.budget();atomic_json(out/"resource_preflight.json",budget);print("resource preflight",budget,flush=True)
 if not budget["allowed"]:
  atomic_json(out/"terminal.json",dict(reason="resource preflight",source_anchor_metadata=meta,anchor_sha256=digest,accepted_steps=0,time=meta["row"]["t"],rows=[],n=g.n,cut=g.cut,dt=args.dt,resource=budget,snapshots=[]))
  return
 u=g.vector("u");v=g.vector("v");acc=g.vector("acc");t0=g.load(anchor,u)
 assert abs(t0-meta["row"]["t"])<1e-14
 h=args.dt;T=t0+args.duration;N=round(args.duration/h);assert N>0 and abs(N*h-args.duration)<1e-12
 assert h*NU*g.cut*g.cut<2.5
 try:g.rhs_into(u,v,(acc,))
 except (ResourceStop,MemoryError,OSError) as exc:
  atomic_json(out/"terminal.json",dict(reason="resource/infrastructure before initial tangent",detail=str(exc),source_anchor_metadata=meta,anchor_sha256=digest,accepted_steps=0,time=t0,rows=[],n=g.n,cut=g.cut,dt=args.dt,resource=budget,snapshots=[]))
  return
 st=g.stats(u);d=g.diag(u,v,st)
 for k in ("E","Z","D","H"):assert abs(d[k]-float(meta["row"][k]))<2e-10*max(1.,abs(d[k])),(k,d[k],meta["row"][k])
 Z0=M=d["Z"];E0=d["E"];J=Jr=Cenergy=0.;lastZ=Z0
 rows=[];accepted=[];t=t0;reason="target";reject=None;wall=time.time()
 max_cfl=h*g.cut*d["cfl_speed"];max_stage_tail=d["tail"];fields=[]
 cf=open(out/"trajectory.csv","w",newline="",buffering=1);writer=None
 def save(step,d,why,field=True):
  nonlocal writer
  row=dict(step=step,t=t,**d,J_segment=J,Jr_segment=Jr,M_segment=M,L_segment=float(np.log(M/Z0)),
           energy_integral_segment=Cenergy,energy_balance_error=d["E"]-E0+Cenergy,
           M_history_sampled_lower=max(M,3451.5094279374757),X_history_sampled=max(M,3451.5094279374757)/1348.250064,
           weighted_cost_sampled=max(d['inner'],0.)**2/(4*NU*d['A']*(max(M,3451.5094279374757)/1348.250064)*d['r2']) if d['r2']>0 else 0.,
           H_inv_sampled=NU**4*d['A']/(max(M,3451.5094279374757)**2*d['Z']),
           max_accepted_stage_CFL=max_cfl,max_accepted_stage_tail=max_stage_tail)
  if not rows or rows[-1]["step"]!=step:
   rows.append(row)
   if writer is None:writer=csv.DictWriter(cf,fieldnames=list(row));writer.writeheader()
   writer.writerow(row);cf.flush();os.fsync(cf.fileno())
  if field and step not in fields:
   base=out/f"state_{step:06d}"
   g.save(base.with_suffix(".npz"),u,t,step)
   atomic_json(base.with_suffix(".json"),dict(anchor_sha256=digest,anchor_time=t0,step=step,dt=h,gate=args.gate,reason=why,n=g.n,cut=g.cut,layout=LAYOUT,recordM=M,Z0_segment=Z0,segment_only=True,checkpoint_sha256=sha(base.with_suffix(".npz")),row=row));fields.append(step)
  atomic_json(out/"progress.json",dict(reason=why,rows=rows,accepted_h=accepted,dt=h,anchor_sha256=digest,n=g.n,cut=g.cut,gate=args.gate,target=T,elapsed=time.time()-wall,snapshots=fields))
  print(g.n,h,step,t,"H",d["H"],"tail",d["tail"],"Jseg",J,"reason",why,flush=True)
 save(0,d,"anchor")
 reason=reason_for(st,h,g.cut,args.gate,args.cfl,"anchor") or "target"
 if reason!="target":reject=dict(stage="anchor",t=t0,stats=st)
 for j in range(1,N+1) if reason=="target" else ():
  if args.wall_minutes is not None and time.time()-wall>=args.wall_minutes*60:reason="wall budget";break
  # Keep enough room for final actual checkpoint; scratch already allocated.
  if shutil.disk_usage(out).free<2*u.nbytes+int(1.5*GB):reason="disk guard";break
  trial=[st];np.copyto(acc,v);v*=.5*h;v+=u
  for stage,weight,coef in (("stage2",2.,.5*h),("stage3",2.,h),("stage4",1.,None)):
   ss=g.stats(v);trial.append(ss);why=reason_for(ss,h,g.cut,args.gate,args.cfl,stage)
   if why:reason=why;reject=dict(stage=stage,attempted_step=j,t=t0+j*h,stats=ss);break
   try:g.rhs_overwrite(v,(u,acc))
   except (ResourceStop,MemoryError,OSError) as exc:
    reason="resource/infrastructure during "+stage;reject=dict(stage=stage,attempted_step=j,detail=str(exc),stats=ss);break
   if weight==2.:v*=2.;acc+=v;v*=.5
   else:acc+=v
   if coef is not None:v*=coef;v+=u
  if reason!="target":break
  acc*=h/6;acc+=u
  ss=g.stats(acc);trial.append(ss);why=reason_for(ss,h,g.cut,args.gate,args.cfl,"endpoint")
  if why:reason=why;reject=dict(stage="endpoint",attempted_step=j,t=t0+j*h,stats=ss);break
  if ss["E"]>d["E"]+1e-11*E0:reason="energy increase";reject=dict(stage="endpoint",attempted_step=j,t=t0+j*h,stats=ss);break
  try:g.rhs_into(acc,v,(u,))
  except (ResourceStop,MemoryError,OSError) as exc:
   reason="resource/infrastructure during endpoint tangent";reject=dict(stage="endpoint",attempted_step=j,detail=str(exc),stats=ss);break
  dn=g.diag(acc,v,ss)
  if not np.isfinite(list(dn.values())).all():reason="nonfinite diagnostic";reject=dict(stage="endpoint",attempted_step=j,t=t0+j*h,stats=dn);break
  dJ=h*(d["Jprime"]+dn["Jprime"])/2;J+=dJ
  if dn["Z"]>M:Jr+=dJ*min(1,max(0,(dn["Z"]-M)/max(dn["Z"]-lastZ,1e-300)));M=dn["Z"]
  Cenergy+=NU*h*(d["Z"]+dn["Z"])/2;lastZ=dn["Z"]
  u,acc=acc,u;d=dn;st=ss;t=t0+j*h;accepted.append(h)
  max_cfl=max(max_cfl,max(h*g.cut*x["cfl_speed"] for x in trial));max_stage_tail=max(max_stage_tail,max(x["tail"] for x in trial))
  if j%args.diag_every==0 or j==N:save(j,d,"target" if j==N else "running",field=(j%args.every==0 or j==N))
 step=len(accepted);save(step,d,reason,field=True);cf.close()
 atomic_json(out/"terminal.json",dict(reason=reason,time=t,n=g.n,cut=g.cut,dt=h,accepted_steps=step,accepted_h=accepted,anchor_sha256=digest,anchor_time=t0,
      source_anchor_metadata=meta,rows=rows,elapsed=time.time()-wall,rejected_attempt=reject,gate=args.gate,cfl_cap=args.cfl,snapshots=fields,resource=budget,
      integrals="segment local, trapezoids consistent with predecessor",method="identical spherical Fourier Galerkin RK4, lossless compact complex128 layout and streamed/mapped float64 products"))
 # Scratch files are runner-local disposable work only; never remove archive output.
 drop(g.phys,flush=True);drop(u,flush=True);drop(v,flush=True);drop(acc,flush=True)
 g.phys=None;del u,v,acc;gc.collect()
 for path in Path(args.work).glob("*.bin"):path.unlink()

if __name__=="__main__":
 p=argparse.ArgumentParser()
 p.add_argument("--anchor",required=True);p.add_argument("--anchor-sha")
 p.add_argument("--out",required=True);p.add_argument("--work",required=True);p.add_argument("--n",type=int,required=True)
 p.add_argument("--dt",type=float,required=True);p.add_argument("--duration",type=float,required=True)
 p.add_argument("--every",type=int,required=True);p.add_argument("--diag-every",type=int,required=True)
 p.add_argument("--gate",type=float,default=1e-4);p.add_argument("--cfl",type=float,default=.2)
 p.add_argument("--workers",type=int,default=1);p.add_argument("--wall-minutes",type=float,default=165)
 run(p.parse_args())
