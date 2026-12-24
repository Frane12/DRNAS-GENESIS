#!/usr/bin/env python3
"""Read-only, full quadratic Fourier/helical energy-transfer audit.
Normalized T^3, E=.5||u||²; all retained input triads, no new DNS.
Pad strictly beyond 4*max-axis, complete quadratic spectrum without alias.
"""
from pathlib import Path
import argparse,csv,hashlib,json,math,os,tempfile,gc
import numpy as np
from scipy import fft
AX=(-3,-2,-1)
WORKERS=int(os.environ.get("FFT_WORKERS","2"))
def sha(p):
 h=hashlib.sha256()
 with open(p,"rb")as f:
  for b in iter(lambda:f.read(2**20),b""):h.update(b)
 return h.hexdigest()
def atom(p,d):
 p=Path(p);tmp=p.with_suffix(".tmp");tmp.write_text(json.dumps(d,indent=2));tmp.replace(p)
def wave(n):
 f=np.rint(fft.fftfreq(n)*n).astype(np.int32);r=np.rint(fft.rfftfreq(n)*n).astype(np.int32)
 return f[:,None,None],f[None,:,None],r[None,None,:]
def wts(n):
 w=np.ones(n//2+1);w[1:]=2
 if n%2==0:w[-1]=1
 return w[None,None,:]
def cprod(a,b):return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
def curl(U,k):return 1j*cprod(k,U)
def project(U,k,q):
 d=sum(k[i]*U[i]for i in range(3));np.divide(d,q,out=d,where=q>0);d[q==0]=0
 for i in range(3):U[i]-=k[i]*d
 return U
def mode_pair(a,b,n):return wts(n)*sum(np.real(a[i].conj()*b[i])for i in range(3))
def specnorm(a,n):return float(sum(np.sum(wts(n)*abs(x)**2)for x in a))
def read_field(path,kind):
 with np.load(path,allow_pickle=False)as f:
  n=int(f["n"]);cut=int(f["cut"]);t=float(f["t"]);nu=float(f["nu"])
  U=f["half"] if "half" in f else f["u"][...,:n//2+1].copy()
 assert U.shape==(3,n,n,n//2+1) and np.isfinite(U).all()
 k=wave(n);q=sum(x*x for x in k)
 axis=n//2-1 if kind=="rectangular" and n%2==0 else n//2 if kind=="rectangular" else cut
 mask=np.broadcast_to((abs(k[0])<=axis)&(abs(k[1])<=axis)&(k[2]<=axis),q.shape)
 if kind=="spherical":mask=mask&(q<=cut**2)
 removed=float(sum(np.sum(wts(n)*abs(v)**2*(~mask))for v in U))
 assert max(np.max(abs(v[~mask]),initial=0)for v in U)<1e-13
 U*=mask
 orig=specnorm(U,n);divmax=float(np.max(abs(sum(k[i]*U[i]for i in range(3)))))
 assert divmax<1e-8*max(1.,math.sqrt(orig)),divmax
 old=U.copy();project(U,k,q);correction=math.sqrt(specnorm(U-old,n)/max(orig,1e-300));del old
 assert correction<1e-10
 return U,dict(n=n,cut=cut,t=t,nu=nu,kind=kind,axis=axis,declared_support_removed_norm2=removed,projection_relative_L2=correction,preprojection_divmax=divmax)
def audit(U,meta,work=None,return_arrays=False):
 n=meta["n"];axis=meta["axis"];k=wave(n);q=sum(x*x for x in k)
 mask=(q<=meta["cut"]**2)if meta["kind"]=="spherical" else np.broadcast_to((abs(k[0])<=axis)&(abs(k[1])<=axis)&(k[2]<=axis),q.shape)
 U=U.copy();assert np.max(abs(U[:,~mask]),initial=0)<1e-13
 om=curl(U,k);kap=np.sqrt(q);ik=np.divide(1.,kap,out=np.zeros_like(kap),where=kap>0)
 up=.5*(U+om*ik);um=.5*(U-om*ik)
 # Mean velocity is neutral, curl zero; assign it wholly to plus for decomposition.
 up[:,0,0,0]=U[:,0,0,0];um[:,0,0,0]=0
 sp=(up,um);ov=(curl(up,k),curl(um,k))
 sumerr=math.sqrt(specnorm(up+um-U,n)/max(specnorm(U,n),1e-300))
 eigenerr=math.sqrt((specnorm(ov[0]-kap*up,n)+specnorm(ov[1]+kap*um,n))/max(specnorm(om,n),1e-300))
 assert sumerr<1e-12 and eigenerr<1e-12
 m=fft.next_fast_len(4*axis+1)
 while m%2 or m<n:m=fft.next_fast_len(m+1)
 assert m>4*axis
 kp=wave(m);qp=sum(x*x for x in kp)
 f=np.rint(fft.fftfreq(n)*n).astype(int);idx=f%m;z=np.arange(n//2+1)
 ix=np.ix_(idx,idx,z)
 def pad(v):
  a=np.zeros((m,m,m//2+1),complex);a[ix]=v;return a
 def iv(v):return fft.irfftn(v,s=(m,m,m),axes=AX,norm="forward",workers=WORKERS)
 def fw(v):return fft.rfftn(v,axes=AX,norm="forward",workers=WORKERS)
 def alloc(name,shape,dtype=float):
  return np.empty(shape,dtype=dtype)if work is None else np.memmap(Path(work)/name,mode="w+",shape=shape,dtype=dtype)
 # 12 real component arrays streamed to disk; no new solver.
 phys=alloc("physical",(2,2,3,m,m,m))
 for s in range(2):
  for j in range(3):
   phys[0,s,j]=iv(pad(sp[s][j]));phys[1,s,j]=iv(pad(ov[s][j]))
 if hasattr(phys,"flush"):phys.flush()
 raw=alloc("raw",(3,m,m,m//2+1),complex)
 def conv(s,t):
  # s,t=None computes the direct full product independently of channel FFT sum.
  for i in range(3):
   j=(i+1)%3;l=(i+2)%3
   if s is None:
    a=(phys[0,0,j]+phys[0,1,j])*(phys[1,0,l]+phys[1,1,l])
    a-=(phys[0,0,l]+phys[0,1,l])*(phys[1,0,j]+phys[1,1,j])
   else:
    a=phys[0,s,j]*phys[1,t,l];a-=phys[0,s,l]*phys[1,t,j]
   raw[i]=fw(a);del a
  raw_energy=specnorm(raw,m);project(raw,kp,qp)
  prj_energy=specnorm(raw,m);divmax=float(np.max(abs(sum(kp[i]*raw[i]for i in range(3)))))
  out=np.stack([a[ix]for a in raw]);native_energy=specnorm(out,n)
  return out,dict(raw_norm2=raw_energy,projected_full_quadratic_norm2=prj_energy,native_box_output_norm2=native_energy,full_projection_divmax=divmax)
 b,bd=conv(None,None)
 direct=mode_pair(U,b,n);hel=2*mode_pair(om,b,n)
 qmax=int(np.max(q[mask]));qq=q[mask].ravel()
 def binv(x):return np.bincount(qq,weights=x[mask].ravel(),minlength=qmax+1)
 T=binv(direct);H=binv(hel)
 Es=binv(.5*mode_pair(U,U,n));Zs=binv(mode_pair(om,om,n))
 assert np.sum(abs(direct[~mask]))<1e-10*max(1.,np.sum(abs(direct)))
 channels={};channelstats={};bsum=np.zeros_like(b);modesum=np.zeros_like(direct);helsum=np.zeros_like(hel)
 labels=("p","m")
 if return_arrays:arrays={}
 for s in range(2):
  for t in range(2):
   bc,stats=conv(s,t);ch=labels[s]+labels[t];bsum+=bc;channelstats[ch]=stats
   for r in range(2):
    key=labels[r]+"_"+ch;tr=mode_pair(sp[r],bc,n);he=2*mode_pair(ov[r],bc,n)
    modesum+=tr;helsum+=he;channels["T_"+key]=binv(tr);channels["helicity_"+key]=binv(he)
    if return_arrays:arrays["T_"+key]=tr
   if return_arrays:arrays["b_"+ch]=bc.copy()
   del bc
 berror=math.sqrt(specnorm(bsum-b,n)/max(specnorm(b,n),1e-300))
 modeerror=float(np.sum(abs(modesum-direct))/max(np.sum(abs(direct)),1e-300))
 hel_reference=2*math.sqrt(specnorm(om,n)*specnorm(b,n))
 hel_error_raw=float(np.sum(abs(helsum-hel)))
 helerror=hel_error_raw/max(hel_reference,np.sum(abs(hel)),1e-300)
 scale=max(np.sum(abs(direct)),1e-300);hscale=max(hel_reference,np.sum(abs(hel)),1e-300)
 eres=float(np.sum(direct))/scale;hres=float(np.sum(hel))/hscale
 assert berror<2e-10 and modeerror<2e-10 and helerror<2e-10,(berror,modeerror,helerror)
 assert abs(eres)<2e-10 and abs(hres)<2e-10,(eres,hres)
 E=float(Es.sum());Z=float(Zs.sum());P=float(np.dot(np.arange(len(T)),T));D=meta["nu"]*float(np.dot(np.arange(len(Zs)),Zs))
 # T(k)=Re(u* b), so P=Σ|k|² T, H=P-D. Flux positive toward high frequencies.
 def flux(t):return np.cumsum(t[::-1])[::-1]-t
 fluxT=flux(T);fluxH=flux(H)
 flux_balance=float(np.max(abs(fluxT+np.cumsum(T)))/max(np.sum(abs(T)),1e-300))
 assert flux_balance<2e-10
 p=np.maximum(T,0);neg=np.maximum(-T,0);levels=np.arange(len(T))
 meanp=float(np.dot(levels,p)/max(p.sum(),1e-300));meann=float(np.dot(levels,neg)/max(neg.sum(),1e-300))
 curves=dict(k2=levels,E_shell=Es,Z_shell=Zs,T=T,helicity_injection=H,flux_high=fluxT,helicity_flux_high=fluxH,
    **channels,**{"flux_"+k:flux(v)for k,v in channels.items()})
 summary=dict(**meta,padded_n=m,pad_guard="strict >4 native axis, complete quadratic output, no additional cut",
     E=E,Z=Z,P=P,D=D,H=P-D,total_nonlinear_energy=float(T.sum()),total_nonlinear_helicity=float(H.sum()),
     normalized_energy_residual=eres,normalized_helicity_residual=hres,per_mode_channel_energy_relative=modeerror,per_mode_channel_helicity_relative=helerror,
     helicity_absolute_scale=hel_reference,helicity_mode_error_raw=hel_error_raw,signed_helicity_mode_L1=float(np.sum(abs(hel))),
     projected_b_channel_rel_L2=berror,helical_decomp_rel_L2=sumerr,helical_curl_eigen_rel=eigenerr,flux_balance_relative=flux_balance,
     max_positive_flux=float(np.max(fluxT)),max_positive_flux_k2=int(np.argmax(fluxT)),min_flux=float(np.min(fluxT)),min_flux_k2=int(np.argmin(fluxT)),
     net_positive_shell_transfer=float(p.sum()),net_negative_shell_transfer_magnitude=float(neg.sum()),positive_transfer_mean_k2=meanp,negative_transfer_mean_k2=meann,
     log_square_transfer=float(np.dot(np.log1p(levels)**2,T)),channel_global={k:float(v.sum())for k,v in channels.items()},
     channel_enstrophy_transfer={k:float(np.dot(levels,v))for k,v in channels.items()if k.startswith("T_")},direct_b=bd,channels=channelstats,
     scope="full projected quadratic output; all receiving native velocity modes and helical input pairs; output modes outside native velocity support have zero instantaneous energy pairing")
 del raw,phys;gc.collect()
 if return_arrays:return summary,curves,b,arrays
 return summary,curves
def write_field(path,meta,out,tag,work):
 U,m=read_field(path,meta.pop("kind"));m.update(meta,sha256=sha(path),tag=tag)
 with tempfile.TemporaryDirectory(dir=work)as w:
  d,c=audit(U,m,w)
 del U
 atom(out/(tag+".json"),d)
 with open(out/(tag+"-shells.csv"),"w")as f:
  writer=csv.writer(f);writer.writerow(c.keys());writer.writerows(zip(*(v.tolist()for v in c.values())))
 print("TRANSFER",json.dumps({k:d[k]for k in ("tag","t","E","Z","P","D","H","normalized_energy_residual","normalized_helicity_residual","projected_b_channel_rel_L2","max_positive_flux","max_positive_flux_k2","min_flux","positive_transfer_mean_k2","negative_transfer_mean_k2","log_square_transfer")}),flush=True)
 return d

def smoke():
 n=12;axis=2;k=wave(n);q=sum(x*x for x in k);f=np.rint(fft.fftfreq(n)*n).astype(int);rng=np.random.default_rng(42)
 u=rng.normal(size=(3,n,n,n));U=fft.rfftn(u,axes=AX,norm="forward");U*=q<=axis**2;project(U,k,q)
 U[:,0,0,0]=0
 meta=dict(n=n,cut=axis,axis=axis,t=0.,nu=.01,kind="spherical")
 d,c,b,a=audit(U,meta,return_arrays=True)
 # Independent direct Fourier convolution over complete signed integer mode list.
 full=fft.fftn(fft.irfftn(U,s=(n,n,n),axes=AX,norm="forward"),axes=AX,norm="forward")
 coeff={}
 for i,x in enumerate(f):
  for j,y in enumerate(f):
   for l,z in enumerate(f):
    if x*x+y*y+z*z<=axis**2:coeff[(x,y,z)]=full[:,i,j,l]
 raw={}
 for p,v in coeff.items():
  for q,w in coeff.items():
   r=tuple(x+y for x,y in zip(p,q));raw[r]=raw.get(r,np.zeros(3,complex))+np.cross(v,1j*np.cross(q,w))
 err=0.;bs=0.
 for r,v in raw.items():
  if r[2]<0:continue
  rr=np.dot(r,r)
  if rr:v=v-np.array(r)*np.dot(r,v)/rr
  z=b[:,r[0]%n,r[1]%n,r[2]]
  err+=sum(abs(v-z)**2);bs+=sum(abs(v)**2)
 assert math.sqrt(err/max(bs,1e-300))<1e-12
 print("smoke",d["normalized_energy_residual"],d["normalized_helicity_residual"],d["projected_b_channel_rel_L2"],"direct discrete convolution rel",math.sqrt(err/bs))

def native_records(folder,batch):
 paths=list(Path(folder).rglob("terminal.json"));assert len(paths)==1
 term=json.loads(paths[0].read_text());root=paths[0].parent
 assert term["n"]==224 and len(term["rows"])==9 and term["accepted_steps"]==len(term["accepted_h"])
 records=[]
 for row in term["rows"]:
  p=root/("state_%06d.npz"%row["step"]);m=json.loads(p.with_suffix(".json").read_text())
  assert m["row"]==row and m["anchor_sha256"]==term["anchor_sha256"] and sha(p)==m["checkpoint_sha256"]
  records.append((p,row,m))
 assert len({m["checkpoint_sha256"]for _,_,m in records})==9
 return records[batch*3:(batch+1)*3]
def mac_records(folder):
 p=list(Path(folder).rglob("summary.json"));assert len(p)==1;root=p[0].parent
 manifest=json.loads((root/"SHA256.json").read_text())
 def verify(p):
  assert sha(p)==manifest[p.name];return p
 for name in ("summary.json","diagnostics.csv","native_steps.csv"):verify(root/name)
 summ=json.loads(p[0].read_text());assert summ["status"]=="complete" and abs(summ["t"]-8)<1e-8
 with open(root/"native_steps.csv")as f:native=list(csv.DictReader(f))
 with open(root/"diagnostics.csv")as f:diag=list(csv.DictReader(f))
 deep=[r for r in diag if (root/("field_%06d.npz"%int(r["step"]))).is_file()]
 bystep={int(r["step"]):r for r in native}
 selected={}
 for t in (3.5,5.5,6.0):
  r=min(deep,key=lambda r:abs(float(r["t"])-t));selected[root/("field_%06d.npz"%int(r["step"]))]="matched half-second target"
 brackets=[(a,b)for a,b in zip(native,native[1:])if float(a["H_MAC"])>0>=float(b["H_MAC"])]
 if brackets:
  a,b=min(brackets,key=lambda x:abs(float(x[1]["t"])-5))
  p=root/("crossing_left_%06d.npz"%int(a["step"]));same=root/("field_%06d.npz"%int(a["step"]))
  selected[same if same.is_file()else p]="actual native crossing left"
  selected[root/("field_%06d.npz"%int(b["step"]))]="actual native crossing right"
 result=[]
 for path,reason in sorted(selected.items(),key=lambda x:int(x[0].stem.split("_")[-1])):
  verify(path);step=int(path.stem.split("_")[-1]);nr=bystep[step]
  with np.load(path,allow_pickle=False)as f:
   faces=f["u_faces"];p=f["p_MAC"];U=f["u"];n=int(f["n"]);t=float(f["t"])
  from tg_mac import MAC,align_project
  g=MAC(n,2);tan=g.tangent(faces);native_replay=g.native(faces,tan)
  assert np.max(abs(tan[1]-p))<1e-9*max(1.,np.max(abs(p)))
  aligned=align_project(g,faces,p)[3];recon=float(np.linalg.norm(U-aligned)/max(np.linalg.norm(aligned),1e-300));assert recon<1e-12
  for key in ("E_MAC","Z_MAC","P_MAC","D_MAC","H_MAC"):assert abs(native_replay[key]-float(nr[key]))<1e-9*max(1.,abs(float(nr[key])))
  assert abs(t-float(nr["t"]))<1e-10
  result.append((path,nr,dict(selected_reason=reason,native_pressure_replay_max=float(np.max(abs(tan[1]-p))),alignment_reproduction_rel_L2=recon)))
  del faces,p,U,tan,aligned
 return result
def compare(d,row):
 for k in ("E","Z","P","D","H"):assert abs(d[k]-float(row[k]))<1e-8*max(1.,abs(float(row[k]))),(k,d[k],row[k])
def main():
 p=argparse.ArgumentParser();p.add_argument("--lane",choices=("n224-primary","n224-half","n192","mac64-base","mac64-half","mac96-base","mac96-half"));p.add_argument("--batch",type=int,default=0);p.add_argument("--input",default="input");p.add_argument("--out",required=True);p.add_argument("--workdir",default=".");p.add_argument("--smoke",action="store_true");a=p.parse_args()
 if a.smoke:smoke();return
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True);results=[]
 if a.lane.startswith("n224"):
  for path,row,m in native_records(a.input,a.batch):
   tag=a.lane+"-step%06d"%row["step"]
   d=write_field(path,dict(kind="spherical",lane=a.lane,native_row=row,native_checkpoint_sha256=m["checkpoint_sha256"],artifact_id=17788715475 if a.lane.endswith("primary")else 17789431338),out,tag,a.workdir)
   compare(d,row);results.append(d)
 elif a.lane=="n192":
  from archive_signed_runner import N192,compact
  for tag,source,digest in N192:
   path=Path(a.workdir)/(tag+".npz");m=compact(source,path,digest)
   d=write_field(path,dict(kind="spherical",lane=a.lane,native_row=m["row"],original_checkpoint_sha256=m["checkpoint_sha256"],compact_sha256=digest),out,tag,a.workdir)
   compare(d,m["row"]);results.append(d);path.unlink()
 else:
  aid={"mac64-base":17790855905,"mac64-half":17788799435,"mac96-base":17789918481,"mac96-half":17794719193}[a.lane]
  for path,row,extra in mac_records(a.input):
   d=write_field(path,dict(kind="rectangular",lane=a.lane,native_discrete_row=row,artifact_id=aid,**extra),out,a.lane+"-"+path.stem,a.workdir)
   results.append(d)
 atom(out/"summary.json",results)
def aggregate(folder,out):
 # Actual snapshot quadrature only, not a time-continuous or certified estimate.
 out=Path(out);out.mkdir(parents=True,exist_ok=True);groups={}
 for p in Path(folder).rglob("summary.json"):
  for d in json.loads(p.read_text()):
   if d.get("tag") is None:continue
   groups.setdefault(d["lane"],[]).append((d,p.parent/(d["tag"]+"-shells.csv")))
 result={}
 for lane,ds in groups.items():
  ds.sort(key=lambda x:x[0]["t"]);ts=[d["t"]for d,_ in ds]
  if lane=="n192":
   result[lane]=dict(count=len(ds),scope="separate compact instantaneous fields; primary and half gate are not one time history",source_fields=[dict(t=d["t"],sha256=d["sha256"],H=d["H"],P=d["P"],max_positive_flux=d["max_positive_flux"],min_flux=d["min_flux"])for d,_ in ds]);continue
  assert len(set(ts))==len(ts)
  def read(p):
   with open(p)as f:r=list(csv.DictReader(f))
   return np.array([float(x["flux_high"])for x in r]),np.array([float(x["T"])for x in r])
  maxlen=max(len(read(p)[0])for _,p in ds);X=[];Y=[]
  for _,p in ds:
   x,y=read(p);X.append(np.pad(x,(0,maxlen-len(x))));Y.append(np.pad(y,(0,maxlen-len(y))))
  X=np.array(X);Y=np.array(Y);dt=np.diff(ts)
  integ=np.sum(.5*(X[:-1]+X[1:])*dt[:,None],axis=0);net=np.sum(.5*(Y[:-1]+Y[1:])*dt[:,None],axis=0)
  with open(out/(lane+"-sampled-time-integral.csv"),"w")as f:
   w=csv.writer(f);w.writerow(["k2","trapezoid_signed_flux","trapezoid_signed_shell_transfer"]);w.writerows(zip(range(maxlen),integ,net))
  result[lane]=dict(count=len(ds),times=ts,source_fields=[dict(t=d["t"],sha256=d["sha256"],H=d["H"],P=d["P"],max_positive_flux=d["max_positive_flux"],min_flux=d["min_flux"])for d,_ in ds],trapezoid_flux_max=float(np.max(integ)),trapezoid_flux_min=float(np.min(integ)),scope="signed trapezoidal quadrature between actual saved fields; no extrapolation; N192 compact selection mixes lanes and is not one physical time history"if lane=="n192"else"same lane sampled trapezoid, no extrapolation")
  if lane=="n192":
   # Compact files include primary/half gates; the preceding quadrature is NOT a valid
   # same-trajectory history. Remove it; keep only separate instantaneous values.
   (out/(lane+"-sampled-time-integral.csv")).unlink();result[lane].pop("trapezoid_flux_max");result[lane].pop("trapezoid_flux_min")
 atom(out/"summary.json",result)
if __name__=="__main__":
 if len(os.sys.argv)>1 and os.sys.argv[1]=="aggregate":aggregate(os.sys.argv[2],os.sys.argv[3])
 else:main()
