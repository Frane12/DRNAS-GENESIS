#!/usr/bin/env python3
"""Actual centered mean H^-1 r^2 negative-C ledger, all spatial modes.
Npad>5K gives alias-free quintic physical pairings. No evolution/cumulative claim.
"""
import argparse,json,math,os,shutil,gc,time
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
cyc=[(1,2),(2,0),(0,1)]
nu=1e-8
def close(a,b,tol=3e-8,scale=0.):
 assert abs(a-b)<=tol*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def run(args):
 root=Path(args.work);root.mkdir(parents=True,exist_ok=True)
 src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
 assert C.sha(src)==meta["checkpoint_sha256"]==args.sha
 assert abs(row["t"]-args.time)<1e-13
 n=meta["n"];g=C.Compact(n,root/"native",1);u=g.vector("u");g.load(src,u)
 k=g.k;N=args.pad;assert N>5*g.cut and N%2==0
 shape=(N,N,N);rshape=(N,N,N//2+1);real_bytes=8*N**3;spec_bytes=16*math.prod(rshape)
 # Peak mapped disk about 22 real-size equivalents; preserve headroom.
 need=20*real_bytes+4*spec_bytes+g.size*80+2*C.GB
 assert shutil.disk_usage(root).free>=need,(shutil.disk_usage(root).free,need)
 zdim=N//2+1
 flat=np.empty(g.size,np.int64)
 for sl in g.chunks():
  ks=k[:,sl].astype(np.int64)
  flat[sl]=((ks[0]%N)*N+(ks[1]%N))*zdim+ks[2]
 def real(name):
  return np.memmap(root/(name+".bin"),dtype=np.float64,mode="w+",shape=shape)
 def discard(a):
  C.drop(a,flush=False);f=a.filename;del a;os.remove(f)
 def guarded():
  free=C.mem_available();limit=C.mem_limit();anon=C.cgroup_anon()
  if limit is not None and anon is not None:free=min(free,limit-anon)
  assert free is not None and free>3*max(real_bytes,spec_bytes)+int(.65*C.GB),(free,real_bytes,spec_bytes)
 def inv_coeff(coeff,dest):
  guarded();full=np.zeros(rshape,np.complex128)
  for sl in g.chunks():full.reshape(-1)[flat[sl]]=coeff(sl)
  out=fft.irfftn(full,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
  dest[:]=out;del full,out;C.drop(dest,flush=True)
 def om(i,sl):
  j,l=cyc[i];return 1j*(k[j,sl]*u[l,sl]-k[l,sl]*u[j,sl])
 def sm(i,j,sl):
  return .5j*(k[j,sl]*u[i,sl]+k[i,sl]*u[j,sl])
 slab=max(1,(24*1024**2)//(N*N*8))
 def slabs():
  for x in range(0,N,slab):yield slice(x,min(x+slab,N))
 omf=[real("omega"+str(i)) for i in range(3)]
 Sf={(i,j):real(f"S{i}{j}") for i,j in pairs};qf=real("q")
 def S(i,j):return Sf[min(i,j),max(i,j)]
 for i in range(3):inv_coeff(lambda sl,i=i:om(i,sl),omf[i]);print("OMEGA",i,flush=True)
 for i,j in pairs:inv_coeff(lambda sl,i=i,j=j:sm(i,j,sl),Sf[i,j]);print("STRAIN",i,j,flush=True)
 U=2*row["E"];Z=row["Z"];A=row["A"];P=row["P"];Y=row["H"];pe=P/Z;c=Z/U;K=U*A/Z**2
 chi=U*Y/(nu*Z**2);pi=K+chi;d0=U*U/(2*nu**2*Z**3);dH=d0*c;r=U*Z/nu**4
 def spec(name):return np.memmap(root/(name+".bin"),dtype=np.complex128,mode="w+",shape=rshape)
 qspec=[];qzero=[];q_phys=Vphys=Zphys=Pphys=Cmean=0.
 for i in range(3):
  for sl in slabs():
   dst=qf[sl];dst[:]=0.
   w=omf[i][sl]
   for j in range(3):dst+=S(i,j)[sl]*omf[j][sl]
   q_phys+=float(np.sum(dst*dst));Vphys+=float(np.sum((dst-pe*w)**2));Zphys+=float(np.sum(w*w));Pphys+=float(np.sum(dst*w))
  C.drop(qf,flush=True);guarded();bh=fft.rfftn(qf,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
  z=complex(bh[0,0,0]);qzero.append([z.real,z.imag]);assert abs(z)<1e-8*max(1.,abs(P),math.sqrt(Z))
  bh[0,0,0]=0 # only known zero mode q=div(u otimes omega); output residual above
  b=spec("qhat"+str(i));b[:]=bh;del bh;C.drop(b,flush=True);qspec.append(b)
  for sl in g.chunks():
   kk=g.q[sl];wt=g.weight[sl];ww=om(i,sl);qh=b.reshape(-1)[flat[sl]]
   Cmean+=float(np.sum(np.divide(wt*np.real(qh*np.conj(ww)),kk,out=np.zeros_like(kk),where=kk>0)))
  C.drop(b);print("QHAT",i,flush=True)
 vol=N**3;q_phys/=vol;Vphys/=vol;Zphys/=vol;Pphys/=vol
 close(Zphys,Z);close(Pphys,P);close(q_phys,Vphys+pe**2*Z)
 del dst,w;discard(qf);del qf;gc.collect()
 a=Cmean/U;x=Cmean/(nu*Z);y=max(0.,-x);delta=x-pi;beta=a-pe
 kf=fft.fftfreq(N,1/N);kr=fft.rfftfreq(N,1/N)
 wz=np.full(len(kr),2.);wz[0]=wz[-1]=1.
 M=D=Qnorm=0.;HG=0.
 for i,b in enumerate(qspec):
  for sl in slabs():
   kk=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2;qb=np.abs(b[sl])**2*wz
   Qnorm+=float(np.sum(np.divide(qb,kk,out=np.zeros_like(kk),where=kk>0)))
  for sl in g.chunks():
   omhat=om(i,sl);b.reshape(-1)[flat[sl]]-=a*omhat
   kk=g.q[sl];wt=g.weight[sl]
   HG+=float(np.sum(np.divide(wt*np.real(b.reshape(-1)[flat[sl]]*np.conj(omhat)),kk,out=np.zeros_like(kk),where=kk>0)))
  C.drop(b,flush=True)
  for sl in slabs():
   kk=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2;hb=np.abs(b[sl])**2*wz
   D+=float(np.sum(hb));M+=float(np.sum(np.divide(hb,kk,out=np.zeros_like(kk),where=kk>0)))
  C.drop(b)
 eta=dH*M;zeta=d0*Vphys;Dnorm=d0*D;Lactual=dH*Qnorm
 close(HG,0.,scale=math.sqrt(M*U));close(Dnorm,zeta+delta**2/2);close(Lactual,eta+x*x/2)
 assert delta**2<=2*(K-1)*eta*(1+1e-8)
 print("CENTERED_SIGNED_C",Cmean,x,y,eta,zeta,flush=True)
 # Dense potential and derivative evaluation from full q-a omega output.
 def dense_inverse(b,dest,d=None):
  guarded();full=np.empty(rshape,np.complex128)
  for sl in slabs():
   ks=[kf[sl,None,None],kf[None,:,None],kr[None,None,:]]
   den=ks[0]**2+ks[1]**2+ks[2]**2
   mul=1. if d is None else 1j*ks[d]
   full[sl]=np.divide(mul*b[sl],den,out=np.zeros_like(b[sl]),where=den>0)
  val=fft.irfftn(full,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True)
  dest[:]=val;del val,full;C.drop(dest,flush=True)
 phi=[real("phi"+str(i)) for i in range(3)];zfield=[real("z"+str(i)) for i in range(3)]
 for i in range(3):
  dense_inverse(qspec[i],phi[i])
  inv_coeff(lambda sl,i=i:np.divide(om(i,sl),g.q[sl],out=np.zeros(g.q[sl].shape,np.complex128),where=g.q[sl]>0),zfield[i])
  print("POTENTIAL",i,flush=True)
 # Pressure Hessian from the exact full Poisson law.
 source=real("pressure_src")
 for sl in slabs():
  ss=source[sl];ss[:]=0.
  for i,j in pairs:
   f=S(i,j)[sl];ss+=(1 if i==j else 2)*f*f
  for i in range(3):
   f=omf[i][sl];ss-=.5*f*f
 C.drop(source,flush=True);guarded()
 bh=fft.rfftn(source,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
 mean_src=complex(bh[0,0,0]);assert abs(mean_src)<1e-8*max(1.,Z)
 pressure_spec=spec("pressure_spec")
 for sl in slabs():
  den=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2
  pressure_spec[sl]=np.divide(bh[sl],den,out=np.zeros_like(bh[sl]),where=den>0)
 del bh,ss;C.drop(pressure_spec,flush=True);discard(source);del source;gc.collect()
 Hp=real("Hp");pphi=pz=ppair=0.
 for i,j in pairs:
  guarded();full=np.empty(rshape,np.complex128)
  for sl in slabs():
   ks=[kf[sl,None,None],kf[None,:,None],kr[None,None,:]]
   full[sl]=-ks[i]*ks[j]*pressure_spec[sl]
  val=fft.irfftn(full,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True);Hp[:]=val;del val,full
  C.drop(Hp,flush=True)
  for sl in slabs():
   hp=Hp[sl]
   for l,m in ((i,j),) if i==j else ((i,j),(j,i)):
    h=hp*omf[m][sl]
    pp=phi[l][sl];zz=zfield[l][sl]
    pphi+=float(np.sum(pp*h));pz+=float(np.sum(zz*h));ppair+=float(np.sum((pp-2*nu*c*y*zz)*h))
  C.drop(Hp);print("PRESSURE_HESSIAN",i,j,flush=True)
 del hp;discard(Hp);discard(pressure_spec);del Hp,pressure_spec;gc.collect()
 pphi/=vol;pz/=vol;ppair/=vol;close(ppair,pphi-2*nu*c*y*pz,scale=abs(pphi)+2*nu*c*y*abs(pz))
 # Mixed J=Σ_d (∂_d S)(∂_d ω), exactly div Fmixed/(2ν).
 # Integrating by parts with full periodic field yields H:F=-φ:(Hpω+2νJ).
 jphi=jz=jpair=gradw2=0.
 Of=[real("domega"+str(i)) for i in range(3)];Dsf=real("dS")
 for d in range(3):
  for i in range(3):
   inv_coeff(lambda sl,i=i,d=d:1j*k[d,sl]*om(i,sl),Of[i])
  for sl in slabs():
   for i in range(3):gradw2+=float(np.sum(Of[i][sl]**2))
  for i,j in pairs:
   inv_coeff(lambda sl,i=i,j=j,d=d:1j*k[d,sl]*sm(i,j,sl),Dsf)
   for sl in slabs():
    ds=Dsf[sl]
    for l,m in ((i,j),) if i==j else ((i,j),(j,i)):
     term=ds*Of[m][sl];pp=phi[l][sl];zz=zfield[l][sl]
     jphi+=float(np.sum(pp*term));jz+=float(np.sum(zz*term));jpair+=float(np.sum((pp-2*nu*c*y*zz)*term))
  print("MIXED_DIRECTION",d,flush=True)
 del ds,pp,zz,term
 for arr in [*Of,Dsf,*phi,*zfield,*omf]:discard(arr)
 del arr,Of,Dsf,phi,zfield,omf;gc.collect()
 jphi/=vol;jz/=vol;jpair/=vol;gradw2/=vol;close(gradw2,A);close(jpair,jphi-2*nu*c*y*jz,scale=abs(jphi)+2*nu*c*y*abs(jz))
 Hpress=-pphi;Gpress=-pz;Hmix=-2*nu*jphi;Gmix=-2*nu*jz;HF=Hpress+Hmix;GF=Gpress+Gmix
 Fpair=-ppair-2*nu*jpair;close(Fpair,HF-2*nu*c*y*GF,scale=abs(HF)+2*nu*c*y*abs(GF))
 # Unprojected full strain commutators. H and G are row gradients (∂_j φ_i),
 # and H⊥G globally, so no additional F projection or shell resetting.
 HH=GG=HGphys=HSH=GSH=0.
 Hrow=[real("Hrow"+str(j)) for j in range(3)]
 Grow=[real("Grow"+str(j)) for j in range(3)]
 for i in range(3):
  for j in range(3):
   dense_inverse(qspec[i],Hrow[j],d=j)
   inv_coeff(lambda sl,i=i,j=j:np.divide(1j*k[j,sl]*om(i,sl),g.q[sl],out=np.zeros(g.q[sl].shape,np.complex128),where=g.q[sl]>0),Grow[j])
  for sl in slabs():
   for j in range(3):
    hj=Hrow[j][sl];gj=Grow[j][sl]
    HH+=float(np.sum(hj*hj));GG+=float(np.sum(gj*gj));HGphys+=float(np.sum(hj*gj))
    for k0 in range(3):
     sjk=S(j,k0)[sl];hk=Hrow[k0][sl]
     HSH+=float(np.sum(hj*sjk*hk));GSH+=float(np.sum(gj*sjk*hk))
  print("STRAIN_COMMUTATOR_ROW",i,flush=True)
 HH/=vol;GG/=vol;HGphys/=vol;HSH/=vol;GSH/=vol
 close(HH,M);close(GG,U);close(HGphys,HG,scale=math.sqrt(M*U))
 if x<0:R2=(3+y)*eta+zeta+(pi-y)**2/2+2*y*y-y**3
 else:R2=(3+x)*eta+zeta+(x-pi)**2/2
 Fnormal=d0/nu*Fpair;HSHnormal=d0/nu*HSH;mean_comm=-4*y*dH*GSH
 RHS=Fnormal+HSHnormal+mean_comm
 R2_effective=R2-mean_comm
 out=dict(scope="Exact untruncated spatial NS contractions evaluated floating on actual native periodic polynomial. No positive-time continuum or cumulative certificate; only one physical terminal snapshot per lane. No extra dissipation and no reset.",
  sha256=args.sha,t=row["t"],n=n,cut=g.cut,padded_N=N,qzero=qzero,mean_pressure_source=[mean_src.real,mean_src.imag],
  U=U,Z=Z,A=A,P=P,Y=Y,c=c,K=K,chi=chi,pi=pi,r_product= r,C=Cmean,a=a,x=x,y=y,delta=delta,beta=beta,
  eta=eta,zeta=zeta,Dnorm=Dnorm,mu_H_over_c=Dnorm/eta,Lactual=Lactual,delta_Gram_saturation=delta**2/(2*(K-1)*eta),eta_minus_y_squared=eta-y*y,y_eta=y*eta,y_cubed=y**3,HG_spectral=HG,HG_physical=HGphys,
  H_pressure=Hpress,G_pressure=Gpress,H_mixed=Hmix,G_mixed=Gmix,H_F=HF,G_F=GF,pair_H_minus_2nucyG_F=Fpair,HSH=HSH,GSH=GSH,
  R2=R2,R2_effective_including_mean_commutator=R2_effective,normalized_F_source=Fnormal,normalized_HSH=HSHnormal,normalized_mean_commutator=mean_comm,
  normalized_full_RHS=RHS,normalized_net_growth=RHS-R2,Theta2=r*r*eta,Theta2_s_instantaneous=r*r*(RHS-R2),negative_C_active=x<0,
  time_integrated_deficit=None,time_integrated_deficit_status="Not measured: terminal instantaneous field only, no cumulative interpolation of missing full forcing.")
 Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_NEGATIVE_C_R2_SNAPSHOT",json.dumps(out),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--time",type=float,required=True);p.add_argument("--pad",type=int,required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True)
 run(p.parse_args())
