#!/usr/bin/env python3
"""Read-only untruncated spatial NS stretching ledger on one actual native snapshot.
Uniform padded trapezoid is alias-free for every integrand, including pressure
quintics, since Npad > 5*native_cut.  Never evolves or changes the actual field.
Full complex128 coefficients, float64 FFT and slab reductions, no rounding certificate.
"""
import argparse,json,math,os,shutil,gc,time
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
cyc=[(1,2),(2,0),(0,1)]
nu=1e-8
def close(a,b,tol=3e-8):
 assert abs(a-b)<=tol*max(1.,abs(a),abs(b)),(a,b)
def run(args):
 root=Path(args.work);root.mkdir(parents=True,exist_ok=True)
 src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
 assert C.sha(src)==meta["checkpoint_sha256"]==args.sha
 assert abs(row["t"]-args.time)<1e-13
 n=meta["n"];g=C.Compact(n,root/"native",1);u=g.vector("u");g.load(src,u)
 k=g.k;N=args.pad;assert N>5*g.cut and N%2==0
 shape=(N,N,N);rshape=(N,N,N//2+1);real_bytes=8*N**3;spec_bytes=16*math.prod(rshape)
 # Peak mapped disk <=19 real scalars + pressure spectrum; require headroom.
 need=20*real_bytes+2*spec_bytes+g.size*80+2*C.GB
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
 Sf={(i,j):real(f"S{i}{j}") for i,j in pairs};qf=[real("q"+str(i)) for i in range(3)]
 def S(i,j):return Sf[min(i,j),max(i,j)]
 for i in range(3):
  inv_coeff(lambda sl,i=i:om(i,sl),omf[i]);print("OMEGA",i,flush=True)
 for i,j in pairs:
  inv_coeff(lambda sl,i=i,j=j:sm(i,j,sl),Sf[i,j]);print("STRAIN",i,j,flush=True)
 Z=P=Q2=V=0.;pe=row["P"]/row["Z"];U=2*row["E"];Z0=row["Z"];A=row["A"];Y=row["H"]
 # Physical q, full (not Galerkin truncated). Unit torus-volume average.
 for sl in slabs():
  for i in range(3):
   q=qf[i][sl];q[:]=0.
   for j in range(3):q+=S(i,j)[sl]*omf[j][sl]
   w=omf[i][sl];Z+=float(np.sum(w*w));P+=float(np.sum(q*w));Q2+=float(np.sum(q*q));v=q-pe*w;V+=float(np.sum(v*v))
 for a in qf:C.drop(a,flush=True)
 vol=N**3;Z/=vol;P/=vol;Q2/=vol;V/=vol
 close(Z,Z0);close(P,row["P"]);close(Q2,V+pe*pe*Z)
 print("CENTERED_MOMENTS",Z,P,Q2,V,flush=True)
 # Full pressure, support <=2K.  No extra cutoff, Poisson zero mode only.
 source=real("pressure_src")
 for sl in slabs():
  s=source[sl];s[:]=0.
  for i,j in pairs:
   f=S(i,j)[sl];s+=(1 if i==j else 2)*f*f
  for i in range(3):
   f=omf[i][sl];s-=.5*f*f
 C.drop(source,flush=True);guarded()
 bh=fft.rfftn(source,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
 mean_src=complex(bh[0,0,0]);assert abs(mean_src)<1e-8*max(1.,Z)
 pressure_spec=np.memmap(root/"pressure_spec.bin",dtype=np.complex128,mode="w+",shape=rshape)
 kf=fft.fftfreq(N,1/N);kr=fft.rfftfreq(N,1/N)
 for sl in slabs():
  den=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2
  # p_hat = (|S|^2 - |ω|^2/2)_hat / |k|².
  pressure_spec[sl]=np.divide(bh[sl],den,out=np.zeros_like(bh[sl]),where=den>0)
 del bh,s;C.drop(pressure_spec,flush=True);discard(source);del source;gc.collect()
 Hp=real("Hp");pww=pqw=pvw=0.
 for i,j in pairs:
  guarded();full=np.empty(rshape,np.complex128)
  for sl in slabs():
   a=[kf[sl,None,None],kf[None,:,None],kr[None,None,:]]
   full[sl]=-a[i]*a[j]*pressure_spec[sl]
  val=fft.irfftn(full,s=shape,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=True);Hp[:]=val;del val,full
  C.drop(Hp,flush=True)
  for sl in slabs():
   hp=Hp[sl]
   for l,m in ((i,j),) if i==j else ((i,j),(j,i)):
    w=omf[l][sl];q=qf[l][sl];h=hp*omf[m][sl]
    pww+=float(np.sum(w*h));pqw+=float(np.sum(q*h));pvw+=float(np.sum((q-pe*w)*h))
  C.drop(Hp);print("PRESSURE_HESSIAN",i,j,flush=True)
 del hp;discard(Hp);discard(pressure_spec);del Hp,pressure_spec;gc.collect()
 pww/=vol;pqw/=vol;pvw/=vol;close(pqw,pvw+pe*pww)
 # \partial_d q = (\partial_d S)omega + S \partial_d omega, then ∇v.
 # Independently integrate mixed Σ contractions with omega,q,v.
 gradq2=gradv2=gradw2=gradqgradw=gradwSgradw=wJ=qJ=vJ=0.
 Of=[real("domega"+str(i)) for i in range(3)];Dq=[real("dq"+str(i)) for i in range(3)];D=real("dS")
 for d in range(3):
  for i in range(3):
   inv_coeff(lambda sl,i=i,d=d:1j*k[d,sl]*om(i,sl),Of[i])
  for sl in slabs():
   for i in range(3):
    dst=Dq[i][sl];dst[:]=0.
    for j in range(3):dst+=S(i,j)[sl]*Of[j][sl]
    gradwSgradw+=float(np.sum(Of[i][sl]*dst))
  for a in Dq:C.drop(a,flush=True)
  for i,j in pairs:
   inv_coeff(lambda sl,i=i,j=j,d=d:1j*k[d,sl]*sm(i,j,sl),D)
   for sl in slabs():
    ds=D[sl]
    for l,m in ((i,j),) if i==j else ((i,j),(j,i)):
     Dq[l][sl]+=ds*omf[m][sl]
     term=ds*Of[m][sl];w=omf[l][sl];q=qf[l][sl]
     wJ+=float(np.sum(w*term));qJ+=float(np.sum(q*term));vJ+=float(np.sum((q-pe*w)*term))
   for a in Dq:C.drop(a,flush=True)
  for sl in slabs():
   for i in range(3):
    dq=Dq[i][sl];dw=Of[i][sl];v=dq-pe*dw
    gradq2+=float(np.sum(dq*dq));gradv2+=float(np.sum(v*v));gradw2+=float(np.sum(dw*dw));gradqgradw+=float(np.sum(dq*dw))
  for a in [*Of,*Dq]:C.drop(a)
  print("GRADIENT_DIRECTION",d,flush=True)
 for a in [D,*Of,*Dq,*omf,*qf,*Sf.values()]:discard(a)
 gradq2/=vol;gradv2/=vol;gradw2/=vol;gradqgradw/=vol;gradwSgradw/=vol;wJ/=vol;qJ/=vol;vJ/=vol
 close(gradw2,A);close(gradv2,gradq2-2*pe*gradqgradw+pe*pe*A);close(qJ,vJ+pe*wJ)
 Cp=-pww;Cnu=-2*nu*gradwSgradw-4*nu*wJ
 Cnu2=-2*nu*gradqgradw-2*nu*wJ;close(Cnu,Cnu2)
 Aprime=2*row["P2"]-2*nu*row["B"];close(Aprime,row["A_prime"])
 Pprime=Q2+Cp+Cnu;Yprime=Pprime-nu*Aprime
 Talpha=Yprime-4*Y*Y/Z0;alpha=Z0*Yprime/(2*Y*Y);Vprime=-2*pe*V-2*nu*gradv2-2*pvw-4*nu*vJ
 pprime=V/Z0+pe*(nu*A/Z0-Y/Z0)+(Cp+Cnu)/Z0
 c=Z0/U;m=A/Z0;y=Y/Z0;chi=U*Y/(nu*Z0**2);K=U*A/Z0**2;a0=U/(2*nu*pe*Z0**2)
 chidot=chi*(Talpha/Y-2*nu*c)
 def activation(b,bdot,kind):
  if chi<=b:return dict(b=b,bdot=bdot,kind=kind,active=False)
  R=chi-b;xi=R/chi;xidot=(b/chi)*Talpha/Y-(bdot+2*nu*c*b)/chi
  g=R*R/(2*chi)
  if kind=="linear_xi":F=xi;Fchi=b/chi**2;Fb=-1/chi
  elif kind=="quadratic_g_over_chi":F=g/chi;Fchi=xi*b/chi**2;Fb=-xi/chi
  elif kind=="quadratic_g":F=g;Fchi=.5*(1-(b/chi)**2);Fb=-xi
  else:raise ValueError(kind)
  a=a0*F
  a0dot=a0*(-2*nu*c-4*y-pprime/pe)
  Fdot=Fchi*chidot+Fb*bdot
  adot=a0dot*F+a0*Fdot
  g_source=2*pe*a*Talpha
  returned=a0*V*Fchi*chi*Talpha/Y
  normreact=-a*V*V/(pe*Z0)
  derivative_terms=dict(linear=-a*(2*nu*c+3*y+nu*m)*V,quadratic_variance=normreact,
     covariance=-a*V*(Cp+Cnu)/(pe*Z0),returned_source=returned,
     moving_boundary=a0*V*(-2*nu*c*chi*Fchi+Fb*bdot))
  close(adot*V,sum(derivative_terms.values()))
  pressure_combined=2*pe*a*Cp-2*a*pvw;close(pressure_combined,-2*a*pqw)
  viscosity_combined=2*pe*a*Cnu-2*nu*a*gradv2-4*nu*a*vJ
  close(viscosity_combined,-2*nu*a*gradq2-2*nu*a*pe*pe*A-4*nu*a*qJ)
  combined=dict(stretch_mean=2*pe*a*(pe*pe*Z0-4*Y*Y/Z0),
   A_derivative=-2*nu*pe*a*Aprime,pressure=pressure_combined,viscosity=viscosity_combined,weight_derivative=adot*V)
  close(g_source+adot*V+a*Vprime,sum(combined.values()))
  return dict(b=b,bdot=bdot,kind=kind,active=True,chi=chi,R=R,xi=xi,xidot=xidot,g=g,F=F,a=a,a0=a0,adot=adot,actual_matched_source=g_source,returned_over_source=returned/g_source if g_source else None,returned_source=returned,negative_variance_normalization=normreact,variance_reaction_over_returned=normreact/returned if returned else None,weight_derivative_components=derivative_terms,shared_combined_terms=combined,aV=a*V,aVprime=adot*V+a*Vprime)
 s=math.log((2*50.005008)/U);f=1/(1+s)**2;b2=1+2*f
 b2dot=-8*nu*c/(1+s)**3
 # b=1 and actual requested moving b2. Snapshot-relative thresholds
 # are fixed illustrative parameters (not assumed future masks).
 kinds=("linear_xi","quadratic_g_over_chi","quadratic_g")
 act=[activation(b,bdot,p) for b,bdot in ((1.,0.),(b2,b2dot),(max(1.,chi*.99),0.),(max(1.,chi*.9999),0.)) for p in kinds]
 d0=U*U/(2*nu*nu*Z0**3);zeta=d0*V;FV=d0/(nu*c)*(-pvw-2*nu*vJ);damping=(2+4*chi+K)*zeta;diffusion=d0/c*gradv2
 zetas=d0*Vprime/(2*nu*c)+d0*(-2-3*chi)*V
 close(zetas+damping+diffusion,FV)
 out=dict(scope="Exact polynomial integrals evaluated floating on actual native periodic snapshot, Npad>5K includes all product modes; untruncated instantaneous continuum NS derivative on this field, not native tangent or certified time evolution. No reset/cutoff, no additional dissipation ownership.",sha256=args.sha,t=row["t"],n=n,cut=g.cut,padded_N=N,mean_pressure_source=[mean_src.real,mean_src.imag],U=U,Z=Z,A=A,P=P,Y=Y,Hnorm=Y/(2*Z0**2),Jrate=max(Y,0.)**2/Z0**3,alpha=alpha,Talpha=Talpha,Q2=Q2,V=V,Pprime=Pprime,Yprime=Yprime,Vprime=Vprime,pprime=pprime,Cp=Cp,Cnu=Cnu,Cnu_from_gradient_q=Cnu2,Aprime=Aprime,pressure_omega=pww,pressure_q=pqw,pressure_v=pvw,gradq2=gradq2,gradv2=gradv2,gradw2=gradw2,gradq_gradw=gradqgradw,gradw_S_gradw=gradwSgradw,mixed_omega=wJ,mixed_q=qJ,mixed_v=vJ,chi=chi,chidot=chidot,K=K,energy_clock=dict(zeta=zeta,zeta_s=zetas,FV=FV,damping=damping,diffusion=diffusion),activations=act)
 Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_COUPLED_STRETCHING_SNAPSHOT",json.dumps(out),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--time",type=float,required=True);p.add_argument("--pad",type=int,required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True)
 run(p.parse_args())
