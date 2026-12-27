#!/usr/bin/env python3
"""Read-only, alias-free H^-1 shell diagnostic on the actual native polynomial.
All original modes used; q=Sω contains all quadratic output modes. Npad>4K
prevents wrap/overlap even in qhat. No pressure or transport shell evolution
claimed; norms evaluated floating point in native periodic mean normalization.
"""
import argparse,json,math,os,shutil,gc
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
cyc=[(1,2),(2,0),(0,1)]
nu=1e-8
def close(a,b,tol=4e-8,scale=None):
 assert abs(a-b)<=tol*max(1.,abs(a),abs(b),abs(scale or 0)),(a,b,scale)
def run(args):
 root=Path(args.work);root.mkdir(parents=True,exist_ok=True)
 src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
 assert C.sha(src)==meta["checkpoint_sha256"]==args.sha and abs(row["t"]-args.time)<1e-13
 n=meta["n"];g=C.Compact(n,root/"native",1);u=g.vector("u");g.load(src,u)
 k=g.k;N=args.pad;assert N>4*g.cut and N%2==0
 shape=(N,N,N);rshape=(N,N,N//2+1);real_bytes=8*N**3;spec_bytes=16*math.prod(rshape)
 need=12*real_bytes+4*spec_bytes+g.size*80+2*C.GB
 assert shutil.disk_usage(root).free>=need,(shutil.disk_usage(root).free,need)
 zdim=N//2+1;flat=np.empty(g.size,np.int64)
 for sl in g.chunks():
  ks=k[:,sl].astype(np.int64);flat[sl]=((ks[0]%N)*N+(ks[1]%N))*zdim+ks[2]
 def real(name):return np.memmap(root/(name+".bin"),dtype=np.float64,mode="w+",shape=shape)
 def spec(name):return np.memmap(root/(name+".bin"),dtype=np.complex128,mode="w+",shape=rshape)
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
 def sm(i,j,sl):return .5j*(k[j,sl]*u[i,sl]+k[i,sl]*u[j,sl])
 slab=max(1,(24*1024**2)//(N*N*8))
 def slabs():
  for x in range(0,N,slab):yield slice(x,min(x+slab,N))
 omf=[real("omega"+str(i)) for i in range(3)]
 Sf={(i,j):real(f"S{i}{j}") for i,j in pairs};qf=real("q")
 def S(i,j):return Sf[min(i,j),max(i,j)]
 for i in range(3):inv_coeff(lambda sl,i=i:om(i,sl),omf[i]);print("OMEGA",i,flush=True)
 for i,j in pairs:inv_coeff(lambda sl,i=i,j=j:sm(i,j,sl),Sf[i,j]);print("STRAIN",i,j,flush=True)
 U=2*row["E"];Z=row["Z"];A=row["A"];P=row["P"];Y=row["H"];pe=P/Z;c=Z/U;K=U*A/Z**2
 chi=U*Y/(nu*Z**2);pi=K+chi;d0=U*U/(2*nu**2*Z**3);dH=d0*c
 # Union of actual relative balls; includes bounded-K record band c/2≤|k|²≤4Kc.
 edge_labels=[(.5**2,"lambda=.5"),(1.,"lambda=1"),(2.**2,"lambda=2"),(4.**2,"lambda=4"),(8.**2,"lambda=8"),(16.**2,"lambda=16"),(.5,"record_lower"),(4*K,"record_upper")]
 edges=np.array(sorted(set(x*c for x,_ in edge_labels)))
 nb=len(edges)+1
 Um=np.zeros((nb,3));Cm=np.zeros_like(Um);Qm=np.zeros_like(Um);Hm=np.zeros_like(Um)
 qspec=[];qzero=[];q_phys=Vphys=Zphys=Pphys=0.
 for i in range(3):
  for sl in slabs():
   dst=qf[sl];dst[:]=0.
   w=omf[i][sl]
   for j in range(3):dst+=S(i,j)[sl]*omf[j][sl]
   q_phys+=float(np.sum(dst*dst));Vphys+=float(np.sum((dst-pe*w)**2));Zphys+=float(np.sum(w*w));Pphys+=float(np.sum(dst*w))
  C.drop(qf,flush=True);guarded();bh=fft.rfftn(qf,axes=(-3,-2,-1),norm="forward",workers=1,overwrite_x=False)
  z=complex(bh[0,0,0]);qzero.append([z.real,z.imag]);assert abs(z)<1e-8*max(1.,abs(P),math.sqrt(Z))
  # q=div(u⊗ω) has exact zero mean. Report actual quadrature residual and
  # restore only that mathematically zero mode for the inverse Laplacian.
  bh[0,0,0]=0
  b=spec("qhat"+str(i));b[:]=bh;del bh;C.drop(b,flush=True);qspec.append(b)
  for sl in g.chunks():
   kk=g.q[sl];wt=g.weight[sl];ww=om(i,sl);qh=b.reshape(-1)[flat[sl]]
   ub=wt*np.abs(ww)**2;cb=wt*np.real(qh*np.conj(ww));bins=np.searchsorted(edges,kk,side="left")
   for j in range(3):
    fac=np.divide(1.,kk,out=np.zeros_like(kk),where=kk>0) if j==0 else (np.ones_like(kk) if j==1 else kk)
    Um[:,j]+=np.bincount(bins,weights=ub*fac,minlength=nb)
    Cm[:,j]+=np.bincount(bins,weights=cb*fac,minlength=nb)
  C.drop(b);print("QHAT",i,flush=True)
 q_phys/=N**3;Vphys/=N**3;Zphys/=N**3;Pphys/=N**3
 close(Zphys,Z);close(Pphys,P);close(Um.sum(axis=0)[0],U);close(Um.sum(axis=0)[1],Z);close(Um.sum(axis=0)[2],A);close(Cm.sum(axis=0)[1],P)
 Ctot=Cm.sum(axis=0)[0];a=Ctot/U;beta=a-pe;delta=beta/(nu*c);ctilde=Ctot/(nu*Z)
 close(ctilde,pi+delta)
 kf=fft.fftfreq(N,1/N);kr=fft.rfftfreq(N,1/N)
 wz=np.full(len(kr),2.);wz[0]=wz[-1]=1.
 # All quadratic output FFT modes included; only known zero mode excluded.
 # Calculate Q moments then subtract the same actual mean in every shell
 # and evaluate H moments directly on qhat-a*omega (not by cancellation).
 for i,b in enumerate(qspec):
  for sl in slabs():
   kk=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2
   bins=np.searchsorted(edges,kk,side="left").reshape(-1);qb=np.abs(b[sl])**2*wz
   for j in range(3):
    fac=np.divide(1.,kk,out=np.zeros_like(kk),where=kk>0) if j==0 else (1. if j==1 else kk)
    Qm[:,j]+=np.bincount(bins,weights=(qb*fac).reshape(-1),minlength=nb)
  for sl in g.chunks():b.reshape(-1)[flat[sl]]-=a*om(i,sl)
  C.drop(b,flush=True)
  for sl in slabs():
   kk=kf[sl,None,None]**2+kf[None,:,None]**2+kr[None,None,:]**2
   bins=np.searchsorted(edges,kk,side="left").reshape(-1);hb=np.abs(b[sl])**2*wz
   for j in range(3):
    fac=np.divide(1.,kk,out=np.zeros_like(kk),where=kk>0) if j==0 else (1. if j==1 else kk)
    Hm[:,j]+=np.bincount(bins,weights=(hb*fac).reshape(-1),minlength=nb)
  C.drop(b);print("SHELLS",i,flush=True)
 totalU=Um.sum(axis=0);totalC=Cm.sum(axis=0);totalQ=Qm.sum(axis=0);totalH=Hm.sum(axis=0)
 close(totalQ[1],q_phys);close(q_phys,Vphys+pe**2*Z)
 # Test full and each shell with signed covariance retained.
 for x in range(nb):
  for j in range(3):close(Hm[x,j],Qm[x,j]-2*a*Cm[x,j]+a*a*Um[x,j],scale=Qm[x,j]+a*a*Um[x,j])
 covariance=Cm-a*Um;close(covariance.sum(axis=0)[0],0.,scale=math.sqrt(totalH[0]*U))
 close(covariance.sum(axis=0)[1]-c*covariance.sum(axis=0)[0],-beta*Z)
 eta=dH*totalH[0];zeta=d0*Vphys;Dnorm=d0*totalH[1];Lactual=dH*totalQ[0]
 close(Dnorm,zeta+delta**2/2);close(Lactual,eta+ctilde**2/2)
 mu=totalH[1]/totalH[0]/c;close(mu,Dnorm/eta)
 sat=delta**2/(2*(K-1)*eta);assert sat<=1+1e-8
 R=(K+4+delta)*eta+zeta+delta*delta/2
 l=max(-math.sqrt(2*(K-1)*eta),-pi-math.sqrt(max(0.,2*(Lactual-eta))))
 h=min(+math.sqrt(2*(K-1)*eta),-pi+math.sqrt(max(0.,2*(Lactual-eta))))
 tol=1e-8*max(1.,abs(delta),abs(l),abs(h));assert l<=h+tol and l-tol<=delta<=h+tol
 delta_star=min(h,max(l,-eta));Rmin=(K+4+delta_star)*eta+zeta+delta_star**2/2
 assert R>=Rmin-1e-8*max(1.,abs(R),abs(Rmin))
 # Global optimum under the same two relaxed Gram constraints, measured zeta,L.
 k0=K+4;disc=2*(K-1)/K*(Lactual-pi*pi/(2*K));assert disc>=-1e-8*max(1.,Lactual)
 center=pi*(K-1)/K;radius=math.sqrt(max(0.,disc));lo=center-radius;hi=center+radius
 cand=[]
 for d in (lo,min(k0,hi),0.,2*(2*K+3)/3):
  if lo<=d<=min(k0,hi):cand.append((zeta+d*d/2+(k0-d)*d*d/(2*(K-1)),d))
 q1=2*(1-2*pi-k0);q0=pi*pi+2*k0*pi-2*Lactual;de=q1*q1-12*q0
 st=() if de<0 else ((-q1-math.sqrt(de))/6,(-q1+math.sqrt(de))/6)
 for d in (max(k0,lo),hi,*st):
  if max(k0,lo)<=d<=hi:cand.append((zeta+d*d/2-(d-k0)*(Lactual-(pi-d)**2/2),d))
 glob=min(cand);assert glob[0]<=R+1e-8*max(1.,abs(R),abs(glob[0]))
 def summarize(i0,i1):
  u=Um[i0:i1].sum(axis=0);q=Qm[i0:i1].sum(axis=0);c0=Cm[i0:i1].sum(axis=0);h0=Hm[i0:i1].sum(axis=0);cov=covariance[i0:i1].sum(axis=0)
  return dict(U=u.tolist(),Q=q.tolist(),C=c0.tolist(),H=h0.tolist(),eta=dH*h0[0],Dnorm=d0*h0[1],u_fraction=u[0]/U,eta_fraction=h0[0]/totalH[0],kappa=(u[2]/c**2-2*u[1]/c+u[0])/U,signed_HG=cov[0],signed_HG1=cov[1]-c*cov[0],signed_qG=c0[0])
 shells=[]
 for x,label in edge_labels:
  idx=int(np.searchsorted(edges,x*c,side="left"))+1
  low=summarize(0,idx);high=summarize(idx,nb);close(low["signed_HG"]+high["signed_HG"],0.,scale=math.sqrt(totalH[0]*U))
  # Joint covariance and high gradient consequences, measured low energy only.
  gq=dH*low["Q"][0];rhs=high["u_fraction"]*eta+low["u_fraction"]*gq
  assert low["eta"]<=rhs+1e-8*max(1.,abs(rhs),low["eta"])
  assert high["Dnorm"]>=max(0.,Dnorm-x*low["eta"])-1e-8*max(1.,Dnorm)
  shells.append(dict(label=label,lambda_squared=x,cut_q=x*c,low=low,high=high,measured_q_low=gq,low_joint_bound=rhs))
 out=dict(scope="Actual full native polynomial Fourier shell moments on padded grid, full quadratic receiving support, native periodic mean normalization, floating diagnostics not certified continuum and not R3 universal bounds. No time evolution or extra cutoff/dissipation.",sha256=args.sha,t=row["t"],n=n,cut=g.cut,padded_N=N,qzero=qzero,U=U,Z=Z,A=A,P=P,Y=Y,c=c,K=K,chi=chi,pi=pi,C=Ctot,a=a,beta=beta,delta=delta,Ctilde=ctilde,V=Vphys,eta=eta,zeta=zeta,Dnorm=Dnorm,mu_H_over_c=mu,delta_Gram_saturation=sat,Lactual=Lactual,gram_expansion=eta+ctilde**2/2,scalar_reaction=R,scalar_reaction_over_eta=R/eta,fixed_eta_delta_interval=[l,h],fixed_eta_delta_star=delta_star,fixed_eta_min_reaction=Rmin,global_relaxed_Gram_min=glob[0],global_relaxed_d=glob[1],raw_U=totalU.tolist(),raw_Q=totalQ.tolist(),raw_C=totalC.tolist(),raw_H=totalH.tolist(),shells=shells)
 Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_HMINUS1_SHELL_SNAPSHOT",json.dumps(out),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sha",required=True);p.add_argument("--time",type=float,required=True);p.add_argument("--pad",type=int,required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True)
 run(p.parse_args())
