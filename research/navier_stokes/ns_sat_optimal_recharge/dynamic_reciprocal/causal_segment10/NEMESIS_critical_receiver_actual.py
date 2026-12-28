#!/usr/bin/env python3
"""Read immutable C12 snapshots; no evolution. Numeric Galerkin identities only."""
import argparse, hashlib, json, pathlib
import numpy as np
from scipy import fft
def ft(a): return fft.fftn(a,axes=(-3,-2,-1),norm='forward',workers=1)
def inv(a): return fft.ifftn(a,axes=(-3,-2,-1),norm='forward',workers=1).real
def mesh(n): return np.meshgrid(*([fft.fftfreq(n,1/n)]*3),indexing='ij',sparse=True)
def curl(v,k): return np.stack([1j*(k[1]*v[2]-k[2]*v[1]),1j*(k[2]*v[0]-k[0]*v[2]),1j*(k[0]*v[1]-k[1]*v[0])])
def project(a,k,q):
  dot=sum(k[i]*a[i] for i in range(3)); dot=np.divide(dot,q,out=np.zeros_like(dot),where=q>0)
  return np.stack([a[i]-k[i]*dot for i in range(3)])
def sumr(x): return float(np.sum(x,dtype=np.float64))
def cuts(U,Z,A,U0,Z0,A0,Up,Zp,Ap):
  m=A/Z; mup=Ap/A-Zp/Z; psraw=np.log(U*A/Z**(5/3)/Z0**(1/3)); F=Up/U+Ap/A-5*Zp/(3*Z)
  psi=max(0.,psraw); psip=F if psraw>0 else 0.
  lo1=10*m/3; lo2=(Z0*Z**1.5*(1+psi)/U)**(4/7)
  lo=min(lo1,lo2); lop=lo*(mup if lo1<lo2 else (4/7)*(1.5*Zp/Z+psip/(1+psi)-Up/U))
  h3=np.sqrt(Z)*(A+A0)**1.5/(Z0**1.5*np.sqrt(A)*(1+psi))
  hi=max(lo,5*m/3,h3)
  hip=lop if hi==lo else hi*(mup if hi==5*m/3 else .5*Zp/Z+1.5*Ap/(A+A0)-.5*Ap/A-psip/(1+psi))
  return lo,hi,lop,hip,psi,psip,F
def smooth(r):
  x=np.clip(r,0,1); return x*x*(3-2*x),np.where((r>0)&(r<1),6*x*(1-x),0.)
def masks(q,lo,hi,lop,hip):
  L,Lr=smooth(2*q/lo-1); H,Hr=smooth(q/hi-1)
  ld=Lr*2*q*lop/lo**2; hd=-Hr*q*hip/hi**2
  return (1-L,L-H,H),(ld,-ld-hd,hd)
def audit(v,N,K,nu,U0,Z0,A0,row):
  n=4*K+2;k=mesh(n);q=sum(x*x for x in k);f=np.arange(-K,K+1);ix=f%n;iv=f%N
  h=np.zeros((3,n,n,n),complex);h[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]=v[:,iv[:,None,None],iv[None,:,None],iv[None,None,:]]
  u=inv(h);w=inv(curl(h,k));Nrot=project(ft(np.cross(u,w,axis=0)),k,q)
  adv=np.stack([sum(u[j]*inv(1j*k[j]*h[i]) for j in range(3)) for i in range(3)])
  Nadv=project(-ft(adv),k,q);Nrot[:,0,0,0]=0;Nadv[:,0,0,0]=0
  active=np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<=K for x in k)))
  mom=np.sum(abs(h)**2,axis=0); t=np.real(np.sum(Nrot*np.conj(h),axis=0));vis=-nu*q*mom;net=t+vis
  U,Z,A,B=[sumr(q**s*mom) for s in range(4)];Up=-2*nu*Z;Zp=2*sumr(q*net);Ap=2*sumr(q*q*net)
  P=sumr(q*t);GA=sumr(q*q*t);m=A/Z;c=Z/U;j=B/A-2*c+c*c/m
  d=q*q/A-5*q/(3*Z);lo,hi,lop,hip,psi,psip,F=cuts(U,Z,A,U0,Z0,A0,Up,Zp,Ap)
  chi,cp=masks(q,lo,hi,lop,hip);sharp=(q<=lo,(q>lo)&(q<=hi),q>hi)
  out=dict(t=row['t'],nu=nu,N=N,K=K,padded_grid=n,U=U,Z=Z,A=A,B=B,P=P,GA=GA,j=j,F=F,psi=psi,weight=1/(1+psi),lo=lo,hi=hi,lop=lop,hip=hip,energy_N=sumr(t),divergence_l2=float(np.linalg.norm(sum(k[i]*h[i] for i in range(3)))),projected_adv_vs_rot_h2_relative=float(np.linalg.norm(q*(Nrot-Nadv))/max(np.linalg.norm(q*Nrot),1e-300)),native_omitted_N_H2_relative=float(np.linalg.norm((q*Nrot)[:,~active])/max(np.linalg.norm(q*Nrot),1e-300)),reference_UZA_relmax=max(abs(x-row['native'][z])/max(1.,abs(x)) for x,z in zip((U,Z,A),('U','Z','A'))),R=F+2*nu*j,bands=[])
  for name,mask,mp,sm in zip(('low','mid','high'),chi,cp,sharp):
    D=mask*d; zz=sumr(mask*q*mom)/Z; aa=sumr(mask*q*q*mom)/A;s=aa-5*zz/3
    source=2*sumr(D*t); visc=2*sumr(D*vis)
    Dh=inv(D*h); forward=-sumr(adv*Dh)/n**3
    backward=sumr(u*np.stack([sum(u[j]*inv(1j*k[j]*D*h[i]) for j in range(3)) for i in range(3)]))/n**3
    move=sumr(mp*d*mom); norm=-Ap/A*aa+5*Zp/Z*zz/3
    sp=source+visc+move+norm
    dp=2*sumr(mask*q*q*net+mp*q*q*mom/2)/A-Ap/A*aa-(5/3)*(2*sumr(mask*q*net+mp*q*mom/2)/Z-Zp/Z*zz)
    wgt=1/(1+psi);wprime=-wgt**2*psip
    rec=dict(name=name,z=zz,a=aa,s=s,raw_N=source,actual_visc=visc,actual_net=source+visc,move=move,normalizer=norm,sprime=sp,weighted_sprime=wgt*sp+wprime*s,sharp_N=2*sumr(sm*d*t),sharp_visc=2*sumr(sm*d*vis),sharp_receiver_count=int(np.sum(sm&active)),triad_half_skew=forward+backward,triad_forward=2*forward,triad_backward=2*backward,triad_defect=source-forward-backward,storage_defect=sp-dp)
    if name=='high':
      valid=(D>0)&(q>0)&active
      # Inactive receivers have uhat=0, and source/visc zero. Do not book generated N² outside native receiver set.
      nv=Nrot[:,valid];uv=h[:,valid];lv=q[valid];dv=D[valid]
      neg=-2*nu*sumr(lv*dv*np.sum(abs(uv-nv/(2*nu*lv))**2,axis=0));pos=sumr(dv*np.sum(abs(nv)**2,axis=0)/(2*nu*lv))
      rec.update(negative_square=neg,positive_completion=pos,square_balance_error=(neg+pos)-(source+visc))
    out['bands'].append(rec)
  bs=out['bands'];out.update(partition_storage_error=sum(b['s'] for b in bs)+2/3,partition_derivative_error=sum(b['sprime'] for b in bs),partition_move_error=sum(b['move'] for b in bs),net_identity_error=sum(b['actual_net'] for b in bs)-2*nu*c-F,sharp_net_identity_error=sum(b['sharp_N']+b['sharp_visc'] for b in bs)-2*nu*c-F)
  return out
def main():
  p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('out');a=p.parse_args();d=pathlib.Path(a.input);r=json.load(open(d/'report.json'));ini=r['rows'][0]['native'];U0,Z0,A0=[ini[s] for s in ('U','Z','A')]
  rows=[]
  for t in (0.,.6,1.2,1.5):
    row=min(r['rows'],key=lambda x:abs(x['t']-t));assert abs(row['t']-t)<1e-12
    file=d/'fields'/row['field_file'];assert hashlib.sha256(file.read_bytes()).hexdigest()==row['field_sha']
    with np.load(file) as h: out=audit(h['uh'],int(h['N']),int(h['K']),float(h['nu']),U0,Z0,A0,row)
    out['snapshot_sha256']=row['field_sha'];rows.append(out);print('NEMESIS_MIDDLE',json.dumps(out,sort_keys=True),flush=True)
  json.dump({'scope':'immutable full periodic Galerkin snapshots; numeric spatial identities only; NOT temporal integration or R3 proof','rows':rows},open(a.out,'w'),sort_keys=True,indent=2)
  for row in rows:
    for key in ('reference_UZA_relmax','projected_adv_vs_rot_h2_relative','partition_storage_error','partition_derivative_error','partition_move_error','net_identity_error','sharp_net_identity_error'): assert abs(row[key])<1e-9,(key,row[key])
    for b in row['bands']:
      assert abs(b['triad_defect'])<1e-9 and abs(b['storage_defect'])<1e-9
      if 'square_balance_error' in b: assert abs(b['square_balance_error'])<1e-9*max(1,abs(b['negative_square']),abs(b['positive_completion']))
if __name__=='__main__':main()
