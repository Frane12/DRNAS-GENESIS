#!/usr/bin/env python3
"""Independent full t=0 replay of archived seed20261693, memory-light original RK4.
Same archived generator source and diagnostic definitions; no midpoint lifting.
All dense energy/enstrophy moments, actual native snapshots, local signed diagnostic.
Periodic numerical only, not a continuum certificate.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,math,hashlib,time,gc
from pathlib import Path
import numpy as np
from scipy import fft
NU=.0002;SEED=20261693
SOURCE_SHA='59eee4cac83589392b63003ad1198c64f09dcc4bc3f3904fc5efe1ae4a0c4323'
def hashfile(path):
 with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def mean(x):return float(np.mean(x))
def mesh(N):
 a=fft.fftfreq(N)*N;b=fft.rfftfreq(N)*N
 ks=(a[:,None,None],a[None,:,None],b[None,None,:])
 q=sum(x*x for x in ks);safe=np.where(q==0,1,q)
 return ks,q,safe
def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=1)
def inv(x,N):return fft.irfftn(x,s=(N,N,N),axes=(-3,-2,-1),workers=1)
def curl(v,ks):
 return 1j*np.stack([ks[1]*v[2]-ks[2]*v[1],ks[2]*v[0]-ks[0]*v[2],ks[0]*v[1]-ks[1]*v[0]])
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def mask_for(N,ks):
 return (abs(ks[0])<N/3)&(abs(ks[1])<N/3)&(abs(ks[2])<N/3)
def project(v,ks,safe,mask):
 # Same archived rotational Leray projection and strict componentwise < N/3.
 dot=sum(ks[i]*v[i] for i in range(3))/safe
 return np.stack([(v[i]-ks[i]*dot)*mask for i in range(3)])
def lift(v,N,L):
 out=np.zeros((3,L,L,L//2+1),complex);q=L//2-N//2
 out[:,q:q+N,q:q+N,:N//2+1]=fft.fftshift(v,axes=(1,2))*(L/N)**3
 return fft.ifftshift(out,axes=(1,2))
def diag(v,N,L):
 ks,q,safe=mesh(L);V=lift(v,N,L);wh=curl(V,ks);w=inv(wh,L)
 R=np.sum(w*w,axis=0);Z=mean(R);rho=R/Z;b=np.log1p(rho);B=mean(rho*b)
 U=float(np.sum(abs(v)**2*halfweight(N)[None,None,None,:]))/N**6
 # Sequential exact Poisson contraction and stretching; never materialize 9 G and 9 D fields simultaneously.
 j=np.zeros_like(R);tr=np.zeros_like(R)
 for i in range(3):
  G=inv(1j*ks[i]*V[i],L);j+=w[i]*w[i]*G;tr+=G*G;del G
 for i in range(3):
  for h in range(i+1,3):
   G=inv(1j*ks[h]*V[i],L);Gr=inv(1j*ks[i]*V[h],L)
   j+=w[i]*w[h]*(G+Gr);tr+=2*G*Gr;del G,Gr
 P=mean(j);Jb=mean(b*j)/Z
 ph=ft(tr)/safe;ph[0,0,0]=0.;del tr
 Ffield=np.zeros_like(R)
 for i in range(3):
  for h in range(i,3):
   Hp=inv(-ks[i]*ks[h]*ph,L);Ffield-=(1 if i==h else 2)*w[i]*w[h]*Hp/Z;del Hp
 p0=mean(Ffield);pb=mean(b*Ffield);pw=pb-B*p0;del Ffield,ph,V
 AA=0.;Db=0.;I=0.
 for h in range(3):
  dot=np.zeros_like(R)
  for i in range(3):
   D=inv(1j*ks[h]*wh[i],L);sq=D*D;AA+=mean(sq);Db+=mean(b*sq)/Z;dot+=w[i]*D;del D,sq
  I+=mean(4*dot*dot/(Z*Z*(1+rho)));del dot
 Y=P-NU*AA;c=Z/U;k=Y/Z;chi=U*Y/(NU*Z*Z);G1=chi-1-math.log(chi) if chi>1 else 0.;f=max(chi-1,0)*2*NU*c
 K=Jb+NU*Db+NU*I/2-k*B;X=K/(NU*c*B);z=pb/(2*NU**2*c*c*B);H=max(0,z)+X*X/2;xi=1-1/chi if chi>1 else 0.;S=xi*(X+H/5)
 return dict(U=U,Z=Z,A=AA,P=P,Y=Y,chi=chi,X=X,z=z,H=H,S=S,Splus=S+2.5*xi,G1=G1,f=f,B=B,Db=Db,I=I,K=K,Jb=Jb,Cp=Jb-(P/Z)*B,p0=p0,pw=pw,pb=pb,xi=xi,L_diag=L)
def halfweight(N):
 w=np.ones(N//2+1);w[1:-1]=2.;return w
def initial(N,source,ks,q,safe,mask):
 bundle=json.load(open(source));s=bundle['sources']['ns_second_extended.py'];assert s['sha256']==SOURCE_SHA and hashlib.sha256(s['text'].encode()).hexdigest()==SOURCE_SHA
 txt=s['text'];i=txt.index('# predetermined 3D triad-rich spectrum');e=txt.index('d0=diag(v);',i)
 gen=txt[i:e];assert 'default_rng(seed)' in gen and 'modes=[' in gen
 # Unchanged generator only, original grid synthesis/FFT/projection and normalization.
 def sign_diag(v,full):
  # Same j integral, exact enough for the widely separated P sign. No extra cut.
  u=inv(v,N);w=inv(curl(v,ks),N);j=0.
  for i in range(3):
   for h in range(3):j+=mean(w[i]*w[h]*inv(1j*ks[h]*v[i],N))
  return {'P':j}
 ns={'N':N,'seed':SEED,'np':np,'fft':fft,'proj':lambda v:project(v,ks,safe,mask),'ft':ft,'inv':lambda v:inv(v,N),'diag':sign_diag}
 exec(gen,ns);v=ns['v'];modes=ns['modes'];assert len(modes)==22;del ns;gc.collect()
 # Hash only actual normalized represented 22 positive and conjugates canonical half-spectrum coefficients;
 # full numeric field checkpoint hash stored separately, no bitwise grid equivalence claimed.
 coeff=[]
 for k in modes:
  k=tuple(k);rep=k if k[2]>=0 else tuple(-x for x in k);a=v[:,rep[0]%N,rep[1]%N,rep[2]]/N**3
  if rep!=k:a=np.conj(a)
  coeff.append([list(k),[[float(z.real),float(z.imag)] for z in a]])
 return v,dict(source_sha=SOURCE_SHA,generator_sha=hashlib.sha256(gen.encode()).hexdigest(),mode_coefficients=coeff,mode_coefficient_sha=hashlib.sha256(json.dumps(coeff,separators=(',',':')).encode()).hexdigest())
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--source',required=True);ap.add_argument('--N',type=int,required=True);ap.add_argument('--dt',type=float,required=True);ap.add_argument('--T',type=float,required=True);ap.add_argument('--sample-step',type=float,default=.05);ap.add_argument('--out',required=True);ap.add_argument('--prior');ap.add_argument('--diag-scale',type=float,default=1.5);a=ap.parse_args()
 N=a.N;dt=a.dt;T=a.T;L=int(a.diag_scale*N);assert N%2==L%2==0 and L>=1.5*N
 ks,q,safe=mesh(N);mask=mask_for(N,ks);w=halfweight(N)[None,None,None,:];norm=N**6
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True);fields=out/'fields';fields.mkdir(exist_ok=True)
 def rhs(v):
  u=inv(v,N);om=inv(curl(v,ks),N);raw=ft(cross(u,om));del u,om
  return project(raw,ks,safe,mask)-NU*q*v
 def moments(v,k1):
  mm=np.sum(abs(v)**2,axis=0)*w[0];U=float(np.sum(mm))/norm;Z=float(np.sum(q*mm))/norm;AA=float(np.sum(q*q*mm))/norm
  Y=float(np.real(np.sum(q*w*np.conj(v)*k1)))/norm;P=Y+NU*AA;chi=U*Y/(NU*Z*Z);f=max(chi-1,0)*2*NU*Z/U;G1=chi-1-math.log(chi) if chi>1 else 0.
  return dict(U=U,Z=Z,A=AA,P=P,Y=Y,chi=chi,f=f,G1=G1)
 T0=0.;base=0;rows=[];dense=[];integ=nuZ=0.;prior=None
 if a.prior:
  old=json.load(open(a.prior));assert old['N']==N and old['dt']==dt and old['seed']==SEED and old['nu']==NU;T0=old['T'];base=round(T0/dt);assert T>T0
  rows=old['rows'];dense=old['dense'];integ=old['integral_f'];nuZ=old['energy_integral'];meta=old['initial_generator'];pth=fields/rows[-1]['field_file'];assert hashfile(pth)==rows[-1]['field_sha']
  with np.load(pth) as d:v=d['v'];assert abs(float(d['t'])-T0)<1e-13
  prior=old['record'];print('SEED20261693_OWN_ANCHOR_VERIFIED',N,dt,T0,rows[-1]['field_sha'],flush=True)
 else:v,meta=initial(N,a.source,ks,q,safe,mask)
 n=round((T-T0)/dt);stride=round(a.sample_step/dt);assert abs(n*dt-(T-T0))<1e-12 and abs(stride*dt-a.sample_step)<1e-12 and n%stride==0
 then=time.time();old=dense[-1] if dense else None;M=dense[-1]['record'] if dense else None;C0=dense[0]['product'] if dense else None
 for i in range(n+1):
  t=T0+i*dt;k1=rhs(v);d=moments(v,k1);U=d['U'];Z=d['Z'];C=U*Z
  if C0 is None:C0=C;M=C
  if i>0 or not a.prior:
   if old is not None:integ+=dt*(old['f']+d['f'])/2;nuZ+=dt*NU*(old['Z']+Z)
   M=max(M,C);Lrec=math.log(M/C0)
   mm=np.sum(abs(v)**2,axis=0)*w[0];edge=(abs(ks[0])>=N/3-2)|(abs(ks[1])>=N/3-2)|(abs(ks[2])>=N/3-2);tail=float(np.sum(mm[edge]))/max(float(np.sum(mm)),1e-300);h2edge=float(np.sum((q*q*mm)[edge]))/max(float(np.sum(q*q*mm)),1e-300)
   d.update(t=t,product=C,record=M,L=Lrec,s=math.log(dense[0]['U']/U) if dense else 0.,tail=tail,H2_edge_fraction=h2edge);dense.append(d);old=d
  if (i%stride==0 or i==n) and (i>0 or not a.prior):
   z=diag(v,N,int(a.diag_scale*N))
   rel=lambda x,y:abs(x-y)/max(1.,abs(x),abs(y));checks={k:rel(d[k],z[k]) for k in ('U','Z','A','P','Y','chi')};assert max(checks.values())<1e-7,checks
   z['t']=t;z['spectral_vs_physical']=checks;z['tail']=dense[-1]['tail'];z['H2_edge_fraction']=dense[-1]['H2_edge_fraction']
   if not rows:z['Ib']=z['aug']=z['aug_shifted']=0.
   else:
    z['Ib']=z['G1']-rows[0]['G1']+integ;z['aug']=z['Ib']+z['S']-rows[0]['S'];z['aug_shifted']=z['Ib']+z['Splus']-rows[0]['Splus']
   path=fields/f'state_{base+i:06d}.npz';np.savez_compressed(path,v=v,t=t,N=N,dt=dt);z['field_file']=path.name;z['field_sha']=hashfile(path);rows.append(z)
   print('SEED20261693_ACTUAL_SAMPLE',N,dt,json.dumps(z),flush=True);gc.collect()
  if i==n:break
  k2=rhs(v+.5*dt*k1);k3=rhs(v+.5*dt*k2);k4=rhs(v+dt*k3)
  v=project(v+dt*(k1+2*k2+2*k3+k4)/6,ks,safe,mask);del k1,k2,k3,k4
  if i%50==0:
   maxspeed=float(np.max(np.sqrt(np.sum(inv(v,N)**2,axis=0))));cfl=dt*maxspeed*N/(2*math.pi);assert cfl<.2 and np.isfinite(v).all()
   print('SEED20261693_PROGRESS',N,dt,i,t,cfl,time.time()-then,flush=True)
 prodlog=np.log([r['product']/C0 for r in dense]);pos=float(np.sum(np.maximum(np.diff(prodlog),0.)));Lrec=dense[-1]['L'];O=max(0.,pos-Lrec)
 # Original unshifted ledger, shifted separate; no continuation theorem or continuum record from samples.
 rec=dict(L=Lrec,O_sampled=O,positive_log_product_variation=pos,I_b=rows[-1]['Ib'],aug=rows[-1]['aug'],aug_shifted=rows[-1]['aug_shifted'],Arec_unshifted=rows[-1]['aug']-O,Arec_shifted=rows[-1]['aug_shifted']-O,deficit_unshifted=Lrec-(rows[-1]['aug']-O),deficit_shifted=Lrec-(rows[-1]['aug_shifted']-O),energy_res=rows[-1]['U']-rows[0]['U']+nuZ)
 report=dict(scope='Independent t0 fixed-resolution numerical periodic RK4 using verified unchanged original generator, strict spectral mask and original unshifted diagnostic definitions. Memory-light algebraically equivalent contractions, full native sampled fields. Dense f clock trapezoids and sampled product record only. No pressure jerk derivative or full true continuum bound. No reset or midstate padding.',seed=SEED,nu=NU,N=N,dt=dt,T=T,T0=T0,initial_generator=meta,rows=rows,dense=dense,integral_f=integ,energy_integral=nuZ,record=rec,prior_record=prior,gates=dict(max_tail=max(r['tail'] for r in dense),max_H2_edge=max(r['H2_edge_fraction'] for r in dense),min_chi=min(r['chi'] for r in dense),all_positive_record_active=all(r['chi']>1 for r in dense)),elapsed=time.time()-then)
 json.dump(report,open(out/'report.json','w'),sort_keys=True)
 print('SEED20261693_ACTUAL_FINAL',json.dumps({k:v for k,v in report.items() if k not in ('rows','dense','initial_generator')},sort_keys=True),flush=True)
if __name__=='__main__':main()
