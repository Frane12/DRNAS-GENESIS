#!/usr/bin/env python3
"""Actual archived periodic shear replay; complete triads grouped by equal sigma.
Receiver masks are unions of sampled cells only, NO full Theta_j or pressure B^p.
Each record cutoff is frozen from t=0 through its endpoint. Nontrivial finite donor selection.
Exact backward W on cellwise D and analytic integral for linearly interpolated source."""
import numpy as np,sys,json,hashlib,pathlib,os
from scipy import fft
def audit(d,M):
 p=pathlib.Path(d);param=dict(s.split('=',1) for s in (p/'parameters.txt').read_text().splitlines() if '=' in s)
 n=int(param['N']);K=int(param['K']);nu=float(param['nu'])
 h=np.genfromtxt(p/'history.csv',delimiter=',',names=True);rec=np.genfromtxt(p/'records.csv',delimiter=',',names=True);ids=rec['k'].astype(int)
 def read(path):
  a=np.fromfile(path,dtype='<c16').reshape(2*K+1,2*K+1,K+1,4);U=np.zeros((3,n,n,n//2+1),complex)
  q=np.arange(-K,K+1)%n;ix=np.ix_(q,q,np.arange(K+1))
  for i,j in enumerate((2,1,0)):U[i][ix]=a[:,:,:,j]
  return U
 k=np.array(np.broadcast_arrays(fft.fftfreq(n,1/n)[:,None,None],fft.fftfreq(n,1/n)[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
 l=np.sum(k*k,axis=0);mask=(np.max(abs(k),axis=0)<=K)&(l>0);wt=np.full(l.shape,2.);wt[:,:,0]=1;wt[:,:,-1]=1
 kfull=np.array(np.meshgrid(*([fft.fftfreq(n,1/n)]*3),indexing='ij')).astype(int);lfull=np.sum(kfull*kfull,axis=0);native=(np.max(abs(kfull),axis=0)<=K)&(lfull>0)
 def ip(a,b,w):return float(np.sum(w*np.sum((a.conj()*b).real,axis=0)))
 def pr(g):return (g-k*np.sum(k*g,axis=0)/np.where(l,l,1))*mask
 def FF(v):return fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
 def II(v):return fft.irfftn(v,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
 def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
 def N(u):return pr(FF(cross(II(u),II(1j*cross(k,u)))))
 def rhs(u):return N(u)-nu*l*u
 def full(u):return fft.fftn(II(u),axes=(-3,-2,-1),norm='forward',workers=1)
 def sample(f,x):return f[:,x[:,0]%n,x[:,1]%n,x[:,2]%n].T
 def modeid(x):return ((x[:,0]+K)*(2*K+1)+(x[:,1]+K))*(2*K+1)+x[:,2]+K
 # fixed complete cycles for each record, actual endpoints define selection.
 sets=[]
 for j in range(len(ids)-1):
  a,b=ids[j:j+2];cut=2**(.4*j);hh=l>cut*cut;high=native&(lfull>cut*cut)
  f0=full(read(p/f'record_{j}.f64'));f1=full(read(p/f'record_{j+1}.f64'))
  score=np.maximum(np.sum(abs(f0)**2,axis=0),np.sum(abs(f1)**2,axis=0))*lfull
  valid=np.flatnonzero(high);top=valid[np.argsort(score.ravel()[valid])[-M:]];ii=np.unravel_index(top,lfull.shape)
  donor=kfull[:,ii[0],ii[1],ii[2]].T;donor=np.unique(np.vstack([donor,-donor]),axis=0)
  dp=np.repeat(donor,len(donor),axis=0);dq=np.tile(donor,(len(donor),1));dr=dp+dq
  kr=np.sum(dr*dr,axis=1);dset={tuple(x) for x in donor};take=np.array([tuple(x) in dset for x in dr])
  dp,dq,dr,kr=[x[take] for x in (dp,dq,dr,kr)]
  keys=np.sort(np.stack([modeid(dp),modeid(dq),modeid(-dr)],axis=1),axis=1)
  gkeys,gidx=np.unique(keys,axis=0,return_inverse=True)
  sig=np.sum(dp*dp+dq*dq+dr*dr,axis=1);gsig=np.rint(np.bincount(gidx,weights=sig)/np.bincount(gidx)).astype(int)
  assert np.all(sig==gsig[gidx]);sigs,si=np.unique(gsig,return_inverse=True)
  sets.append(dict(j=j,a=int(a),b=int(b),cut=cut,hh=hh,dp=dp,dq=dq,dr=dr,kr=kr,gidx=gidx,ng=len(gkeys),sigs=sigs,si=si,nd=len(donor),T=[],Ts=[],Js=[],Jm=[],P=[],Q=[],Z=[],mom=[],Eerr=[],Herr=[]))
 u=read(p/'record_0.f64');E0=ip(u,u,wt)/2;mst=E0/(2*nu);Z0=ip(u,u,wt*l)/2
 zerr=0.;yerr=0.;cp=[]
 for z in range(ids[-1]+1):
  nn=N(u);Pfull=ip(u,nn,wt*l);Dfull=nu*ip(u,u,wt*l*l);zt=ip(u,u,wt*l)/2
  zerr=max(zerr,abs(2*zt-h['Z'][z]));yerr=max(yerr,abs(2*(Pfull-Dfull)-h['Y'][z]))
  for o in sets:
   if z>o['b']:continue
   dp,dq,dr,kr,g,ng,si=o['dp'],o['dq'],o['dr'],o['kr'],o['gidx'],o['ng'],o['si']
   v=u*o['hh'];fv=N(v)*o['hh'];mv=nn*o['hh']-fv
   pf=ip(v,fv,wt*l);av=ip(v,v,wt*l*l);gv=ip(v,v,wt*l);uv=ip(v,v,wt)
   cv=ip(v,1j*cross(k,v),wt);jv=ip(l*v,1j*cross(k,v),wt);den=gv-cv*cv/uv if uv else 0
   # Only positivity-preserving Gram formula; use direct determinant divided UGA for beta^2 a0^2.
   det=float(np.linalg.det([[uv,cv,gv],[cv,gv,jv],[gv,jv,av]]))
   gram=max(0.,det/(uv*gv*av)) if uv*gv*av>0 else 0.
   F=full(v);p0,q0,r0=sample(F,dp),sample(F,dq),sample(F,dr)
   oq=1j*np.cross(dq,q0);pp=np.cross(p0,oq);terms=kr*np.sum(r0.conj()*pp,axis=1)
   def group(w):return np.bincount(g,weights=w.real,minlength=ng)+1j*np.bincount(g,weights=w.imag,minlength=ng)
   def sigma(w):return np.bincount(si,weights=w.real,minlength=len(o['sigs']))
   def gs(src):
    f=full(src);a,b,c=sample(f,dp),sample(f,dq),sample(f,dr)
    dz=kr*(np.sum(c.conj()*pp,axis=1)+np.sum(r0.conj()*np.cross(a,oq),axis=1)+np.sum(r0.conj()*np.cross(p0,1j*np.cross(dq,b)),axis=1))
    return sigma(group(dz))
   T=group(terms);o['T'].append(T);o['Ts'].append(sigma(T));o['Js'].append(gs(fv));o['Jm'].append(gs(mv))
   o['P'].append(pf);o['Q'].append(pf-nu*av);o['Z'].append(zt);o['mom'].append(gram**2*gv**3)
   o['Eerr'].append(float(np.max(abs(group(terms/kr)))))
   o['Herr'].append(float(np.max(abs(group(np.sum(np.conj(1j*np.cross(dr,r0))*pp,axis=1))))))
  if z in ids[1:]:
   j=int(np.where(ids==z)[0][0]);ref=read(p/f'record_{j}.f64');cp.append(float(np.sqrt(ip(u-ref,u-ref,wt*(1+l)**2)/ip(ref,ref,wt*(1+l)**2))))
  if z==ids[-1]:break
  dt=h['t'][z+1]-h['t'][z];ff=nn-nu*l*u;g=rhs(u+dt*ff);q=rhs(u+.25*dt*(ff+g));u=pr(u+dt/6*(ff+g+4*q))
 out=[]
 for o in sets:
  j=o['j'];a=o['a'];b=o['b'];ts=h['t'][:b+1];dt=np.diff(ts)
  T=np.asarray(o['T']);S=np.asarray(o['Ts']);Js=np.asarray(o['Js']);Jm=np.asarray(o['Jm']);P=np.asarray(o['P']);Q=np.asarray(o['Q']);Z=np.asarray(o['Z']);mom=np.asarray(o['mom'])
  R=Z0*2**j;mj=float(np.sum(dt[a:]*(Z[a:b]+Z[a+1:b+1])/2));mu=mj/mst
  # all selected time cells, or sampled record advancement, or cheap receiver cells. Theta not available.
  base=np.zeros(b,dtype=bool);base[a:b]=True;runR=np.maximum.accumulate(Z)
  front=base&(runR[1:]>runR[:-1]+1e-14)
  gmid=mst*(mom[:-1]+mom[1:])/(nu**3*R*np.maximum(Z[:-1]+Z[1:],1e-300))
  masks={'all_record':base,'sampled_front':front}
  for Mtest in (1,10,100,1000,1e4,1e6):masks[f'front_g_le_{Mtest:g}']=front&(gmid<=Mtest*max(1,j))
  aheat=nu*o['sigs'].astype(float);x=dt[:,None]*aheat
  ex=np.exp(-x);I0=-np.expm1(-x)/aheat
  # I1 integral of (s/h) exp(-a(h-s)); stable enough x>1e-5, series for very small.
  I1=np.where(abs(x)<1e-4,dt[:,None]*(.5-x/6+x*x/24),(1+np.expm1(-x)/x)/aheat)
  jconv=lambda J:I0*J[:-1]+I1*(J[1:]-J[:-1])
  convs=jconv(Js);convm=jconv(Jm)
  local_def=S[1:]-(ex*S[:-1]+convs+convm)
  def dtint(t,m):return np.sum((dt*m).reshape((-1,)+(1,)*(t.ndim-1))*(t[:-1]+t[1:])/2,axis=0)
  setsout={}
  for name,D in masks.items():
   tg=dtint(T,D);A_D=float(dtint(np.sum(abs(T),axis=1),D));direct=dtint(S,D)
   tau=float(np.sum(abs(tg))/A_D) if A_D else 0
   lam=float(np.sum(np.maximum(direct,0))/A_D) if A_D else 0
   xi=float(max(float(direct.sum()),0)/A_D) if A_D else 0
   # exact W(t_k) and analytic integral against piecewise-linear J per cell.
   W=np.zeros_like(S)
   for z in range(b-1,-1,-1):W[z]=D[z]*I0[z]+ex[z]*W[z+1]
   old=W[0]*S[0];ds=dm=np.zeros_like(old)
   def source(J,conv):
    return np.sum(D[:,None]/aheat*dt[:,None]*(J[:-1]+J[1:])/2+(W[1:]-D[:,None]/aheat)*conv,axis=0)
   ds=source(Js,convs);dm=source(Jm,convm);X=old+ds+dm
   fullp=float(dtint(P,D));selp=float(direct.sum())
   phaseF=float(lam**4*dtint(mom,D)/(nu**3*R*mu)) if mu else 0.
   # This uses SELECTED lambda and actual full moments, NOT a bound on complete F.
   setsout[name]=dict(cells=int(D.sum()),duration=float(np.sum(dt[D])),tau=tau,lambda_sigma=lam,xi=xi,
     selected_sigma_positive=float(np.maximum(direct,0).sum()),selected_signed=selp,full_signed=fullp,
     selected_signed_coverage=selp/fullp if fullp else None,denominator=A_D,
     Duhamel_signed=float(X.sum()),Duhamel_positive=float(np.maximum(X,0).sum()),
     Duhamel_L1_error=float(abs(X-direct).sum()),Duhamel_signed_error=float((X-direct).sum()),
     old_signed=float(old.sum()),old_L1=float(abs(old).sum()),self_signed=float(ds.sum()),mixed_signed=float(dm.sum()),
     selected_phaseF_not_bound=phaseF,pressure_Bp=None)
  out.append(dict(j=j,cut=o['cut'],steps=b-a,history_steps=b,donors=o['nd'],complete_groups=o['ng'],sigma_count=len(o['sigs']),sigma_min=int(o['sigs'].min()),sigma_max=int(o['sigs'].max()),
    R=R,mj=mj,mu=mu,fullP_record=float(dtint(P,base)),fullQ_record=float(dtint(Q,base)),
    max_group_energy_error=max(o['Eerr']),max_group_helicity_error=max(o['Herr']),
    sigma_one_step_L1_max=float(abs(local_def).sum(axis=1).max()),sets=setsout))
 return dict(run=d,N=n,nu=nu,M=M,records=out,checkpoint_H2=cp,max_Zerr=zerr,max_Yerr=yerr,
 sha={f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in ['record_0.f64','record_1.f64','record_2.f64','history.csv','records.csv']})
if __name__=='__main__':
 for d in sys.argv[1:]:print(json.dumps(audit(d,int(os.environ.get('SIGMA_DONORS','384'))),separators=(',',':')),flush=True)
